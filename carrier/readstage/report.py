#!/usr/bin/env python3
"""Render Stage 4 results.json into a local full report, a share-safe QC summary, and PharmCAT outside calls."""
import argparse
from dataclasses import dataclass
import json
import re
import subprocess
import sys
import time
from pathlib import Path

CPIC_SNAPSHOT = {
    "*1": 1.0, "*2": 1.0, "*33": 1.0, "*35": 1.0,
    "*3": 0.0, "*4": 0.0, "*5": 0.0, "*6": 0.0, "*7": 0.0, "*8": 0.0, "*11": 0.0, "*12": 0.0,
    "*13": 0.0, "*15": 0.0, "*36": 0.0, "*40": 0.0, "*42": 0.0, "*68": 0.0,
    "*9": 0.25, "*10": 0.25, "*41": 0.25,
    "*14": 0.5, "*17": 0.5, "*29": 0.5, "*49": 0.5,
}


@dataclass(frozen=True, slots=True)
class ReadstageShareQC:
    """Share-safe Stage 4 QC summary (no genotypes, CNs, repeats, or exon gene names unless share_pgx)."""

    stamp: str
    qc_lines: tuple[str, ...]
    pgx_lines: tuple[str, ...] = ()


def cpic_activity(live_api=False, no_net=False):
    if live_api and not no_net:
        p = subprocess.run(
            ["curl", "-s", "-m", "30", "https://api.cpicpgx.org/v1/allele?genesymbol=eq.CYP2D6&select=name,activityvalue"],
            capture_output=True,
        )
        try:
            d = json.loads(p.stdout.decode("utf-8", "replace"))
            t = {}
            for x in d:
                try:
                    t[x["name"]] = float(x["activityvalue"])
                except (TypeError, ValueError):
                    t[x["name"]] = None
            if t:
                return t, "CPIC API (live)"
        except ValueError:
            pass
    return dict(CPIC_SNAPSHOT), "built-in CPIC snapshot"


def hap_activity(h, table):
    tot, unk = 0.0, []
    for part in h.split("+"):
        m = re.fullmatch(r"(\*\d+(?:\.\d+)?)(?:x(\d+|N))?", part.strip())
        if not m:
            unk.append(part)
            continue
        a, n = m.group(1), m.group(2)
        v = table.get(a)
        if v is None:
            unk.append(a)
            continue
        k = 2 if n == "N" else int(n) if n else 1
        tot += v * k
    return (None if unk else tot), unk


def phenotype(score):
    if score is None:
        return "indeterminate"
    if score == 0:
        return "poor metabolizer"
    if score < 1.25:
        return "intermediate metabolizer"
    if score <= 2.25:
        return "normal metabolizer"
    return "ultrarapid metabolizer"


def cyp2d6_block(c, table, src):
    out, call = [], None
    gt = c.get("genotype")
    out.append(
        f"- Cyrius genotype: **{gt}** (filter {c.get('filter')}); CYP2D6+CYP2D7 total CN {c.get('total_cn')}, "
        f"CYP2D7 spacer CN {c.get('spacer_cn')}, CNV group {c.get('cnv_group')}"
    )
    if gt and gt != "None" and c.get("filter") in ("PASS", "More_than_one_possible_genotype"):
        rows = []
        for opt in gt.split(";"):
            scores = [hap_activity(h, table) for h in opt.split("/")]
            if any(s is None for s, _ in scores):
                unk = sorted({u for _, us in scores for u in us})
                rows.append((opt, None, f"no CPIC activity value for {', '.join(unk)}"))
            else:
                sc = sum(s for s, _ in scores)
                rows.append((opt, sc, phenotype(sc)))
        for opt, sc, ph in rows:
            out.append(f"- {opt}: activity score {sc if sc is not None else 'n/a'} -> {ph}")
        phs = {ph for _, _, ph in rows}
        if (len(rows) == 1 or len(phs) == 1) and rows[0][1] is not None:
            call = rows[0]
        out.append(f"- Activity values: {src}. PharmCAT outside-call export matches this call.")
    return out, call


def render_share_qc(doc: ReadstageShareQC) -> str:
    if not isinstance(doc, ReadstageShareQC):
        raise TypeError("render_share_qc requires a ReadstageShareQC")
    out = [f"# Read stage QC ({doc.stamp})", ""]
    if doc.pgx_lines:
        out.extend(doc.pgx_lines)
    out += ["## QC", ""] + list(doc.qc_lines) + ["", "Detailed findings are written only to the local report."]
    return "\n".join(out) + "\n"


def render_reports(R, bait="n/a", stamp=None, *, share_pgx=False, live_api=False, no_net=False):
    stamp = stamp or time.strftime("%Y-%m-%d_%H%M")
    pgx_share = []
    Lc = [f"# Read stage — full results ({stamp}, LOCAL ONLY)", ""]
    errs = R.get("_errors", {})
    qc = [
        f"- Proband sex: {R.get('proband_sex', 'XY')}",
        f"- Bait: {bait}",
        f"- Depth estimate (3,000 normalization regions): {R.get('norm', {}).get('depth_est')}x "
        f"(region MAD {R.get('norm', {}).get('mad', 0):.1%})",
    ]
    if errs:
        qc.append("- Failed callers: " + ", ".join(sorted(errs)) + " (see callers.log)")
    outside = []

    if "cyp2d6" in R:
        table, src = cpic_activity(live_api=live_api, no_net=no_net)
        lines, call = cyp2d6_block(R["cyp2d6"], table, src)
        if call:
            outside.append(("CYP2D6", call[0]))
        if share_pgx:
            pgx_share += ["## CYP2D6 (Cyrius)", ""] + lines + [""]
        Lc += ["## CYP2D6 (Cyrius)", ""] + lines + ["", "```", json.dumps(R["cyp2d6"], indent=1), "```", ""]
        qc.append(f"- CYP2D6: Cyrius ran (filter {R['cyp2d6'].get('filter')})")

    if "hla" in R:
        g = R["hla"]["genes"]
        hla_lines = ["## HLA class I (T1K, IPD-IMGT/HLA)", ""]
        for gene in ("HLA-A", "HLA-B", "HLA-C"):
            al = g.get(gene, [])
            if al:
                first = lambda x: x["allele"].split(",")[0]
                good = [x for x in al if x["quality"] >= 5]
                txt = " / ".join(
                    f"{first(x)} (quality {x['quality']}"
                    + (f", {len(x['allele'].split(','))} equivalent names" if "," in x["allele"] else "")
                    + ")"
                    for x in al
                )
                note = ""
                if len(al) == 1:
                    note = " (homozygous)"
                elif len(good) < 2:
                    note = " (second allele low support; not passed to PharmCAT)"
                hla_lines.append(f"- {gene}: {txt}{note}")
                if gene in ("HLA-A", "HLA-B") and ((len(al) == 1 and al[0]["quality"] >= 5) or len(good) == 2):
                    def two_field(x):
                        m = re.match(r"HLA-[A-Z0-9]+(\*\d+:\d+)", first(x))
                        return m.group(1) if m else first(x)
                    two = al * 2 if len(al) == 1 else good
                    outside.append((gene, "/".join(two_field(x) for x in two[:2])))
            else:
                hla_lines.append(f"- {gene}: no call")
        fl = R["hla"].get("cpic_flags", [])
        hla_lines.append(
            "- CPIC-relevant alleles: "
            + (", ".join(f"{f['allele']} ({f['relevance']})" for f in fl) if fl else "none of B*57:01, B*58:01, B*15:02, A*31:01")
        )
        hla_lines.append("")
        if share_pgx:
            pgx_share += hla_lines
        Lc += hla_lines
        Lc += ["### All T1K HLA calls", "", "| gene | alleles |", "|---|---|"]
        for gene, al in sorted(g.items()):
            Lc.append(f"| {gene} | " + "; ".join(f"{x['allele']} ab {x['abundance']:.1f} q {x['quality']}" for x in al) + " |")
        Lc.append("")
        qc.append(f"- HLA: T1K called {len(g)} genes")

    if "str" in R:
        S = R["str"]
        flagged = [x for x in S if x.get("ranges_apply") and any(c not in ("normal", "below normal range") for c in x.get("class", []))]
        big = [x for x in S if not x.get("ranges_apply") and x.get("delta") and max(x["delta"]) >= 10 and x.get("role") == "pathogenic motif"]
        Lc += [
            "## Repeat loci (ExpansionHunter 5; Illumina disease catalog + STRchive)", "",
            f"{len(S)} repeat variants genotyped; STRchive ranges applied at {sum(1 for x in S if x.get('ranges_apply'))}.", "",
            f"Outside normal range: {len(flagged)}; >=10 units above reference where ranges do not apply: {len(big)}.", "",
            "| locus | gene | inheritance | genotype (CI) | hg38 ref | class | ranges (normal / intermediate / pathogenic) | tags |",
            "|---|---|---|---|---|---|---|---|",
        ]
        for x in sorted(S, key=lambda x: (0 if x in flagged else 1 if x in big else 2, x["locus"])):
            rg = x.get("ranges")
            rgs = f"{rg['normal']} / {rg['intermediate']} / {rg['pathogenic_from']}" if rg else "not applied"
            tags = ", ".join(t for t in x.get("tags", []) if t in ("paternal_expansion", "maternal_expansion", "anticipation", "somatic_instability"))
            Lc.append(
                f"| {x['variant']} | {x.get('gene') or ''} | {','.join(x.get('inheritance') or [])} | "
                f"{x.get('genotype')} ({x.get('ci')}) | {x.get('ref_call')} | {', '.join(x.get('class', []))} | "
                f"{rgs} | {tags} |"
            )
        Lc.append("")
        qc.append(f"- Repeats: {len(S)} variants genotyped, {sum(1 for x in S if not x.get('genotype'))} no-calls")

    if "gba" in R:
        t = R["gba"]["tsv"]
        Lc += ["## GBA1 (Gauchian)", ""] + [f"- {k}: {v}" for k, v in t.items() if k != "Sample"] + [""]
        qc.append("- GBA1: Gauchian ran" + (" (call present)" if t else ""))

    if "hba" in R:
        h = R["hba"]
        Lc += [
            "## Alpha-globin (HBA1/HBA2)", "",
            f"- Call: **{h['call']}** ({h['confidence']})",
            f"- Calibration: {h.get('calibration')}", "",
            "| segment | copies (calibrated) | SD | raw | reads |", "|---|---|---|---|---|",
        ]
        for k, v in h["segments"].items():
            Lc.append(f"| {k} | {v['calibrated']} | {v['sd']} | {v['raw']} | {v['reads']} |")
        Lc += ["", "Best-fitting patterns (chi-square): " + "; ".join(f"{n} {c}" for c, n in h["fit"]), ""]
        qc.append(f"- Alpha-globin: {'confident call' if h['confidence'] == 'confident' else 'indeterminate'}")

    if "exon" in R:
        e = R["exon"]
        Lc += [
            "## Exon copy number (MANE coding exons, MAPQ >= 20)", "",
            f"- Exons: {e['exons_total']:,}; assessed {e['exons_assessed']:,}; low bait capture {e['exons_low_capture']:,}; "
            f"noise SD {e['sd_log2']} (log2); panel of normals: {'yes' if e['pon'] else 'no'}", "",
        ]
        if e["candidates"]:
            Lc += ["| gene | change | exons | mean log2 | z | het sites | balanced het | allelic test |", "|---|---|---|---|---|---|---|---|"]
            for c in sorted(e["candidates"], key=lambda c: -c["z"]):
                Lc.append(
                    f"| {c['gene']} | {c['state']} | {','.join(c['exons'])} | {c['mean_log2']} | {c['z']} | "
                    f"{c.get('het_sites', 'n/a')} | {c.get('balanced_het_sites', 'n/a')} | {c.get('allelic', '')} |"
                )
        else:
            Lc.append("No exon run passed thresholds.")
        kept = sum(1 for c in e["candidates"] if not str(c.get("allelic", "")).startswith("refuted"))
        Lc += ["", f"Candidates not refuted by allelic evidence: {kept}", ""]
        qc.append(f"- Exon CNV: {e['exons_assessed']:,} exons assessed, noise SD {e['sd_log2']}")

    Lc += ["## QC", ""] + qc
    if errs:
        Lc += ["", "## Caller errors", ""] + [f"- {k}: {v[:600]}" for k, v in errs.items()]
    if outside:
        Lc += ["", f"PharmCAT outside calls written for: {', '.join(g for g, _ in outside)}"]

    share_doc = ReadstageShareQC(stamp=stamp, qc_lines=tuple(qc), pgx_lines=tuple(pgx_share))
    return share_doc, "\n".join(Lc) + "\n", outside


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--share", required=True, help="directory for share-safe QC summary")
    ap.add_argument("--local", required=True, help="directory for local full report")
    ap.add_argument("--share-pgx", action="store_true", help="include CYP2D6 & HLA class I PGx calls in share-safe file")
    ap.add_argument("--live-api", action="store_true", help="opt-in: fetch live CPIC CYP2D6 activity table")
    ap.add_argument("--no-net", action="store_true", help="use built-in CPIC snapshot without network call (default)")
    ap.add_argument("--open", dest="open_files", action="store_true", help="open output files on macOS")
    a = ap.parse_args()

    run = Path(a.run)
    R = json.loads((run / "results.json").read_text())
    stamp = time.strftime("%Y-%m-%d_%H%M")
    bait = (run / "bait.done").read_text().strip() if (run / "bait.done").exists() else "n/a"
    share_doc, local_md, outside = render_reports(
        R, bait=bait, stamp=stamp, share_pgx=a.share_pgx, live_api=a.live_api, no_net=a.no_net,
    )
    if outside:
        (run / "pharmcat_outside_calls.tsv").write_text("".join(f"{g}\t{d}\n" for g, d in outside))

    Path(a.share).mkdir(parents=True, exist_ok=True)
    Path(a.local).mkdir(parents=True, exist_ok=True)
    f_ok = Path(a.share) / f"readstage_qc_{stamp}.md"
    f_lo = Path(a.local) / f"readstage_{stamp}.local.md"
    f_ok.write_text(render_share_qc(share_doc))
    f_lo.write_text(local_md)
    print(f"local:      {f_lo}\nshare-safe: {f_ok}")
    if a.open_files and sys.platform == "darwin":
        for f in (f_lo, f_ok):
            subprocess.run(["open", "-R", str(f)])
            subprocess.run(["open", str(f)])


if __name__ == "__main__":
    main()
