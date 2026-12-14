#!/usr/bin/env python3
"""Targeted gVCF panel: MT-RNR1 (CPIC aminoglycoside ototoxicity) and FUT2 (secretor status).

MT-RNR1 (chrM:648-1601): evaluates every base against the CPIC MT-RNR1 allele functionality
table (built-in snapshot by default; pass --live-api to refresh from api.cpicpgx.org),
measuring heteroplasmy and per-base callability.

FUT2 (chr19:48,695,953-48,705,951): genotypes rs601338 (W143X / se428; GRCh38 ref G is
functional, A is nonsense) and rs1047781 (I129F / se385 weak-secretor allele), plus lists
other FUT2 variants in the local report.
"""
import argparse
import datetime
import json
import os
import re
import subprocess
import sys
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from carrier import paths as CP

DP_MIN, GQ_MIN = 10, 20
MTRNR1 = ("chrM", 648, 1601)
FUT2 = ("chr19", 48695953, 48705951)
FUT2_SITES = [
    ("rs601338", 48703417, "G", "A", "W143X (se428)", "nonsense; two copies = non-secretor"),
    ("rs1047781", 48703374, "A", "T", "I129F (se385)", "weak-secretor allele"),
]

CPIC_SNAPSHOT = {
    "m.1555A>G": "increased risk", "m.1494C>T": "increased risk", "m.1095T>C": "increased risk",
    "m.827A>G": "normal risk", "m.807A>C": "uncertain risk", "m.807A>G": "uncertain risk",
    "m.839A>G": "uncertain risk", "m.1537C>T": "uncertain risk", "m.960C>del": "uncertain risk",
    "m.961T>del": "uncertain risk", "m.961T>G": "uncertain risk", "m.669T>C": "uncertain risk",
    "m.747A>G": "uncertain risk", "m.988G>A": "uncertain risk", "m.1189T>C": "uncertain risk",
    "m.1520T>C": "uncertain risk", "m.786G>A": "uncertain risk", "m.1243T>C": "uncertain risk",
    "m.896A>G": "uncertain risk", "m.1556C>T": "uncertain risk", "m.930G>A": "uncertain risk",
    "m.951G>A": "uncertain risk", "m.663A>G": "uncertain risk", "m.961T>del+Cn": "uncertain risk",
}


def run(cmd, check=True):
    p = subprocess.run(cmd, capture_output=True)
    out = p.stdout.decode("utf-8", errors="replace")
    err = p.stderr.decode("utf-8", errors="replace")
    if check and p.returncode != 0:
        raise SystemExit(f"ERROR running {' '.join(cmd[:3])}:\n{err[-800:]}")
    return out, err, p.returncode


def curl_json(url, data=None):
    cmd = ["curl", "-s", "--max-time", "40", "-H", "Accept: application/json"]
    if data is not None:
        cmd += ["-H", "Content-Type: application/json", "-X", "POST", "-d", json.dumps(data)]
    cmd.append(url)
    out, _, rc = run(cmd, check=False)
    if rc != 0 or not out.strip():
        return None
    try:
        return json.loads(out)
    except ValueError:
        return None


def preflight(gvcf, bcf):
    gvcf = Path(gvcf)
    if not gvcf.exists():
        raise SystemExit(f"ERROR: gVCF not found: {gvcf}")
    if not (Path(str(gvcf) + ".tbi").exists() or Path(str(gvcf) + ".csi").exists()):
        raise SystemExit(f"ERROR: missing .tbi/.csi index beside {gvcf}")
    hdr, _, _ = run([bcf, "view", "-h", str(gvcf)])
    contigs = set(re.findall(r"##contig=<ID=([^,>]+)", hdr))
    miss = {"chrM", "chr19"} - contigs
    if miss:
        raise SystemExit(f"ERROR: gVCF lacks contig(s) {sorted(miss)}")
    samples = run([bcf, "query", "-l", str(gvcf)])[0].split()
    return samples[0] if samples else "sample"


def parse_records(gvcf, chrom, start, end, bcf):
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/END\t[%GT]\t[%AD]\t[%DP]\t[%GQ]\t[%MIN_DP]\t[%AF]\n"
    out, err, rc = run([bcf, "query", "-r", f"{chrom}:{start}-{end}", "-f", fmt, str(gvcf)], check=False)
    if rc != 0:
        fmt = "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/END\t[%GT]\t[%AD]\t[%DP]\t[%GQ]\t.\t.\n"
        out, err, rc = run([bcf, "query", "-r", f"{chrom}:{start}-{end}", "-f", fmt, str(gvcf)], check=False)
        if rc != 0:
            raise SystemExit("ERROR: bcftools query failed:\n" + err[-800:])
    recs = []
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue

        def num(x):
            try:
                return int(float(x))
            except ValueError:
                return None

        pos = int(f[1])
        endv = num(f[5])
        alts = [a for a in f[3].split(",") if a not in ("<NON_REF>", "<*>", ".", "*")]
        ad = [num(x) for x in f[7].split(",")] if f[7] not in (".", "") else []
        recs.append({
            "chrom": f[0], "pos": pos, "ref": f[2], "alts": alts, "filter": f[4],
            "end": endv if endv else pos + len(f[2]) - 1, "gt": f[6], "ad": ad,
            "dp": num(f[8]), "gq": num(f[9]), "min_dp": num(f[10]), "af": f[11],
        })
    return recs


def depth_of(r):
    return r["min_dp"] if (not r["alts"] and r["min_dp"] is not None) else r["dp"]


def confident(r):
    d = depth_of(r)
    return d is not None and d >= DP_MIN and r["gq"] is not None and r["gq"] >= GQ_MIN


def site_status(recs, pos, ref, alt):
    for r in recs:
        if r["alts"] and r["pos"] == pos:
            gt = re.split(r"[/|]", r["gt"])
            names = [r["ref"]] + r["alts"]
            letters = []
            for g in gt:
                if g in (".", ""):
                    letters.append(".")
                else:
                    i = int(g)
                    letters.append(names[i] if i < len(names) else "?")
            n_alt = sum(1 for x in letters if x == alt)
            if "." in letters:
                return "nocall", r, letters
            if any(x not in (ref, alt) for x in letters):
                return "other", r, letters
            return {0: "ref", 1: "het", 2: "hom"}.get(n_alt, "other"), r, letters
    for r in recs:
        if not r["alts"] and r["pos"] <= pos <= r["end"]:
            if confident(r):
                return "ref", r, [ref, ref]
            return "nocall", r, []
    return "nocall", None, []


def allele_fraction(r):
    if not r or len(r["ad"]) < 2 or any(x is None for x in r["ad"]):
        return None
    tot = sum(r["ad"])
    return (sum(r["ad"][1:]) / tot) if tot else None


def hgvs_m(r, alt):
    ref = r["ref"]
    if len(ref) == 1 and len(alt) == 1:
        return f"m.{r['pos']}{ref}>{alt}"
    if len(ref) > len(alt) and ref.startswith(alt):
        d = ref[len(alt):]
        p0 = r["pos"] + len(alt)
        return f"m.{p0}{d}>del" if len(d) == 1 else f"m.{p0}_{p0 + len(d) - 1}del"
    if len(alt) > len(ref) and alt.startswith(ref):
        return f"m.{r['pos'] + len(ref) - 1}_{r['pos'] + len(ref)}ins{alt[len(ref):]}"
    return f"m.{r['pos']}{ref}>{alt}"


def cpic_table(live_api):
    if live_api:
        d = curl_json("https://api.cpicpgx.org/v1/allele?genesymbol=eq.MT-RNR1&select=name,clinicalfunctionalstatus")
        if isinstance(d, list) and d:
            t = {}
            for x in d:
                s = (x.get("clinicalfunctionalstatus") or "").lower()
                t[x["name"]] = s.replace(" of aminoglycoside-induced hearing loss", "")
            return t, "CPIC API (live)"
    return dict(CPIC_SNAPSHOT), "built-in CPIC snapshot"


def eval_mtrnr1(gvcf, bcf, live_api):
    chrom, s, e = MTRNR1
    recs = parse_records(gvcf, chrom, s, e, bcf)
    covered = set()
    for r in recs:
        if confident(r) or (r["alts"] and r["dp"] and r["dp"] >= DP_MIN):
            for p in range(max(s, r["pos"]), min(e, r["end"]) + 1):
                covered.add(p)
    table, src = cpic_table(live_api)
    found = []
    for r in recs:
        if not r["alts"] or r["pos"] < s or r["pos"] > e:
            continue
        for a in r["alts"]:
            name = hgvs_m(r, a)
            cls = table.get(name)
            if cls is None and "del" in name:
                for k, v in table.items():
                    if k.startswith(name.split("del")[0]) and "del" in k:
                        cls = v
            found.append({
                "name": name, "class": cls or "not in CPIC table",
                "af": allele_fraction(r), "dp": r["dp"], "gq": r["gq"], "filter": r["filter"], "gt": r["gt"],
            })
    depths = [depth_of(r) for r in recs if depth_of(r) is not None]
    return {
        "covered": len(covered), "len": e - s + 1, "found": found, "src": src,
        "median_depth": sorted(depths)[len(depths) // 2] if depths else None,
        "named": {k: v for k, v in table.items() if v == "increased risk"},
    }


def eval_fut2(gvcf, bcf):
    chrom, s, e = FUT2
    recs = parse_records(gvcf, chrom, s, e, bcf)
    sites = []
    for rid, pos, ref, alt, label, meaning in FUT2_SITES:
        st, r, letters = site_status(recs, pos, ref, alt)
        qc_ok = bool(r) and (confident(r) if not r["alts"] else (r["dp"] or 0) >= DP_MIN and (r["gq"] or 0) >= GQ_MIN)
        sites.append({
            "rsid": rid, "pos": pos, "ref": ref, "alt": alt, "label": label, "meaning": meaning,
            "status": st, "letters": letters, "dp": depth_of(r) if r else None, "gq": r["gq"] if r else None,
            "af": allele_fraction(r) if r and r["alts"] else None, "qc_ok": qc_ok, "filter": r["filter"] if r else None,
        })
    others = [r for r in recs if r["alts"] and s <= r["pos"] <= e and r["pos"] not in {x[1] for x in FUT2_SITES}]
    calls = {x["rsid"]: x for x in sites}
    w, sx = calls["rs601338"], calls["rs1047781"]
    if not (w["qc_ok"] and sx["qc_ok"]) or "nocall" in (w["status"], sx["status"]) or "other" in (w["status"], sx["status"]):
        verdict = "indeterminate (named site failed QC or no-call)"
    else:
        dead = {"ref": 0, "het": 1, "hom": 2}[w["status"]]
        weak = {"ref": 0, "het": 1, "hom": 2}[sx["status"]]
        if dead == 2:
            verdict = "non-secretor (homozygous W143X)"
        elif dead == 1 and weak >= 1:
            verdict = f"secretor or weak secretor (1x W143X + {weak}x se385; depends on cis/trans phase)"
        elif dead == 1:
            verdict = "secretor (heterozygous W143X)"
        elif weak == 2:
            verdict = "weak secretor (homozygous se385)"
        elif weak == 1:
            verdict = "secretor (heterozygous se385)"
        else:
            verdict = "secretor (no W143X or se385)"
    return {"sites": sites, "others": others, "verdict": verdict}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gvcf", help="input GRCh38 gVCF (.gvcf.gz); defaults to CARRYSCAN_GVCF or input/*.gvcf.gz")
    ap.add_argument("--out-local", default=str(CP.LOCAL))
    ap.add_argument("--live-api", action="store_true", help="refresh CPIC MT-RNR1 allele table from api.cpicpgx.org")
    a = ap.parse_args()

    bcf = CP.tool("bcftools")
    gvcf = CP.find_gvcf(a.gvcf)
    if not gvcf or not gvcf.exists():
        sys.exit("ERROR: no input gVCF found. Pass --gvcf PATH or set CARRYSCAN_GVCF.")
    sample = preflight(gvcf, bcf)
    stamp = datetime.datetime.now().strftime("%Y-%m-%d_%H%M")
    mt = eval_mtrnr1(gvcf, bcf, a.live_api)
    fu = eval_fut2(gvcf, bcf)

    inc = [x for x in mt["found"] if x["class"] == "increased risk"]
    cov = mt["covered"] / mt["len"]
    if inc:
        mt_verdict = "INCREASED RISK: " + ", ".join(
            f"{x['name']} ({f'{100 * x['af']:.0f}%' if x['af'] is not None else 'unknown'} heteroplasmy)" for x in inc
        )
    elif cov >= 0.99:
        mt_verdict = f"normal risk: none of {', '.join(sorted(mt['named']))} detected ({mt['covered']}/{mt['len']} bp called)"
    else:
        mt_verdict = f"no increased-risk variant called, but incomplete coverage ({mt['covered']}/{mt['len']} bp)"

    L = [
        f"# MT-RNR1 & FUT2 Panel ({stamp}, LOCAL ONLY)", "",
        f"Source: {gvcf.name} (sample {sample}). QC floor: DP >= {DP_MIN}, GQ >= {GQ_MIN}.", "",
        "## MT-RNR1 (aminoglycoside-induced hearing loss, chrM:648-1601)", "",
        f"- Result: **{mt_verdict}**",
        f"- Median depth: {mt['median_depth']}; CPIC table: {mt['src']}", "",
    ]
    if mt["found"]:
        L += ["| variant | CPIC class | heteroplasmy | depth | GQ | filter | GT |", "|---|---|---|---|---|---|---|"]
        for x in mt["found"]:
            L.append(
                f"| {x['name']} | {x['class']} | {f'{100 * x['af']:.1f}%' if x['af'] is not None else 'n/a'} | "
                f"{x['dp']} | {x['gq']} | {x['filter']} | {x['gt']} |"
            )
    else:
        L.append("No variant calls in MT-RNR1.")
    L += ["", "## FUT2 Secretor Status (chr19:48,695,953-48,705,951)", "", f"- Result: **{fu['verdict']}**", ""]
    L += ["| site | label | pos | genotype | depth | GQ | QC | filter |", "|---|---|---|---|---|---|---|---|"]
    for x in fu["sites"]:
        L.append(
            f"| {x['rsid']} | {x['label']} | {x['pos']} | {'/'.join(x['letters']) or 'no call'} | "
            f"{x['dp']} | {x['gq']} | {'pass' if x['qc_ok'] else 'FAIL'} | {x['filter']} |"
        )
    L += ["", "### Other FUT2 variant calls", ""]
    if fu["others"]:
        L += ["| pos | ref | alt | GT | depth | GQ | alt fraction |", "|---|---|---|---|---|---|---|"]
        for r in fu["others"]:
            af = allele_fraction(r)
            L.append(
                f"| {r['pos']} | {r['ref']} | {','.join(r['alts'])} | {r['gt']} | {r['dp']} | {r['gq']} | "
                f"{f'{af:.2f}' if af is not None else 'n/a'} |"
            )
    else:
        L.append("None.")
    L.append("")

    out_dir = Path(a.out_local)
    out_dir.mkdir(parents=True, exist_ok=True)
    f_lo = out_dir / f"mtrnr1_fut2_{stamp}.local.md"
    f_lo.write_text("\n".join(L) + "\n")
    print(f"wrote (local): {f_lo}")


if __name__ == "__main__":
    main()
