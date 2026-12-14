#!/usr/bin/env python3
"""Generate human-readable report, calls CSV, clinic screening request, and share-safe QC summary."""
import argparse
import collections
from collections.abc import Mapping, Sequence
import csv
from dataclasses import dataclass
import sqlite3
import sys
import textwrap
from pathlib import Path
from typing import Any

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import data as D
from carrier import lib
from carrier import paths as CP

W = 96

# Always included on clinical screening requests because standard short-read sequencing alone misses common alleles
STANDING = [
    ("SMN1", "Spinal muscular atrophy",
     "SMN1 copy number (MLPA/qPCR or validated NGS) plus the c.*3+80T>G silent-carrier SNP; report residual risk for 2 copies"),
    ("HBA1/HBA2", "Alpha-thalassemia",
     "deletion/duplication analysis of the alpha-globin cluster (-a3.7, -a4.2, --SEA, --MED, --FIL, --THAI) plus sequencing"),
    ("FMR1", "Fragile X syndrome",
     "CGG repeat sizing with AGG interruptions (required for egg source / XX partner)"),
    ("HBB", "Beta-thalassemia, sickle cell disease",
     "full HBB sequencing (CBC/hemoglobin electrophoresis as backup)"),
    ("CFTR", "Cystic fibrosis",
     "full CFTR sequencing with deletion/duplication analysis, not a fixed mutation panel"),
]

LOWAF_TAG = {
    "lowaf_artifact": "set aside: low-fraction library artifact",
    "possible_mosaic": "possible mosaic, low fraction",
}


@dataclass(frozen=True, slots=True)
class ShareSafeQC:
    """Run-level QC summary with no findings, gene names, or coordinates."""

    stamp: str
    sex: str
    stage2_finished: str
    stage2_minutes: float
    input_clinvar: str
    input_gencc: str
    input_gff: str
    tier_a_genes: str
    tier_b_genes: str
    founders_resolved: str
    founders_total: str
    founders_readable: int
    founders_count: int
    nonref_calls_checked: str
    stage3_line: str
    gvcf_has_min_dp: str
    callability_line: str
    tests_line: str


def build_share_qc(
    run_name: str,
    info: Mapping[str, Any],
    founders: Sequence[Mapping[str, Any]],
    callab_fractions: Sequence[float],
    tests_summary: str = "",
) -> ShareSafeQC:
    fr = sorted(callab_fractions)
    s3_line = (
        f"stage 3 finished {info['stage3_finished']} in {int(info.get('stage3_seconds', 0)) / 60:.1f} min; "
        f"reference tables built {info.get('stage3_table_built', '?')}"
        if "stage3_finished" in info
        else "stage 3 not run"
    )
    cal_line = (
        f"disease-gene coding callability: median {fr[len(fr) // 2]:.3f}; "
        f">=99% in {sum(1 for x in fr if x >= 0.99)}/{len(fr)} genes; <90% in {sum(1 for x in fr if x < 0.90)}"
        if fr
        else ""
    )
    return ShareSafeQC(
        stamp=run_name.replace("carrier_", ""),
        sex=str(info.get("proband_sex", "XY")),
        stage2_finished=str(info.get("stage2_finished", "?")),
        stage2_minutes=int(info.get("stage2_seconds", 0)) / 60.0,
        input_clinvar=str(info.get("input_clinvar", "?")),
        input_gencc=str(info.get("input_gencc", "?")),
        input_gff=str(info.get("input_gff", "?")),
        tier_a_genes=str(info.get("build_genes_tier_A")),
        tier_b_genes=str(info.get("build_genes_tier_B")),
        founders_resolved=str(info.get("build_founders_resolved")),
        founders_total=str(info.get("build_founders_total")),
        founders_readable=sum(1 for f in founders if f.get("status") in ("CARRIER", "CONFIRMED_REFERENCE")),
        founders_count=len(founders),
        nonref_calls_checked=str(info.get("nonref_calls_checked")),
        stage3_line=s3_line,
        gvcf_has_min_dp=str(info.get("gvcf_has_MIN_DP")),
        callability_line=cal_line,
        tests_line=tests_summary.strip(),
    )


def render_share_qc(qc: ShareSafeQC) -> str:
    if not isinstance(qc, ShareSafeQC):
        raise TypeError("render_share_qc requires a ShareSafeQC")
    lines = [
        "CARRIER SCAN — QC ONLY (no findings)",
        f"run {qc.stamp} (sex={qc.sex})",
        f"stage 2 finished {qc.stage2_finished} in {qc.stage2_minutes:.1f} min",
        f"inputs: ClinVar {qc.input_clinvar}, GenCC {qc.input_gencc}, Ensembl {qc.input_gff}",
        f"gene universe: tier A {qc.tier_a_genes}, tier B {qc.tier_b_genes}",
        f"founder sites resolved {qc.founders_resolved}/{qc.founders_total}; "
        f"readable {qc.founders_readable}/{qc.founders_count}",
        f"non-reference calls checked: {qc.nonref_calls_checked}",
        qc.stage3_line,
        f"gVCF has MIN_DP: {qc.gvcf_has_min_dp}",
    ]
    if qc.callability_line:
        lines.append(qc.callability_line)
    if qc.tests_line:
        lines.append(f"tests: {qc.tests_line}")
    return "\n".join(lines) + "\n"


def wrap(s, indent=4):
    return textwrap.fill(s, W, initial_indent=" " * indent, subsequent_indent=" " * (indent + 2))


def pick_conditions(clinvar_disease, gene_diseases, n=3):
    names = [d.strip() for d in (clinvar_disease or "").replace("; ", "|").split("|") if d.strip()]
    names = [d for d in names if not any(g in d.lower() for g in D.GENERIC_CONDITIONS)]
    ref = set(w for w in (gene_diseases or "").lower().replace("-", " ").split() if len(w) > 3)
    names.sort(key=lambda d: -len(ref & set(d.lower().replace("-", " ").split())))
    seen, out = set(), []
    for d in names:
        if d.lower() not in seen:
            seen.add(d.lower())
            out.append(d)
    return "; ".join(out[:n])


def het_affected(c, genes):
    return c["gene"] in D.HET_AFFECTED


def report_bins(c, genes):
    b = c["bins"].split(";")
    if "recessive" in b and "dominant" in b:
        if het_affected(c, genes):
            return b, False
        return [x for x in b if x != "dominant"], True
    return b, False


def pct(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return ""
    if v == 0:
        return "0"
    return f"{v * 100:.3g}%"


def variant_line(c):
    name = c.get("clinvar_name") or (f"{c['gene']} {c['protein_change']}".strip() if c.get("protein_change") else "")
    return f"{name}  [{c['vcf_id']}]" if name else c["vcf_id"]


def describe_pred(c, bin_):
    p = c["p_pathogenic"]
    label = {
        "3_missense_predicted": "rare missense",
        "4_splice_predicted": "possible splice effect",
        "5_inframe": "in-frame length change",
    }.get(c["class"], c["class"])
    out = [
        f"  {c['gene']}  —  {c['zygosity']}, reaches {c['reaches']}  —  predicted {label}: "
        f"probability pathogenic ~{float(p) * 100:.0f}%  ({c['confidence'].upper()})"
    ]
    out.append(wrap("variant: " + (f"{c['gene']} {c['protein_change']}  " if c["protein_change"] else "") + f"[{c['vcf_id']}]"))
    ev = [f"consequence {c['consequence']}"]
    if c["revel"] != "":
        ev.append(f"REVEL {float(c['revel']):.3f}")
    if c["alphamissense"] != "":
        ev.append(f"AlphaMissense {float(c['alphamissense']):.3f} ({c['am_class'].replace('_', ' ')})")
    if c["spliceai"] != "":
        ev.append(f"SpliceAI {c['spliceai']}")
    bs2 = int(c.get("bs2_points") or 0)
    if bs2:
        ev.append(
            f"scored by {c['evidence_tool']} {int(c['raw_points']):+d}, gnomAD homozygotes {bs2:+d} "
            f"(ClinGen BS2; recessive onset {c.get('gene_onset') or 'unknown'}) = {c['evidence_points']} point(s)"
        )
    else:
        ev.append(f"scored by {c['evidence_tool']}, {c['evidence_points']} ClinGen point(s)")
    out.append(wrap("evidence: " + "; ".join(ev)))
    if c["gnomad_status"] in ("present", "present_live"):
        fr = (
            f"gnomAD popmax {pct(c['gnomad_popmax'])}" + (f" ({c['gnomad_popmax_group']})" if c["gnomad_popmax_group"] else "")
            + f"; NFE {pct(c['gnomad_af_nfe']) or '0'}, AMR {pct(c['gnomad_af_amr']) or '0'}, "
            f"AFR {pct(c['gnomad_af_afr']) or '0'}; homozygotes {c['gnomad_nhomalt'] or ('n/a (live)' if c['gnomad_status'] == 'present_live' else 0)}"
        )
    else:
        fr = {
            "not_looked_up": "gnomAD: not looked up (outside local coding tables; pass --live-freq to query Ensembl)",
            "live_absent": "gnomAD: not in gnomAD or dbSNP (live lookup)",
            "live_no_gnomad": "gnomAD: in dbSNP, no gnomAD frequency (live lookup)",
        }.get(c["gnomad_status"], "gnomAD: below 0.001% in every population, or absent")
    out.append(wrap("frequency: " + fr))
    if c["gene_diseases"]:
        out.append(wrap("conditions for this gene: " + c["gene_diseases"].replace(" || ", "; ")))
    out.append(wrap(
        f"reads: depth {c['dp']}, ref/alt {c['ad_ref']}/{c['ad_alt']} (AB {c['allele_balance']}), "
        f"GQ {c['gq']}, filter {c['filter']}" + (f"; QC: {c['qc_flags'].replace(';', ', ')}" if c["qc_flags"] else "")
    ))
    if c["hard_locus"]:
        out.append(wrap(f"hard locus: {c['hard_locus']} — confirm via read-level caller or clinical assay"))
    return out


def describe(c, bin_):
    out = [f"  {c['gene'] or '(no gene)'}  —  {c['zygosity']}, reaches {c['reaches']}  —  confidence: {c['confidence'].upper()}"]
    out.append(wrap("variant: " + variant_line(c)))
    ev = []
    if c["clinvar_id"]:
        ev.append(
            f"ClinVar {c['clinvar_sig']} ({c['clinvar_stars']} star{'s' if str(c['clinvar_stars']) != '1' else ''}; "
            f"{c['clinvar_review']}; VariationID {c['clinvar_id']})"
        )
        if c["clinvar_conflict"]:
            ev.append(f"submitters disagree: {c['clinvar_conflict']}")
        if c["low_penetrance"]:
            ev.append("ClinVar marks low penetrance")
    if c["consequence"]:
        ev.append(f"consequence {c['consequence']}" + (f" ({c['protein_change']})" if c["protein_change"] else ""))
    if c["class"].startswith("2"):
        ev.append(
            f"{c['lof_evidence_clinvar']} ClinVar P/LP truncating variants in this gene"
            + (" — LoF mechanism unestablished" if c["class"] == "2b_lof_mechanism_unestablished" else "")
        )
    if c["lof_flags"]:
        ev.append(
            "flags: " + c["lof_flags"].replace(";", ", ")
            + (" (may escape nonsense-mediated decay)" if "NMD_ESCAPE" in c["lof_flags"] else "")
        )
    out.append(wrap("evidence: " + "; ".join(ev)))
    dis = pick_conditions(c["clinvar_disease"], c["gene_diseases"])
    if c["gene_diseases"]:
        out.append(wrap("conditions for this gene: " + c["gene_diseases"].replace(" || ", "; ")))
    if dis:
        out.append(wrap("ClinVar condition for this exact variant: " + dis))
    if bin_ == "X" and c["zygosity"] == "hemizygous":
        out.append(wrap("hemizygous X allele: expressed in a 46,XY proband; personal clinical history informs severity"))
    out.append(wrap(
        f"reads: depth {c['dp']}, ref/alt {c['ad_ref']}/{c['ad_alt']} "
        f"(AB {c['allele_balance']}), GQ {c['gq']}, filter {c['filter']}"
        + (f"; QC: {c['qc_flags'].replace(';', ', ')}" if c["qc_flags"] else "")
    ))
    if c["hard_locus"]:
        out.append(wrap(f"hard locus: {c['hard_locus']} — confirm via read-level caller or clinical assay"))
    mk = D.marker_note(c["gene"], c["clinvar_name"])
    if mk:
        out.append(wrap(f"marker variant: {mk}. ClinVar benign votes rate the base change, not the linked copy-number state"))
    if c["acmg_sf"]:
        out.append(wrap("ACMG SF v3.2 actionable gene"))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="run folder containing carrier.sqlite")
    ap.add_argument(
        "--panel", action="append", default=[], choices=sorted(D.OPTIONAL_PANELS),
        help="optional focused gene-panel summary section(s) to append to report.txt",
    )
    a = ap.parse_args()
    run = Path(a.run)
    with sqlite3.connect(run / "carrier.sqlite") as db:
        info = {r["key"]: r["value"] for r in lib.db_rows(db, "select * from run_info")}
        calls = lib.db_rows(db, "select * from calls")
        founders = lib.db_rows(db, "select * from founder_sites")
        dels = lib.db_rows(db, "select * from founder_deletions")
        callab = lib.db_rows(db, "select * from callability")
        genes = {g["symbol"]: g for g in lib.db_rows(db, "select * from genes")}

        pred_all, revs = [], {}
        if lib.db_has_table(db, "calls_predicted"):
            pred_all = lib.db_rows(db, "select * from calls_predicted")
        if lib.db_has_table(db, "stage2_revisions"):
            revs = {r["vcf_id"]: r for r in lib.db_rows(db, "select * from stage2_revisions")}
    for c in calls:
        rv = revs.get(c["vcf_id"], {})
        c["revision"], c["revision_note"] = rv.get("revision", ""), rv.get("note", "")
        if "NET_INFRAME_CLUSTER" in c["revision"]:
            c["qc_flags"] = ";".join(x for x in (c["qc_flags"], "NET_INFRAME_CLUSTER") if x)
            c["confidence"] = "review"
        if c["class"] != "2x_lof_clinvar_benign" and "UNRATED_LOF_HOMOZYGOTES" in c["revision"]:
            c["confidence"] = "review"

    shown, filtered, set_aside, lowaf_art, mosaic = [], [], [], [], []
    for c in calls:
        bucket = D.route_call(c["class"], c.get("call_type"), c["revision"], is_predicted=False)
        if bucket == "filtered":
            filtered.append(c)
        elif bucket == "set_aside":
            set_aside.append(c)
        elif bucket == "lowaf_artifact":
            lowaf_art.append(c)
        elif bucket == "possible_mosaic":
            mosaic.append(c)
        else:
            shown.append(c)

    pred, unscored, pred_aside, pred_pop = [], [], [], []
    for c in pred_all:
        bucket = D.route_call(c["class"], c.get("call_type"), "", is_predicted=True)
        if bucket == "unscored":
            unscored.append(c)
        elif bucket == "set_aside":
            (pred_aside if c["class"] == "6s_common_at_filtered_site" else pred_pop).append(c)
        elif bucket == "lowaf_artifact":
            lowaf_art.append(c)
        elif bucket == "possible_mosaic":
            mosaic.append(c)
        elif bucket != "filtered":
            pred.append(c)

    by_bin = collections.defaultdict(list)
    pred_bin = collections.defaultdict(list)
    cross = []
    for c in shown:
        bs, both = report_bins(c, genes)
        for b in bs:
            by_bin[b].append(c)
        if both:
            cross.append(c)
    for c in pred:
        bs, _ = report_bins(c, genes)
        for b in bs:
            pred_bin[b].append(c)

    sex = info.get("proband_sex", "XY")
    pop_label = info.get("stage3_pop_label") or "supplemental 1000G population"

    L = [
        "HERITABLE-RISK CARRIER SCAN",
        "=" * W,
        f"run folder: {run.name}    proband sex: {sex}    stage 2 finished: {info.get('stage2_finished', '?')}",
        f"inputs: {info.get('gvcf', '?')}; ClinVar {info.get('input_clinvar', '?')}; "
        f"GenCC {info.get('input_gencc', '?')}; Ensembl {info.get('input_gff', '?')}",
        f"gene universe: {info.get('build_genes_tier_A', '?')} tier-A (definitive/strong/moderate) "
        f"+ {info.get('build_genes_tier_B', '?')} tier-B (supportive) genes",
        "",
        "WHAT THIS RUN COVERS",
    ]
    done = (
        "done: genome-wide ClinVar P/LP join (any star level), predicted loss-of-function in disease genes, "
        f"{len(founders)} resolved multi-ancestry founder sites, structural founder depth checks, "
        "and per-gene coding callability"
    )
    if "stage3_finished" in info:
        done += (
            "; stage 3: ClinGen-calibrated REVEL/AlphaMissense rare missense, SpliceAI splice predictions, "
            "in-frame indels, gnomAD v4.1 frequency checks (BA1/unrated LoF), and net in-frame indel clusters"
        )
    todo = (
        "gVCF limits (use FASTQ paralog callers or clinical assays): SMN1/SMN2, HBA1/HBA2, CYP21A2, GBA1, "
        "other paralogous loci, repeat expansions (FMR1, etc.), exon-level CNVs/SVs, and Y AZF copy number"
    )
    if "stage3_finished" not in info:
        todo = "not run: stage 3 (rare missense, splice predictions, in-frame indels); " + todo
    for s in (done, todo):
        L.append(wrap(s, 2))
    L.append("")
    L.append("HOW TO READ IT")
    x_desc = (
        "X-LINKED: for a 46,XY proband, transmitted to every daughter and no son; "
        "for a 46,XX proband, 50% transmission per child (sons inheriting an XLR allele are affected)."
    )
    for s in [
        "RECESSIVE: a heterozygous carrier transmits the allele to 50% of children; a child is affected only if "
        "the partner also transmits a pathogenic allele in the same gene.",
        "DOMINANT: 50% transmission per child regardless of partner status; embryo testing (PGT-M) applies if confirmed.",
        x_desc,
        "confidence HIGH = ClinVar-backed or clear LoF with clean read QC; REVIEW = QC flag, conflicting ClinVar, "
        "0 stars, paralog gene, or NMD escape.",
        "PREDICTED findings (stage 3) are unclassified variants with a Bayesian posterior probability of pathogenicity "
        "from the ClinGen prior (4.41%) updated by calibrated evidence points (1 pt ~9%, 2 pt ~17%, 3 pt ~29%, 4 pt ~46%).",
    ]:
        L.append(wrap(s, 2))
    L.append("")
    L.append("SUMMARY")
    for b, label in (
        ("recessive", "recessive"), ("dominant", "dominant"), ("X", "X-linked"),
        ("Y", "Y"), ("mito", "mitochondrial"), ("unclassified", "outside curated disease genes"),
    ):
        hs = [c for c in by_bin.get(b, []) if c["confidence"] == "high"]
        rs = [c for c in by_bin.get(b, []) if c["confidence"] == "review"]
        ps = pred_bin.get(b, [])
        L.append(
            f"  {label:<32} {len(hs):>3} high   {len(rs):>3} review"
            + (f"   {len(ps):>3} predicted" if pred or "stage3_finished" in info else "")
        )
    if set_aside:
        L.append(f"  set aside (common in gnomAD / unrated LoF filter): {len(set_aside)}")
    if cross:
        L.append(
            f"  ({len(cross)} recessive finding(s) in genes with both AR and AD conditions; "
            f"cross-referenced under DOMINANT)"
        )
    L.append("")

    sections = [
        ("recessive", "RECESSIVE CARRIER FINDINGS — clinically relevant when partner carries the same gene"),
        ("dominant", "DOMINANT — 1 in 2 transmission regardless of partner status"),
        ("X", "X-LINKED — sex-dependent transmission"),
        ("Y", "Y CHROMOSOME — paternal transmission to sons"),
        ("mito", "MITOCHONDRIAL — maternal transmission only"),
        ("unclassified", "OTHER CLINVAR P/LP — outside curated universe or inheritance mode unknown"),
    ]
    for b, title in sections:
        L.append(title)
        L.append("-" * W)
        cs = sorted(by_bin.get(b, []), key=lambda c: (c["confidence"] != "high", c["gene"]))
        if not cs and not pred_bin.get(b) and not (b == "dominant" and cross):
            L.append("  none found in stages run so far")
        for c in cs:
            L.extend(describe(c, b))
            if b == "dominant" and "recessive" in c["bins"] and het_affected(c, genes):
                note = D.HET_AFFECTED[c["gene"]]
                L.append(wrap(
                    f"also listed under RECESSIVE; heterozygous carriers can be affected ({note})."
                ))
            if c.get("revision_note"):
                L.append(wrap("stage 3 note: " + c["revision_note"]))
            L.append("")
        ps = sorted(pred_bin.get(b, []), key=lambda c: -float(c["p_pathogenic"] or 0))
        if ps:
            L.append(wrap("Predicted (stage 3), highest probability first:", 2))
            for c in ps:
                L.extend(describe_pred(c, b))
                L.append("")
        if b == "dominant" and cross:
            L.append(wrap(
                "Genes with both recessive and dominant conditions, listed under RECESSIVE above. "
                "Check variant-specific mechanism before treating as dominant:", 2,
            ))
            done_g = set()
            for c in sorted(cross, key=lambda c: c["gene"]):
                if c["gene"] in done_g:
                    continue
                done_g.add(c["gene"])
                g = genes.get(c["gene"], {})
                L.append(wrap(
                    f"{c['gene']} — see the recessive section. Dominant conditions: "
                    f"{(g.get('dis_AD') or g.get('dis_SD') or '').split(' | ')[0]}", 4,
                ))
                cond = pick_conditions(c["clinvar_disease"], c["gene_diseases"])
                if cond:
                    L.append(wrap(f"ClinVar condition for this variant: {cond}", 6))
            L.append("")
        L.append("")

    L.append("FOUNDER SITES (explicitly checked regardless of frequency filters)")
    L.append("-" * W)
    L.append(
        "  CARRIER = allele present; CONFIRMED_REFERENCE = all bases read at depth/GQ floor without call; "
        "NOT_READABLE = insufficient depth/GQ"
    )
    grp = None
    for f in sorted(founders, key=lambda r: (r["group"], r["gene"])):
        if f["group"] != grp:
            grp = f["group"]
            L.append(f"  {grp}")
        L.append(f"    {f['status']:<22} {f['label']}  ({f['gene']} {f['cdna']})")
        if f["status"] != "CONFIRMED_REFERENCE":
            L.append(wrap(f["detail"], 29))
    for d in dels:
        L.append(f"  {d['group']}")
        L.append(f"    {d['verdict'].split(' ')[0]:<22} {d['label']}")
        L.append(wrap(
            f"{d['verdict']}; depth vs 20-kb flanks {d['depth_ratio_vs_flanks']}, "
            f"balanced heterozygous sites inside {d['balanced_het_sites_inside']}", 29,
        ))
    L.append("")

    cmap = {r["gene"]: r for r in callab}
    for pname in a.panel:
        spec = D.OPTIONAL_PANELS[pname]
        L.append(f"{spec['title']} (optional panel view)")
        L.append("-" * W)
        L.append(wrap(spec["description"], 2))
        for g, (what, inh) in spec["genes"].items():
            found = []
            for c in calls:
                if c["gene"] != g or c["class"] == "2x_lof_clinvar_benign":
                    continue
                tag = (
                    "set aside as common" if D.set_aside_rev(c["revision"])
                    else LOWAF_TAG[c["call_type"]] if c.get("call_type") in LOWAF_TAG
                    else f"{c['class']}, {c['confidence'].upper()}"
                )
                found.append(f"{variant_line(c)} {c['zygosity']} ({tag})")
            for c in pred:
                if c["gene"] == g:
                    found.append(
                        f"{g} {c['protein_change'] or ''} [{c['vcf_id']}] {c['zygosity']} "
                        f"(predicted, ~{float(c['p_pathogenic']) * 100:.0f}% likely pathogenic)"
                    )
            for c in lowaf_art + mosaic:
                if c["gene"] == g and "evidence_tool" in c:
                    found.append(f"{g} {c.get('protein_change') or ''} [{c['vcf_id']}] (predicted; {LOWAF_TAG[c['call_type']]})")
            for c in pred_aside:
                if c["gene"] == g:
                    found.append(
                        f"{g} {c['protein_change'] or ''} [{c['vcf_id']}] {c['zygosity']} "
                        "(set aside: common at a gnomAD-filtered site)"
                    )
            for c in unscored:
                if c["gene"] == g:
                    found.append(f"[{c['vcf_id']}] {c['zygosity']} (unscored rare splice-region variant)")
            cr = cmap.get(g)
            readable = f"{float(cr['readable_fraction']):.1%} of coding sequence read" if cr else "not in gene universe"
            L.append(f"  {g:<9} {what} [{inh}]")
            if found:
                for f_ in found:
                    L.append(wrap(f_, 12))
                L.append(wrap(readable, 12))
            else:
                L.append(wrap(f"nothing found; {readable}", 12))
        L.append("")

    if set_aside:
        L.append("SET ASIDE: COMMON IN gnomAD (ClinGen BA1) OR UNRATED LoF FILTERED")
        L.append("-" * W)
        for c in sorted(set_aside, key=lambda c: c["gene"]):
            L.append(f"  {c['gene']}  —  {c['zygosity']}  —  {variant_line(c)}")
            L.append(wrap(c["revision_note"]))
        L.append("")
    if mosaic:
        L.append("POSSIBLE MOSAIC CALLS (low fraction, alt reads in both orientations)")
        L.append("-" * W)
        L.append(wrap(
            "Low-fraction calls with alt reads on both read-pair orientations. Deep amplicon sequencing "
            "is required to confirm true mosaicism and assess germline transmission fraction.", 2,
        ))
        for c in sorted(mosaic, key=lambda c: c["gene"]):
            ab = c.get("allele_balance")
            L.append(
                f"  {c['gene']}  —  {c['ad_alt']} of {int(c['ad_ref'] or 0) + int(c['ad_alt'] or 0)} reads"
                f" ({float(ab):.0%})  —  alt reads F1R2/F2R1 {c.get('alt_orientation')}  —  {variant_line(c)}"
                if ab not in (None, "") else f"  {c['gene']}  —  {variant_line(c)}"
            )
        L.append("")
    if lowaf_art:
        L.append("SET ASIDE: LOW-FRACTION LIBRARY ARTIFACTS")
        L.append("-" * W)
        L.append(wrap(
            "Low-fraction calls whose alt reads fall on a single read-pair orientation (signature of "
            "library preparation damage such as 8-oxoguanine G>T).", 2,
        ))
        for c in sorted(lowaf_art, key=lambda c: c["gene"]):
            L.append(f"  {c['gene']}  —  {c['ad_alt']} alt reads, F1R2/F2R1 {c.get('alt_orientation')}  —  [{c['vcf_id']}]")
        L.append("")
    if pred_aside:
        L.append("SET ASIDE: COMMON AT gnomAD-FILTERED SITES (stage 3)")
        L.append("-" * W)
        for c in sorted(pred_aside, key=lambda c: c["gene"]):
            L.append(
                f"  {c['gene']}  —  {c['zygosity']}  —  {c['consequence']} {c['protein_change'] or ''} [{c['vcf_id']}]"
                f"  (gnomAD popmax {pct(c['gnomad_popmax'])}, site filter on)"
            )
        L.append("")
    if pred_pop:
        L.append(f"SET ASIDE: TOO COMMON IN {pop_label.upper()} (stage 3)")
        L.append("-" * W)
        for c in sorted(pred_pop, key=lambda c: c["gene"]):
            L.append(
                f"  {c['gene']}  —  {c['zygosity']}  —  {c['consequence']} {c['protein_change'] or ''} [{c['vcf_id']}]"
                f"  ({pop_label} {c['pop_ac']} of {c['pop_an']}, {pct(c['pop_af'])})"
            )
        L.append("")
    if unscored:
        L.append(
            f"NOT SCORED: {len(unscored)} rare splice-region variants lack precomputed SpliceAI scores "
            "(class 4u in calls_predicted.csv); run bin/run_spliceai.sh to score locally."
        )
        L.append("")

    L.append("CODING CALLABILITY (CDS +-10 bp, depth >=10 diploid / >=5 haploid, GQ >=20)")
    L.append("-" * W)
    fr = sorted(float(r["readable_fraction"]) for r in callab)
    if fr:
        L.append(
            f"  {len(fr):,} genes; median {fr[len(fr)//2]:.3f} readable; "
            f"{sum(1 for x in fr if x >= 0.99):,} >=99%, {sum(1 for x in fr if x < 0.90):,} <90%"
        )
    low = [
        r for r in callab
        if float(r["readable_fraction"]) < 0.95
        and genes.get(r["gene"])
        and set(genes[r["gene"]]["moi"].split(";")) & {"AR", "SD", "XL", "XLR"}
    ]
    low.sort(key=lambda r: float(r["readable_fraction"]))
    L.append(wrap("Recessive and X-linked genes below 95% readable:", 2))
    for r in low[:60]:
        hl = f"  [{r['hard_locus']}]" if r["hard_locus"] else ""
        L.append(f"    {r['gene']:<12} {float(r['readable_fraction']):6.1%} readable ({r['unreadable_bases']} bases unread){hl}")
    if len(low) > 60:
        L.append(f"    ... {len(low) - 60} more in gene_callability.csv")
    L.append("")
    if filtered:
        L.append(f"FILTERED: {len(filtered)} predicted LoF calls rated benign by ClinVar (kept in calls.csv, class 2x)")
        L.append("")
    L.append("LIMITS")
    L.append("-" * W)
    for s in [
        "For research and educational use only: confirm any actionable finding in a CLIA-certified lab before clinical decisions.",
        "A negative gene lowers residual carrier probability only in proportion to its coding callability and assay sensitivity.",
        "Bracketed IDs are left-aligned GRCh38 chrom-pos-ref-alt coordinates.",
    ]:
        L.append(wrap(s, 2))
    (run / "report.txt").write_text("\n".join(L) + "\n")

    if calls:
        with open(run / "calls.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(calls[0].keys()))
            w.writeheader()
            w.writerows(calls)

    req, seen = [], set()
    for b in ("recessive", "X"):
        for c in sorted(by_bin.get(b, []), key=lambda c: c["gene"]):
            if c["gene"] in seen:
                continue
            seen.add(c["gene"])
            g = genes.get(c["gene"], {})
            cond = g.get("dis_AR") or g.get("dis_XL") or g.get("dis_XLR") or g.get("dis_SD") or c["clinvar_disease"] or ""
            method = "full gene sequencing"
            if c["gene"] in D.HARD_LOCI:
                method += f" plus assay for {D.HARD_LOCI[c['gene']]}"
            req.append({
                "gene": c["gene"],
                "why": "proband variant" + (" (X-linked)" if b == "X" else ""),
                "condition": cond.split(" | ")[0],
                "proband_variant": variant_line(c),
                "proband_confidence": c["confidence"],
                "partner_test_must_include": method,
            })
    for b in ("recessive", "X"):
        for c in sorted(pred_bin.get(b, []), key=lambda c: -float(c["p_pathogenic"] or 0)):
            if c["gene"] in seen or float(c["p_pathogenic"] or 0) < 0.08:
                continue
            seen.add(c["gene"])
            g = genes.get(c["gene"], {})
            cond = g.get("dis_AR") or g.get("dis_XL") or g.get("dis_XLR") or g.get("dis_SD") or ""
            method = "full gene sequencing"
            if c["gene"] in D.HARD_LOCI:
                method += f" plus assay for {D.HARD_LOCI[c['gene']]}"
            req.append({
                "gene": c["gene"],
                "why": f"predicted variant (~{float(c['p_pathogenic']) * 100:.0f}% posterior)" + (" (X-linked)" if b == "X" else ""),
                "condition": cond.split(" | ")[0],
                "proband_variant": f"{c['gene']} {c['protein_change']} [{c['vcf_id']}]",
                "proband_confidence": "predicted",
                "partner_test_must_include": method,
            })
    for gene, cond, method in STANDING:
        if gene in seen:
            continue
        req.append({
            "gene": gene,
            "why": (
                "standing: standard short-read sequencing misses common alleles"
                if gene in ("SMN1", "HBA1/HBA2", "FMR1")
                else "standing: high pan-ethnic carrier frequency (ACMG Tier 1-2)"
            ),
            "condition": cond,
            "proband_variant": "requires read-level/clinical assay" if gene in ("SMN1", "HBA1/HBA2", "FMR1") else "none found",
            "proband_confidence": "",
            "partner_test_must_include": method,
        })
    fields = ["gene", "why", "condition", "proband_variant", "proband_confidence", "partner_test_must_include"]
    with open(run / "clinic_request.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(req)
    T = [
        "PARTNER / DONOR SCREENING REQUEST",
        "=" * W,
        "Proband findings are research-grade (30x WGS) pending CLIA confirmation.",
        "",
    ]
    for r in req:
        T.append(f"{r['gene']} — {r['condition']}")
        T.append(wrap(
            f"reason: {r['why']}; proband: {r['proband_variant']}"
            + (f" (confidence {r['proband_confidence']})" if r["proband_confidence"] else ""), 2,
        ))
        T.append(wrap(f"recommended assay: {r['partner_test_must_include']}", 2))
        T.append("")
    (run / "clinic_request.txt").write_text("\n".join(T))

    tests_summary = ""
    tests = run / "tests.txt"
    if tests.exists():
        last = [l for l in tests.read_text().splitlines() if "passed" in l and "failed" in l]
        if last:
            tests_summary = last[-1].strip()
    share_qc = build_share_qc(run.name, info, founders, fr, tests_summary=tests_summary)
    try:
        if run.resolve().parent == CP.LOCAL.resolve():
            CP.SHARE.mkdir(parents=True, exist_ok=True)
            (CP.SHARE / f"carrier_qc_{share_qc.stamp}.share.txt").write_text(render_share_qc(share_qc))
    except OSError:
        pass
    print(f"  report, CSVs, and clinic request written to {run.name}/")


if __name__ == "__main__":
    main()
