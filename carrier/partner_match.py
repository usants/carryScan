#!/usr/bin/env python3
"""Joint offspring carrier-risk model combining proband WGS results with a partner/donor report.

Step 1 — generate a template CSV for a partner/donor:
  python3 -m carrier.partner_match --template --label partnerA

Step 2 — score joint offspring risk per gene:
  python3 -m carrier.partner_match --partner partnerA_template_<stamp>.csv --label partnerA [--panel-genes FILE]

Output stays strictly local in results/local/partner_match/.
"""
import argparse
import collections
import csv
import math
import os
import re
import sqlite3
import sys
import textwrap
import time
from collections.abc import Sequence
from pathlib import Path
from typing import Literal

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import data as D
from carrier import lib as L
from carrier import paths as CP

STANDING = ["SMN1", "HBA1", "HBA2", "FMR1", "HBB", "CFTR"]
UNSEEN_BY_GVCF = {"SMN1", "SMN2", "HBA1", "HBA2", "FMR1", "CYP21A2", "GBA1", "F8", "DMD", "STRC", "GJB6", "IKBKG", "NEB"}
NO_PRIOR = {"HBA1", "HBA2", "CYP21A2"}


def outdir():
    return Path(os.environ.get("CARRYSCAN_PARTNER_OUT", CP.LOCAL / "partner_match")).expanduser()


def cf_path():
    return CP.STAGE3 / "gene_carrier_freq.tsv"


def parse_risk(x):
    if x is None:
        return None
    s = str(x).strip().lower().replace(",", "").replace("<", "").replace("~", "").replace("≤", "")
    if not s:
        return None
    m = re.match(r"^1\s*(?:in|/|:)\s*([0-9.]+)$", s)
    if m:
        return 1 / float(m.group(1))
    if s.endswith("%"):
        try:
            return float(s[:-1]) / 100
        except ValueError:
            return None
    try:
        v = float(s)
        return v if v <= 1 else None
    except ValueError:
        return None


def parse_dr(x):
    if x is None or not str(x).strip():
        return None
    s = str(x).strip().replace(">", "").replace("≥", "").replace("~", "")
    if s.endswith("%"):
        return float(s[:-1]) / 100
    v = float(s)
    return v / 100 if v > 1 else v


def one_in(p):
    if p is None:
        return "?"
    if p <= 0:
        return "0"
    if p >= 0.5:
        return f"{p:.0%}"
    n = 1 / p
    if n < 1000:
        return f"1 in {n:,.0f}"
    if n < 1e6:
        return f"1 in {round(n, -2):,.0f}"
    return "< 1 in a million"


def newest_run():
    run = CP.newest_run()
    if not run:
        sys.exit(f"ERROR: no carrier run with carrier.sqlite in {CP.LOCAL}; run bin/run_scan.sh first.")
    return run


def load_run(run):
    with sqlite3.connect(run / "carrier.sqlite") as db:
        info = {r["key"]: r["value"] for r in L.db_rows(db, "select * from run_info")} if L.db_has_table(db, "run_info") else {}
        calls = L.db_rows(db, "select * from calls")
        pred = L.db_rows(db, "select * from calls_predicted") if L.db_has_table(db, "calls_predicted") else []
        revs = {r["vcf_id"]: r for r in L.db_rows(db, "select * from stage2_revisions")} if L.db_has_table(db, "stage2_revisions") else {}
        callab = {r["gene"]: r for r in L.db_rows(db, "select * from callability")}
        genes = {g["symbol"]: g for g in L.db_rows(db, "select * from genes")}
    return info, calls, pred, revs, callab, genes


def var_label(c):
    nm = c.get("clinvar_name") or ""
    if ":" in nm:
        return nm.split(":", 1)[1]
    pc = c.get("protein_change") or ""
    if pc and len(pc) <= 24:
        return f"p.{pc}"
    return c["vcf_id"]


def residual_carrier_risk(prior: float, sensitivity: float) -> float:
    """Bayesian posterior carrier probability after a negative test with given sensitivity."""
    if prior <= 0.0:
        return 0.0
    if prior >= 1.0:
        return 1.0 if sensitivity < 1.0 else 0.0
    s = min(max(sensitivity, 0.0), 1.0)
    denom = 1.0 - prior * s
    return prior * (1.0 - s) / denom if denom > 0.0 else 0.0


def combined_transmission_prob(hits: Sequence[tuple[float, float]]) -> float:
    """Probability that at least one independent pathogenic variant in a gene is transmitted."""
    q = 1.0
    for p, t in hits:
        q *= 1.0 - min(max(p, 0.0), 1.0) * min(max(t, 0.0), 1.0)
    return 1.0 - q


def joint_offspring_risk(
    mode: Literal["recessive", "X-linked"],
    proband_tx: float | None,
    partner_carrier: float | None,
    proband_sex: str = "XY",
    embryo_sex: Literal["all", "XY", "XX"] = "all",
) -> float | None:
    """Per-offspring affected probability for autosomal recessive or X-linked loci."""
    if mode == "X-linked":
        if proband_sex.upper() == "XY":
            son = partner_carrier * 0.5 if partner_carrier is not None else None
            daughter = (
                proband_tx * partner_carrier * 0.5
                if (proband_tx is not None and partner_carrier is not None)
                else None
            )
        else:
            son = proband_tx if proband_tx is not None else None
            daughter = (
                proband_tx * partner_carrier
                if (proband_tx is not None and partner_carrier is not None)
                else None
            )
        if embryo_sex == "XY":
            return son
        if embryo_sex == "XX":
            return daughter
        return None if (son is None or daughter is None) else (son + daughter) / 2.0
    if proband_tx is None or partner_carrier is None:
        return None
    return proband_tx * partner_carrier * 0.5


def finding_prob(c, revs):
    rv = revs.get(c["vcf_id"], {}).get("revision", "")
    bucket = D.route_call(c["class"], c.get("call_type"), rv, is_predicted=("evidence_tool" in c))
    if bucket in ("filtered", "unscored", "set_aside"):
        return 0.0, 0.0, "set aside"
    if bucket == "lowaf_artifact":
        return 0.0, 0.0, "set aside: low-fraction library artifact"
    qc = c.get("qc_flags") or ""
    real = D.CALL_REAL["clean"]
    if "NET_INFRAME_CLUSTER" in rv:
        real = D.CALL_REAL["net_inframe"]
    elif "PARALOG" in qc:
        real = D.CALL_REAL["paralog"]
    elif qc or "UNRATED_LOF_HOMOZYGOTES" in rv:
        real = D.CALL_REAL["qc"]
    k = c["class"]
    if k == "1_clinvar_plp":
        sig = c.get("clinvar_sig") or ""
        p = D.FINDING_PROB["Pathogenic"] if (sig.startswith("Pathogenic") and "Likely" not in sig.split("/")[0]) else D.FINDING_PROB["Likely pathogenic"]
        note = f"ClinVar {sig}"
    elif k == "1c_clinvar_conflicting":
        p, note = D.FINDING_PROB["conflicting"], "ClinVar conflicting"
    elif k == "2_lof":
        nmd = "NMD_ESCAPE" in (c.get("lof_flags") or "")
        p = D.FINDING_PROB["2_lof_nmd_escape" if nmd else "2_lof"]
        note = "predicted LoF" + (" (NMD escape)" if nmd else "")
    elif k == "2b_lof_mechanism_unestablished":
        p, note = D.FINDING_PROB[k], "LoF, mechanism unestablished"
    else:
        p = min(max(float(c.get("p_pathogenic") or 0), 0.0), 1.0)
        note = f"predicted ({c.get('evidence_tool', '')})"
    t = 1.0 if c.get("zygosity") in ("homozygous", "hemizygous") else 0.5
    if bucket == "possible_mosaic":
        try:
            t = max(0.0, min(0.5, float(c.get("allele_balance") or 0)))
        except ValueError:
            t = 0.5
        note += f"; possible mosaic, transmission modeled at blood fraction ({t:.0%})"
    if "VARIABLE_PENETRANCE" in rv:
        note += "; reduced/variable penetrance allele"
    return p * real, t, note + (f"; call confidence x{real:g}" if real < 1 else "")


def load_cf():
    p = cf_path()
    if not p.exists():
        sys.exit(f"ERROR: {p.name} missing in {CP.STAGE3}. Run bin/setup.sh or build stage-3 tables first.")
    return {r["gene"]: r for r in L.read_tsv(p)}


def gene_condition(g, genes, xl=False):
    if xl and g in D.XL_PANEL_GENES:
        return D.XL_PANEL_GENES[g]
    gr = genes.get(g, {})
    for k in ("dis_AR", "dis_XLR", "dis_XL", "dis_SD", "dis_AD"):
        if gr.get(k):
            return gr[k].split(" | ")[0].split(" [")[0]
    return ""


def make_template(run, label):
    _, calls, pred, revs, _, genes = load_run(run)
    mine = collections.OrderedDict()
    for c in calls + pred:
        p, _, note = finding_prob(c, revs)
        if p <= 0 or not c.get("gene"):
            continue
        b = (c.get("bins") or "").split(";")
        if not ({"recessive", "X"} & set(b)):
            continue
        if c in pred and p < 0.08:
            continue
        mine.setdefault(c["gene"], f"proband finding ({note})")
    rowsout = [{"gene": g, "why_listed": why, "condition": gene_condition(g, genes)} for g, why in mine.items()]
    for g in STANDING:
        if g not in mine:
            rowsout.append({
                "gene": g,
                "why_listed": (
                    "standing request (sequencing alone misses common alleles)"
                    if g in ("SMN1", "HBA1", "HBA2", "FMR1") else "standing request"
                ),
                "condition": gene_condition(g, genes, xl=True),
            })
    have = {r["gene"] for r in rowsout}
    for g, cond in D.XL_PANEL_GENES.items():
        if g not in have:
            rowsout.append({"gene": g, "why_listed": "X-linked panel gene (relevant for maternal X)", "condition": cond})
    od = outdir()
    od.mkdir(parents=True, exist_ok=True)
    path = od / f"{label}_template_{time.strftime('%Y-%m-%d_%H%M')}.csv"
    fields = ["gene", "why_listed", "condition", "result", "variant", "method", "detection_rate", "lab_residual_risk", "notes"]
    L.write_csv(path, rowsout, fields)
    print(f"template written: {path.name}")
    print(f"  folder: {od}")


def match(run, partner_csv, label, panel_file, partner_pop, proband_pop, embryo_sex):
    info, calls, pred, revs, callab, genes = load_run(run)
    proband_sex = info.get("proband_sex", "XY").upper()
    cf = load_cf()
    partner = {}
    with open(partner_csv, newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            g = (r.get("gene") or "").strip()
            if g:
                partner[g] = {k: (v or "").strip() for k, v in r.items()}
    panel = set()
    if panel_file:
        with open(panel_file, encoding="utf-8-sig") as f:
            for line in f:
                g = line.strip().split(",")[0].split("\t")[0]
                if g and not g.startswith("#"):
                    panel.add(g)
    for g in panel:
        r = partner.setdefault(g, {"gene": g})
        if not r.get("result"):
            r["result"] = "negative"

    mine = collections.defaultdict(list)
    for c in calls + pred:
        if not c.get("gene"):
            continue
        p, t, note = finding_prob(c, revs)
        if p > 0:
            mine[c["gene"]].append((p, t, note, c))

    def prior_for(g, pop_key):
        if g not in cf:
            return 0.0
        if pop_key == "max":
            return max(float(cf[g].get(f"cf_{x}", 0) or 0) for x in ("nfe", "amr", "afr"))
        return float(cf[g].get(f"cf_{pop_key}", 0) or 0)

    def proband_side(g):
        hits = mine.get(g, [])
        if hits:
            tx = combined_transmission_prob([(p, t) for p, t, _, _ in hits])
            notes = "; ".join(
                f"{var_label(c)}: {note}, {'carrier' if t == 0.5 else c.get('zygosity')} p={p:.2f}"
                for p, t, note, c in hits
            )
            return tx, notes
        if g in NO_PRIOR:
            return None, "nothing found, but common alleles are structural (requires read-level or clinical assay)"
        prior = prior_for(g, proband_pop)
        frac = float(callab.get(g, {}).get("readable_fraction", 0) or 0)
        sens = 0.0 if g in UNSEEN_BY_GVCF or g in D.PARALOG_GENES else 0.9 * frac
        resid = residual_carrier_risk(prior, sens)
        pop_desc = "max across NFE/AMR/AFR" if proband_pop == "max" else proband_pop
        why = (
            f"nothing found; prior {one_in(prior)} ({pop_desc}), "
            + (
                "gVCF cannot resolve structural/paralog alleles"
                if sens == 0 else f"{frac:.0%} coding read, residual {one_in(resid)}"
            )
        )
        return resid * 0.5, why

    def partner_side(g):
        r = partner.get(g)
        prior = prior_for(g, partner_pop)
        if not r or (r.get("result") or "").lower() in ("", "not_tested", "not tested", "untested"):
            if g in NO_PRIOR:
                return None, "not tested; carrier frequency unknown (structural alleles)", "not_tested"
            return prior, f"not tested; population prior {one_in(prior)}", "not_tested"
        res = r["result"].lower()
        if res in ("carrier", "positive", "pathogenic", "likely_pathogenic"):
            return 1.0, f"CARRIER{(': ' + r['variant']) if r.get('variant') else ''}", "carrier"
        if res == "vus":
            return max(0.1, prior), f"VUS{(': ' + r['variant']) if r.get('variant') else ''}", "vus"
        lab = parse_risk(r.get("lab_residual_risk"))
        if lab is not None:
            return lab, f"negative; lab residual risk {one_in(lab)}", "negative"
        if g in NO_PRIOR:
            return None, "negative, no lab residual risk provided for structural locus", "negative"
        method = (r.get("method") or "").lower()
        dr = parse_dr(r.get("detection_rate"))
        dr_note = "" if dr is not None else " (method default)"
        if dr is None:
            dr = D.DEFAULT_DR.get(method, D.DEFAULT_DR[""])
        resid = residual_carrier_risk(prior, dr)
        return resid, f"negative by {method or 'unstated method'}, DR {dr:.0%}{dr_note}; residual {one_in(resid)}", "negative"

    genes_considered = set(mine) | set(partner) | set(STANDING) | set(D.XL_PANEL_GENES)
    out = []
    for g in sorted(genes_considered):
        gr = genes.get(g, {})
        moi = set((gr.get("moi") or "").split(";"))
        xl = gr.get("chrom") == "chrX" or g in D.XL_PANEL_GENES
        recessive = bool(moi & {"AR", "SD", "DIG"}) or g in ("HBA1", "HBA2", "SMN1") or not gr
        if not (xl or recessive):
            continue
        p_tr, p_note = proband_side(g)
        q_p, q_note, q_status = partner_side(g)
        mode = "X-linked" if xl else "recessive"
        risk = joint_offspring_risk(mode, p_tr, q_p, proband_sex=proband_sex, embryo_sex=embryo_sex)
        proband_col = (
            "not passed to XY offspring"
            if (xl and proband_sex == "XY" and embryo_sex == "XY")
            else p_note
        )
        out.append({
            "gene": g,
            "mode": mode,
            "condition": gene_condition(g, genes, xl=bool(xl)),
            "proband_side": proband_col,
            "proband_transmission": round(p_tr, 6) if (not xl and p_tr is not None) else "",
            "partner_side": q_note,
            "partner_status": q_status,
            "partner_carrier_prob": round(q_p, 6) if q_p is not None else "",
            "child_risk": risk if risk is not None else "",
            "child_risk_text": one_in(risk) if risk is not None else "not computable yet",
            "proband_has_finding": "yes" if mine.get(g) else "",
        })
    out.sort(key=lambda r: -(r["child_risk"] if r["child_risk"] != "" else -1))

    gaps = [r for r in out if r["proband_has_finding"] and r["partner_status"] == "not_tested" and r["mode"] == "recessive"]
    partner_pos = [r for r in out if r["partner_status"] in ("carrier", "vus")]
    rec_total = 1 - math.prod(1 - r["child_risk"] for r in out if r["mode"] == "recessive" and r["child_risk"] != "")
    xl_total = 1 - math.prod(1 - r["child_risk"] for r in out if r["mode"] == "X-linked" and r["child_risk"] != "")
    unknown = [r["gene"] for r in out if r["child_risk"] == ""]

    W = 96
    child_lbl = {"all": "all offspring (50/50 XY/XX)", "XY": "XY offspring only", "XX": "XX offspring only"}[embryo_sex]
    T = [
        f"PARTNER / DONOR MATCH — {label}",
        "=" * W,
        f"run: {run.name}    proband sex: {proband_sex}    partner file: {Path(partner_csv).name}    "
        f"priors: proband={proband_pop}, partner={partner_pop}"
        + (f"    panel list: {Path(panel_file).name} ({len(panel)} genes)" if panel_file else ""),
        f"offspring modeled: {child_lbl}",
        "",
        "SUMMARY",
        f"  recessive conditions (combined): {one_in(rec_total)} per child",
        f"  X-linked conditions (combined):  {one_in(xl_total)} per child",
        f"  proband findings untested in partner: {len(gaps)}",
        f"  partner carrier/VUS genes:            {len(partner_pos)}",
    ]
    if unknown:
        T.append(f"  not computable yet (structural alleles; assay or lab residual risk needed): {', '.join(unknown)}")
    T.append("")
    if gaps:
        T.append("PRIORITY SCREENING GAPS — proband has a finding and partner was not tested")
        T.append("-" * W)
        for r in gaps:
            T.append(f"  {r['gene']:<10} {r['condition'][:70]}")
            T.append(f"      proband: {r['proband_side']}")
            T.append(f"      partner: {r['partner_side']}  ->  child risk {r['child_risk_text']}")
        T.append("")
    if partner_pos:
        T.append("PARTNER CARRIER / VUS GENES")
        T.append("-" * W)
        for r in partner_pos:
            T.append(f"  {r['gene']:<10} {r['condition'][:70]}")
            T.append(f"      partner: {r['partner_side']}")
            T.append(f"      proband: {r['proband_side']}  ->  child risk {r['child_risk_text']}")
        T.append("")
    T.append("ALL GENES, HIGHEST RISK FIRST")
    T.append("-" * W)
    T.append(f"  {'gene':<10} {'mode':<14} {'child risk':<18} partner")
    for r in out:
        T.append(f"  {r['gene']:<10} {r['mode']:<14} {r['child_risk_text']:<18} {r['partner_status']}")
    T.append("")
    T.append("MODEL ASSUMPTIONS (configurable in carrier/data.py)")
    T.append("-" * W)
    for s in [
        f"ClinVar priors: Pathogenic={D.FINDING_PROB['Pathogenic']}, Likely pathogenic={D.FINDING_PROB['Likely pathogenic']}, "
        f"conflicting={D.FINDING_PROB['conflicting']}; LoF={D.FINDING_PROB['2_lof']} ({D.FINDING_PROB['2_lof_nmd_escape']} NMD escape); "
        "stage-3 calls use calibrated Bayesian posteriors.",
        f"Call-reality weights: clean={D.CALL_REAL['clean']}, QC flag={D.CALL_REAL['qc']}, "
        f"paralog={D.CALL_REAL['paralog']}, net in-frame cluster={D.CALL_REAL['net_inframe']}.",
        f"Negative proband genes use prior ({proband_pop}) reduced by 0.9 x coding callability (0 sensitivity for structural/paralog loci).",
        f"Negative partner genes use printed lab residual risk when available, else Bayesian residual with default DR {D.DEFAULT_DR}.",
        "Research and educational use only; confirm findings in a CLIA laboratory before clinical use.",
    ]:
        T.append(textwrap.fill(s, W, initial_indent="  - ", subsequent_indent="    "))
    od = outdir()
    od.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y-%m-%d_%H%M")
    txt = od / f"{label}_match_{stamp}.txt"
    txt.write_text("\n".join(T) + "\n")
    fields = [
        "gene", "mode", "condition", "child_risk_text", "child_risk", "proband_has_finding", "proband_side",
        "proband_transmission", "partner_status", "partner_side", "partner_carrier_prob",
    ]
    L.write_csv(od / f"{label}_match_{stamp}.csv", out, fields)
    print(f"partner match written: {txt.name} and .csv")
    print(f"  folder: {od}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--template", action="store_true", help="write a template CSV for a partner/donor")
    ap.add_argument("--partner", "--donor", dest="partner", help="filled-in partner/donor CSV")
    ap.add_argument("--label", default="partner", help="short label used in output filenames")
    ap.add_argument("--panel-genes", help="newline-separated genes tested negative on partner's panel")
    ap.add_argument("--run", help="carrier run folder (default: newest in results/local)")
    ap.add_argument("--partner-pop", "--pop", dest="partner_pop", default="nfe", choices=["nfe", "amr", "afr", "all", "max"],
                    help="population prior for untested partner genes (default: nfe)")
    ap.add_argument("--proband-pop", default="max", choices=["nfe", "amr", "afr", "all", "max"],
                    help="population prior for negative proband genes (default: max across nfe/amr/afr)")
    ap.add_argument("--embryo-sex", choices=["all", "XY", "XX"], default="all",
                    help="offspring sex modeled for X-linked risk (default: all)")
    a = ap.parse_args()
    label = re.sub(r"[^A-Za-z0-9_-]", "_", a.label)
    run = Path(a.run) if a.run else newest_run()
    if a.template:
        make_template(run, label)
    elif a.partner:
        match(run, a.partner, label, a.panel_genes, a.partner_pop, a.proband_pop, a.embryo_sex)
    else:
        ap.error("use --template or --partner")


if __name__ == "__main__":
    main()
