#!/usr/bin/env python3
"""Generate a pseudonymized digest (IDs only, share-safe) paired with a local-only key.

Outputs:
  results/share/carrier_digest_<stamp>.md      IDs (K1, P1, M1, S1) with evidence, QC, and
                                               frequency bands; no genes, positions, HGVS, or rsIDs.
  results/local/carrier_digest_key_<stamp>.md  Mapping from ID -> gene, variant, position, condition.
"""
import argparse
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import re
import sqlite3
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Literal

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import data as D
from carrier import lib as L
from carrier import paths as CP

GROUP = {
    "recessive": "recessive",
    "dominant": "dominant",
    "X": "X-linked",
    "Y": "Y-linked",
    "mito": "mitochondrial",
    "unclassified": "outside curated disease genes",
}
EVIDENCE = {
    "1_clinvar_plp": "ClinVar P/LP",
    "1c_clinvar_conflicting": "ClinVar conflicting (with P/LP votes)",
    "2_lof": "loss of function (gene has LoF disease alleles)",
    "2b_lof_mechanism_unestablished": "loss of function (mechanism unestablished)",
    "3_missense_predicted": "predicted: rare missense",
    "4_splice_predicted": "predicted: splice",
    "5_inframe": "predicted: in-frame length change",
    "6s_common_at_filtered_site": "would have scored, but common at a gnomAD-filtered site",
    "6p_common_in_pop": "would have scored, but too common in supplemental 1000G population",
}
SPLICE = ("splice_donor", "splice_acceptor")

DigestSection = Literal["known", "predicted", "mosaic", "set_aside"]
DigestPrefix = Literal["K", "P", "M", "S"]

# Fields that identify a specific gene, locus, variant, or condition and must never exist on ShareSafeRow.
IDENTIFYING_FIELDS: frozenset[str] = frozenset({
    "gene", "hgnc", "chrom", "pos", "ref", "alt", "vcf_id", "genomic_name",
    "clinvar_id", "clinvar_name", "clinvar_disease", "gene_diseases",
    "protein_change", "transcript", "hard_locus", "revision_note", "rsid",
})

_ALLOWED_ZYG = frozenset({"heterozygous", "homozygous", "hemizygous", "compound", "ref", ""})
_ALLOWED_CONF = frozenset({"high", "review", "set_aside", ""})
_ALLOWED_CSQ = frozenset(L.CSQ_ORDER) | {"utr", "intron", ""}
_ALLOWED_TOOLS = frozenset({
    "REVEL", "AlphaMissense", "PM4", "PM4 (in repeat: reduced)",
    "SpliceAI", "SpliceAI (local)", "none", "",
})
_ALLOWED_ONSETS = frozenset({"early", "variable", "late", "adult", "not_in_orphanet", "unknown"})
_ALLOWED_QC = frozenset({
    "LOW_DP", "LOW_GQ", "AB_OUTSIDE_0.30-0.70", "HOM_AB_LOW", "HET_WHERE_ONE_COPY",
    "FILTER", "PARALOG", "HOMOPOLYMER", "TANDEM_REPEAT", "LOW_FRACTION", "NOT_ANNOTATED",
    "GNOMAD_FILTERED_SITE", "GNOMAD_HOMOZYGOTES", "PREDICTORS_DISAGREE", "NET_INFRAME_CLUSTER",
})
_ORIENT_RE = re.compile(r"^\d+/\d+$")


@dataclass(frozen=True, slots=True)
class ShareSafeRow:
    """De-identified digest row; physically holds no gene, coordinate, HGVS, or condition fields."""

    row_id: str
    section: DigestSection
    group: str
    zygosity: str
    evidence: str
    consequence: str
    confidence: str
    p_pathogenic: str
    gnomad_popmax: str
    gnomad_faf95: str
    gnomad_hom: str
    pop_cell: str
    transcript_view: str
    qc_flags: str
    notes: str


@dataclass(frozen=True, slots=True)
class ShareSafeDigest:
    """Complete de-identified digest payload passed to the share-safe renderer."""

    run_name: str
    has_pop: bool
    pop_label: str
    median_callability: float
    genes_ge_99: int
    total_genes: int
    n_unscored: int
    known: tuple[ShareSafeRow, ...]
    predicted: tuple[ShareSafeRow, ...]
    mosaic: tuple[ShareSafeRow, ...]
    set_aside: tuple[ShareSafeRow, ...]


@dataclass(frozen=True, slots=True)
class DigestKeyRow:
    """Local-only key mapping a pseudonymized digest ID back to identifying variant details."""

    row_id: str
    gene: str
    variant: str
    position: str
    condition: str


def gcell(st, pmx):
    if st == "not_looked_up":
        return "not looked up"
    if st == "live_absent":
        return "not in gnomAD or dbSNP (live)"
    if st == "live_no_gnomad":
        return "in dbSNP, no gnomAD data (live)"
    return band(pmx) + (" (live)" if st == "present_live" else "")


def band(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return "below 0.001% or absent"
    for lim, lab in (
        (0.00001, "below 0.001%"), (0.0001, "0.001-0.01%"), (0.001, "0.01-0.1%"),
        (0.01, "0.1-1%"), (0.05, "1-5%"),
    ):
        if v < lim:
            return lab
    return "5% or more"


def pop_cell(c):
    af, ac, an = c.get("pop_af"), c.get("pop_ac"), c.get("pop_an")
    if af in (None, ""):
        return "not covered"
    try:
        if float(af) == 0:
            return "not seen (0)"
        return f"{band(af)} ({int(float(ac))} of {int(float(an))})"
    except (TypeError, ValueError):
        return ""


def hom_bucket(x):
    try:
        n = int(float(x))
    except (TypeError, ValueError):
        return "0"
    return "0" if n == 0 else "1" if n == 1 else "2-9" if n < 10 else "10+"


def conflict_counts(s):
    short = {
        "pathogenic": "P", "likely pathogenic": "LP", "uncertain significance": "VUS",
        "likely benign": "LB", "benign": "B",
    }
    out = []
    for part in (s or "").split("|"):
        m = re.match(r"\s*([A-Za-z ]+?)\s*\((\d+)\)", part)
        if m and m.group(1).lower() in short:
            out.append(f"{short[m.group(1).lower()]}{m.group(2)}")
    return " ".join(out)


def generic_qc(flags):
    keep = []
    for f in (flags or "").split(";"):
        if not f:
            continue
        f = re.sub(r"_\d+$", "", f)
        f = f.split(":")[0]
        keep.append(f if f in _ALLOWED_QC else "OTHER_QC")
    return ", ".join(dict.fromkeys(keep))


def _safe_orientation(orient: Any) -> str:
    s = str(orient or "").strip()
    if s == "not in gVCF" or _ORIENT_RE.match(s):
        return s
    return "unknown"


def _safe_groups(bins_str: str | None, het_affected: bool) -> str:
    b = (bins_str or "").split(";")
    if "recessive" in b and "dominant" in b and not het_affected:
        b = [x for x in b if x != "dominant"]
    return ", ".join(GROUP[x] for x in b if x in GROUP)


def deidentify_call(
    c: Mapping[str, Any],
    row_id: str,
    kind: DigestPrefix,
    section: DigestSection,
    txi: L.TxIndex | None,
    pop_label: str = "1000G subpop",
) -> ShareSafeRow:
    """Project a raw call dict through the privacy boundary into a ShareSafeRow."""
    gene = str(c.get("gene") or "")
    klass = str(c.get("class") or "")
    call_type = str(c.get("call_type") or "")
    rev = str(c.get("_rev") or "")

    p = c.get("p_pathogenic")
    if call_type == "lowaf_artifact":
        ev, prob = "low-fraction call, alt reads on one orientation (library artifact)", ""
    elif klass in D.PRED_SET_ASIDE:
        tool = str(c.get("evidence_tool") or "")
        tool = tool if tool in _ALLOWED_TOOLS else "predictor"
        raw_pts = L.to_int(c.get("raw_points"))
        pts_txt = str(raw_pts) if raw_pts is not None else "0"
        ev, prob = EVIDENCE[klass] + f" (was {tool}, {pts_txt} pt)", ""
    elif kind in ("K", "S") or "evidence_tool" not in c:
        ev = EVIDENCE.get(klass, "other")
        stars_i = L.to_int(c.get("clinvar_stars"))
        if c.get("clinvar_stars") not in (None, "") and stars_i is not None:
            ev += f", {stars_i} star(s)"
        cc = conflict_counts(c.get("clinvar_conflict"))
        if cc:
            ev += f" [{cc}]"
        prob = ""
    else:
        tool = str(c.get("evidence_tool") or "")
        tool = tool if tool in _ALLOWED_TOOLS else "predictor"
        bs2 = L.to_int(c.get("bs2_points")) or 0
        raw_pts = L.to_int(c.get("raw_points")) or 0
        ev_pts = L.to_int(c.get("evidence_points")) or 0
        onset = str(c.get("gene_onset") or "unknown")
        onset = onset if onset in _ALLOWED_ONSETS else "unknown"
        ev = EVIDENCE.get(klass, "other") + (
            f" ({tool} {raw_pts:+d}, homozygotes {bs2:+d} [onset {onset}] = {ev_pts} pt)"
            if bs2 else f" ({tool}, {ev_pts} pt)"
        )
        try:
            prob = f"{float(p) * 100:.0f}%" if p not in (None, "") else ""
        except (TypeError, ValueError):
            prob = ""

    notes = []
    if call_type in ("lowaf_artifact", "possible_mosaic"):
        orient = _safe_orientation(c.get("alt_orientation"))
        try:
            notes.append(f"{float(c.get('allele_balance')):.0%} of reads; alt reads F1R2/F2R1 {orient}")
        except (TypeError, ValueError):
            notes.append(f"alt reads F1R2/F2R1 {orient}")
    if "NET_INFRAME_CLUSTER" in rev:
        notes.append("indel pair nets in-frame")
    if "VARIABLE_PENETRANCE" in rev:
        notes.append("variable-penetrance allele")
    if "COMMON_IN_POP" in rev:
        notes.append(f"common in {pop_label}")
    if "COMMON_BUT_GNOMAD_FILTERED" in rev:
        notes.append("common but gnomAD-filtered site")
    if "UNRATED_LOF_SET_ASIDE" in rev:
        notes.append("unrated LoF set aside on gnomAD frequency or homozygotes")
    if "UNRATED_LOF_HOMOZYGOTES" in rev:
        notes.append("unrated LoF with 2+ gnomAD homozygotes: review")
    if D.marker_note(gene, c.get("clinvar_name")):
        notes.append("copy-number marker: requires dosage assay")
    if gene in D.HET_AFFECTED:
        notes.append("carriers can be affected")
    if c.get("hard_locus"):
        notes.append("needs lab assay")
    if c.get("acmg_sf") == "yes":
        notes.append("ACMG actionable gene")

    pmx = c.get("_popmax") if "_popmax" in c else c.get("gnomad_popmax")
    faf = c.get("_faf") if "_faf" in c else c.get("gnomad_faf95")
    nh = c.get("_nhom") if "_nhom" in c else c.get("gnomad_nhomalt")
    gst = c.get("_gstat") if "_gstat" in c else c.get("gnomad_status")
    hom_txt = (
        ("n/a" if gst == "not_looked_up" else "n/a (live)")
        if gst in ("present_live", "live_absent", "live_no_gnomad", "not_looked_up")
        else hom_bucket(nh)
    )

    raw_cons = str(c.get("consequence") or "")
    cons = raw_cons if raw_cons in _ALLOWED_CSQ else "other"
    zyg = str(c.get("zygosity") or "")
    zyg = zyg if zyg in _ALLOWED_ZYG else "unknown"
    conf = str(c.get("confidence") or "")
    conf = conf if conf in _ALLOWED_CONF else "review"

    tview = ""
    if txi is not None and gene and c.get("pos") not in (None, ""):
        pos_i = int(c["pos"])
        span_end = pos_i + max(len(str(c.get("ref") or "N")) - 1, 0)
        tview = txi.view(gene, pos_i, splice=any(x in cons for x in SPLICE), end=span_end)

    return ShareSafeRow(
        row_id=row_id,
        section=section,
        group=_safe_groups(c.get("bins"), gene in D.HET_AFFECTED),
        zygosity=zyg,
        evidence=ev,
        consequence=cons,
        confidence=conf,
        p_pathogenic=prob,
        gnomad_popmax=gcell(gst, pmx),
        gnomad_faf95=band(faf) if faf not in (None, "") else "",
        gnomad_hom=hom_txt,
        pop_cell=pop_cell(c),
        transcript_view=tview,
        qc_flags=generic_qc(c.get("qc_flags")),
        notes="; ".join(notes),
    )


def key_row_for(c: Mapping[str, Any], row_id: str) -> DigestKeyRow:
    gene = str(c.get("gene") or "")
    var = str(c.get("clinvar_name") or f"{gene} {c.get('protein_change') or ''}")
    cond = str(c.get("clinvar_disease") or c.get("gene_diseases") or "").split("|")[0].split(" || ")[0]
    return DigestKeyRow(
        row_id=row_id,
        gene=gene,
        variant=var,
        position=str(c.get("vcf_id") or ""),
        condition=cond[:90],
    )


def build_digest(
    run_name: str,
    calls: Sequence[Mapping[str, Any]],
    pred: Sequence[Mapping[str, Any]],
    revs: Mapping[str, Mapping[str, Any]],
    callab: Sequence[Mapping[str, Any]],
    txi: L.TxIndex | None,
    *,
    has_pop: bool = False,
    pop_label: str = "1000G subpop",
) -> tuple[ShareSafeDigest, tuple[DigestKeyRow, ...]]:
    """Route and de-identify calls into a ShareSafeDigest paired with local DigestKeyRows."""
    known_raw: list[dict[str, Any]] = []
    pred_raw: list[dict[str, Any]] = []
    mosaic_s2: list[dict[str, Any]] = []
    mosaic_s3: list[dict[str, Any]] = []
    aside_s2: list[dict[str, Any]] = []
    aside_s3_pred: list[dict[str, Any]] = []
    aside_s3_art: list[dict[str, Any]] = []
    n_unscored = 0

    for raw in calls:
        c = dict(raw)
        rv = revs.get(c.get("vcf_id", ""), {})
        c["_rev"] = rv.get("revision", "") or ""
        c["_popmax"] = rv.get("gnomad_popmax", "")
        c["_gstat"] = rv.get("gnomad_status", "")
        c["_faf"] = rv.get("gnomad_faf95", "")
        c["_nhom"] = rv.get("gnomad_nhomalt", "")
        for f_ in ("pop_ac", "pop_an", "pop_af"):
            c[f_] = rv.get(f_, "")
        if "UNRATED_LOF_HOMOZYGOTES" in c["_rev"]:
            c["confidence"] = "review"
        bucket = D.route_call(c.get("class"), c.get("call_type"), c["_rev"], is_predicted=False)
        if bucket == "filtered":
            continue
        if bucket in ("set_aside", "lowaf_artifact"):
            aside_s2.append(c)
        elif bucket == "possible_mosaic":
            mosaic_s2.append(c)
        elif bucket == "unscored":
            n_unscored += 1
        else:
            known_raw.append(c)

    for raw in pred:
        p = dict(raw)
        bucket = D.route_call(p.get("class"), p.get("call_type"), "", is_predicted=True)
        if bucket == "filtered":
            continue
        if bucket == "unscored":
            n_unscored += 1
        elif bucket == "set_aside":
            p["_popmax"] = p.get("gnomad_popmax")
            p["_faf"] = p.get("gnomad_faf95")
            p["_nhom"] = p.get("gnomad_nhomalt")
            aside_s3_pred.append(p)
        elif bucket == "lowaf_artifact":
            aside_s3_art.append(p)
        elif bucket == "possible_mosaic":
            mosaic_s3.append(p)
        else:
            pred_raw.append(p)

    known_raw.sort(key=lambda c: (c.get("confidence") != "high", c.get("class") or ""))
    pred_raw.sort(key=lambda p: -float(p.get("p_pathogenic") or 0))
    mosaic_raw = mosaic_s2 + mosaic_s3
    aside_raw = aside_s2 + aside_s3_pred + aside_s3_art

    keys: list[DigestKeyRow] = []

    def project(
        items: Sequence[Mapping[str, Any]],
        prefix: DigestPrefix,
        section: DigestSection,
    ) -> tuple[ShareSafeRow, ...]:
        out_rows = []
        for i, c in enumerate(items, 1):
            rid = f"{prefix}{i}"
            out_rows.append(deidentify_call(c, rid, prefix, section, txi, pop_label=pop_label))
            keys.append(key_row_for(c, rid))
        return tuple(out_rows)

    known_rows = project(known_raw, "K", "known")
    pred_rows = project(pred_raw, "P", "predicted")
    mosaic_rows = project(mosaic_raw, "M", "mosaic")
    aside_rows = project(aside_raw, "S", "set_aside")

    fr = sorted(float(r.get("readable_fraction") or 0) for r in callab)
    digest = ShareSafeDigest(
        run_name=run_name,
        has_pop=has_pop,
        pop_label=pop_label,
        median_callability=(fr[len(fr) // 2] if fr else 0.0),
        genes_ge_99=sum(1 for x in fr if x >= 0.99),
        total_genes=len(fr),
        n_unscored=n_unscored,
        known=known_rows,
        predicted=pred_rows,
        mosaic=mosaic_rows,
        set_aside=aside_rows,
    )
    return digest, tuple(keys)


def _format_share_row(r: ShareSafeRow, has_pop: bool) -> str:
    cells = [
        r.row_id, r.group, r.zygosity, r.evidence, r.consequence, r.confidence,
        r.p_pathogenic, r.gnomad_popmax, r.gnomad_faf95, r.gnomad_hom,
    ]
    if has_pop:
        cells.append(r.pop_cell)
    cells += [r.transcript_view, r.qc_flags, r.notes]
    return "| " + " | ".join(cells) + " |"


def render_share_digest(digest: ShareSafeDigest) -> str:
    """Render share-safe markdown exclusively from a typed ShareSafeDigest."""
    if not isinstance(digest, ShareSafeDigest):
        raise TypeError("render_share_digest requires a ShareSafeDigest")
    hcols = [
        "ID", "group", "zygosity", "evidence", "consequence", "confidence", "P(pathogenic)",
        "gnomAD popmax", "gnomAD filtering AF", "gnomAD homozygotes",
    ]
    if digest.has_pop:
        hcols.append(digest.pop_label)
    hcols += ["transcript", "read QC flags", "notes"]
    head = "| " + " | ".join(hcols) + " |"
    sep = "|" + "---|" * len(hcols)

    S = [
        f"# Carrier scan digest (pseudonymized) — run {digest.run_name}", "",
        "IDs only: no gene names, genomic coordinates, variant names, conditions, or rsIDs. Key is kept local.", "",
        f"Coverage: median disease-gene coding callability {digest.median_callability:.3f}; "
        f"{digest.genes_ge_99:,} of {digest.total_genes:,} genes at >=99%.", "",
        "## Known findings (ClinVar or loss of function)", "", head, sep,
    ]
    for r in digest.known:
        S.append(_format_share_row(r, digest.has_pop))
    S += ["", "## Predicted findings (stage 3), highest probability first", "", head, sep]
    for r in digest.predicted:
        S.append(_format_share_row(r, digest.has_pop))
    S += ["", f"Rare splice-region variants lacking precomputed SpliceAI score (not listed): {digest.n_unscored}", ""]
    if digest.mosaic:
        S += [
            "## Possible mosaic calls (low fraction, alt reads in both orientations)", "",
            "Low-fraction calls without single-orientation damage bias; confirm with deep amplicon sequencing.", "",
            head, sep,
        ]
        for r in digest.mosaic:
            S.append(_format_share_row(r, digest.has_pop))
        S.append("")
    S += [
        "## Set aside", "",
        "S rows are BA1 common variants (>=5% filtering AF), unrated LoF calls filtered by frequency/homozygotes, "
        "stage-3 calls common at gnomAD-filtered sites or in the optional supplemental population table, and "
        "single-orientation low-fraction library artifacts.", "",
        head, sep,
    ]
    for r in digest.set_aside:
        S.append(_format_share_row(r, digest.has_pop))
    S += [
        "",
        "Probability scale: ClinGen prior (4.41%) updated by calibrated points: "
        "1 pt ~9%, 2 pt ~17%, 3 pt ~29%, 4 pt ~46%; 0 stays at 4.4%, negative points fall below prior.",
    ]
    return "\n".join(S) + "\n"


def render_digest_key(run_name: str, keys: Sequence[DigestKeyRow]) -> str:
    K = [
        f"# Carrier digest key — run {run_name} (LOCAL ONLY)", "",
        "| ID | gene | variant | position | condition (first listed) |",
        "|---|---|---|---|---|",
    ]
    for r in keys:
        K.append(f"| {r.row_id} | {r.gene} | {r.variant} | {r.position} | {r.condition} |")
    return "\n".join(K) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", help="run folder (default: newest run in results/local)")
    ap.add_argument("--out", help="write both digest and key to this folder")
    ap.add_argument("--open", dest="open_files", action="store_true", help="open output files on macOS")
    a = ap.parse_args()
    if a.run:
        run = Path(a.run)
    else:
        run = CP.newest_run()
        if not run:
            sys.exit(f"ERROR: no carrier run found in {CP.LOCAL}.")
    with sqlite3.connect(run / "carrier.sqlite") as db:
        info = {r["key"]: r["value"] for r in L.db_rows(db, "select * from run_info")} if L.db_has_table(db, "run_info") else {}
        calls = L.db_rows(db, "select * from calls")
        pred = L.db_rows(db, "select * from calls_predicted") if L.db_has_table(db, "calls_predicted") else []
        revs = {r["vcf_id"]: r for r in L.db_rows(db, "select * from stage2_revisions")} if L.db_has_table(db, "stage2_revisions") else {}
        callab = L.db_rows(db, "select readable_fraction from callability")

    txi = L.TxIndex(CP.BUILD / "transcripts.tsv", CP.STAGE3 / "coding_junctions.tsv.gz")
    has_pop = bool(info.get("stage3_pop_table"))
    pop_label = info.get("stage3_pop_label") or "1000G subpop"

    digest, key_rows = build_digest(
        run.name, calls, pred, revs, callab, txi, has_pop=has_pop, pop_label=pop_label,
    )
    stamp = time.strftime("%Y-%m-%d_%H%M")
    out_share = Path(a.out) if a.out else CP.SHARE
    out_local = Path(a.out) if a.out else CP.LOCAL
    out_share.mkdir(parents=True, exist_ok=True)
    out_local.mkdir(parents=True, exist_ok=True)
    ok = out_share / f"carrier_digest_{stamp}.md"
    lo = out_local / f"carrier_digest_key_{stamp}.md"
    lo.write_text(render_digest_key(run.name, key_rows))
    ok.write_text(render_share_digest(digest))
    print(f"key (local): {lo}")
    print(f"digest (share-safe): {ok}")
    if a.open_files and sys.platform == "darwin" and not a.out:
        for cmd in (["open", str(lo)], ["open", "-R", str(ok)], ["open", str(ok)]):
            subprocess.run(cmd)


if __name__ == "__main__":
    main()
