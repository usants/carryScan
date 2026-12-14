#!/usr/bin/env python3
"""Stage 3: computational pathogenicity scoring, gnomAD v4.1 frequency filtering, and stage-2 revisions.

Classes emitted:
  3_missense_predicted        rare missense with ClinGen-calibrated REVEL/AlphaMissense points
  4_splice_predicted          rare non-canonical splice variant with SpliceAI >= 0.2
  5_inframe                   rare in-frame indel or stop-lost (PM4)
  4u_splice_unscored          rare splice-region variant lacking a precomputed SpliceAI score
  6s_common_at_filtered_site  set aside: common (>= 1%) at a gnomAD-filtered site
  6p_common_in_pop            set aside: common in optional supplemental 1000G population table

Also rechecks stage-2 calls for BA1 (>= 5% filtering AF), unrated LoF filtering,
variable-penetrance alleles, and nearby indels netting to an in-frame change.
"""
import argparse
import bisect
import collections
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
import sqlite3
import sys
import time
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import data as D
from carrier import lib as L
from carrier import livefreq as LF
from carrier import paths as CP
from carrier import stage2_small as S2

PRIOR = 0.0441
ODDS_PER_POINT = 350 ** (1 / 8)

# ClinGen calibrated intervals (Pejaver 2022; Bergquist 2025)
REVEL_PP3 = [(0.932, 4), (0.879, 3), (0.773, 2), (0.644, 1)]
REVEL_BP4 = [(0.016, -4), (0.183, -2), (0.290, -1)]
AM_PP3 = [(0.990, 4), (0.972, 3), (0.906, 2), (0.792, 1)]
AM_BP4 = [(0.099, -2), (0.169, -1)]
SPLICEAI_PP3 = 0.2
SPLICEAI_BP4 = 0.1
RARE_RECESSIVE = 0.01
RARE_DOMINANT = 0.0001
BA1 = 0.05
UNRATED_LOF = ("2_lof", "2b_lof_mechanism_unestablished")

# ClinGen SVI BA1 exceptions (Ghosh et al. 2018) + malaria-selected hemoglobin/G6PD alleles
BA1_EXCEPTIONS = {
    ("HFE", "p.Cys282Tyr"), ("HFE", "p.His63Asp"), ("GJB2", "p.Val37Ile"),
    ("BTD", "p.Asp444His"), ("F5", "p.Arg534Gln"), ("MEFV", "p.Glu148Gln"),
    ("ACAD9", "c.-44_-41dup"), ("PIBF1", "p.Arg405Gln"), ("BTD", "p.Asp446His"),
    ("HBB", "p.Glu7Val"), ("HBB", "p.Glu7Lys"), ("HBB", "p.Glu27Lys"),
    ("G6PD", "p.Val98Met"), ("G6PD", "p.Asn156Asp"), ("G6PD", "p.Ser218Phe"),
}


def points_from(score, pp3, bp4):
    if score is None:
        return None
    for lo, pts in pp3:
        if score >= lo:
            return pts
    for hi, pts in bp4:
        if score <= hi:
            return pts
    return 0


def bs2_points(nhom, onset):
    if not nhom:
        return 0
    if onset == "early":
        return -4 if nhom >= 2 else -1
    return -1 if nhom >= 2 else 0


def posterior(points):
    o = ODDS_PER_POINT ** points
    return o * PRIOR / (1 - PRIOR + o * PRIOR)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def need_files():
    s3 = CP.STAGE3
    files = {
        "regions": s3 / "stage3_regions.tsv",
        "gnomad": s3 / "stage3_gnomad.tsv.gz",
        "am": s3 / "alphamissense_disease_cds.tsv.gz",
        "revel": s3 / "revel_disease_cds.tsv.gz",
        "info": s3 / "stage3_info.json",
        "onset": s3 / "gene_onset.tsv",
    }
    missing = [f"{k} ({v.name})" for k, v in files.items() if not v.exists()]
    for k in ("gnomad", "am", "revel"):
        if files[k].exists() and not Path(str(files[k]) + ".tbi").exists():
            missing.append(f"{k} index ({files[k].name}.tbi)")
    if missing:
        sys.exit("ERROR: stage-3 reference files missing: " + ", ".join(missing) + "\n  Run: bash bin/setup.sh")
    # Optional supplemental 1000 Genomes subpopulation table (e.g., stage3_pop.tsv.gz or legacy stage3_pur.tsv.gz)
    for cand in ("stage3_pop.tsv.gz", "stage3_pur.tsv.gz"):
        p = s3 / cand
        if p.exists() and Path(str(p) + ".tbi").exists():
            files["pop"] = p
            break
    else:
        files["pop"] = None
    return files


def faf95(ac, an):
    """Poisson lower 95% bound on allele frequency (gnomAD filtering-AF method)."""
    if not an or not ac:
        return 0.0
    lo, hi = 0.0, float(ac)
    for _ in range(60):
        lam = (lo + hi) / 2
        term, cdf = math.exp(-lam), 0.0
        for i in range(ac):
            cdf += term
            term *= lam / (i + 1)
        if 1 - cdf < 0.05:
            lo = lam
        else:
            hi = lam
    return lo / an


def lookup(tabix, table, positions_file, ncols_key=4):
    out = {}
    for line in L.stream(f"'{tabix}' -R '{positions_file}' '{table}'"):
        p = line.split("\t")
        if len(p) < ncols_key:
            continue
        out.setdefault((p[0], int(p[1]), p[2], p[3]), p[4:])
    return out


def splice_distance(T, pos):
    ex = sorted(T["exons"])
    for i, (s, e) in enumerate(ex):
        if s <= pos <= e:
            d = min(pos - s if i > 0 else 10**9, e - pos if i < len(ex) - 1 else 10**9)
            return (d if d < 10**9 else None), None
    for i in range(len(ex) - 1):
        a, b = ex[i][1], ex[i + 1][0]
        if a < pos < b:
            return None, min(pos - a, b - pos)
    return None, None


class TxSpans:
    def __init__(self, genes, tx):
        by = collections.defaultdict(list)
        for sym, g in genes.items():
            for t in (g.get("transcripts") or "").split(","):
                if t in tx and tx[t]["exons"]:
                    ex = tx[t]["exons"]
                    by[tx[t]["chrom"]].append((min(s for s, _ in ex), max(e for _, e in ex), sym, t))
                    break
        self.by = {c: sorted(v) for c, v in by.items()}
        self.st = {c: [x[0] for x in v] for c, v in self.by.items()}

    def find(self, chrom, pos):
        v = self.by.get(chrom)
        if not v:
            return None
        i = bisect.bisect_right(self.st[chrom], pos)
        for j in range(i - 1, max(-1, i - 40), -1):
            s, e, sym, t = v[j]
            if s <= pos <= e:
                return sym, t
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="run folder written by stage 2")
    ap.add_argument("--pop-label", default="1000G subpop", help="label for optional supplemental 1000G table")
    ap.add_argument("--live-freq", action="store_true",
                    help="opt-in: query Ensembl REST (gnomAD v4 + 1000G) for stage-2 calls outside local tables")
    a = ap.parse_args()
    t0 = time.time()
    run = Path(a.run)
    if not (run / "carrier.sqlite").exists():
        sys.exit("ERROR: run stage 2 first (no carrier.sqlite in run folder).")
    files = need_files()
    bcf, tabix = CP.tool("bcftools"), CP.tool("tabix")
    s3info = json.loads(files["info"].read_text())
    altv = CP.CACHE / "alt_norm.vcf.gz"
    if not altv.exists():
        sys.exit("ERROR: normalized variant cache missing; rerun bin/run_scan.sh.")
    with sqlite3.connect(run / "carrier.sqlite") as db_r:
        rinfo = dict(db_r.execute("select key, value from run_info").fetchall())
    sex = rinfo.get("proband_sex", "XY")
    pop_label = a.pop_label
    if pop_label == "1000G subpop" and files["pop"] and files["pop"].name == "stage3_pur.tsv.gz":
        pop_label = "PUR (1000G)"
    L.say("Stage 3: rare missense, splice predictions, in-frame changes, frequency checks")

    genes = {r["symbol"]: r for r in L.read_tsv(CP.BUILD / "genes.tsv")}
    tx = {}
    for r in L.read_tsv(CP.BUILD / "transcripts.tsv"):
        r["exons"] = [tuple(map(int, x.split("-"))) for x in r["exons"].split(",") if x]
        r["cds"] = [tuple(map(int, x.split("-"))) for x in r["cds"].split(",") if x]
        tx[r["transcript"]] = r
    spans = TxSpans(genes, tx)
    onset = {r["gene"]: r["recessive_onset"] for r in L.read_tsv(files["onset"])}
    local_sai = {}
    lsf = CP.CACHE / "spliceai_local.tsv"
    if lsf.exists():
        for r in L.read_tsv(lsf):
            local_sai[(r["chrom"], int(r["pos"]), r["ref"], r["alt"])] = r["ds_max"]
    with open(run / "calls_small.csv", newline="") as f:
        stage2 = list(csv.DictReader(f))
    s2keys = {r["vcf_id"]: r for r in stage2}
    has_orient = L.has_format(bcf, altv, "F1R2") and L.has_format(bcf, altv, "F2R1")

    L.say("  annotating calls in disease-gene coding regions (+-40 bp)...")
    orient_fmt = "\\t%F1R2\\t%F2R1" if has_orient else ""
    cmd = (
        f"'{bcf}' view -R '{files['regions']}' '{altv}' -Ou"
        f" | '{bcf}' csq -l -B 12 -s - -f '{CP.FASTA}' -g '{CP.GFF_FILTERED}' --force -Ou 2>'{run}/csq3_warnings.txt'"
        f" | '{bcf}' query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/BCSQ\\t[%GT\\t%AD\\t%DP\\t%GQ{orient_fmt}]\\n'"
    )
    mine, seen = [], set()
    for line in L.stream(cmd):
        parts = line.split("\t")
        c, pos, ref, alt, filt, bcsq, gt, ad, dp, gq = parts[:10]
        f1r2, f2r1 = (parts[10], parts[11]) if has_orient and len(parts) >= 12 else ("", "")
        k = (c, int(pos), ref, alt)
        if k in seen:
            continue
        seen.add(k)
        mine.append((k, filt, bcsq, gt, ad, dp, gq, f1r2, f2r1))
    L.say(f"    {len(mine):,} calls fall in coding regions")

    posf = CP.CACHE / "stage3_positions.tsv"
    allkeys = {k for k, *_ in mine}
    for r in stage2:
        allkeys.add((r["chrom"], int(r["pos"]), r["ref"], r["alt"]))
    with open(posf, "w") as f:
        for c, p, *_ in sorted(allkeys, key=lambda k: (L.chrom_sort_key(k[0]), k[1])):
            f.write(f"{c}\t{p}\n")
    L.say("  looking up population frequencies and predictor scores (local tables)...")
    has_pop = files["pop"] is not None
    try:
        with ThreadPoolExecutor(max_workers=4) as pool:
            f_gn = pool.submit(lookup, tabix, files["gnomad"], posf)
            f_am = pool.submit(lookup, tabix, files["am"], posf)
            f_rv = pool.submit(lookup, tabix, files["revel"], posf)
            f_pop = pool.submit(lookup, tabix, files["pop"], posf) if has_pop else None
            gn = f_gn.result()
            am = f_am.result()
            rv = f_rv.result()
            pop_tbl = f_pop.result() if f_pop else {}
    finally:
        posf.unlink(missing_ok=True)

    reg_by = {}
    with open(files["regions"]) as f:
        for line in f:
            c_, s_, e_ = line.split()[:3]
            reg_by.setdefault(c_, []).append((int(s_), int(e_)))
    for c_ in reg_by:
        reg_by[c_].sort()
    reg_starts = {c_: [s_ for s_, _ in v] for c_, v in reg_by.items()}

    def in_regions(c_, p_):
        i = bisect.bisect_right(reg_starts.get(c_, []), p_) - 1
        return i >= 0 and reg_by[c_][i][0] <= p_ <= reg_by[c_][i][1]

    def pop_fields(k):
        if not has_pop:
            return {"pop_ac": "", "pop_an": "", "pop_af": "", "pop_faf95": "", "pop2_af": ""}
        g = pop_tbl.get(k)
        if not g:
            if not in_regions(k[0], k[1]):
                lf = live.get(k)
                pc, ic = lf.get("_pop1"), lf.get("_pop2")
                if not pc:
                    return {"pop_ac": "", "pop_an": "", "pop_af": "", "pop_faf95": "", "pop2_af": ""}
                ac, an = pc
                return {
                    "pop_ac": ac,
                    "pop_an": an,
                    "pop_af": round(ac / an, 5) if an else "",
                    "pop_faf95": round(faf95(ac, an), 5),
                    "pop2_af": round(ic[0] / ic[1], 5) if ic and ic[1] else "",
                }
            return {"pop_ac": 0, "pop_an": "", "pop_af": 0.0, "pop_faf95": 0.0, "pop2_af": 0.0}
        ac, an, ac2, an2 = ((L.to_int(x) or 0) for x in (g + [0] * 4)[:4])
        return {
            "pop_ac": ac,
            "pop_an": an,
            "pop_af": round(ac / an, 5) if an else "",
            "pop_faf95": round(faf95(ac, an), 5),
            "pop2_af": round(ac2 / an2, 5) if an2 else "",
        }

    def gnomad_fields(k):
        g = gn.get(k)
        if not g and not in_regions(k[0], k[1]):
            lf = live.get(k)
            return {f_: v_ for f_, v_ in lf.items() if not f_.startswith("_")}
        if not g:
            return {
                "gnomad_status": "absent_or_below_0.001pct", "gnomad_af": "", "gnomad_popmax": "",
                "gnomad_popmax_group": "", "gnomad_faf95": "", "gnomad_nhomalt": "",
                "gnomad_af_nfe": "", "gnomad_af_amr": "", "gnomad_af_afr": "", "spliceai": "", "pangolin": "",
            }
        af, pmx, grp, faf, nh, nfe, amr, afr, an, flt, sai, pang = (g + [""] * 12)[:12]
        status = "present" if fnum(af) is not None else "scores_only"
        return {
            "gnomad_status": status,
            "gnomad_af": af if af != "." else "",
            "gnomad_popmax": pmx if pmx != "." else "",
            "gnomad_popmax_group": grp if grp != "." else "",
            "gnomad_faf95": faf if faf != "." else "",
            "gnomad_nhomalt": nh if nh != "." else "",
            "gnomad_af_nfe": nfe if nfe != "." else "",
            "gnomad_af_amr": amr if amr != "." else "",
            "gnomad_af_afr": afr if afr != "." else "",
            "spliceai": sai if sai != "." else "",
            "pangolin": pang if pang != "." else "",
        }

    live = LF.LiveFreq(CP.CACHE / "live_freq_cache.json", enabled=a.live_freq)
    outside = sorted({
        (r["chrom"], int(r["pos"]), r["ref"], r["alt"])
        for r in stage2
        if (r["chrom"], int(r["pos"]), r["ref"], r["alt"]) not in gn and not in_regions(r["chrom"], int(r["pos"]))
    })
    if outside:
        L.say(
            f"  {len(outside)} stage-2 call(s) sit outside local stage-3 tables; "
            + ("querying Ensembl REST (cached)..." if a.live_freq else "marked not_looked_up (pass --live-freq to query Ensembl)")
        )
        if a.live_freq:
            for i, k in enumerate(outside, 1):
                live.get(k)
                if i % 10 == 0:
                    live.save()
            live.save()
            L.say(f"    live lookup: {live.fetched} fetched, {len(outside) - live.fetched - live.failed} cached, {live.failed} failed")

    L.say("  rechecking stage-2 calls against population frequency and neighboring indels...")
    indels = collections.defaultdict(list)
    fs_windows = collections.defaultdict(list)
    for r in stage2:
        if "frameshift" in (r.get("consequence") or ""):
            p0 = int(r["pos"])
            fs_windows[r["chrom"]].append((max(1, p0 - 10), p0 + 10))
    if fs_windows:
        fs_reg = CP.CACHE / "stage3_fs_windows.tsv"
        with open(fs_reg, "w") as f:
            for c in sorted(fs_windows, key=L.chrom_sort_key):
                for s_, e_ in L.merge(fs_windows[c]):
                    f.write(f"{c}\t{s_}\t{e_}\n")
        try:
            qcmd = f"'{bcf}' query -R '{fs_reg}' -i 'strlen(REF)!=strlen(ALT)' -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\n' '{altv}'"
            for line in L.stream(qcmd):
                c, p, r_, a_, gt = line.split("\t")
                indels[c].append((int(p), len(a_) - len(r_), gt))
        finally:
            fs_reg.unlink(missing_ok=True)
        for c in indels:
            indels[c].sort()
    founder_keys = {
        L.vcf_name(f["chrom"], f["pos"], f["ref"], f["alt"])
        for f in L.read_tsv(CP.BUILD / "founders.tsv")
        if f["status"] == "RESOLVED"
    }
    revisions = []
    for r in stage2:
        k = (r["chrom"], int(r["pos"]), r["ref"], r["alt"])
        gf = gnomad_fields(k)
        flags, notes = [], []
        faf = fnum(gf["gnomad_faf95"]) or fnum(gf["gnomad_popmax"])
        named = f"{r['clinvar_name']} {r['protein_change']}"
        exempt = any(r["gene"] == g and v in named for g, v in BA1_EXCEPTIONS) or r["vcf_id"] in founder_keys
        gflt = gn.get(k, [""] * 10)[9] if k in gn else ""
        if faf is not None and faf >= BA1 and gflt not in ("PASS", ""):
            flags.append("COMMON_BUT_GNOMAD_FILTERED")
            notes.append(
                f"gnomAD frequency {faf:.1%}, but gnomAD flags this site ({gflt}), so frequency is not trusted and call is kept"
            )
        elif faf is not None and faf >= BA1 and not exempt and str(r.get("clinvar_stars") or "0") not in ("3", "4"):
            flags.append("BA1_COMMON")
            notes.append(
                f"gnomAD filtering AF {faf:.1%} in {gf['gnomad_popmax_group'] or 'some population'}"
                f" (homozygotes in gnomAD: {gf['gnomad_nhomalt'] or '0'}); exceeds BA1 (5%)"
            )
        pf_ = pop_fields(k)
        gf.update(pf_)
        pfaf = pf_["pop_faf95"] if pf_["pop_faf95"] != "" else None
        rated = r["class"] not in UNRATED_LOF
        if r["class"] in UNRATED_LOF and not exempt and "BA1_COMMON" not in flags:
            raw = max(fnum(gf["gnomad_popmax"]) or 0, fnum(gf["gnomad_faf95"]) or 0)
            nh = L.to_int(gf["gnomad_nhomalt"]) or 0
            g_on = onset.get(r["gene"], "not_in_orphanet")
            rec = "recessive" in (r.get("bins") or "")
            why = ""
            if faf is not None and faf >= BA1:
                why = f"gnomAD frequency {faf:.1%} (BA1)"
            elif gflt not in ("PASS", "") and raw >= RARE_RECESSIVE:
                why = f"gnomAD flags this site ({gflt}) and sees it in {raw:.1%} of some population"
            elif rec and nh >= 10 and g_on == "early":
                why = f"{nh} homozygotes in gnomAD for an early-onset recessive gene"
            elif pfaf is not None and pfaf >= BA1:
                why = f"{pop_label} frequency {pf_['pop_af']:.1%} (lower 95% bound {pfaf:.1%})"
            elif pfaf is not None and rec and pfaf >= RARE_RECESSIVE and g_on == "early":
                why = f"{pop_label} frequency {pf_['pop_af']:.1%} (lower 95% bound {pfaf:.1%}) in an early-onset gene"
            if why:
                flags = [f for f in flags if f != "COMMON_BUT_GNOMAD_FILTERED"]
                notes = [n for n in notes if "frequency is not trusted" not in n]
                flags.append("UNRATED_LOF_SET_ASIDE")
                notes.append(f"unrated loss of function set aside: {why}")
            elif rec and nh >= 2:
                flags.append("UNRATED_LOF_HOMOZYGOTES")
                notes.append(f"{nh} homozygotes in gnomAD (recessive onset: {g_on}); kept for review")
        if pfaf is not None and pfaf >= RARE_RECESSIVE and "UNRATED_LOF_SET_ASIDE" not in flags:
            flags.append("COMMON_IN_POP")
            notes.append(
                f"{pop_label} frequency {pf_['pop_af']:.1%} (lower 95% bound {pfaf:.1%})"
                + ("; ClinVar-rated, kept (possible founder allele)" if rated or exempt else "; kept for review")
            )
        vp = [note for g, frag, note in D.VARIABLE_PENETRANCE if r["gene"] == g and frag in named]
        if vp:
            flags.append("VARIABLE_PENETRANCE")
            notes.append("reduced/variable penetrance: " + vp[0])
        if r["consequence"] == "frameshift" or ("frameshift" in (r["consequence"] or "")):
            p0 = int(r["pos"])
            near = [(p, dl, gt) for p, dl, gt in indels.get(r["chrom"], []) if abs(p - p0) <= 10]
            if len(near) >= 2:
                net = sum(dl for _, dl, _ in near)
                if net % 3 == 0:
                    flags.append("NET_INFRAME_CLUSTER")
                    notes.append(
                        f"{len(near)} indels within 10 bp sum to net {net:+d} bp (multiple of 3): "
                        "likely one in-frame change split across calls"
                    )
        if flags or gf["gnomad_status"] != "absent_or_below_0.001pct":
            revisions.append({"vcf_id": r["vcf_id"], "revision": ";".join(flags), "note": " | ".join(notes), **gf})

    L.say("  scoring rare variants...")
    out = []
    with L.Fasta(CP.FASTA) as fa:
        for (c, pos, ref, alt), filt, bcsq, gt, ad, dp, gq, f1r2, f2r1 in mine:
            key = L.vcf_name(c, pos, ref, alt)
            if key in s2keys:
                continue
            csqs = [x for x in L.parse_bcsq(bcsq) if x["transcript"] in tx and x["gene"] in genes]
            if csqs:
                best = min(csqs, key=lambda x: (L.csq_rank(x["worst"]), tx[x["transcript"]]["mane"] != "yes"))
            else:
                hit = spans.find(c, pos)
                if not hit:
                    continue
                g_, t_ = hit
                T_ = tx[t_]
                in_exon = any(s_ <= pos <= e_ for s_, e_ in T_["exons"])
                best = {"gene": g_, "transcript": t_, "worst": "utr" if in_exon else "intron", "aa": ""}
            gene, term = best["gene"], best["worst"]
            grow = genes[gene]
            T = tx[best["transcript"]]
            b = S2.bins_for(c, pos, grow)
            rec_ok = any(x in b for x in ("recessive", "X", "Y"))
            gf = gnomad_fields((c, pos, ref, alt))
            gflt = gn.get((c, pos, ref, alt), [""] * 10)[9] if (c, pos, ref, alt) in gn else ""
            pmx = fnum(gf["gnomad_popmax"])
            faf = fnum(gf["gnomad_faf95"]) or pmx
            site_filtered = gflt not in ("PASS", "")
            raw_common = site_filtered and max(x for x in (pmx, faf, 0.0) if x is not None) >= RARE_RECESSIVE
            if site_filtered:
                pmx = faf = None
            if faf is not None and faf >= BA1:
                continue
            rare_rec = pmx is None or pmx < RARE_RECESSIVE
            rare_dom = pmx is None or pmx < RARE_DOMINANT
            if not (rare_rec and rec_ok) and not rare_dom:
                continue
            if not rare_dom:
                b = [x for x in b if x != "dominant"] or b
            sai = fnum(gf["spliceai"])
            sai_local = False
            if sai is None and (c, pos, ref, alt) in local_sai:
                sai, sai_local = fnum(local_sai[(c, pos, ref, alt)]), True
                gf["spliceai"] = local_sai[(c, pos, ref, alt)]
            exd, ind = splice_distance(T, pos)
            klass, pts, tool, extra = None, 0, "", {}
            rvs = fnum(rv.get((c, pos, ref, alt), [None])[0]) if (c, pos, ref, alt) in rv else None
            amr_ = am.get((c, pos, ref, alt))
            ams = fnum(amr_[0]) if amr_ else None
            amc = amr_[1] if amr_ and len(amr_) > 1 else ""
            if term == "missense":
                rp, ap_ = points_from(rvs, REVEL_PP3, REVEL_BP4), points_from(ams, AM_PP3, AM_BP4)
                if rp is not None:
                    pts, tool = rp, "REVEL"
                elif ap_ is not None:
                    pts, tool = ap_, "AlphaMissense"
                if pts >= 1:
                    klass = "3_missense_predicted"
                    if rp is not None and ap_ is not None and ((rp >= 1 and ap_ < 0) or (rp < 0 and ap_ >= 1)):
                        extra["predictors_disagree"] = "yes"
            if klass is None and term in ("inframe_deletion", "inframe_insertion", "inframe_altering", "stop_lost"):
                rc = L.repeat_context(fa, c, pos, ref, alt)
                klass, pts, tool = "5_inframe", (1 if rc else 2), ("PM4 (in repeat: reduced)" if rc else "PM4")
                if rc:
                    extra["repeat"] = rc
            if klass is None and term not in L.LOF and sai is not None and sai >= SPLICEAI_PP3:
                klass, pts, tool = "4_splice_predicted", (2 if sai >= 0.5 else 1), "SpliceAI" + (" (local)" if sai_local else "")
            if (
                klass is None
                and term not in L.LOF
                and sai is None
                and gf["gnomad_status"] == "absent_or_below_0.001pct"
                and ((exd is not None and exd <= 3) or (ind is not None and 3 <= ind <= 20))
            ):
                klass, pts, tool = "4u_splice_unscored", 0, "none"
            if klass is None:
                continue
            raw_pts, bs2 = pts, 0
            nh = L.to_int(gf["gnomad_nhomalt"])
            g_onset = onset.get(gene, "not_in_orphanet")
            if klass != "4u_splice_unscored" and "recessive" in b:
                bs2 = bs2_points(nh, g_onset)
                pts = raw_pts + bs2
            pf_ = pop_fields((c, pos, ref, alt))
            gf.update(pf_)
            rec_route = any(x in b for x in ("recessive", "X", "Y"))
            pop_common = pf_["pop_faf95"] != "" and pf_["pop_faf95"] >= (RARE_RECESSIVE if rec_route else RARE_DOMINANT)
            if raw_common:
                klass = "6s_common_at_filtered_site"
            elif pop_common and klass != "4u_splice_unscored":
                klass = "6p_common_in_pop"
            zyg = L.zygosity(gt)
            hap = L.haploid(c, pos, sex=sex)
            if zyg == "homozygous" and hap:
                zyg = "hemizygous"
            r_, a_, ab = L.allele_balance(ad)
            dpi, gqi = L.to_int(dp), L.to_int(gq)
            qc = []
            if dpi is not None and dpi < L.depth_floor(c, pos, sex=sex):
                qc.append("LOW_DP")
            if gqi is not None and gqi < D.MIN_GQ:
                qc.append("LOW_GQ")
            if zyg == "heterozygous" and ab is not None and not (0.30 <= ab <= 0.70):
                qc.append("AB_OUTSIDE_0.30-0.70")
            if hap and zyg == "heterozygous":
                qc.append("HET_WHERE_ONE_COPY")
            if filt not in ("PASS", "."):
                qc.append(f"FILTER:{filt}")
            if gene in D.PARALOG_GENES:
                qc.append("PARALOG")
            if site_filtered:
                qc.append("GNOMAD_FILTERED_SITE:" + gflt.replace(";", "+"))
            if nh and "recessive" in b:
                qc.append(f"GNOMAD_HOMOZYGOTES_{nh}")
            if extra.get("predictors_disagree"):
                qc.append("PREDICTORS_DISAGREE")
            call_type, orient = L.lowaf_inline(filt, zyg, ab, ref, alt, f1r2, f2r1, has_orient=has_orient)
            if call_type != "germline":
                qc.append("LOW_FRACTION")
            p_path = round(posterior(pts), 3) if klass not in ("4u_splice_unscored",) + D.PRED_SET_ASIDE else ""
            conf = (
                "set_aside" if klass in D.PRED_SET_ASIDE or call_type == "lowaf_artifact"
                else "review" if (qc or klass == "4u_splice_unscored") else "high"
            )
            diseases = []
            for m in ("AR", "AD", "SD", "XL", "XLR", "XLD", "YL", "DIG"):
                if grow.get(f"dis_{m}"):
                    diseases.append(f"{m}: {grow[f'dis_{m}']}")
            out.append({
                "class": klass,
                "confidence": conf,
                "bins": ";".join(b),
                "reaches": S2.reaches(c, pos, zyg, sex=sex),
                "gene": gene,
                "hgnc": grow["hgnc"],
                "in_universe": "yes",
                "moi": grow["moi"],
                "chrom": c,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "vcf_id": key,
                "genomic_name": L.genomic_hgvs(c, pos, ref, alt),
                "gt": gt,
                "zygosity": zyg,
                "ad_ref": r_,
                "ad_alt": a_,
                "allele_balance": round(ab, 3) if ab is not None else "",
                "dp": dpi,
                "gq": gqi,
                "filter": filt,
                "call_type": call_type,
                "alt_orientation": orient,
                "qc_flags": ";".join(qc),
                "transcript": best["transcript"],
                "consequence": term,
                "protein_change": best["aa"],
                "p_pathogenic": p_path,
                "evidence_points": pts,
                "evidence_tool": tool,
                "raw_points": raw_pts,
                "bs2_points": bs2,
                "gene_onset": g_onset,
                "revel": rvs if rvs is not None else "",
                "alphamissense": ams if ams is not None else "",
                "am_class": amc,
                "splice_exonic_distance": exd if exd is not None else "",
                "splice_intronic_distance": ind if ind is not None else "",
                **gf,
                "hard_locus": D.HARD_LOCI.get(gene, ""),
                "acmg_sf": "yes" if gene in D.ACMG_SF else "",
                "gene_diseases": " || ".join(diseases),
            })

    order = {
        "3_missense_predicted": 0,
        "4_splice_predicted": 1,
        "5_inframe": 2,
        "4u_splice_unscored": 3,
        "6s_common_at_filtered_site": 4,
        "6p_common_in_pop": 5,
    }
    out.sort(key=lambda r: (order[r["class"]], -(r["p_pathogenic"] or 0), r["gene"]))
    fields = [
        "class", "confidence", "bins", "reaches", "gene", "hgnc", "in_universe", "moi", "chrom", "pos", "ref",
        "alt", "vcf_id", "genomic_name", "gt", "zygosity", "ad_ref", "ad_alt", "allele_balance", "dp", "gq",
        "filter", "call_type", "alt_orientation", "qc_flags", "transcript", "consequence", "protein_change",
        "p_pathogenic", "evidence_points", "evidence_tool", "raw_points", "bs2_points", "gene_onset", "revel",
        "alphamissense", "am_class", "spliceai", "pangolin", "splice_exonic_distance", "splice_intronic_distance",
        "gnomad_status", "gnomad_af", "gnomad_popmax", "gnomad_popmax_group", "gnomad_faf95", "gnomad_nhomalt",
        "gnomad_af_nfe", "gnomad_af_amr", "gnomad_af_afr", "pop_ac", "pop_an", "pop_af", "pop_faf95", "pop2_af",
        "hard_locus", "acmg_sf", "gene_diseases",
    ]
    L.write_csv(run / "calls_predicted.csv", out, fields)
    rfields = [
        "vcf_id", "revision", "note", "gnomad_status", "gnomad_af", "gnomad_popmax", "gnomad_popmax_group",
        "gnomad_faf95", "gnomad_nhomalt", "gnomad_af_nfe", "gnomad_af_amr", "gnomad_af_afr", "spliceai", "pangolin",
        "pop_ac", "pop_an", "pop_af", "pop_faf95", "pop2_af",
    ]
    L.write_csv(run / "stage2_revisions.csv", revisions, rfields)

    with sqlite3.connect(run / "carrier.sqlite") as db:
        L.db_write_table(db, "calls_predicted", out, fields)
        L.db_write_table(db, "stage2_revisions", revisions, rfields)
        info = {
            "stage3_finished": time.strftime("%Y-%m-%d %H:%M"),
            "stage3_seconds": round(time.time() - t0),
            "stage3_calls_in_regions": len(mine),
            "stage3_table_built": s3info.get("built", "?"),
            "stage3_gnomad": s3info.get("gnomad", "?"),
            "stage3_alphamissense": s3info.get("alphamissense", "?"),
            "stage3_revel": s3info.get("revel", "?"),
            "stage3_pop_table": files["pop"].name if has_pop else "",
            "stage3_pop_label": pop_label if has_pop else "",
        }
        db.execute("CREATE TABLE IF NOT EXISTS run_info (key TEXT PRIMARY KEY, value TEXT)")
        db.executemany("INSERT OR REPLACE INTO run_info VALUES (?, ?)", [(k, str(v)) for k, v in info.items()])
    L.say(f"  stage 3 done in {(time.time() - t0) / 60:.1f} min; results written to {run.name}/")


if __name__ == "__main__":
    main()
