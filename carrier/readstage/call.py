#!/usr/bin/env python3
"""Stage 4 callers executed on a single baited, GRCh38-aligned BAM:
  cyp2d6  Cyrius 1.1.1 (star alleles, CNVs, CYP2D6/2D7 hybrids)
  gba     Gauchian 1.0.2 (GBA1/GBAP1 copy number, recombinants, target variants)
  hba     GC-corrected alpha-globin (HBA1/HBA2) copy-pattern fit (calibrated on 21 1000G genomes)
  str     ExpansionHunter 5.0.0 on 82 disease repeat loci (Illumina 31 + STRchive)
  hla     T1K against IPD-IMGT/HLA
  exon    GC-corrected MANE coding exon copy number + gVCF balanced-het refutation

Runs inside the Stage 4 environment (pysam, numpy, statsmodels, cyrius, gauchian).
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pysam

ENV_BIN = Path(sys.executable).parent
PKG_DATA = Path(__file__).resolve().parent / "data"


def log(msg):
    print(time.strftime("%H:%M:%S ") + msg, flush=True)


def run(cmd, logf, env=None):
    with open(logf, "ab") as lf:
        lf.write(("\n$ " + " ".join(map(str, cmd)) + "\n").encode())
        p = subprocess.run(list(map(str, cmd)), stdout=lf, stderr=subprocess.STDOUT, env=env)
    if p.returncode:
        tail = Path(logf).read_bytes()[-1500:].decode("utf-8", "replace")
        tail = re.sub(r"(?<![A-Za-z_0-9.])\d{5,}", "<n>", tail)
        raise RuntimeError(f"{Path(cmd[0]).name} exited {p.returncode}; log tail:\n{tail}")


def load_json_asset(refdata, name):
    for root in (Path(refdata), PKG_DATA):
        p = root / name
        if p.exists():
            return json.loads(p.read_text())
        pz = root / (name + ".gz")
        if pz.exists():
            with gzip.open(pz, "rt", encoding="utf-8") as f:
                return json.load(f)
    raise FileNotFoundError(f"missing readstage asset {name} in {refdata} or {PKG_DATA}")


def asset_path(refdata, name):
    for root in (Path(refdata), PKG_DATA):
        p = root / name
        if p.exists():
            return p
    raise FileNotFoundError(f"missing readstage asset {name} in {refdata} or {PKG_DATA}")


def norm_regions():
    import cyrius
    bed = Path(cyrius.__file__).parent / "data" / "CYP2D6_region_38.bed"
    out = []
    with open(bed) as fh:
        for ln in fh:
            f = ln.split()
            if len(f) >= 6 and f[4] == "norm":
                out.append((f[0], int(f[1]), int(f[2]), float(f[5])))
    return out


def count_starts(bam, c, s, e, mapq=0):
    n = 0
    for r in bam.fetch(c, s, e):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if r.mapping_quality < mapq or not (s <= r.reference_start < e):
            continue
        n += 1
    return n


def gc_of(fa, c, s, e):
    seq = fa.fetch(c, s, e).upper()
    acgt = sum(seq.count(x) for x in "ACGT")
    return (seq.count("G") + seq.count("C")) / acgt if acgt else 0.4


class Norm:
    def __init__(self, bam, mapq=0):
        from statsmodels.nonparametric.smoothers_lowess import lowess
        regs = norm_regions()
        rates, gcs = [], []
        for c, s, e, gc in regs:
            rates.append(count_starts(bam, c, s, e, mapq) / (e - s))
            gcs.append(gc)
        self.rates, self.gcs = np.array(rates), np.array(gcs)
        self.median = float(np.median(self.rates))
        ok = self.rates > 0
        fit = lowess(self.rates[ok] / self.median, self.gcs[ok], frac=0.3, return_sorted=True)
        self.gx, self.gy = fit[:, 0], fit[:, 1]
        r = self.rates[ok] / self.median
        self.mad = float(np.median(np.abs(r - np.median(r))) * 1.4826)

    def expected(self, gc):
        return self.median * float(np.interp(gc, self.gx, self.gy))


def run_cyrius(bam, ref, out, threads, logf):
    d = out / "cyrius"
    d.mkdir(exist_ok=True)
    (d / "manifest.txt").write_text(str(bam) + "\n")
    run([ENV_BIN / "cyrius", "--manifest", d / "manifest.txt", "--genome", "38", "--prefix", "sample",
         "--outDir", d, "--threads", threads, "--reference", ref], logf)
    js = json.loads((d / "sample.json").read_text())
    rec = list(js.values())[0]
    with open(d / "sample.tsv", newline="") as fh:
        tsv = list(csv.DictReader(fh, delimiter="\t"))[0]
    return {
        "genotype": tsv.get("Genotype"),
        "filter": tsv.get("Filter"),
        "total_cn": rec.get("Total_CN"),
        "total_cn_raw": rec.get("Total_CN_raw"),
        "spacer_cn": rec.get("Spacer_CN"),
        "cnv_group": rec.get("CNV_group"),
        "median_depth": rec.get("Median_depth"),
        "coverage_mad": rec.get("Coverage_MAD"),
        "variants": rec.get("Variants_called"),
        "raw_star": rec.get("Raw_star_allele"),
        "d67_snp_call": rec.get("d67_snp_call"),
    }


def run_gauchian(bam, ref, out, threads, logf):
    d = out / "gauchian"
    d.mkdir(exist_ok=True)
    (d / "manifest.txt").write_text(str(bam) + "\n")
    run([ENV_BIN / "gauchian", "-m", d / "manifest.txt", "-g", "38", "-p", "sample", "-o", d, "-t", threads,
         "--reference", ref], logf)
    js = json.loads((d / "sample.json").read_text())
    rec = list(js.values())[0]
    with open(d / "sample.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {"json": rec, "tsv": rows[0] if rows else {}}


HBA_WIN = (140000, 200000)
HBA_CTL = (1000000, 1500000)
HBA_SEG_SHORT = {
    "U1": [(170142, 172005)],
    "U2": [(174517, 175809)],
    "Z": [(172005, 173614), (175809, 177425)],
    "X": [(169498, 170142), (173755, 174517)],
    "up": [(165000, 169400)],
    "mid": [(177500, 180400)],
    "dn": [(181300, 185000)],
}
HBA_KEYS = {
    "U1": "U1 (lost in -a4.2)",
    "U2": "U2 (lost in -a3.7)",
    "Z": "Z blocks, summed",
    "X": "X blocks, summed",
    "up": "upstream unique 165.0-169.4 kb",
    "mid": "HBA1-HBQ1 unique",
    "dn": "downstream unique 181.3-185 kb",
}
HBA_HYP = {
    "aa/aa (4 alpha genes)": dict(U1=2, U2=2, Z=4, X=4, mid=2),
    "-a3.7/aa (3 alpha genes, silent carrier)": dict(U1=2, U2=1, Z=3, X=3, mid=2),
    "-a4.2/aa (3 alpha genes, silent carrier)": dict(U1=1, U2=2, Z=3, X=3, mid=2),
    "aaa(anti3.7)/aa (5 alpha genes)": dict(U1=2, U2=3, Z=5, X=5, mid=2),
    "aaa(anti4.2)/aa (5 alpha genes)": dict(U1=3, U2=2, Z=5, X=5, mid=2),
    "-a3.7/-a3.7 (2 alpha genes, alpha-thalassemia trait)": dict(U1=2, U2=0, Z=2, X=2, mid=2),
    "-a4.2/-a4.2 (2 alpha genes, alpha-thalassemia trait)": dict(U1=0, U2=2, Z=2, X=2, mid=2),
    "-a3.7/-a4.2 (2 alpha genes, alpha-thalassemia trait)": dict(U1=1, U2=1, Z=2, X=2, mid=2),
    "--/aa double-gene deletion (2 alpha genes, alpha-thalassemia trait; --SEA/--MED/--FIL/--THAI)":
        dict(U1=1, U2=1, Z=2, X=2, mid=1),
}


def run_hba(bam, fa, cal):
    def gcq(s, e):
        return gc_of(fa, "chr16", s, e)

    xs, ys = [], []
    for s in range(HBA_CTL[0], HBA_CTL[1], 1000):
        xs.append(gcq(s, s + 1000))
        ys.append(count_starts(bam, "chr16", s, s + 1000, 20) / 1000)
    xs, ys = np.array(xs), np.array(ys)
    ok = ys > 0
    if ok.sum() < 100:
        raise RuntimeError("too few reads in chr16 control region")
    poly = np.polyfit(xs[ok], ys[ok], 2)
    raw, reads = {}, {}
    for k, parts in HBA_SEG_SHORT.items():
        mq = 0 if k in ("Z", "X") else 20
        n = sum(count_starts(bam, "chr16", s, e, mq) for s, e in parts)
        ex = sum(np.polyval(poly, gcq(s, e)) * (e - s) for s, e in parts)
        raw[k], reads[k] = 2 * n / ex * len(parts), n
    calib = {k: raw[k] * ((4 if k in ("Z", "X") else 2) / cal[k]["median"]) for k in raw}
    sdk = {k: cal[k]["sd"] * ((4 if k in ("Z", "X") else 2) / cal[k]["median"]) for k in raw}
    fits = []
    for name, h in HBA_HYP.items():
        chi = sum(
            ((calib[k] - v) / max(sdk[k] * max(v, 1) / (4 if k in ("Z", "X") else 2), 0.08)) ** 2
            for k, v in h.items()
        )
        fits.append((chi, name))
    fits.sort()
    best, second = fits[0], fits[1]
    if best[0] <= 25 and second[0] - best[0] >= 9:
        call, conf = best[1], "confident"
    else:
        call = best[1]
        conf = f"indeterminate: best {best[1]} (chi2 {best[0]:.1f}) vs {second[1]} (chi2 {second[0]:.1f})"
    segs = {
        HBA_KEYS[k]: {"raw": round(raw[k], 2), "calibrated": round(calib[k], 2), "sd": round(sdk[k], 2), "reads": reads[k]}
        for k in raw
    }
    rows = []
    for s in range(HBA_WIN[0], HBA_WIN[1], 1000):
        e = s + 1000
        exp = np.polyval(poly, gcq(s, e))
        rows.append({
            "start": s,
            "end": e,
            "cn_all": round(2 * count_starts(bam, "chr16", s, e, 0) / 1000 / exp, 2),
            "cn_unique": round(2 * count_starts(bam, "chr16", s, e, 20) / 1000 / exp, 2),
        })
    return {
        "call": call,
        "confidence": conf,
        "fit": [(round(c, 1), n) for c, n in fits[:4]],
        "segments": segs,
        "windows": rows,
        "calibration": cal.get("_source"),
    }


def run_strs(bam, ref, out, rd, threads, sex, logf):
    d = out / "eh"
    d.mkdir(exist_ok=True)
    eh_sex = "male" if sex.upper() == "XY" else "female"
    cat_path = asset_path(rd, "str_catalog.json")
    run([ENV_BIN / "ExpansionHunter", "--reads", bam, "--reference", ref, "--variant-catalog", cat_path,
         "--output-prefix", d / "sample", "--sex", eh_sex, "--threads", threads], logf)
    js = json.loads((d / "sample.json").read_text())
    meta = load_json_asset(rd, "strchive_loci.json")
    by_id = {x["id"]: x for x in meta}
    by_gene = {}
    for x in meta:
        by_gene.setdefault(x["gene"].upper(), []).append(x)
    alias = {"C9ORF72": "C9ORF72", "NOTCH2NL": "NOTCH2NLC"}
    refcalls = load_json_asset(rd, "eh_ref_calls.json")
    res = []

    def rcm(u):
        return u.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

    def same(u, m):
        if len(u) != len(m):
            return False
        mm = m.replace("N", ".")
        rots = [u[i:] + u[:i] for i in range(len(u))] + [rcm(u)[i:] + rcm(u)[:i] for i in range(len(u))]
        return any(re.fullmatch(mm, r) for r in rots)

    for lid, L in js.get("LocusResults", {}).items():
        info = by_id.get(lid) or (by_gene.get(alias.get(lid.upper(), lid.upper())) or [{}])[0]
        pmotifs = [m.upper() for m in (info.get("pathogenic_motif_reference_orientation") or [])]
        for vid, v in L.get("Variants", {}).items():
            gt, unit = v.get("Genotype"), (v.get("RepeatUnit") or "").upper()
            row = {
                "locus": lid, "variant": vid, "unit": unit, "genotype": gt, "ci": v.get("GenotypeConfidenceInterval"),
                "gene": info.get("gene"), "disease": info.get("disease"), "inheritance": info.get("inheritance"),
                "tags": info.get("locus_tags", []), "depth": L.get("Coverage"),
            }
            rc = refcalls.get(vid)
            ref_n = None
            if rc and "/" in rc and len(set(rc.split("/"))) == 1:
                ref_n = int(rc.split("/")[0])
            elif rc and "/" not in rc:
                ref_n = int(rc)
            row["ref_call"] = ref_n
            row["role"] = "pathogenic motif" if not pmotifs or any(same(unit, m) for m in pmotifs) else "neighboring repeat"
            if not gt:
                row["class"] = ["no call"]
                res.append(row)
                continue
            al = [int(x) for x in gt.split("/")]
            row["alleles"] = al
            row["delta"] = [x - ref_n for x in al] if ref_n is not None else None
            bmin, bmax = info.get("benign_min"), info.get("benign_max")
            imin, imax, pmin = info.get("intermediate_min"), info.get("intermediate_max"), info.get("pathogenic_min")

            def cls(n):
                if pmin is not None and n >= pmin:
                    return "pathogenic range"
                if imin is not None and n >= imin:
                    return "intermediate"
                if bmax is not None and n > bmax:
                    return "above normal, below intermediate"
                if bmin is not None and n < bmin:
                    return "below normal range"
                return "normal"

            fits = ref_n is not None and row["role"] == "pathogenic motif" and (pmin is not None or imin is not None) and cls(ref_n) == "normal"
            row["ranges_apply"] = bool(fits)
            if fits:
                row["class"] = [cls(x) for x in al]
                row["ranges"] = {"normal": [bmin, bmax], "intermediate": [imin, imax], "pathogenic_from": pmin}
            else:
                row["class"] = [
                    f"{dlt:+d} units vs reference" if dlt is not None else "sized only"
                    for dlt in (row["delta"] or [None] * len(al))
                ]
            res.append(row)
    return res


CPIC_HLA = {
    "HLA-B*57:01": "abacavir hypersensitivity",
    "HLA-B*58:01": "allopurinol SCAR",
    "HLA-B*15:02": "carbamazepine/oxcarbazepine/phenytoin SJS-TEN",
    "HLA-A*31:01": "carbamazepine hypersensitivity",
}


def run_t1k(r1, r2, hla_fa, out, threads, logf):
    d = out / "t1k"
    d.mkdir(exist_ok=True)
    run([ENV_BIN / "run-t1k", "-1", r1, "-2", r2, "--preset", "hla-wgs", "-f", hla_fa, "-t", threads,
         "-o", "sample", "--od", d], logf)
    res = {}
    for ln in open(d / "sample_genotype.tsv"):
        f = ln.rstrip("\n").split("\t")
        if len(f) < 5:
            continue
        gene, n = f[0], int(f[1])
        al = []
        for i in range(n):
            a, ab, q = f[2 + 3 * i: 5 + 3 * i]
            al.append({"allele": a, "abundance": float(ab), "quality": int(float(q))})
        res[gene] = al
    flags = []
    for _, al in res.items():
        for a in al:
            for k, why in CPIC_HLA.items():
                if a["allele"].startswith(k):
                    flags.append({"allele": a["allele"], "relevance": why, "quality": a["quality"]})
    return {"genes": res, "cpic_flags": flags}


def run_exon_cnv(bam, fa, refdata, gvcf, sex):
    from statsmodels.nonparametric.smoothers_lowess import lowess
    cover = {}
    for r in csv.DictReader(open(refdata / "exon_cover.tsv"), delimiter="\t"):
        k = int(r["kmers"])
        cover[r["region"]] = (int(r["kept"]) / k) if k else 0.0
    ex = []
    for ln in open(refdata / "exons.bed"):
        c, s, e, g, t, n = ln.rstrip("\n").split("\t")
        if sex.upper() == "XX" and c == "chrY":
            continue
        s, e = int(s), int(e)
        ex.append([c, s, e, g, t, n, cover.get(f"{c}:{s + 1}-{e}", 0.0)])
    pon = {}
    pf = refdata / "exon_pon.tsv"
    if pf.exists():
        for r in csv.DictReader(open(pf), delimiter="\t"):
            pon[(r["chrom"], int(r["start"]))] = (float(r["log2_median"]), float(r["log2_mad"]), int(r["n"]))
    rows = []
    for c, s, e, g, t, n, cv in ex:
        cnt = 0
        for r in bam.fetch(c, s, e):
            if r.is_secondary or r.is_supplementary or r.is_duplicate or r.mapping_quality < 20:
                continue
            if r.get_overlap(s, e) >= 40:
                cnt += 1
        L = (e - s) + 150 - 80
        rows.append({
            "chrom": c, "start": s, "end": e, "gene": g, "exon": n, "capture": round(cv, 3),
            "count": cnt, "rate": cnt / max(L, 1), "gc": gc_of(fa, c, max(0, s - 50), e + 50),
        })
    auto = [r for r in rows if r["chrom"] not in ("chrX", "chrY") and r["capture"] >= 0.95 and r["count"] >= 10]
    med = np.median([r["rate"] for r in auto])
    x = np.array([r["gc"] for r in auto])
    y = np.log2(np.array([r["rate"] for r in auto]) / med)
    fit = lowess(y, x, frac=0.2, return_sorted=True)
    for r in rows:
        ploidy = 2
        if sex.upper() == "XY" and (r["chrom"] == "chrY" or (r["chrom"] == "chrX" and 2781479 <= r["start"] <= 155701383)):
            ploidy = 1
        lr = math.log2(max(r["rate"], 1e-9) / med) - float(np.interp(r["gc"], fit[:, 0], fit[:, 1]))
        p = pon.get((r["chrom"], r["start"]))
        if p:
            lr -= p[0]
        r["ploidy"] = ploidy
        r["log2"] = round(lr - math.log2(ploidy / 2), 3)
        r["cn"] = round(2 * 2 ** lr, 2)
    good = [r for r in rows if r["capture"] >= 0.95 and r["count"] >= 10 and r["ploidy"] == 2]
    sd = float(np.median(np.abs([r["log2"] for r in good])) * 1.4826)

    cands, bygene = [], {}
    for r in rows:
        bygene.setdefault((r["gene"], r["chrom"]), []).append(r)
    for (g, c), rs in bygene.items():
        rs.sort(key=lambda r: r["start"])
        run_ = []
        for r in rs + [None]:
            state = None
            if r and r["capture"] >= 0.95 and r["count"] >= 5:
                state = "loss" if r["log2"] <= -0.6 else "gain" if r["log2"] >= 0.4 else None
            if state and run_ and run_[-1][1] == state:
                run_.append((r, state))
            else:
                if run_:
                    m = np.mean([q["log2"] for q, _ in run_])
                    z = abs(m) / (sd / math.sqrt(len(run_)))
                    if (len(run_) >= 2 and z >= 5) or z >= 7:
                        cands.append({
                            "gene": g, "chrom": c, "state": run_[0][1], "n_exons": len(run_),
                            "exons": [q["exon"] for q, _ in run_], "start": run_[0][0]["start"],
                            "end": run_[-1][0]["end"], "mean_log2": round(float(m), 3), "z": round(z, 1),
                        })
                run_ = [(r, state)] if state else []

    if gvcf and Path(gvcf).exists():
        with pysam.VariantFile(gvcf) as vf:
            for cd in cands:
                bal, tot = 0, 0
                try:
                    it = vf.fetch(cd["chrom"], max(0, cd["start"] - 600), cd["end"] + 600)
                except ValueError:
                    it = []
                for rec in it:
                    alts = [a for a in (rec.alts or ()) if not a.startswith("<")]
                    if not alts:
                        continue
                    smp = rec.samples[0]
                    gt, ad = smp.get("GT"), smp.get("AD")
                    if not gt or None in gt or len(set(gt)) < 2 or not ad or None in ad:
                        continue
                    tot += 1
                    a, b = ad[0], sum(ad[1:])
                    if a + b >= 15 and 0.25 <= b / (a + b) <= 0.75:
                        bal += 1
                cd["het_sites"] = tot
                cd["balanced_het_sites"] = bal
                if cd["state"] == "loss":
                    cd["allelic"] = (
                        "refuted: balanced het reads prove two copies" if bal
                        else "consistent (no balanced het site; absence alone does not prove loss)"
                    )
                else:
                    cd["allelic"] = "n/a for gains"
    return {
        "sd_log2": round(sd, 3),
        "exons_total": len(rows),
        "exons_assessed": len(good),
        "exons_low_capture": sum(1 for r in rows if r["capture"] < 0.95),
        "pon": bool(pon),
        "candidates": cands,
        "rows": rows,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--r1")
    ap.add_argument("--r2")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--refdata", required=True)
    ap.add_argument("--gvcf")
    ap.add_argument("--sex", choices=["XY", "XX"], default="XY")
    ap.add_argument("--threads", default="4")
    ap.add_argument("--only", default="cyp2d6,gba,hba,str,hla,exon")
    a = ap.parse_args()

    out = Path(a.run)
    rd = Path(a.refdata)
    logf = out / "callers.log"
    only = set(a.only.split(","))
    resf = out / "results.json"
    res = json.loads(resf.read_text()) if resf.exists() else {}
    res["proband_sex"] = a.sex
    t0 = time.time()

    with pysam.AlignmentFile(a.bam) as bam, pysam.FastaFile(a.ref) as fa:
        log("normalization regions (3,000, GC-corrected)...")
        norm = Norm(bam)
        res["norm"] = {"median_rate": norm.median, "mad": norm.mad, "depth_est": round(norm.median * 150, 1)}

        sub_names = [n for n in ("cyp2d6", "gba", "str", "hla") if n in only]
        n_threads = max(1, int(a.threads))
        per_t = str(max(1, n_threads // max(1, len(sub_names))))
        sub_steps = {
            "cyp2d6": lambda lf: run_cyrius(a.bam, a.ref, out, per_t, lf),
            "gba": lambda lf: run_gauchian(a.bam, a.ref, out, per_t, lf),
            "str": lambda lf: run_strs(a.bam, a.ref, out, rd, per_t, a.sex, lf),
            "hla": lambda lf: run_t1k(a.r1, a.r2, rd / "t1k" / "hlaidx_dna_seq.fa", out, per_t, lf),
        }
        inproc_steps = [
            ("hba", lambda: run_hba(bam, fa, load_json_asset(rd, "hba_cal.json"))),
            ("exon", lambda: run_exon_cnv(bam, fa, rd, a.gvcf, a.sex)),
        ]

        futs = {}
        with ThreadPoolExecutor(max_workers=max(1, len(sub_names))) as pool:
            for name in sub_names:
                log(f"{name} (parallel, {per_t} threads)...")
                futs[pool.submit(sub_steps[name], out / f"caller_{name}.log")] = name

            for name, fn in inproc_steps:
                if name not in only:
                    continue
                log(f"{name}...")
                try:
                    res[name] = fn()
                    res.setdefault("_errors", {}).pop(name, None)
                except Exception as ex:
                    res.setdefault("_errors", {})[name] = str(ex)[-1500:]
                    log(f"  {name} FAILED: {str(ex).splitlines()[0][:200]}")
                resf.write_text(json.dumps(res, indent=1, default=str))

            for fut in as_completed(futs):
                name = futs[fut]
                try:
                    res[name] = fut.result()
                    res.setdefault("_errors", {}).pop(name, None)
                except Exception as ex:
                    res.setdefault("_errors", {})[name] = str(ex)[-1500:]
                    log(f"  {name} FAILED (see caller_{name}.log): {str(ex).splitlines()[0][:200]}")
                resf.write_text(json.dumps(res, indent=1, default=str))

        with open(logf, "wb") as lf_all:
            for name in sub_names:
                p = out / f"caller_{name}.log"
                if p.exists():
                    lf_all.write(f"\n=== {name} ===\n".encode())
                    lf_all.write(p.read_bytes())

    log(f"callers done in {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
