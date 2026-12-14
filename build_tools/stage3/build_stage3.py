#!/usr/bin/env python3
"""
build_stage3.py — builds the stage-3 reference tables that ship with the carrier kit.
Public data only: gnomAD v4.1 exomes (frequencies, SpliceAI, Pangolin), ClinVar,
GenCC, Ensembl. No genome of anyone is read.

Inputs
  --regions   disease-gene coding regions +-40 bp (made from stage 1's universe_cds)
  --exomes    folder of fetch_gnomad.sh outputs (*.tsv): CHROM POS REF ALT FILTER AF AF_grpmax grpmax
              fafmax_faf95_max nhomalt AF_nfe AF_amr AF_afr AN spliceai_ds_max pangolin_largest_ds revel_max
  --build     the carrier kit's refdata/carrier/build (genes.tsv, clinvar_plp.tsv.gz)
  --out       output folder (becomes refdata/carrier/stage3 on the Mac)

Outputs
  stage3_regions.tsv          the regions (sorted, merged)
  stage3_gnomad.tsv.gz/.tbi   variants with popmax AF >= 0.001% or a splice score >= 0.1:
      chrom pos ref alt af popmax popmax_group faf95 nhomalt af_nfe af_amr af_afr an filters spliceai pangolin
  gene_carrier_freq.tsv       per disease gene: carrier frequency from ClinVar P/LP (>=1 star)
                              summed over gnomAD frequencies, by population; literature
                              values where SNV sums cannot work (SMN1, FMR1)
  stage3_info.json            versions, counts, thresholds, and validation checks
"""
import argparse
import bisect
import collections
import glob
import gzip
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ORDER = {**{f"chr{i}": i for i in range(1, 23)}, "chrX": 23, "chrY": 24, "chrM": 25}

# Literature carrier frequencies where gnomAD SNV sums cannot capture the disease alleles.
LITERATURE = {
    "SMN1": {"nfe": 1 / 47, "amr": 1 / 68, "afr": 1 / 72, "all": 1 / 54,
             "source": "Sugarman et al. 2012, Eur J Hum Genet 20:27-32 (SMN1 copy number, 72,453 samples): "
                       "Caucasian 1 in 47, Hispanic 1 in 68, African American 1 in 72, pan-ethnic 1 in 54"},
    "FMR1": {"nfe": 1 / 151, "amr": 1 / 151, "afr": 1 / 151, "all": 1 / 151,
             "source": "premutation (55-200 CGG) in women; Seltzer et al. 2012, Am J Med Genet B 159B:589-97: 1 in 151 "
                       "women. Matters through the donor: her premutation can expand in her sons and daughters"},
}
STRUCTURAL = {"HBA1": "alpha-globin deletions are structural; use the lab's residual risk",
              "HBA2": "alpha-globin deletions are structural; use the lab's residual risk",
              "CYP21A2": "most alleles are pseudogene conversions/deletions; use the lab's residual risk",
              "GBA1": "pseudogene-derived alleles; SNV sum is a lower bound",
              "F8": "intron 22/1 inversions are structural; SNV sum is a lower bound",
              "DMD": "about 70% of alleles are exon deletions/duplications; SNV sum is a lower bound",
              "STRC": "deletions with STRCP1; SNV sum is a lower bound",
              "GJB6": "309-kb deletion is structural; SNV sum is a lower bound"}

# Reduced/variable-penetrance alleles ClinVar lists as pathogenic: excluded from carrier sums
# (kept in step with VARIABLE_PENETRANCE in carrier/carrier_data.py)
VARIABLE_PENETRANCE = [("CFTR", "c.1210-12T[5]"), ("CFTR", "c.1210-11T>G"), ("CFTR", "p.Arg117His"),
                       ("CFTR", "p.Asp1152His"), ("GJB2", "p.Met34Thr"), ("GJB2", "p.Val37Ile"),
                       ("HFE", "p.Cys282Tyr"), ("HFE", "p.His63Asp"), ("BTD", "p.Asp444His"),
                       ("MEFV", "p.Glu148Gln"), ("SERPINA1", "p.Glu288Val"), ("GALT", "p.Asn314Asp")]

# Published carrier frequencies used to check the method (not used by the kit)
CHECKS = [("CFTR", "nfe", 1 / 22, 1 / 35, "CFTR in Europeans ~1 in 25-30 (ACOG)"),
          ("PAH", "nfe", 1 / 40, 1 / 70, "PAH in Europeans ~1 in 50"),
          ("HEXA", "nfe", 1 / 200, 1 / 400, "HEXA in non-Jewish Europeans ~1 in 250-300"),
          ("GJB2", "nfe", 1 / 25, 1 / 60, "GJB2 in Europeans ~1 in 30-50")]


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load_regions(path):
    iv = collections.defaultdict(list)
    for line in open(path):
        c, s, e = line.split()[:3]
        iv[c].append((int(s), int(e)))
    merged = {}
    for c, v in iv.items():
        m = []
        for s, e in sorted(v):
            if m and s <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        merged[c] = m
    return merged


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True)
    ap.add_argument("--exomes", required=True)
    ap.add_argument("--build", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.time()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    reg = load_regions(a.regions)
    st = {c: [s for s, _ in v] for c, v in reg.items()}

    def inside(c, p):
        s = st.get(c)
        if not s:
            return False
        i = bisect.bisect_right(s, p) - 1
        return i >= 0 and reg[c][i][0] <= p <= reg[c][i][1]

    with open(out / "stage3_regions.tsv", "w") as f:
        for c in sorted(reg, key=lambda c: ORDER.get(c, 99)):
            for s, e in reg[c]:
                f.write(f"{c}\t{s}\t{e}\n")
    region_bases = sum(e - s + 1 for v in reg.values() for s, e in v)

    # ---- ClinVar P/LP keys -> gene (for carrier frequencies)
    genes = {}
    with open(Path(a.build) / "genes.tsv") as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            genes[r["symbol"]] = r
    plp = {}
    excluded_vp = collections.defaultdict(list)
    with gzip.open(Path(a.build) / "clinvar_plp.tsv.gz", "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            if r["kind"] != "PLP" or int(r["stars"] or 0) < 1 or r["low_penetrance"]:
                continue
            gs = [g for g in r["genes"].split(",") if g in genes]
            if len(gs) != 1:
                continue
            if any(gs[0] == g and frag in r.get("name", "") for g, frag in VARIABLE_PENETRANCE):
                excluded_vp[gs[0]].append(r.get("name", "").split(":")[-1])
                continue
            plp[(r["chrom"], int(r["pos"]), r["ref"], r["alt"])] = gs[0]

    # ---- one pass over the exome records, one chromosome at a time (memory stays small)
    q = collections.defaultdict(lambda: collections.defaultdict(float))
    nvar = collections.Counter()
    top = collections.defaultdict(float)
    n_j = n_in = n_rows = 0
    tmp = out / "stage3_gnomad.tsv"
    files = sorted(glob.glob(os.path.join(a.exomes, "*.tsv")),
                   key=lambda f: ORDER.get(os.path.basename(f).split(".")[0], 99))
    with open(tmp, "w") as fo:
        for fn in files:
            seen = set()
            last = 0
            for line in open(fn):
                p = line.rstrip("\n").split("\t")
                if len(p) < 17:
                    continue
                n_j += 1
                c, pos = p[0], int(p[1])
                if pos < last:
                    sys.exit(f"ERROR: {fn} is not sorted at {c}:{pos}")
                last = pos
                if not inside(c, pos):
                    continue
                k = (pos, p[2], p[3])
                if k in seen:
                    continue
                seen.add(k)
                n_in += 1
                filt, af, pmx, grp, faf, nh, nfe, amr, afr, an, sai, pang, _revel = p[4:17]
                afv, pmxv = fnum(af), fnum(pmx)
                g = plp.get((c, pos, p[2], p[3]))
                if g is not None and (pmxv is None or pmxv < 0.05) and filt in ("PASS", "."):
                    for pop, v in (("nfe", nfe), ("amr", amr), ("afr", afr), ("all", af)):
                        x = fnum(v)
                        if x:
                            q[g][pop] += x
                    nvar[g] += 1
                    top[g] = max(top[g], fnum(nfe) or 0)
                saiv, pangv = fnum(sai), fnum(pang)
                sp = (saiv is not None and saiv >= 0.1) or (pangv is not None and abs(pangv) >= 0.1)
                if (pmxv is not None and pmxv >= 1e-5) or (afv is not None and afv >= 1e-5) or sp:
                    fo.write("\t".join([c, p[1], p[2], p[3], af, pmx, grp, faf, nh, nfe, amr, afr, an,
                                         filt if filt != "." else "PASS", sai, pang]) + "\n")
                    n_rows += 1
            print(f"  {os.path.basename(fn)}: {len(seen):,} records in regions", flush=True)
    subprocess.run(f"bgzip -f '{tmp}' && tabix -f -s1 -b2 -e2 '{tmp}.gz'", shell=True, check=True)
    rows = range(n_rows)

    # ---- carrier frequencies
    cf_rows = []
    for g, gr in genes.items():
        r = {"gene": g, "hgnc": gr["hgnc"], "moi": gr["moi"], "n_plp_variants_in_gnomad": nvar.get(g, 0)}
        for pop in ("nfe", "amr", "afr", "all"):
            qq = min(q[g][pop], 0.5)
            r[f"cf_{pop}"] = round(1 - (1 - qq) ** 2, 7)
        r["top_variant_share_nfe"] = round(top[g] / q[g]["nfe"], 3) if q[g]["nfe"] else ""
        r["source"] = "gnomAD v4.1 exomes x ClinVar P/LP (>=1 star, coding +-40 bp)"
        r["note"] = "; ".join(x for x in (STRUCTURAL.get(g, ""),
                                          ("excludes variable-penetrance alleles " + ", ".join(sorted(set(excluded_vp[g]))))
                                          if excluded_vp.get(g) else "") if x)
        if g in LITERATURE:
            lit = LITERATURE[g]
            for pop in ("nfe", "amr", "afr", "all"):
                r[f"cf_{pop}"] = round(lit[pop], 7)
            r["source"] = lit["source"]
        cf_rows.append(r)
    cf_rows.sort(key=lambda r: r["gene"])
    fields = list(cf_rows[0].keys())
    with open(out / "gene_carrier_freq.tsv", "w") as f:
        f.write("\t".join(fields) + "\n")
        for r in cf_rows:
            f.write("\t".join(str(r[x]) for x in fields) + "\n")

    cfm = {r["gene"]: r for r in cf_rows}
    checks = []
    for g, pop, hi, lo, label in CHECKS:
        v = cfm.get(g, {}).get(f"cf_{pop}", 0)
        checks.append({"gene": g, "population": pop, "computed": f"1 in {round(1 / v) if v else 'inf'}",
                       "expected": label, "within_range": bool(lo <= v <= hi)})
    info = {
        "built": time.strftime("%Y-%m-%d"),
        "gnomad": "v4.1 exomes (frequencies, spliceai_ds_max, pangolin_largest_ds)",
        "alphamissense": "AlphaMissense_hg38.tsv.gz (2023-09)", "revel": "REVEL v1.3 (Zenodo 7072866)",
        "clinvar": "release used by stage 1 at build time",
        "region_bases": region_bases, "exome_records_scanned": n_j, "exome_records_in_regions": n_in, "rows_shipped": len(rows),
        "keep_rule": "popmax AF >= 1e-5 or AF >= 1e-5, or SpliceAI/Pangolin >= 0.1",
        "carrier_frequency_checks": checks, "seconds": round(time.time() - t0),
    }
    (out / "stage3_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps({k: v for k, v in info.items() if k != "carrier_frequency_checks"}, indent=1))
    for c in checks:
        print(f"  check {c['gene']} {c['population']}: {c['computed']} vs {c['expected']} -> {'ok' if c['within_range'] else 'OUTSIDE'}")


if __name__ == "__main__":
    main()
