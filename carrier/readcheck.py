#!/usr/bin/env python3
"""Read-level gVCF QC for findings listed in a carrier digest key.

Inspects FILTER, GT, DP, AD, allele balance, GQ, read-pair orientation (F1R2/F2R1),
and strand bias (SB) straight from the gVCF, with a pooled orientation test across
low-fraction calls. Writes a share-safe IDs-only table and a local-only annotated table.
"""
import argparse
import math
import re
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import lib as CL
from carrier import paths as CP

COMP = str.maketrans("ACGT", "TGCA")


def sh(cmd):
    return subprocess.run(cmd, capture_output=True, text=True, errors="replace").stdout


def read_key(path):
    out = []
    for ln in Path(path).read_text(errors="replace").splitlines():
        m = re.match(r"\|\s*([KPMS]\d+)\s*\|\s*([^|]*)\|[^|]*\|\s*(chr[^|\s]+)-(\d+)-([ACGTN]+)-([ACGTN]+)\s*\|", ln)
        if m:
            out.append(dict(id=m[1], gene=m[2].strip(), chrom=m[3], pos=int(m[4]), ref=m[5], alt=m[6]))
    return out


def sub_class(ref, alt):
    if len(ref) != 1 or len(alt) != 1:
        d = len(alt) - len(ref)
        return f"{'ins' if d > 0 else 'del'} {abs(d)} bp" if d else f"MNV {len(ref)} bp"
    r, a = (ref, alt) if ref in "CT" else (ref.translate(COMP), alt.translate(COMP))
    shown = f"{r}>{a}"
    return shown + (f" (as {ref}>{alt})" if (ref, alt) != (r, a) else "")


def binom_two_sided(k, n):
    if n == 0:
        return 1.0
    k = min(k, n - k)
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n)


def fmt_tags(gvcf, bcf):
    return set(re.findall(r"##FORMAT=<ID=([^,]+)", sh([bcf, "view", "-h", str(gvcf)])))


def query(gvcf, site, tags, bcf):
    span = len(site["ref"])
    reg = f"{site['chrom']}:{max(1, site['pos'] - 25)}-{site['pos'] + span + 25}"
    want = [t for t in ("GT", "AD", "DP", "GQ", "F1R2", "F2R1", "SB") if t in tags]
    q = "%POS\t%REF\t%ALT\t%FILTER\t" + "\t".join(f"[%{t}]" for t in want) + "\n"
    recs = []
    for ln in sh([bcf, "query", "-r", reg, "-f", q, str(gvcf)]).splitlines():
        f = ln.split("\t")
        alts = f[2].split(",")
        recs.append(dict(pos=int(f[0]), ref=f[1], alts=alts, filter=f[3], **dict(zip(want, f[4:]))))
    d0 = len(site["alt"]) - len(site["ref"])
    best = None
    for r in recs:
        for i, a in enumerate(r["alts"], 1):
            if a.startswith("<"):
                continue
            if r["pos"] == site["pos"] and r["ref"] == site["ref"] and a == site["alt"]:
                return r, i, "exact"
            if len(a) - len(r["ref"]) == d0 and d0 != 0:
                dist = abs(r["pos"] - site["pos"])
                if best is None or dist < best[0]:
                    best = (dist, r, i)
    return (best[1], best[2], f"nearby ({best[0]} bp, left-alignment)") if best else (None, None, "no record")


def nums(s):
    try:
        return [int(x) for x in s.split(",")]
    except (ValueError, AttributeError):
        return None


def assess(site, rec, ai):
    row = dict(id=site["id"], cls=sub_class(site["ref"], site["alt"]))
    if rec is None:
        row.update(note="no variant record in gVCF here")
        return row
    ad = nums(rec.get("AD", ""))
    gt = rec.get("GT", ".")
    al = gt.replace("|", "/").split("/")
    haploid = len(al) == 1
    other = next((int(a) for a in al if a.isdigit() and int(a) not in (0, ai)), None)
    base = other if other is not None and "0" not in al else 0
    ref_n = ad[base] if ad and len(ad) > base else None
    alt_n = ad[ai] if ad and len(ad) > ai else None
    row.update(
        filter=rec["filter"], gt=gt, dp=rec.get("DP", "."), gq=rec.get("GQ", "."),
        ref_n=ref_n, alt_n=alt_n, vs="other alt" if base else "ref",
    )
    if ref_n is not None and alt_n is not None and ref_n + alt_n:
        row["ab"] = alt_n / (ref_n + alt_n)
    f1, f2 = nums(rec.get("F1R2", "")), nums(rec.get("F2R1", ""))
    if f1 and f2 and len(f1) > ai and len(f2) > ai:
        row["orient"] = (f1[ai], f2[ai])
    sb = nums(rec.get("SB", ""))
    if sb and len(sb) >= 4 and ai == 1:
        row["strand"] = (sb[2], sb[3])
    flags = []
    if rec["filter"] not in ("PASS", "."):
        flags.append("FILTER")
    try:
        if int(row["gq"]) < 20:
            flags.append("LOW_GQ")
    except ValueError:
        pass
    ab = row.get("ab")
    hom = len(set(al)) == 1 and al[0] not in ("0", ".")
    if ab is not None and not haploid and not hom and not 0.30 <= ab <= 0.70:
        flags.append("AB_SKEW")
    if "orient" in row:
        a, b = row["orient"]
        if a + b >= 4 and binom_two_sided(a, a + b) < 0.05 and min(a, b) / (a + b) < 0.2:
            flags.append("ORIENTATION_BIAS")
    if "strand" in row:
        a, b = row["strand"]
        if a + b >= 4 and binom_two_sided(a, a + b) < 0.05 and min(a, b) / (a + b) < 0.2:
            flags.append("STRAND_BIAS")
    if row["cls"].startswith("C>A"):
        flags.append("C>A_CLASS")
    zyg = "heterozygous" if (not haploid and not hom and base == 0) else "other"
    row["low_fraction"] = CL.low_fraction(rec["filter"], zyg, ab)
    if row["low_fraction"]:
        flags.append("LOW_FRACTION")
    row["flags"] = flags
    if row["low_fraction"]:
        row["verdict"] = (
            "library artifact (alt reads on one orientation)"
            if CL.one_sided(row.get("orient"), site["ref"], site["alt"])
            else "possible mosaic (alt reads both ways)"
        )
    elif not set(flags) - {"C>A_CLASS"}:
        row["verdict"] = "reads clean (one copy)" if haploid else "reads clean" if hom else "reads look like a true het"
    elif {"FILTER", "AB_SKEW"} <= set(flags):
        row["verdict"] = "likely artifact"
    else:
        row["verdict"] = "mixed; needs reads"
    row["match"] = ""
    return row


def pooled(rows):
    lf = [r for r in rows if r.get("low_fraction") and r.get("orient") and sum(r["orient"]) >= 2]
    one = [r for r in lf if min(r["orient"]) == 0]
    if not lf:
        return None
    log2p = sum(1 - sum(r["orient"]) for r in one)
    return len(lf), len(one), sum(sum(r["orient"]) for r in one), log2p


def table(rows, local, keyrows):
    kmap = {k["id"]: k for k in keyrows}
    head = (
        ["ID"]
        + (["gene", "position"] if local else [])
        + [
            "change class", "FILTER", "GT", "DP", "ref/alt reads", "allele balance", "GQ",
            "alt reads F1R2/F2R1", "alt reads fwd/rev", "flags", "verdict",
        ]
    )
    L = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in rows:
        k = kmap[r["id"]]
        cells = (
            [r["id"]]
            + ([k["gene"], f"{k['chrom']}-{k['pos']}-{k['ref']}-{k['alt']}"] if local else [])
            + [
                r["cls"], r.get("filter", ""), r.get("gt", ""), str(r.get("dp", "")),
                (f"{r['ref_n']}/{r['alt_n']}" + (" (vs other alt)" if r.get("vs") == "other alt" else ""))
                if r.get("ref_n") is not None else "",
                f"{r['ab']:.2f}" if "ab" in r else "",
                str(r.get("gq", "")),
                "{}/{}".format(*r["orient"]) if "orient" in r else "not in gVCF",
                "{}/{}".format(*r["strand"]) if "strand" in r else "not in gVCF",
                "; ".join(x for x in (", ".join(r.get("flags", [])), r.get("match", "")) if x),
                r.get("verdict", r.get("note", "")),
            ]
        )
        L.append("| " + " | ".join(cells) + " |")
    return L


def run(key_path, gvcf, ids, share_dir, local_dir, open_files=False):
    bcf = CP.tool("bcftools")
    keyrows = read_key(key_path)
    if ids:
        keyrows = [k for k in keyrows if k["id"] in set(ids)]
    tags = fmt_tags(gvcf, bcf)
    rows = []
    for k in keyrows:
        rec, ai, how = query(gvcf, k, tags, bcf)
        r = assess(k, rec, ai)
        if how not in ("exact", "no record"):
            r["match"] = how
        rows.append(r)
    stamp = datetime.now().strftime("%Y-%m-%d_%H%M")
    pl = pooled(rows)
    pool = []
    if pl:
        n, k, reads, log2p = pl
        pool = [
            "",
            f"Low-fraction calls with 2+ alt reads: {n}. All alt reads on one orientation: {k} of {n} "
            f"({reads} reads)."
            + (f" Chance under unbiased orientation: ~1 in {2 ** -log2p:,.0f}." if k else ""),
        ]
    notes = pool + [
        "",
        "Orientation: F1R2/F2R1 count alt reads by read-pair orientation. True variants show alt reads in both "
        "orientations; library damage (e.g. 8-oxoG G>T / C>A) clusters in one orientation. Low-fraction calls "
        "(MosaicLowAF, or filtered with <20% alt reads) are classified as library artifacts when one-sided "
        "(>=2 reads for C>A, >=3 otherwise) and possible mosaics otherwise.",
        f"FORMAT tags available in this gVCF: {', '.join(sorted(tags))}.",
    ]
    Path(share_dir).mkdir(parents=True, exist_ok=True)
    Path(local_dir).mkdir(parents=True, exist_ok=True)
    ok = Path(share_dir) / f"carrier_readcheck_{stamp}.md"
    lo = Path(local_dir) / f"carrier_readcheck_{stamp}.local.md"
    ok.write_text("\n".join([f"# Carrier read check — key {Path(key_path).name} (IDs only)", ""] + table(rows, False, keyrows) + notes) + "\n")
    lo.write_text("\n".join([f"# Carrier read check — key {Path(key_path).name} (LOCAL ONLY)", ""] + table(rows, True, keyrows) + notes) + "\n")
    print(f"local:      {lo}\nshare-safe: {ok}")
    if open_files and sys.platform == "darwin":
        for cmd in (["open", "-R", str(ok)], ["open", str(ok)]):
            subprocess.run(cmd)
    return rows


def selftest():
    bcf = CP.tool("bcftools")
    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        vcf = d / "t.vcf"
        hdr = [
            "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100000>",
            '##FILTER=<ID=MosaicLowAF,Description="m">', '##FILTER=<ID=PASS,Description="ok">',
            '##FILTER=<ID=LowGQ,Description="low">',
        ] + [
            f'##FORMAT=<ID={t},Number={n},Type={ty},Description="x">' for t, n, ty in [
                ("GT", 1, "String"), ("AD", "R", "Integer"), ("DP", 1, "Integer"), ("GQ", 1, "Integer"),
                ("F1R2", "R", "Integer"), ("F2R1", "R", "Integer"), ("SB", 4, "Integer"),
            ]
        ] + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
        body = [
            "chr1\t1000\t.\tG\tT,<NON_REF>\t5\tLowGQ\t.\tGT:AD:DP:GQ:F1R2:F2R1:SB\t0/1:30,6,0:36:9:15,6,0:15,0,0:15,15,3,3",
            "chr1\t2000\t.\tC\tT,<NON_REF>\t50\tPASS\t.\tGT:AD:DP:GQ:F1R2:F2R1:SB\t0/1:18,17,0:35:60:9,8,0:9,9,0:9,9,8,9",
            "chr1\t3000\t.\tCAG\tC,<NON_REF>\t50\tPASS\t.\tGT:AD:DP:GQ:F1R2:F2R1:SB\t0/1:20,19,0:39:70:10,9,0:10,10,0:10,10,9,10",
            "chr1\t4000\t.\tG\tT,<NON_REF>\t5\tMosaicLowAF\t.\tGT:AD:DP:GQ:F1R2:F2R1:SB\t0/1:30,2,0:32:8:15,2,0:15,0,0:15,15,1,1",
            "chr1\t5000\t.\tC\tT,<NON_REF>\t5\tMosaicLowAF\t.\tGT:AD:DP:GQ:F1R2:F2R1:SB\t0/1:30,5,0:35:20:15,3,0:15,2,0:15,15,2,3",
            "chr1\t6000\t.\tA\tAT,ATT,<NON_REF>\t20\tPASS\t.\tGT:AD:DP:GQ:F1R2:F2R1:SB\t1/2:0,18,10,0:28:21:0,9,5,0:0,9,5,0:0,0,9,9",
            "chr1\t7000\t.\tC\tA,<NON_REF>\t50\tPASS\t.\tGT:AD:DP:GQ:F1R2:F2R1:SB\t1:0,20,0:20:51:0,9,0:0,11,0:0,0,14,6",
        ]
        vcf.write_text("\n".join(hdr + body) + "\n")
        subprocess.run([bcf, "view", "-Oz", "-o", str(vcf) + ".gz", str(vcf)], check=True)
        subprocess.run([bcf, "index", "-t", str(vcf) + ".gz"], check=True)
        key = d / "key.md"
        key.write_text(
            "| ID | gene | variant | position | condition |\n|---|---|---|---|---|\n"
            "| P1 | GENEA | x | chr1-1000-G-T | y |\n| P2 | GENEB | x | chr1-2000-C-T | y |\n"
            "| K1 | GENEC | x | chr1-2998-AGC-A | y |\n| K2 | GENED | x | chr1-4000-G-T | y |\n"
            "| M1 | GENEE | x | chr1-5000-C-T | y |\n| S1 | GENEF | x | chr1-6000-A-AT | y |\n"
            "| S2 | GENEF | x | chr1-6000-A-ATT | y |\n| K3 | GENEG | x | chr1-7000-C-A | y |\n"
        )
        rows = run(key, str(vcf) + ".gz", None, d, d, open_files=False)
        by = {r["id"]: r for r in rows}
        checks = [
            ("filtered 17% G>T, one-sided = artifact", by["P1"]["verdict"].startswith("library artifact")),
            ("MosaicLowAF G>T with 2 one-sided reads = artifact", by["K2"]["verdict"].startswith("library artifact")),
            ("MosaicLowAF with reads both ways = possible mosaic", by["M1"]["verdict"].startswith("possible mosaic")),
            ("1/2 call compares the two alts, not ref", by["S1"]["ref_n"] == 10 and by["S1"]["alt_n"] == 18
             and "AB_SKEW" not in by["S1"]["flags"] and by["S2"]["alt_n"] == 10),
            ("hemizygous call not flagged as skewed", "AB_SKEW" not in by["K3"]["flags"]
             and by["K3"]["verdict"] == "reads clean (one copy)"),
            ("pooled test counts one-sided calls", pooled(rows)[:2] == (3, 2)),
            ("G>T shown as C>A", by["P1"]["cls"].startswith("C>A")),
            ("orientation parsed", by["P1"]["orient"] == (6, 0)),
            ("clean het passes", by["P2"]["verdict"] == "reads look like a true het"),
            ("left-shifted deletion matched", "nearby" in by["K1"].get("match", "") and by["K1"]["alt_n"] == 19),
            ("no gene name in share-safe file", "GENEA" not in next(d.glob("carrier_readcheck_*[0-9].md")).read_text()),
        ]
        for name, ok in checks:
            print(("PASS " if ok else "FAIL ") + name)
        sys.exit(0 if all(ok for _, ok in checks) else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ids", nargs="*", help="restrict to specific digest IDs (e.g. P5 K1)")
    ap.add_argument("--key", help="digest key markdown file (default: newest in results/local)")
    ap.add_argument("--gvcf", help="input gVCF path (default: CARRYSCAN_GVCF or input/*.gvcf.gz)")
    ap.add_argument("--open", dest="open_files", action="store_true", help="open output on macOS")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    gvcf = CP.find_gvcf(a.gvcf)
    if not gvcf or not gvcf.exists():
        sys.exit("ERROR: no input gVCF found. Pass --gvcf PATH or set CARRYSCAN_GVCF.")
    keys = sorted(CP.LOCAL.glob("carrier_digest_key_*.md"), key=lambda p: p.stat().st_mtime)
    key = a.key or (keys[-1] if keys else sys.exit(f"ERROR: no carrier_digest_key_*.md in {CP.LOCAL}"))
    run(key, gvcf, a.ids, CP.SHARE, CP.LOCAL, open_files=a.open_files)
