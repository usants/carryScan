#!/usr/bin/env python3
"""Build the Stage 4 k-mer bait set (bait.kset) and MANE exon capturability table.

Target classes and genome-count ceilings:
  cyp2d6  Cyrius regions (CYP2D6/CYP2D7/REP/spacer)            ceiling 8
  gba     Gauchian regions (GBA1/GBAP1)                        ceiling 8
  norm    3,000 depth-normalization regions                    ceiling 8
  hba     chr16 alpha-globin cluster + local control           ceiling 8
  str     merged disease repeat catalog (+-1,500 bp)           ceiling 8
  motif   pure repeat-unit 31-mers (in-repeat reads anywhere)  no ceiling
  hla     IPD-IMGT/HLA allele sequences (T1K index)            ceiling 8
  exon    MANE Select coding exons (+-150 bp)                  ceiling 8
"""
import argparse
import gzip
import importlib
import json
import re
import subprocess
import sys
import time
from pathlib import Path

CEIL_CN = 8
CEIL_HLA = 8
CEIL_EXON = 8
PAD_EXON = 150
PAD_STR = 1500
PAD_CN = 300
HBA = ("chr16", 100000, 240000)
HBA_CTL = ("chr16", 1000000, 1500000)
PRIMARY = {f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]}


def sh(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, **kw)
    if p.returncode:
        sys.exit("FAILED: %s\n%s" % (" ".join(map(str, cmd))[:300], p.stderr.decode("utf-8", "replace")[-1500:]))
    return p.stdout.decode("utf-8", "replace")


def region_beds(pkg):
    m = importlib.import_module(pkg)
    d = Path(m.__file__).parent / "data"
    bed = d / ("CYP2D6_region_38.bed" if pkg == "cyrius" else "GBA_region_38.bed")
    out = []
    for ln in open(bed):
        f = ln.split()
        if len(f) >= 5:
            out.append((f[0], int(f[1]), int(f[2]), f[4]))
    return out


def motif_kmers(motif):
    motif = motif.upper()
    if not re.fullmatch(r"[ACGT]+", motif):
        return []
    out = set()
    for r in range(len(motif)):
        rot = motif[r:] + motif[:r]
        out.add((rot * (31 // len(rot) + 2))[:31])
    return sorted(out)


def mane_exons(gtf):
    ex = []
    op = gzip.open if str(gtf).endswith(".gz") else open
    with op(gtf, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            x = ln.rstrip("\n").split("\t")
            if len(x) < 9 or x[2] != "CDS" or 'tag "MANE_Select"' not in x[8]:
                continue
            g = re.search(r'gene_name "([^"]+)"', x[8])
            t = re.search(r'transcript_id "([^"]+)"', x[8])
            n = re.search(r'exon_number "?(\d+)', x[8])
            c = x[0] if x[0].startswith("chr") else "chr" + x[0]
            if c not in PRIMARY:
                continue
            ex.append((
                c, int(x[3]) - 1, int(x[4]),
                g.group(1) if g else "?", t.group(1) if t else "?", n.group(1) if n else "?",
            ))
    return sorted(set(ex))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, help="GRCh38 no-alt FASTA (+.fai)")
    ap.add_argument("--strchive", required=True, help="merged repeat catalog (str_catalog.json)")
    ap.add_argument("--mane", required=True, help="MANE ensembl_genomic.gtf.gz")
    ap.add_argument("--hla", required=True, help="T1K hlaidx_dna_seq.fa")
    ap.add_argument("--out", required=True)
    ap.add_argument("--bait", required=True, help="compiled bait executable")
    ap.add_argument("--ceil-cn", type=int, default=CEIL_CN)
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    fai = {ln.split("\t")[0]: int(ln.split("\t")[1]) for ln in open(a.ref + ".fai")}
    for c in PRIMARY:
        if c not in fai:
            sys.exit(f"ERROR: reference lacks {c} (found e.g. {list(fai)[:4]})")

    regs = []

    def add(c, s, e, cls, lab, ceil):
        s, e = max(0, s), min(fai[c], e)
        if e > s:
            regs.append((c, s, e, cls, lab, ceil))

    for pkg, cls in (("cyrius", "cyp2d6"), ("gauchian", "gba")):
        for c, s, e, typ in region_beds(pkg):
            if typ == "norm":
                add(c, s - PAD_CN, e + PAD_CN, "norm", f"{c}:{s}-{e}", a.ceil_cn)
            else:
                add(c, s - PAD_CN, e + PAD_CN, cls, typ, a.ceil_cn)
    add(*HBA, "hba", "HBA_cluster", a.ceil_cn)
    add(*HBA_CTL, "hba", "HBA_control", a.ceil_cn)
    cat = json.load(open(a.strchive))
    motifs = set()
    for L in cat:
        rr = L["ReferenceRegion"]
        rr = rr if isinstance(rr, list) else [rr]
        for r in rr:
            c, se = r.split(":")
            s, e = map(int, se.split("-"))
            add(c, s - PAD_STR, e + PAD_STR, "str", L["LocusId"], a.ceil_cn)
        for m in re.findall(r"\(([ACGTN]+)\)[*+]", L["LocusStructure"]):
            motifs.add(m)
    exons = mane_exons(a.mane)
    with open(out / "exons.bed", "w") as f:
        for c, s, e, g, t, n in exons:
            f.write(f"{c}\t{s}\t{e}\t{g}\t{t}\t{n}\n")
            add(c, s - PAD_EXON, e + PAD_EXON, "exon", f"{g}_e{n}", CEIL_EXON)

    regs = [r for r in regs if r[0] in PRIMARY]
    with open(out / "targets.bed", "w") as f:
        for r in sorted(regs):
            f.write("%s\t%d\t%d\t%s\t%s\t%d\n" % r)

    by = {}
    for c, s, e, cls, lab, ceil in regs:
        by.setdefault((cls, ceil), []).append((c, s, e))
    rl = out / "regions.txt"
    tfa = out / "targets.fa"
    with open(tfa, "w") as fo:
        for (cls, ceil), iv in by.items():
            iv.sort()
            merged = []
            for c, s, e in iv:
                if merged and merged[-1][0] == c and s <= merged[-1][2]:
                    merged[-1][2] = max(merged[-1][2], e)
                else:
                    merged.append([c, s, e])
            rl.write_text("".join(f"{c}:{s + 1}-{e}\n" for c, s, e in merged))
            seq = sh(["samtools", "faidx", "-r", str(rl), a.ref])
            fo.write(re.sub(r">(\S+)", lambda m: f">{cls}_{m.group(1)}|max={ceil}", seq))
            print(f"  {cls:7s} {len(merged):>7,} intervals  {sum(e - s for _, s, e in merged) / 1e6:7.2f} Mb  ceiling {ceil}", flush=True)
        n = 0
        for m in sorted(motifs):
            for k in motif_kmers(m):
                fo.write(f">motif_{m}_{n}|max=0\n{k}\n")
                n += 1
        print(f"  motif   {len(motifs)} motifs, {n} repeat-unit k-mers, no ceiling", flush=True)
        hla_bp = 0
        with open(a.hla, errors="replace") as h:
            for ln in h:
                if ln.startswith(">"):
                    fo.write(">hla_" + ln[1:].split()[0] + f"|max={CEIL_HLA}\n")
                else:
                    fo.write(ln)
                    hla_bp += len(ln) - 1
        print(f"  hla     {hla_bp / 1e6:.1f} Mb allele sequence, ceiling {CEIL_HLA}", flush=True)
    rl.unlink()

    print("counting target k-mers across reference (one pass, ~5-15 min)...", flush=True)
    p = subprocess.run([a.bait, "build", str(tfa), a.ref, str(out / "bait.kset"), str(CEIL_EXON)], capture_output=True)
    sys.stdout.write(p.stdout.decode("utf-8", "replace"))
    if p.returncode:
        sys.exit("bait build failed:\n" + p.stderr.decode("utf-8", "replace")[-2000:])
    print([ln for ln in p.stderr.decode("utf-8", "replace").splitlines() if "genome count" in ln][-1])

    efa = out / "exons_plain.fa"
    rl.write_text("".join(f"{c}:{s + 1}-{e}\n" for c, s, e, *_ in exons))
    efa.write_text(sh(["samtools", "faidx", "-r", str(rl), a.ref]))
    rl.unlink()
    cov = sh([a.bait, "cover", str(out / "bait.kset"), str(efa)])
    efa.unlink()
    with open(out / "exon_cover.tsv", "w") as f:
        f.write("region\tkmers\tkept\n" + cov)
    low = sum(1 for ln in cov.splitlines() if int(ln.split("\t")[1]) and int(ln.split("\t")[2]) / int(ln.split("\t")[1]) < 0.95)
    info = {
        "built": time.strftime("%Y-%m-%d %H:%M"),
        "ceil_cn": a.ceil_cn,
        "ceil_exon": CEIL_EXON,
        "ceil_hla": CEIL_HLA,
        "exons": len(exons),
        "exons_low_capture": low,
        "motifs": sorted(motifs),
        "minutes": round((time.time() - t0) / 60, 1),
    }
    (out / "info.json").write_text(json.dumps(info, indent=1))
    tfa.unlink()
    print(f"bait ready: {len(exons):,} MANE coding exons ({low:,} below 95% capture); {info['minutes']} min")


if __name__ == "__main__":
    main()
