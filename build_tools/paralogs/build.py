#!/usr/bin/env python3
"""Build candidate 31-mers for SMN1/SMN2 and CYP21A2/CYP21A1P paralog copy-number calling.

Usage:
  python3 build.py --fasta /path/to/GRCh38_no_alt_analysis_set.fna
"""
import argparse
import json
import random
import subprocess
from collections import Counter

K = 31

LABELS = {
    "cyp": {
        32038514: "P30L",
        32039081: "intron 2 splice (I2G)",
        32039426: "I172N",
        32039807: "exon 6 cluster",
        32039810: "exon 6 cluster",
        32039816: "exon 6 cluster",
        32040110: "V281L",
        32040421: "Q318X",
        32040535: "R356W",
    },
    "smn": {70951946: "exon 7 c.840 (gene-defining)"},
}


def rd(f):
    lines = open(f).read().split("\n")
    h = lines[0][1:]
    s = "".join(lines[1:]).upper()
    c, r = h.split(":")
    a, _ = r.split("-")
    return c, int(a), s


def gc(s):
    return (s.count("G") + s.count("C")) / max(1, len(s) - s.count("N"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="GRCh38 no-alt FASTA with .fai index")
    a = ap.parse_args()

    P = json.load(open("psv.json"))
    rows = []
    for loc, fa, fb in (("smn", "smn1.fa", "smn2.fa"), ("cyp", "cyp21a2.fa", "cyp21a1p.fa")):
        _, sa, A = rd(fa)
        _, sb, B = rd(fb)
        Bset = {B[i:i + K] for i in range(len(B) - K + 1)}
        Aset = {A[i:i + K] for i in range(len(A) - K + 1)}
        for p in P[loc]["psv"]:
            if p["near_indel"]:
                continue
            for side, S, st, pos, other in (("gene", A, sa, p["a_pos"], Bset), ("paralog", B, sb, p["b_pos"], Aset)):
                i = pos - st
                ctx = S[max(0, i - 150):i + 150]
                for o in range(K):
                    s = S[i - o:i - o + K]
                    if len(s) != K or "N" in s or s in other:
                        continue
                    rows.append(dict(
                        kmer=s, kind=side, locus=loc, site=p["a_pos"],
                        label=LABELS[loc].get(p["a_pos"], ""), gc=round(gc(ctx), 3),
                    ))
        for i in range(0, len(A) - K + 1, 7):
            s = A[i:i + K]
            if "N" in s or s not in Bset:
                continue
            rows.append(dict(
                kmer=s, kind="shared", locus=loc, site=sa + i + 15, label="", gc=round(gc(A[max(0, i - 135):i + 165]), 3),
            ))

    fai = [l.split("\t") for l in open(a.fasta + ".fai")]
    chroms = [(c, int(L)) for c, L, *_ in fai if c in [f"chr{i}" for i in range(1, 23)]]
    random.seed(7)
    tot = sum(L for _, L in chroms)
    regs = []
    while len(regs) < 400:
        x = random.randrange(tot)
        for c, L in chroms:
            if x < L:
                break
            x -= L
        if c == "chr6" and 28_000_000 < x < 34_000_000:
            continue
        if c == "chr5" and 68_000_000 < x < 73_000_000:
            continue
        regs.append((c, x, x + 5000))
    for c, st, en in regs:
        s = "".join(
            subprocess.run(["samtools", "faidx", a.fasta, f"{c}:{st}-{en}"], capture_output=True, text=True).stdout.split("\n")[1:]
        ).upper()
        for i in range(150, len(s) - 150 - K, 100):
            k = s[i:i + K]
            if "N" in k:
                continue
            rows.append(dict(kmer=k, kind="control", locus=c, site=st + i, label="", gc=round(gc(s[i - 135:i + 165]), 3)))
    open("cand.txt", "w").write("\n".join(r["kmer"] for r in rows) + "\n")
    json.dump(rows, open("cand.json", "w"))
    print(len(rows), Counter((r["locus"] if r["kind"] != "control" else "ctl", r["kind"]) for r in rows))


if __name__ == "__main__":
    main()
