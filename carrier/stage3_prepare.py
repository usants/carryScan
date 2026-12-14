#!/usr/bin/env python3
"""One-time preparation of local AlphaMissense and REVEL tabix tables restricted to disease-gene CDS.

Reads public downloads in data/refdata/downloads/ and writes indexed tables to data/refdata/stage3/.
Touches no genome file.
"""
import argparse
import bisect
import collections
import gzip
import io
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import lib as L
from carrier import paths as CP

ORDER = {**{f"chr{i}": i for i in range(1, 23)}, "chrX": 23, "chrY": 24, "chrM": 25}


class Regions:
    def __init__(self, path):
        iv = collections.defaultdict(list)
        with open(path) as f:
            for line in f:
                p = line.split()
                if len(p) >= 3 and not line.startswith("#"):
                    iv[p[0]].append((int(p[1]), int(p[2])))
        self.iv = {c: L.merge(v) for c, v in iv.items()}
        self.st = {c: [s for s, _ in v] for c, v in self.iv.items()}

    def __contains__(self, cp):
        c, p = cp
        st = self.st.get(c)
        if not st:
            return False
        i = bisect.bisect_right(st, p) - 1
        return i >= 0 and self.iv[c][i][0] <= p <= self.iv[c][i][1]


def sort_index(rows_path, out_gz, keep_max_score_col=None):
    bgzip, tabix = CP.tool("bgzip"), CP.tool("tabix")
    tmpd = tempfile.mkdtemp(dir=CP.STAGE3)
    sort_keys = "-k1,1n -k3,3n -k4,4 -k5,5"
    if keep_max_score_col:
        sort_keys += f" -k{keep_max_score_col + 1},{keep_max_score_col + 1}gr"
    dedup = "awk -F'\\t' '{k=$1 FS $3 FS $4 FS $5; if (k!=prev) print; prev=k}'"
    cmd = (
        f"set -o pipefail; LC_ALL=C sort -t \"$(printf '\\t')\" {sort_keys} -S 1G -T '{tmpd}' '{rows_path}'"
        f" | {dedup} | cut -f2- | '{bgzip}' -c > '{out_gz}.part'"
        f" && mv '{out_gz}.part' '{out_gz}' && '{tabix}' -f -s1 -b2 -e2 '{out_gz}'"
    )
    try:
        p = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True, errors="replace")
    finally:
        shutil.rmtree(tmpd, ignore_errors=True)
    if p.returncode != 0:
        sys.exit(f"ERROR building {Path(out_gz).name}:\n{L.mask(p.stderr[-1500:])}")


def prep_am(src, reg, out_gz):
    t = time.time()
    tmp = CP.STAGE3 / "am_rows.tmp"
    n = k = 0
    with gzip.open(src, "rt") as f, open(tmp, "w") as o:
        for line in f:
            if line[0] == "#":
                continue
            n += 1
            p = line.rstrip("\n").split("\t")
            if p[0] in ORDER and (p[0], int(p[1])) in reg:
                k += 1
                o.write(f"{ORDER[p[0]]}\t{p[0]}\t{p[1]}\t{p[2]}\t{p[3]}\t{p[8]}\t{p[9]}\t{p[6]}\n")
    sort_index(tmp, out_gz)
    tmp.unlink()
    L.say(f"  AlphaMissense: {k:,} of {n:,} variants in disease-gene coding regions ({time.time() - t:.0f} s)")


def prep_revel(src, reg, out_gz):
    t = time.time()
    tmp = CP.STAGE3 / "revel_rows.tmp"
    n = k = 0
    with zipfile.ZipFile(src) as z:
        name = [x for x in z.namelist() if not x.endswith("/")][0]
        with z.open(name) as raw, open(tmp, "w") as o:
            f = io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
            head = f.readline().strip().split(",")
            ix = {h: i for i, h in enumerate(head)}
            need = ("chr", "grch38_pos", "ref", "alt", "REVEL")
            if any(h not in ix for h in need):
                sys.exit(f"ERROR: REVEL columns changed; expected {need}, got {head}")
            it = ix.get("Ensembl_transcriptid")
            for line in f:
                n += 1
                p = line.rstrip("\n").split(",")
                pos = p[ix["grch38_pos"]]
                if pos == "." or not pos:
                    continue
                c = "chr" + p[ix["chr"]]
                if c in ORDER and (c, int(pos)) in reg:
                    k += 1
                    o.write(
                        f"{ORDER[c]}\t{c}\t{pos}\t{p[ix['ref']]}\t{p[ix['alt']]}\t{p[ix['REVEL']]}\t"
                        f"{p[it] if it is not None and it < len(p) else ''}\n"
                    )
    sort_index(tmp, out_gz, keep_max_score_col=5)
    tmp.unlink()
    L.say(f"  REVEL: {k:,} of {n:,} rows in disease-gene coding regions ({time.time() - t:.0f} s)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", action="store_true", help="rebuild even if indexed tables already exist")
    a = ap.parse_args()
    reg_path = CP.STAGE3 / "stage3_regions.tsv"
    if not reg_path.exists():
        sys.exit(f"ERROR: {reg_path} missing. Build stage-3 tables via build_tools/stage3/ first.")
    reg = Regions(reg_path)
    jobs = [
        ("AlphaMissense", CP.DOWNLOADS / "AlphaMissense_hg38.tsv.gz", CP.STAGE3 / "alphamissense_disease_cds.tsv.gz", prep_am),
        ("REVEL", CP.DOWNLOADS / "revel-v1.3_all_chromosomes.zip", CP.STAGE3 / "revel_disease_cds.tsv.gz", prep_revel),
    ]
    for label, src, out, fn in jobs:
        if out.exists() and Path(str(out) + ".tbi").exists() and not a.force:
            L.say(f"  have {out.name}")
            continue
        if not src.exists():
            sys.exit(f"ERROR: {src.name} not downloaded; run bin/setup.sh.")
        L.say(f"  preparing {label}...")
        fn(src, reg, out)


if __name__ == "__main__":
    main()
