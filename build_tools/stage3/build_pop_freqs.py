#!/usr/bin/env python3
"""Build optional 1000 Genomes (NYGC 30x phased GRCh38) subpopulation allele counts over stage-3 regions.

Useful when gnomAD's broad ancestry groupings dilute founder alleles in a specific subpopulation
(e.g., PUR/IBS, ASJ, FIN, etc.). Downloads only compressed BGZF byte ranges overlapping
stage3_regions.tsv. Public data only.

Usage:
  python3 build_pop_freqs.py stage3_regions.tsv integrated_call_samples_v3.20130502.ALL.panel OUTDIR [--groups PUR,IBS] [--threads 6]
"""
import argparse
import bisect
import concurrent.futures as cf
import struct
import subprocess
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_ranges import curl, parse_tbi, voffsets

BASE = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
    "20220422_3202_phased_SNV_INDEL_SV/"
)
NAMES = [
    "1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz",
    "1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz",
]


def raw_block_text(url, sv, ev):
    cs, ce = sv >> 16, ev >> 16
    data = curl(url, cs, ce + 65535)
    pos, parts = 0, []
    while pos < len(data):
        if data[pos:pos + 4] != b"\x1f\x8b\x08\x04":
            raise RuntimeError("not a BGZF block boundary")
        bsize = struct.unpack_from("<H", data, pos + 16)[0] + 1
        if pos + bsize > len(data):
            break
        parts.append(zlib.decompress(data[pos + 18:pos + bsize - 8], -15))
        if cs + pos >= ce:
            break
        pos += bsize
    if cs + pos < ce:
        raise RuntimeError("range ended before last block")
    text = b"".join(parts)
    return text[sv & 0xFFFF: len(text) - len(parts[-1]) + (ev & 0xFFFF)]


def find_url(c):
    for n in NAMES:
        u = BASE + n.format(c=c)
        if subprocess.run(["curl", "-sfI", u + ".tbi"], capture_output=True).returncode == 0:
            return u
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("regions", help="stage3_regions.tsv")
    ap.add_argument("panel", help="1000G sample panel file")
    ap.add_argument("outdir", help="output directory")
    ap.add_argument("--groups", default="PUR,IBS", help="two comma-separated 1000G population codes (default: PUR,IBS)")
    ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()

    g1, g2 = [x.strip().upper() for x in a.groups.split(",")[:2]]
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    groups_f = out / "groups.txt"
    keep_f = out / "keep.txt"
    with open(a.panel) as f, open(groups_f, "w") as g, open(keep_f, "w") as k:
        next(f)
        for line in f:
            s, pop = line.split()[:2]
            if pop in (g1, g2):
                g.write(f"{s}\t{pop}\n")
                k.write(s + "\n")

    by = {}
    for line in open(a.regions):
        c, s, e = line.split()[:3]
        by.setdefault(c, []).append((int(s), int(e)))

    for c in sorted(by, key=lambda c: (len(c), c)):
        done = out / f"{c}.tsv"
        if done.exists():
            continue
        url = find_url(c)
        if not url:
            print(f"{c}: no 1000G panel file", flush=True)
            done.write_text("")
            continue
        idx = parse_tbi(curl(url + ".tbi"))
        if c not in idx:
            print(f"{c}: not in index", flush=True)
            done.write_text("")
            continue
        bins, ioff = idx[c]
        vr = sorted({v for s, e in sorted(by[c]) for v in voffsets(bins, ioff, s - 1, e)})
        merged = []
        for s, e in vr:
            if merged and (s >> 16) <= (merged[-1][1] >> 16) + 65536 and ((e >> 16) - (merged[-1][0] >> 16)) < 12 << 20:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        hdr = subprocess.run(["bcftools", "view", "-h", url], capture_output=True).stdout.decode()
        hl = hdr.rstrip("\n").split("\n")
        cols = hl[-1].split("\t")
        want = set(open(keep_f).read().split())
        kept_idx = list(range(9)) + [i for i, n in enumerate(cols) if i >= 9 and n in want]
        hl[-1] = "\t".join(cols[i] for i in kept_idx)
        spans = sorted(by[c])
        starts = [s for s, _ in spans]

        def inside(p):
            i = bisect.bisect_right(starts, p) - 1
            return i >= 0 and spans[i][0] <= p <= spans[i][1] + 200

        body = out / f"{c}.body.vcf"
        seen = set()
        with open(body, "w") as o, cf.ThreadPoolExecutor(a.threads) as ex:
            o.write("\n".join(hl) + "\n")
            for t in ex.map(lambda r: raw_block_text(url, r[0], r[1]), merged):
                for ln in t.decode(errors="replace").split("\n"):
                    if not ln or ln[0] == "#":
                        continue
                    cols_ = ln.split("\t", 5)
                    p = int(cols_[1])
                    if not inside(p) or (p, cols_[3], cols_[4]) in seen:
                        continue
                    seen.add((p, cols_[3], cols_[4]))
                    f_ = ln.split("\t")
                    o.write("\t".join(f_[i] for i in kept_idx) + "\n")
        q = f"%CHROM\\t%POS\\t%REF\\t%ALT\\t%AC_{g1}\\t%AN_{g1}\\t%AC_{g2}\\t%AN_{g2}\\n"
        cmd = (
            f"set -o pipefail; bcftools sort -Ou '{body}' 2>/dev/null"
            f" | bcftools view -T '{a.regions}' -Ou"
            f" | bcftools norm -m -any -Ou 2>/dev/null"
            f" | bcftools +fill-tags -Ou -- -S '{groups_f}' -t AC,AN"
            f" | bcftools query -i 'AC_{g1}>0 || AC_{g2}>0' -f '{q}' > '{done}.part' && mv '{done}.part' '{done}'"
        )
        p = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True, errors="replace")
        if p.returncode != 0:
            sys.exit(f"{c}: {p.stderr[-600:]}")
        body.unlink()
        n = sum(1 for _ in open(done))
        print(f"{c}: {len(by[c])} regions, {len(merged)} byte ranges, {n:,} sites", flush=True)

    final = out / "stage3_pop.tsv"
    with open(final, "w") as o:
        for c in sorted(by, key=lambda c: (len(c), c)):
            f = out / f"{c}.tsv"
            if f.exists():
                o.write(f.read_text())
    subprocess.run(
        f"sort -k1,1V -k2,2n '{final}' -o '{final}' && bgzip -f '{final}' && tabix -f -s1 -b2 -e2 '{final}.gz'",
        shell=True, check=True,
    )
    print(f"Done: {final}.gz", flush=True)


if __name__ == "__main__":
    main()
