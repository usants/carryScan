#!/usr/bin/env python3
"""
fetch_ranges.py — pull only the gnomAD records inside the given regions, by reading the
tabix index and downloading exactly the compressed byte ranges that hold them.

htslib's remote reader re-opens the stream at every region and reads ahead, so with tens
of thousands of small regions it downloads and inflates far more than it keeps. This reads
the .tbi once per chromosome, coalesces the regions' BGZF chunks into byte ranges, fetches
each range once with curl, inflates the blocks with zlib, trims to the exact virtual
offsets, and passes the text to xinfo (C) to extract the INFO fields.

Usage: fetch_ranges.py regions.tsv URL_TEMPLATE outdir [threads] -- INFO_KEY ...
       URL_TEMPLATE contains {chrom}, e.g.
       https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.{chrom}.vcf.bgz
Public data only.
"""
import collections
import concurrent.futures as cf
import gzip
import os
import struct
import subprocess
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
XINFO = str(HERE / "xinfo")


def curl(url, a=None, b=None):
    cmd = ["curl", "-sS", "--fail", "--retry", "5", "--retry-delay", "3"]
    if a is not None:
        cmd += ["-r", f"{a}-{b}"]
    p = subprocess.run(cmd + [url], capture_output=True)
    if p.returncode != 0:
        raise RuntimeError(f"curl failed {url} {a}-{b}: {p.stderr[-300:]!r}")
    return p.stdout


def parse_tbi(raw):
    d = gzip.decompress(raw)
    assert d[:4] == b"TBI\x01", "not a tabix index"
    n_ref, fmt, cs, cb, ce, meta, skip, l_nm = struct.unpack_from("<8i", d, 4)
    off = 36
    names = d[off:off + l_nm].split(b"\x00")[:n_ref]
    off += l_nm
    idx = {}
    for i in range(n_ref):
        (n_bin,) = struct.unpack_from("<i", d, off)
        off += 4
        bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack_from("<Ii", d, off)
            off += 8
            ch = struct.unpack_from(f"<{2 * n_chunk}Q", d, off)
            off += 16 * n_chunk
            bins[b] = list(zip(ch[0::2], ch[1::2]))
        (n_intv,) = struct.unpack_from("<i", d, off)
        off += 4
        ioff = struct.unpack_from(f"<{n_intv}Q", d, off)
        off += 8 * n_intv
        idx[names[i].decode()] = (bins, ioff)
    return idx


def reg2bins(beg, end):
    end -= 1
    out = [0]
    for k, sh in ((1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)):
        out.extend(range(k + (beg >> sh), k + (end >> sh) + 1))
    return out


def voffsets(bins, ioff, beg, end):
    """BGZF chunks (virtual offset pairs) that can hold records overlapping 0-based [beg, end).

    Chunks come from every bin on the path to the region; large bins hold long records and
    sit elsewhere in the file, so the chunks are kept separate, not spanned. Chunks ending
    before the linear-index minimum for the region's 16-kb window are skipped (as htslib does)."""
    mn = ioff[beg >> 14] if (beg >> 14) < len(ioff) else (ioff[-1] if ioff else 0)
    out = []
    for b in reg2bins(beg, end):
        for s, e in bins.get(b, ()):
            if e > mn:
                out.append((max(s, mn), e))
    return out


def job(url, sv, ev, keys):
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
        raise RuntimeError("range ended before the last block")
    text = b"".join(parts)
    text = text[sv & 0xFFFF: len(text) - len(parts[-1]) + (ev & 0xFFFF)]
    p = subprocess.run([XINFO] + keys, input=text, capture_output=True)
    if p.returncode != 0:
        raise RuntimeError("xinfo failed")
    return p.stdout


def main():
    a = sys.argv[1:]
    sep = a.index("--")
    reg, tmpl, outdir = a[0], a[1], Path(a[2])
    threads = int(a[3]) if sep > 3 else 6
    keys = a[sep + 1:]
    outdir.mkdir(parents=True, exist_ok=True)
    by = collections.defaultdict(list)
    for line in open(reg):
        c, s, e = line.split()[:3]
        by[c].append((int(s), int(e)))
    order = sorted(by, key=lambda c: (len(c), c))
    with cf.ThreadPoolExecutor(threads) as ex:
        for c in order:
            done = outdir / f"{c}.done"
            if done.exists():
                continue
            url = tmpl.format(chrom=c)
            idx = parse_tbi(curl(url + ".tbi"))
            if c not in idx:
                print(f"{c}: not in index", flush=True)
                done.touch()
                continue
            bins, ioff = idx[c]
            vr = []
            for s, e in sorted(by[c]):
                vr.extend(voffsets(bins, ioff, s - 1, e))
            vr = sorted(set(vr))
            merged = []
            for s, e in vr:       # coalesce ranges whose compressed blocks touch or nearly touch (<64 KB apart)
                if merged and (s >> 16) <= (merged[-1][1] >> 16) + 65536 and ((e >> 16) - (merged[-1][0] >> 16)) < 12 << 20:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            futs = [ex.submit(job, url, s, e, keys) for s, e in merged]
            n = 0
            with open(outdir / f"{c}.tsv", "wb") as o:
                for f in futs:
                    out = f.result()
                    n += out.count(b"\n")
                    o.write(out)
            done.touch()
            print(f"{c}: {len(by[c])} regions, {len(merged)} byte ranges, {n:,} records", flush=True)
    print("FETCHDONE", flush=True)


if __name__ == "__main__":
    main()
