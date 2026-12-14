#!/usr/bin/env python3
"""Alignment-free paralog copy number from paired WGS FASTQs via GC-normalized 31-mers.

Covers two near-identical clinical paralog pairs invisible to standard short-read gVCFs:
  - SMN1 / SMN2 (spinal muscular atrophy)
  - CYP21A2 / CYP21A1P (congenital adrenal hyperplasia / RCCX module)

Streams R1 and R2 FASTQs through pigz/gzip into a small C 31-mer counter compiled on first run.
Writes a share-safe locus-coded summary (results/share/) and a local annotated report + raw counts
table (results/local/).
"""
import argparse
import bisect
import gzip
import json
import os
import random
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from datetime import datetime
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from carrier import paths as CP

DATA = CP.PARALOG_DATA


def load():
    gz = DATA / "cn_kmers.json.gz"
    if gz.exists():
        with gzip.open(gz, "rt", encoding="utf-8") as f:
            d = json.load(f)
    else:
        d = json.loads((DATA / "cn_kmers.json").read_text())
    return d["meta"], d["kmers"]


def kcount_bin():
    src = DATA / "kcount.c"
    CP.CACHE.mkdir(parents=True, exist_ok=True)
    exe = CP.CACHE / "kcount"
    if not exe.exists() or exe.stat().st_mtime < src.stat().st_mtime:
        cc = shutil.which("cc") or shutil.which("clang") or shutil.which("gcc")
        if not cc:
            sys.exit("ERROR: no C compiler found (cc/clang/gcc).")
        r = subprocess.run([cc, "-O3", "-o", str(exe), str(src)], capture_output=True, text=True, errors="replace")
        if r.returncode:
            sys.exit("ERROR compiling kcount:\n" + r.stderr[-2000:])
    return exe


def count(fastqs, kmers, workdir):
    exe = kcount_bin()
    kt = Path(workdir) / "kmers.txt"
    kt.write_text("\n".join(k["kmer"] for k in kmers) + "\n")
    dec = shutil.which("pigz") or shutil.which("gzip")
    procs, outs = [], []
    t0 = time.time()
    for i, fq in enumerate(fastqs):
        out = Path(workdir) / f"counts_{i}.tsv"
        outs.append(out)
        if str(fq).endswith(".gz"):
            p1 = subprocess.Popen([dec, "-dc", str(fq)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        else:
            p1 = subprocess.Popen(["cat", str(fq)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        with open(out, "w") as fout:
            p2 = subprocess.Popen([str(exe), str(kt), "fastq"], stdin=p1.stdout, stdout=fout, stderr=subprocess.PIPE)
        p1.stdout.close()
        procs.append((fq, p1, p2))
    print(
        f"Counting {len(kmers):,} 31-mers across {len(fastqs)} FASTQ(s) "
        f"({'pigz' if dec and 'pigz' in dec else 'gzip'})...",
        flush=True,
    )
    for fq, p1, p2 in procs:
        e2 = p2.communicate()[1]
        e1 = p1.wait()
        if p2.returncode or e1:
            sys.exit(
                f"ERROR counting {fq.name}: decompressor={e1}, kcount={p2.returncode}\n"
                + (e2 or b"").decode(errors="replace")[-1500:]
                + (p1.stderr.read() or b"").decode(errors="replace")[-1500:]
            )
    tot = [0] * len(kmers)
    for out in outs:
        for i, ln in enumerate(open(out)):
            tot[i] += int(ln.rstrip("\n").split("\t")[1])
    print(f"Counted in {(time.time() - t0) / 60:.1f} min.", flush=True)
    return tot


def analyse(meta, kmers, counts):
    ctl = sorted(((k["gc"], c) for k, c in zip(kmers, counts) if k["kind"] == "control"), key=lambda x: x[0])
    ctl_med = statistics.median(c for _, c in ctl)
    if ctl_med < 3:
        return dict(error=f"Control k-mers have median count {ctl_med}; FASTQs appear empty or mismatched.")
    gcs = [g for g, _ in ctl]

    def norm(gc):
        w = 0.02
        while True:
            lo, hi = bisect.bisect_left(gcs, gc - w), bisect.bisect_right(gcs, gc + w)
            if hi - lo >= 200 or w > 0.2:
                return statistics.median(c for _, c in ctl[lo:hi]) if hi > lo else ctl_med
            w += 0.01

    cache, copies = {}, []
    for k, c in zip(kmers, counts):
        if k["kind"] == "control":
            copies.append(None)
            continue
        g = round(k["gc"], 2)
        if g not in cache:
            cache[g] = norm(g)
        copies.append(2 * c / cache[g] if cache[g] else 0.0)

    res = dict(ctl_median=ctl_med, ctl_n=len(ctl), loci={})
    for loc in meta["loci"]:
        sites, shared = {}, []
        for k, cp in zip(kmers, copies):
            if k["locus"] != loc or cp is None:
                continue
            if k["kind"] == "shared":
                shared.append(cp)
            else:
                s = sites.setdefault(
                    k["site"],
                    dict(sid=k["sid"], label=meta["labels"][loc].get(str(k["site"]), ""), gene=[], paralog=[]),
                )
                s[k["kind"]].append(cp)
        T = statistics.median(shared) if shared else None
        rows = []
        for pos in sorted(sites):
            s = sites[pos]
            gd, pd = statistics.median(s["gene"]), statistics.median(s["paralog"])
            f = gd / (gd + pd) if gd + pd > 0 else 0.0
            rows.append(dict(
                pos=pos, sid=s["sid"], label=s["label"],
                gene=f * T if T else gd, paralog=(1 - f) * T if T else pd,
                gene_depth=gd, paralog_depth=pd, n=(len(s["gene"]), len(s["paralog"])),
            ))
        res["loci"][loc] = dict(rows=rows, shared=T, n_shared=len(shared))
    return res


def call(x):
    if x is None:
        return "—", ""
    r = round(x)
    return str(r), ("" if abs(x - r) <= 0.3 else " (between integers: uncertain)")


def interpret(meta, res):
    ok, lo = [], []
    smn, cyp = res["loci"]["smn"], res["loci"]["cyp"]
    mA = meta["loci"]["smn"]
    key = next((r for r in smn["rows"] if r["pos"] == mA["key_site"]), None)
    core = [r for r in smn["rows"] if mA["core"][0] <= r["pos"] <= mA["core"][1]]
    cg = statistics.median(r["gene"] for r in core) if core else None
    cp = statistics.median(r["paralog"] for r in core) if core else None
    kg, kp = (key["gene"], key["paralog"]) if key else (None, None)
    c1, u1 = call(cg)
    c2, u2 = call(cp)
    ct, ut = call(smn["shared"])
    conv = kg is not None and cg is not None and abs(kg - cg) > 0.7
    verdict_A = (
        "one functional copy (deletion carrier)" if c1 == "1"
        else "zero functional copies" if c1 == "0"
        else f"{c1} functional copies (not a simple deletion carrier)" if c1 != "—"
        else "not read"
    )
    if conv:
        verdict_A += "; exon 7 c.840 disagrees with neighbors (possible gene conversion; confirm clinically)"
    ok += [
        "## Locus A", "",
        f"- Consensus over {len(core)} decisive sites: **gene {cg:.2f} -> {c1}**{u1}; paralog {cp:.2f} -> {c2}{u2}.",
        f"- Gene-defining site alone: gene {kg:.2f}, paralog {kp:.2f}.",
        f"- Total (shared k-mers, n={smn['n_shared']:,}): {smn['shared']:.2f} -> {ct}{ut}.",
        f"- **Reading: {verdict_A}.** Copy count alone cannot distinguish 1+1 from 2+0 silent carriers.", "",
    ]
    lo += [
        "## SMN1 / SMN2", "",
        f"- Consensus over {len(core)} intron 6–exon 8 PSVs: SMN1 {cg:.2f} -> {c1}{u1}; SMN2 {cp:.2f} -> {c2}{u2}.",
        f"- SMN1 c.840 alone (chr5:{mA['key_site']}): SMN1 {kg:.2f}; SMN2 {kp:.2f}.",
        f"- SMN1 + SMN2 (shared k-mers): {smn['shared']:.2f} -> {ct}{ut}.",
        f"- Reading: {verdict_A}.", "",
    ]
    head = "| Site | gene copies | paralog copies | depth alone (gene/paralog) | k-mers (gene/paralog) |"
    ok += ["Sites 5' to 3':", "", head, "|---|---|---|---|---|"]
    lo += ["| Site | position | named | SMN1 | SMN2 | depth alone | k-mers |", "|---|---|---|---|---|---|---|"]
    for r in smn["rows"]:
        ok.append(f"| {r['sid']} | {r['gene']:.2f} | {r['paralog']:.2f} | {r['gene_depth']:.2f}/{r['paralog_depth']:.2f} | {r['n'][0]}/{r['n'][1]} |")
        lo.append(f"| {r['sid']} | chr5:{r['pos']} | {r['label']} | {r['gene']:.2f} | {r['paralog']:.2f} | {r['gene_depth']:.2f}/{r['paralog_depth']:.2f} | {r['n'][0]}/{r['n'][1]} |")

    rows = cyp["rows"]
    G = statistics.median(r["gene"] for r in rows)
    groups = []
    for r in rows:
        if groups and r["pos"] - groups[-1][-1]["pos"] <= 40:
            groups[-1].append(r)
        else:
            groups.append([r])
    gval = [statistics.median(r["gene"] for r in g) for g in groups]
    sm = [statistics.median(gval[max(0, i - 1):i + 2]) for i in range(len(gval))]
    segs, cur = [], []
    for g, s in zip(groups, sm):
        if s <= 1.4:
            cur.append(g)
        else:
            if len(cur) >= 3 and cur[-1][-1]["pos"] - cur[0][0]["pos"] >= 300:
                segs.append([r for x in cur for r in x])
            cur = []
    if len(cur) >= 3 and cur[-1][-1]["pos"] - cur[0][0]["pos"] >= 300:
        segs.append([r for x in cur for r in x])

    named = [r for r in rows if r["label"]]

    def cls(v):
        return "one copy" if v <= 1.3 else "two copies" if v >= 1.7 else "unclear"

    flagged = [r for r in named if cls(r["gene"]) == "one copy" and not any(r in s for s in segs)]
    first = groups[0][0] if groups else None
    low = [r for r in rows if r["gene"] <= 1.4]
    if segs and segs[0][0] is first:
        verdict_B = (
            f"sites {segs[0][0]['sid']}–{segs[0][-1]['sid']} read one gene copy as a contiguous 5' block: "
            "pattern of a CYP21A1P/CYP21A2 fusion deletion chimera; confirm clinically"
        )
    elif segs:
        verdict_B = (
            "contiguous block (" + "; ".join(f"{s[0]['sid']}–{s[-1]['sid']}" for s in segs)
            + ") reads one gene copy: possible gene conversion from pseudogene; confirm clinically"
        )
    elif flagged:
        verdict_B = (
            "no deletion or large conversion; isolated named disease site(s) "
            + ", ".join(r["sid"] for r in flagged)
            + " read ~1 gene copy (confirm with read-anchored phasing or clinical assay)"
        )
    else:
        verdict_B = "no deletion chimera, large conversion, or reduced copy number at named disease sites"

    ok += [
        "", "## Locus B", "",
        f"- Median gene copies across {len(rows)} sites: {G:.2f}; gene + pseudogene total: {cyp['shared']:.2f}.",
        f"- Single sites <= 1.4 gene copies: {', '.join(r['sid'] for r in low) or 'none'}.",
        "- Named disease sites: " + "; ".join(f"{r['sid']} {r['gene']:.2f} ({cls(r['gene'])})" for r in named) + ".",
        f"- **Reading: {verdict_B}.**", "", head, "|---|---|---|---|---|",
    ]
    lo += [
        "", "## CYP21A2 / CYP21A1P", "",
        f"- Median CYP21A2 copies across {len(rows)} PSVs: {G:.2f}; CYP21A2 + CYP21A1P (shared): {cyp['shared']:.2f}.",
        f"- Reading: {verdict_B}.", "",
        "| Site | position | named | CYP21A2 | CYP21A1P | depth alone | k-mers |", "|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        ok.append(f"| {r['sid']} | {r['gene']:.2f} | {r['paralog']:.2f} | {r['gene_depth']:.2f}/{r['paralog_depth']:.2f} | {r['n'][0]}/{r['n'][1]} |")
        lo.append(f"| {r['sid']} | chr6:{r['pos']} | {r['label']} | {r['gene']:.2f} | {r['paralog']:.2f} | {r['gene_depth']:.2f}/{r['paralog_depth']:.2f} | {r['n'][0]}/{r['n'][1]} |")
    return ok, lo, dict(A=(cg, cp, smn["shared"]), B_low=[r["sid"] for r in low], B_verdict=verdict_B)


def report(meta, kmers, counts, out_share=None, out_local=None, open_files=False, note=""):
    res = analyse(meta, kmers, counts)
    stamp = datetime.now().strftime("%Y-%m-%d_%H%M")
    share_dir = Path(out_share or CP.SHARE)
    local_dir = Path(out_local or CP.LOCAL)
    share_dir.mkdir(parents=True, exist_ok=True)
    local_dir.mkdir(parents=True, exist_ok=True)
    f_ok = share_dir / f"paralog_cn_{stamp}.md"
    f_lo = local_dir / f"paralog_cn_{stamp}.local.md"
    f_ct = local_dir / f"paralog_cn_counts_{stamp}.tsv"
    f_ct.write_text("".join(f"{k['kmer']}\t{c}\n" for k, c in zip(kmers, counts)))
    if "error" in res:
        ok = lo = [res["error"]]
        summ = {}
    else:
        ok, lo, summ = interpret(meta, res)
    intro = [
        f"Control k-mers: {res.get('ctl_n', 0):,}, median count {res.get('ctl_median', 0)} per diploid pair. "
        "Copies = 2 x (k-mer count / GC-matched control median).", note, "",
    ]
    f_ok.write_text("\n".join(["# Paralog copy number from FASTQ 31-mers (share-safe: locus codes only)", ""] + intro + ok) + "\n")
    f_lo.write_text("\n".join(["# Paralog copy number from FASTQ 31-mers (LOCAL ONLY)", ""] + intro + lo + ["", f"Raw counts: {f_ct.name}"]) + "\n")
    print(f_ok.read_text())
    print(f"local:      {f_lo}\nshare-safe: {f_ok}")
    if open_files and sys.platform == "darwin":
        subprocess.run(["open", "-R", str(f_ok)])
        subprocess.run(["open", str(f_ok)])
    return res, summ, f_ok


def selftest():
    if not CP.FASTA.exists():
        sys.exit(f"ERROR: selftest needs reference FASTA at {CP.FASTA}")
    meta, kmers = load()
    sam = CP.tool("samtools")

    def fa(region):
        return "".join(subprocess.run([sam, "faidx", str(CP.FASTA), region], capture_output=True, text=True, errors="replace").stdout.split("\n")[1:]).upper()

    rnd = random.Random(int(os.environ.get("CN_SEED", "3")))
    smn1 = fa("chr5:70923030-70955942")
    smn2 = fa("chr5:70047635-70080522")
    c2 = fa("chr6:32036300-32044321")
    c1p = fa("chr6:32003689-32011399")
    c2_off = 32036300
    buckets = sorted({(k["locus"], k["site"] // 5000 * 5000) for k in kmers if k["kind"] == "control"})
    ctl_regions, last = [], {}
    for c, a in buckets:
        if a - last.get(c, -10**9) >= 13000:
            ctl_regions.append((c, a))
            last[c] = a
        if len(ctl_regions) == 120:
            break
    ctl = [fa(f"{c}:{a - 1000}-{a + 11000}") for c, a in ctl_regions]

    v281 = 32040110 - c2_off
    c2_v = c2[:v281] + "T" + c2[v281 + 1:]
    j1p, j2 = 32006519 - 32003689, 32039250 - c2_off
    chim = c1p[:j1p] + c2[j2:]

    def sim(haps, depth=30, rl=150, frag=350):
        reads = []
        for seq in haps:
            n = int(len(seq) * depth / 2 / (2 * rl))
            for _ in range(n):
                a = rnd.randrange(0, max(1, len(seq) - frag))
                f = seq[a:a + frag]
                r1 = list(f[:rl])
                r2 = list(f[-rl:].translate(str.maketrans("ACGT", "TGCA"))[::-1])
                for r in (r1, r2):
                    for i in range(rl):
                        if rnd.random() < 0.002:
                            r[i] = rnd.choice("ACGT")
                reads.append(("".join(r1), "".join(r2)))
        return reads

    cases = {
        "normal: 2 SMN1, 2 SMN2, 2 normal CYP21A2": dict(
            haps=[smn1, smn1, smn2, smn2, c2, c2, c1p, c1p], want_A=("2", "2"), want_B="clean",
        ),
        "carrier: 1 SMN1, 3 SMN2, CYP21A1P/CYP21A2 deletion chimera + V281L": dict(
            haps=[smn1, smn2, smn2, smn2, c2_v, chim, c1p], want_A=("1", "3"), want_B="chimera",
        ),
    }
    allok = True
    for name, cs in cases.items():
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            haps = cs["haps"] + [x for x in ctl for _ in (0, 1)]
            reads = sim(haps)
            rnd.shuffle(reads)
            with gzip.open(d / "R1.fastq.gz", "wt", compresslevel=1) as f1, gzip.open(d / "R2.fastq.gz", "wt", compresslevel=1) as f2:
                for i, (a, b) in enumerate(reads):
                    f1.write(f"@r{i}/1\n{a}\n+\n{'I' * len(a)}\n")
                    f2.write(f"@r{i}/2\n{b}\n+\n{'I' * len(b)}\n")
            sim_ctl = [k for k in kmers if k["kind"] == "control" and (k["locus"], k["site"] // 5000 * 5000) in set(ctl_regions)]
            use = [k for k in kmers if k["kind"] != "control"] + sim_ctl
            counts = count([d / "R1.fastq.gz", d / "R2.fastq.gz"], use, d)
            res, summ, _ = report(meta, use, counts, out_share=d / "share", out_local=d / "local", open_files=False, note=f"SELFTEST: {name}")
            g, p, _ = summ["A"]
            okA = call(g)[0] == cs["want_A"][0] and call(p)[0] == cs["want_A"][1]
            okB = ("no deletion chimera" in summ["B_verdict"]) if cs["want_B"] == "clean" else ("fusion deletion chimera" in summ["B_verdict"])
            print(("PASS " if okA else "FAIL ") + f"{name}: locus A gene={g:.2f} paralog={p:.2f}")
            print(("PASS " if okB else "FAIL ") + f"{name}: locus B {summ['B_verdict']}")
            allok &= okA and okB
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--r1", help="input R1 FASTQ (.fastq.gz)")
    ap.add_argument("--r2", help="input R2 FASTQ (.fastq.gz)")
    ap.add_argument("--counts", help="re-report from a saved raw counts TSV")
    ap.add_argument("--open", dest="open_files", action="store_true", help="open output on macOS")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    meta, kmers = load()
    if a.counts:
        counts = [int(l.split("\t")[1]) for l in open(a.counts)]
        report(meta, kmers, counts, open_files=a.open_files)
        sys.exit(0)
    r1, r2 = CP.find_fastqs(a.r1, a.r2)
    if not (r1 and r2 and r1.exists() and r2.exists()):
        sys.exit("ERROR: FASTQs not found. Pass --r1 and --r2, set CARRYSCAN_FASTQ_R1/R2, or place paired FASTQs in input/.")
    with tempfile.TemporaryDirectory() as td:
        counts = count([r1, r2], kmers, td)
    report(meta, kmers, counts, open_files=a.open_files)
