#!/usr/bin/env python3
"""Read-level anchor phasing for CYP21A2 V281L (c.844G>T) vs. CYP21A1P pseudogene from raw FASTQs.

CYP21A2 and CYP21A1P are identical for 97 bp on either side of V281L (chr6:32040110, site B47),
so 31-mers cannot assign variant reads to gene vs. pseudogene. Full 150-bp reads reach two
downstream paralog-specific anchors:
  - B48 (+106 bp): fixed difference (gene G, pseudogene C)
  - F306 T-run (+72 bp): 7 Ts in gene, 8 Ts in pseudogene

Validation uses dual-anchor concordance on reads spanning both B48 and F306 (independent of
which base CYP21A1P carries at B47, which varies across individuals).
"""
import argparse
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from datetime import datetime
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from carrier import paths as CP
from carrier.paralogs import cn_kmer as CN

W = json.loads((CP.PARALOG_DATA / "cyp_v281l.json").read_text())
F = W["features"]
RC = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(RC)[::-1]


def window_kmers():
    ks = set()
    for s in (W["gene_window"], W["pseudo_window"]):
        for i in range(len(s) - 30):
            ks.add(s[i:i + 31])
    return sorted(ks)


def pull(fastqs, workdir):
    exe = CN.kcount_bin()
    kt = Path(workdir) / "window_kmers.txt"
    kt.write_text("\n".join(window_kmers()) + "\n")
    dec = shutil.which("pigz") or shutil.which("gzip")
    procs, outs = [], []
    t0 = time.time()
    for i, fq in enumerate(fastqs):
        out = Path(workdir) / f"reads_{i}.txt"
        outs.append(out)
        p1 = subprocess.Popen(
            [dec, "-dc", str(fq)] if str(fq).endswith(".gz") else ["cat", str(fq)],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        with open(out, "w") as fout:
            p2 = subprocess.Popen([str(exe), str(kt), "grab"], stdin=p1.stdout, stdout=fout, stderr=subprocess.PIPE)
        p1.stdout.close()
        procs.append((fq, p1, p2))
    print(f"Pulling window reads from {len(fastqs)} FASTQ(s)...", flush=True)
    for fq, p1, p2 in procs:
        e2 = p2.communicate()[1]
        e1 = p1.wait()
        if p2.returncode or e1:
            sys.exit(
                f"ERROR pulling reads from {fq.name}: decompressor={e1}, kcount={p2.returncode}\n"
                + (e2 or b"").decode(errors="replace")[-1500:]
            )
    reads = [ln.strip() for o in outs for ln in open(o) if ln.strip()]
    print(f"Pulled {len(reads):,} reads in {(time.time() - t0) / 60:.1f} min.", flush=True)
    return reads


def base_after(read, flank):
    i = read.find(flank)
    if i < 0 or read.find(flank, i + 1) >= 0 or i + len(flank) >= len(read):
        return None
    return read[i + len(flank)]


def trun(read):
    f = F["F306"]
    i = read.find(f["left"])
    if i < 0 or read.find(f["left"], i + 1) >= 0:
        return None
    j = i + len(f["left"])
    n = 0
    while j + n < len(read) and read[j + n] == "T":
        n += 1
    if read[j + n:j + n + len(f["right"])] != f["right"]:
        return None
    return n


def classify(reads):
    fw = (
        {W["gene_window"][i:i + 20] for i in range(0, len(W["gene_window"]) - 20, 5)}
        | {W["pseudo_window"][i:i + 20] for i in range(0, len(W["pseudo_window"]) - 20, 5)}
    )
    rows = []
    for r in reads:
        r = r.upper()
        if not any(k in r for k in fw):
            r = rc(r)
            if not any(k in r for k in fw):
                continue
        rows.append(dict(
            b47=base_after(r, F["B47"]["flank"]),
            b48=base_after(r, F["B48"]["flank"]),
            b46=base_after(r, F["B46"]["flank"]),
            t=trun(r),
        ))
    return rows


def pair_of(x):
    b48, t = x["b48"], x["t"]
    if b48 is None or t is None:
        return None
    g = b48 == F["B48"]["gene"] and t == F["F306"]["gene"]
    ps = b48 == F["B48"]["pseudo"] and t == F["F306"]["pseudo"]
    return "gene pair" if g else "pseudogene pair" if ps else "discordant pair"


def side_of(x):
    votes = set()
    if x["b48"] == F["B48"]["gene"] or x["t"] == F["F306"]["gene"]:
        votes.add("gene")
    if x["b48"] == F["B48"]["pseudo"] or x["t"] == F["F306"]["pseudo"]:
        votes.add("pseudogene")
    return None if not votes else votes.pop() if len(votes) == 1 else "conflict"


def tally(rows):
    g47, p47 = F["B47"]["gene"], F["B47"]["pseudo"]

    def cnt(sel):
        c = Counter(x["b47"] for x in rows if x["b47"] and sel(x))
        return dict(normal=c.get(g47, 0), variant=c.get(p47, 0), other=sum(v for k, v in c.items() if k not in (g47, p47)))

    out = {}
    for cls in ("gene pair", "pseudogene pair", "discordant pair"):
        out["both anchors: " + cls] = cnt(lambda x, cls=cls: pair_of(x) == cls)
    out["gene, either anchor (none disagreeing)"] = cnt(lambda x: side_of(x) == "gene")
    out["pseudogene, either anchor (none disagreeing)"] = cnt(lambda x: side_of(x) == "pseudogene")
    out["_noanchor"] = sum(1 for x in rows if x["b47"] and side_of(x) is None)
    return out


def verdict(t):
    gp, pp, dp = (t["both anchors: " + k] for k in ("gene pair", "pseudogene pair", "discordant pair"))
    tot3 = lambda d: d["normal"] + d["variant"] + d["other"]
    n_pair, n_disc = tot3(gp) + tot3(pp), tot3(dp)
    tot = n_pair + n_disc
    if tot == 0:
        check = "Method check: no read reached both anchors, so anchor agreement is untested."
    else:
        reliable = n_disc == 0 or (tot >= 10 and n_disc / tot <= 0.05)
        check = (
            f"Method check: on {tot} reads reaching both anchors, {n_pair} agree and {n_disc} disagree. "
            + (
                "Anchors are concordant."
                if reliable else
                "High anchor discordance: a hybrid or converted copy may lie between them; interpret cautiously."
            )
        )
    ps = t["pseudogene, either anchor (none disagreeing)"]
    pn = ps["normal"] + ps["variant"]
    pinfo = (
        f"Pseudogene-anchored reads: {ps['variant']} of {pn} carry the variant base at B47 (informational only)."
        if pn else "No pseudogene-anchored read reached B47."
    )
    g = t["gene, either anchor (none disagreeing)"]
    n, v = g["normal"] + g["variant"], g["variant"]
    head = check + " " + pinfo
    if n < 6:
        return head, f"Too few gene-anchored reads ({n}) to call."
    if v >= 2:
        return head, (
            f"At least one functional gene copy carries the variant: {v} of {n} gene-anchored reads ({v / n:.0%}). "
            "Confirm zygosity and copy number clinically."
        )
    if v == 0:
        p3, p2 = (2 / 3) ** n, 0.5 ** n
        return head, (
            f"No gene-anchored read carries the variant (0 of {n}): likely pseudogene-derived if called by short-read gVCF. "
            f"P(0/{n} | 1 of 3 copies) = {p3:.1%}; P(0/{n} | 1 of 2 copies) = {p2:.2%}."
        )
    return head, f"1 of {n} gene-anchored reads carries the variant: too close to call (possible sequencing error)."


def report(rows, reads, out_share=None, out_local=None, open_files=False, note=""):
    t = tally(rows)
    check, v = verdict(t)
    head = ["| Reads (anchors: B48 base, T-run length) | normal base at B47 | variant base at B47 | other |", "|---|---|---|---|"]
    tab = [f"| {k} | {x['normal']} | {x['variant']} | {x['other']} |" for k, x in t.items() if not k.startswith("_")]
    body = [
        f"Reads touching window: {len(reads):,}; reads reaching B47: {sum(1 for x in rows if x['b47'])}.",
        note, "", *head, *tab, "", f"- {check}", f"- **{v}**", "",
        f"Only reads spanning B47 and a downstream anchor are tallied ({t['_noanchor']} reached B47 without an anchor).",
    ]
    stamp = datetime.now().strftime("%Y-%m-%d_%H%M")
    share_dir = Path(out_share or CP.SHARE)
    local_dir = Path(out_local or CP.LOCAL)
    share_dir.mkdir(parents=True, exist_ok=True)
    local_dir.mkdir(parents=True, exist_ok=True)
    f_ok = share_dir / f"cyp21a2_reads_{stamp}.md"
    f_lo = local_dir / f"cyp21a2_reads_{stamp}.local.md"
    f_ok.write_text("\n".join(["# Locus B, site B47: gene-anchored reads (share-safe)", ""] + body) + "\n")
    f_lo.write_text(
        "\n".join([
            "# CYP21A2 V281L (c.844G>T) read-anchored phasing (LOCAL ONLY)", "",
            "Anchors: B48 (chr6:32040216, gene G / pseudogene C), F306 T-run (7T gene / 8T pseudogene), "
            "B46 (chr6:32040013, benign polymorphic).", "",
        ] + body + ["", "## Pulled reads", ""] + reads) + "\n"
    )
    print(f_ok.read_text())
    print(f"local:      {f_lo}\nshare-safe: {f_ok}")
    if open_files and sys.platform == "darwin":
        subprocess.run(["open", "-R", str(f_ok)])
        subprocess.run(["open", str(f_ok)])
    return t, v


def selftest():
    rnd = random.Random(int(os.environ.get("CN_SEED", "5")))
    G, P = W["gene_window"], W["pseudo_window"]
    i47 = 32040110 - W["gene_start"]
    Gv = G[:i47] + "T" + G[i47 + 1:]
    Pn = P[:i47] + G[i47] + P[i47 + 1:]
    pad = lambda s: "".join(rnd.choice("ACGT") for _ in range(400)) + s + "".join(rnd.choice("ACGT") for _ in range(400))
    cases = {
        "two gene copies (one variant), three pseudogenes": ([Gv, G, P, P, P], ("At least one functional gene copy",)),
        "two normal gene copies, three pseudogenes": ([G, G, P, P, P], ("No gene-anchored read",)),
        "three gene copies (one variant), two pseudogenes": ([Gv, G, G, P, P], ("At least one functional gene copy", "too close to call")),
        "two normal gene copies, pseudogenes normal at B47": ([G, G, Pn, Pn, P], ("No gene-anchored read",)),
        "one variant gene copy, pseudogenes normal at B47": ([Gv, G, Pn, Pn], ("At least one functional gene copy",)),
    }
    ok_all = True
    for name, (haps, wants) in cases.items():
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            reads = []
            for h in haps:
                s = pad(h)
                for _ in range(int(len(s) * 15 / 150)):
                    a = rnd.randrange(0, len(s) - 150)
                    r = list(s[a:a + 150])
                    for k in range(150):
                        if rnd.random() < 0.002:
                            r[k] = rnd.choice("ACGT")
                    r = "".join(r)
                    reads.append(r if rnd.random() < 0.5 else rc(r))
            half = len(reads) // 2
            for nm, part in (("R1", reads[:half]), ("R2", reads[half:])):
                with gzip.open(d / f"{nm}.fastq.gz", "wt") as f:
                    for i, r in enumerate(part):
                        f.write(f"@{nm}_{i}\n{r}\n+\n{'I' * len(r)}\n")
            got = pull([d / "R1.fastq.gz", d / "R2.fastq.gz"], d)
            t, v = report(classify(got), got, out_share=d / "share", out_local=d / "local", open_files=False, note=f"SELFTEST: {name}")
            chk = verdict(t)[0]
            okc = any(w in v for w in wants) and "Anchors are concordant" in chk
            print(("PASS " if okc else "FAIL ") + f"{name}: {v}")
            ok_all &= okc
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--r1", help="input R1 FASTQ (.fastq.gz)")
    ap.add_argument("--r2", help="input R2 FASTQ (.fastq.gz)")
    ap.add_argument("--open", dest="open_files", action="store_true", help="open output on macOS")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    r1, r2 = CP.find_fastqs(a.r1, a.r2)
    if not (r1 and r2 and r1.exists() and r2.exists()):
        sys.exit("ERROR: FASTQs not found. Pass --r1 and --r2, set CARRYSCAN_FASTQ_R1/R2, or place paired FASTQs in input/.")
    with tempfile.TemporaryDirectory() as td:
        reads = pull([r1, r2], td)
    report(classify(reads), reads, open_files=a.open_files)
