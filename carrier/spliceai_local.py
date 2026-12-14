#!/usr/bin/env python3
"""Score rare splice-region variants lacking precomputed SpliceAI scores (class 4u) locally.

Saves results to results/local/cache/spliceai_local.tsv and reruns stage 3 and report
generation on the same run folder. Variants outside SpliceAI's built-in GENCODE v24
annotation receive a second pass using current Ensembl MANE/canonical transcripts.
"""
import argparse
import csv
import subprocess
import sys
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import lib as L
from carrier import paths as CP


def write_annotation(genes, path):
    """UCSC-style SpliceAI annotation: 0-based starts, 1-based ends, comma-terminated exon lists."""
    by = {}
    for r in L.read_tsv(CP.BUILD / "transcripts.tsv"):
        if r["symbol"] in genes and r["exons"]:
            by.setdefault(r["symbol"], []).append(r)
    n = 0
    with open(path, "w") as f:
        f.write("#NAME\tCHROM\tSTRAND\tTX_START\tTX_END\tEXON_START\tEXON_END\n")
        for g, rows in by.items():
            pick = (
                [r for r in rows if r["mane"] == "yes" or r.get("plus_clinical") == "yes"]
                or [r for r in rows if r["cds"]]
                or rows
            )
            for r in pick:
                ex = sorted(tuple(map(int, x.split("-"))) for x in r["exons"].split(","))
                f.write(
                    f"{g}\t{r['chrom'].replace('chr', '')}\t{r['strand']}\t{ex[0][0] - 1}\t{ex[-1][1]}\t"
                    + "".join(f"{s - 1}," for s, _ in ex)
                    + "\t"
                    + "".join(f"{e}," for _, e in ex)
                    + "\n"
                )
                n += 1
    return n


def score(exe, rows, annotation, have, source="spliceai_2016"):
    fai = [ln.split("\t")[:2] for ln in open(str(CP.FASTA) + ".fai")]
    vin, vout = CP.CACHE / "spliceai_in.vcf", CP.CACHE / "spliceai_out.vcf"
    with open(vin, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        for c, n in fai:
            if c in L.PRIMARY_CONTIGS:
                f.write(f"##contig=<ID={c},length={n}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in sorted(rows, key=lambda r: (L.chrom_sort_key(r["chrom"]), int(r["pos"]))):
            f.write(f"{r['chrom']}\t{r['pos']}\t.\t{r['ref']}\t{r['alt']}\t.\t.\t.\n")
    p = subprocess.run(
        [str(exe), "-I", str(vin), "-O", str(vout), "-R", str(CP.FASTA), "-A", annotation],
        capture_output=True, text=True, errors="replace",
    )
    if p.returncode != 0:
        errf = CP.CACHE / "spliceai_errors.txt"
        errf.write_text(p.stderr)
        print(L.tail_masked(errf, 12))
        sys.exit("ERROR: SpliceAI failed (messages above, positions masked).")
    for line in open(vout):
        if line.startswith("#"):
            continue
        c, pos, _, ref, alt, _, _, info = line.rstrip("\n").split("\t")[:8]
        ds = ""
        for fld in info.split(";"):
            if fld.startswith("SpliceAI="):
                vals = []
                for ann in fld[9:].split(","):
                    x = ann.split("|")
                    if len(x) >= 6 and x[0] == alt:
                        vals += [float(v) for v in x[2:6] if v not in (".", "")]
                ds = f"{max(vals):.2f}" if vals else ""
        have[(c, pos, ref, alt)] = {
            "chrom": c, "pos": pos, "ref": ref, "alt": alt, "ds_max": ds or "NA", "annotation": source
        }
    vin.unlink(missing_ok=True)
    vout.unlink(missing_ok=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", help="run folder (default: newest run with stage-3 results)")
    ap.add_argument("--spliceai", default=str(CP.SPLICEAI_VENV / "bin" / "spliceai"))
    ap.add_argument("--no-rerun", action="store_true", help="score only; do not rerun stage 3 and report")
    a = ap.parse_args()
    exe = Path(a.spliceai)
    if not exe.exists():
        sys.exit("ERROR: SpliceAI is not installed. Run: bash bin/run_spliceai.sh --install")
    if a.run:
        run = Path(a.run)
    else:
        runs = sorted(
            (p for p in CP.LOCAL.glob("carrier_2*") if (p / "calls_predicted.csv").exists()),
            key=lambda p: p.stat().st_mtime,
        )
        if not runs:
            sys.exit(f"ERROR: no carrier run with stage-3 results in {CP.LOCAL}.")
        run = runs[-1]
    todo = [r for r in csv.DictReader(open(run / "calls_predicted.csv", newline="")) if r["class"] == "4u_splice_unscored"]
    CP.CACHE.mkdir(parents=True, exist_ok=True)
    cache = CP.CACHE / "spliceai_local.tsv"
    have = {}
    if cache.exists():
        for r in L.read_tsv(cache):
            r.setdefault("annotation", "") or r.update(annotation="spliceai_2016")
            have[(r["chrom"], r["pos"], r["ref"], r["alt"])] = r
    key = lambda r: (r["chrom"], r["pos"], r["ref"], r["alt"])
    new = [r for r in todo if key(r) not in have]
    retry = [r for r in todo if key(r) in have and have[key(r)]["ds_max"] == "NA" and have[key(r)]["annotation"] != "ensembl"]
    L.say(
        f"SpliceAI: {len(todo)} unscored splice-region variants; {len(new)} new, "
        f"{len(retry)} to retry with Ensembl annotation"
    )
    if new or retry:
        if new:
            L.say("  running SpliceAI on CPU...")
            score(exe, new, "grch38", have)
        left = [r for r in new + retry if have[key(r)]["ds_max"] == "NA"]
        if left:
            ann = CP.CACHE / "spliceai_annotation_ensembl.txt"
            n_tx = write_annotation({r["gene"] for r in left}, ann)
            L.say(f"  {len(left)} outside SpliceAI built-in list; second pass with {n_tx} Ensembl transcript(s)...")
            score(exe, left, str(ann), have, source="ensembl")
            ann.unlink(missing_ok=True)
        L.write_tsv(cache, list(have.values()), ["chrom", "pos", "ref", "alt", "ds_max", "annotation"])
    scored = [have.get(key(r), {}).get("ds_max", "NA") for r in todo]
    n_na = sum(1 for d in scored if d == "NA")
    n_hi = sum(1 for d in scored if d != "NA" and float(d) >= 0.2)
    n_ens = sum(
        1 for r in todo
        if have.get(key(r), {}).get("annotation") == "ensembl" and have[key(r)]["ds_max"] != "NA"
    )
    L.say(f"  scored {len(todo) - n_na} ({n_ens} via Ensembl annotation); {n_na} still unscored; {n_hi} >= 0.2")
    if a.no_rerun:
        return
    for mod in ("carrier.stage3_predicted", "carrier.report"):
        L.say(f"  rerunning {mod} on {run.name}...")
        r = subprocess.run([sys.executable, "-m", mod, "--run", str(run)])
        if r.returncode != 0:
            sys.exit(f"ERROR: {mod} failed")
    L.say("done. Run python3 -m carrier.digest for a fresh pseudonymized digest.")


if __name__ == "__main__":
    main()
