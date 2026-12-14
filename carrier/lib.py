"""Shared utilities for Carrier Scan (Python standard library only)."""
import bisect
import csv
import gzip
import os
import re
import subprocess
import sys
import time
from pathlib import Path

from carrier import data as D

csv.field_size_limit(sys.maxsize)

PRIMARY_CONTIGS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
_SEQ = re.compile(r"[ACGTNacgtn]{6,}")
_NUM = re.compile(r"(?<![A-Za-z_0-9.])\d{4,}")


def run(cmd, log=None, **kw):
    t = time.time()
    cmd = "set -o pipefail; " + cmd
    p = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True, errors="replace", **kw)
    if log is not None:
        log.write(f"$ {cmd}\n{p.stderr[-4000:]}\n")
    if p.returncode != 0:
        sys.exit(f"ERROR running:\n  {cmd}\n{mask(p.stderr[-2000:])}")
    return p.stdout, time.time() - t


def stream(cmd):
    cmd = "set -o pipefail; " + cmd
    p = subprocess.Popen(cmd, shell=True, executable="/bin/bash", stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True, errors="replace", bufsize=1 << 20)
    for line in p.stdout:
        yield line.rstrip("\n")
    err = p.stderr.read()
    if p.wait() != 0:
        sys.exit(f"ERROR running:\n  {cmd}\n{mask(err[-2000:])}")


def say(msg):
    print(msg, flush=True)


def mask(text):
    """Mask genomic coordinates and sequences in tool messages before printing."""
    return _NUM.sub("####", _SEQ.sub("<seq>", text or ""))


def tail_masked(path, n=15):
    try:
        with open(path, errors="replace") as f:
            lines = f.read().splitlines()[-n:]
    except OSError:
        return "(no log)"
    return "\n".join("    " + mask(l) for l in lines)


def preflight_contigs(bcf, vcf, fasta, need=("chr1", "chrX")):
    fai = {}
    with open(str(fasta) + ".fai") as f:
        for line in f:
            p = line.split("\t")
            fai[p[0]] = int(p[1])
    p = subprocess.run(f"'{bcf}' view -h '{vcf}'", shell=True, executable="/bin/bash",
                       capture_output=True, text=True, errors="replace")
    if p.returncode != 0:
        sys.exit(f"ERROR: cannot read the header of {Path(vcf).name}:\n{mask(p.stderr[-800:])}")
    hdr = {}
    for line in p.stdout.splitlines():
        if line.startswith("##contig=<"):
            body = line[10:].rstrip(">")
            kv = dict(x.split("=", 1) for x in body.split(",") if "=" in x)
            if "ID" in kv:
                hdr[kv["ID"]] = int(kv["length"]) if kv.get("length", "").isdigit() else None
    if not hdr:
        return 0, []
    problems = []
    for c in need:
        if c not in hdr:
            alt_name = c.replace("chr", "")
            hint = f" (file uses '{alt_name}'; expected chr-prefixed names)" if alt_name in hdr else ""
            problems.append(f"{c} missing from {Path(vcf).name}{hint}")
    shared = [c for c in PRIMARY_CONTIGS if c in hdr and c in fai]
    for c in shared:
        if hdr[c] is not None and hdr[c] != fai[c]:
            problems.append(f"{c} length {hdr[c]:,} in {Path(vcf).name} vs {fai[c]:,} in reference (genome build mismatch?)")
    if problems:
        sys.exit("ERROR: contig check failed:\n  " + "\n  ".join(problems))
    extra = [c for c in hdr if c not in PRIMARY_CONTIGS]
    return len(shared), extra


class Fasta:
    """Indexed random access to an uncompressed FASTA via its .fai file."""

    def __init__(self, path):
        self.path = str(path)
        self.idx = {}
        with open(self.path + ".fai") as f:
            for line in f:
                name, length, offset, lb, lw = line.split("\t")[:5]
                self.idx[name] = (int(length), int(offset), int(lb), int(lw))
        self.fh = open(self.path, "rb")

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self):
        if self.fh and not self.fh.closed:
            self.fh.close()

    def fetch(self, chrom, start, end):
        if chrom not in self.idx:
            return ""
        length, offset, lb, lw = self.idx[chrom]
        start = max(1, start)
        end = min(length, end)
        if end < start:
            return ""
        s0, e0 = start - 1, end
        b0 = offset + (s0 // lb) * lw + s0 % lb
        b1 = offset + (e0 // lb) * lw + e0 % lb
        self.fh.seek(b0)
        return self.fh.read(b1 - b0).decode().replace("\n", "").replace("\r", "").upper()


def merge(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + 1:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


class IntervalSet:
    def __init__(self, intervals):
        self.iv = merge(intervals)
        self.starts = [s for s, _ in self.iv]

    def overlap(self, s, e):
        tot = 0
        i = max(0, bisect.bisect_right(self.starts, s) - 1)
        while i < len(self.iv) and self.iv[i][0] <= e:
            a, b = self.iv[i]
            lo, hi = max(a, s), min(b, e)
            if hi >= lo:
                tot += hi - lo + 1
            i += 1
        return tot

    def gaps(self, s, e):
        out, cur = [], s
        i = max(0, bisect.bisect_right(self.starts, s) - 1)
        while i < len(self.iv) and self.iv[i][0] <= e:
            a, b = self.iv[i]
            if b >= cur:
                if a > cur:
                    out.append((cur, min(a - 1, e)))
                cur = max(cur, b + 1)
            i += 1
        if cur <= e:
            out.append((cur, e))
        return out


def in_par(chrom, pos):
    return any(a <= pos <= b for a, b in D.PAR.get(chrom, []))


def haploid(chrom, pos, sex="XY"):
    """True when the proband has one copy of the locus."""
    if chrom == "chrM":
        return True
    if sex.upper() == "XY" and chrom in ("chrX", "chrY"):
        return not in_par(chrom, pos)
    return False


def depth_floor(chrom, pos, sex="XY"):
    return D.MIN_DP_HAPLOID if haploid(chrom, pos, sex=sex) else D.MIN_DP_DIPLOID


def chrom_sort_key(c):
    c = c.replace("chr", "")
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return (int(c), "") if c.isdigit() else (order.get(c, 99), c)


def zygosity(gt):
    al = gt.replace("|", "/").split("/")
    alts = [a for a in al if a not in ("0", ".")]
    if not alts:
        return "ref"
    if len(al) == 1:
        return "hemizygous"
    if len(alts) == len(al):
        return "homozygous" if len(set(alts)) == 1 else "compound"
    return "heterozygous"


def to_int(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


def allele_balance(ad):
    try:
        parts = [int(v) for v in ad.split(",") if v not in (".", "")]
    except ValueError:
        return None, None, None
    if len(parts) < 2:
        return None, None, None
    ref, alt = parts[0], parts[1]
    return ref, alt, (alt / (ref + alt) if ref + alt else None)


# Low-fraction calls: single-orientation alt reads indicate library damage (e.g. 8-oxoG G>T);
# dual-orientation alt reads are retained in a separate possible-mosaic bucket.
LOWAF_FILTERS = ("MosaicLowAF",)
LOWAF_AB = 0.20
_hdr_cache = {}


def has_format(bcf, vcf, tag):
    vcf = str(vcf)
    if vcf not in _hdr_cache:
        _hdr_cache[vcf] = subprocess.run(
            [bcf, "view", "-h", vcf], capture_output=True, text=True, errors="replace",
        ).stdout
    return f"##FORMAT=<ID={tag}," in _hdr_cache[vcf]


def low_fraction(filt, zyg, ab):
    if any(f in (filt or "") for f in LOWAF_FILTERS):
        return True
    return zyg == "heterozygous" and filt not in ("PASS", ".", "") and ab is not None and ab < LOWAF_AB


def parse_orientation(f1r2, f2r1, alt_idx=1):
    if not f1r2 or not f2r1 or f1r2 == "." or f2r1 == ".":
        return None
    try:
        a = [int(x) for x in f1r2.split(",")]
        b = [int(x) for x in f2r1.split(",")]
        return a[alt_idx], b[alt_idx]
    except (ValueError, IndexError):
        return None


def orientation_counts(bcf, vcf, chrom, pos, ref, alt):
    if not (has_format(bcf, vcf, "F1R2") and has_format(bcf, vcf, "F2R1")):
        return None
    out = subprocess.run(
        [bcf, "query", "-r", f"{chrom}:{pos}-{pos}", "-f", "%POS\t%REF\t%ALT\t[%F1R2\t%F2R1]\n", str(vcf)],
        capture_output=True, text=True, errors="replace",
    ).stdout
    for ln in out.splitlines():
        f = ln.split("\t")
        if len(f) < 5 or int(f[0]) != int(pos) or f[1] != ref:
            continue
        alts = f[2].split(",")
        if alt not in alts:
            continue
        return parse_orientation(f[3], f[4], alts.index(alt) + 1)
    return None


def sub_class(ref, alt):
    if len(ref) != 1 or len(alt) != 1:
        return "indel"
    comp = str.maketrans("ACGT", "TGCA")
    r, a = (ref, alt) if ref in "CT" else (ref.translate(comp), alt.translate(comp))
    return f"{r}>{a}"


def one_sided(orient, ref, alt):
    if not orient:
        return False
    a, b = orient
    n = a + b
    need = 2 if sub_class(ref, alt) == "C>A" else 3
    return n >= need and min(a, b) <= 0.1 * n


def lowaf_type(orient, ref, alt):
    return "lowaf_artifact" if one_sided(orient, ref, alt) else "possible_mosaic"


def lowaf_inline(filt, zyg, ab, ref, alt, f1r2="", f2r1="", has_orient=False):
    if not low_fraction(filt, zyg, ab):
        return "germline", ""
    o = parse_orientation(f1r2, f2r1) if has_orient else None
    return lowaf_type(o, ref, alt), (f"{o[0]}/{o[1]}" if o else "not in gVCF")


def lowaf_fields(bcf, vcf, chrom, pos, ref, alt, filt, zyg, ab):
    if not low_fraction(filt, zyg, ab):
        return "germline", ""
    o = orientation_counts(bcf, vcf, chrom, pos, ref, alt)
    return lowaf_type(o, ref, alt), (f"{o[0]}/{o[1]}" if o else "not in gVCF")


STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
}


def stars(revstat):
    return STARS.get(revstat, 0)


def clinvar_class(clnsig, clnsigconf):
    s = clnsig or ""
    terms = [t for t in s.replace("|", "/").replace(",_low_penetrance", "_LOWPEN").split("/")]
    if any(t.startswith(("Pathogenic", "Likely_pathogenic")) for t in terms):
        return "PLP", s
    if s.startswith("Conflicting_classifications_of_pathogenicity"):
        conf = clnsigconf or ""
        if "Pathogenic" in conf or "Likely_pathogenic" in conf:
            return "CONFLICT_PLP", f"{s} [{conf}]"
        return None, s
    if all(t in ("Benign", "Likely_benign") for t in terms if t):
        return ("BENIGN", s) if s else (None, s)
    return None, s


CSQ_ORDER = [
    "stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost",
    "stop_lost", "inframe_deletion", "inframe_insertion", "inframe_altering",
    "missense", "splice_region", "start_retained", "stop_retained", "synonymous",
    "coding_sequence", "feature_elongation", "5_prime_utr", "3_prime_utr",
    "intron", "non_coding", "upstream", "downstream", "intergenic",
]
LOF = {"stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost"}


def csq_rank(term):
    t = term.lstrip("*@")
    return CSQ_ORDER.index(t) if t in CSQ_ORDER else len(CSQ_ORDER)


def parse_bcsq(bcsq):
    out = []
    if not bcsq or bcsq == ".":
        return out
    for item in bcsq.split(","):
        f = item.split("|")
        if not f or f[0].startswith("@"):
            continue
        terms = [t.lstrip("*") for t in f[0].split("&")]
        out.append({
            "terms": terms,
            "worst": min(terms, key=csq_rank),
            "gene": f[1] if len(f) > 1 else "",
            "transcript": f[2] if len(f) > 2 else "",
            "biotype": f[3] if len(f) > 3 else "",
            "strand": f[4] if len(f) > 4 else "",
            "aa": f[5] if len(f) > 5 else "",
            "dna": f[6] if len(f) > 6 else "",
        })
    return out


def read_tsv(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def write_csv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def db_rows(db, sql, params=()):
    cur = db.execute(sql, params)
    cols = [d[0] for d in cur.description]
    return [dict(zip(cols, r)) for r in cur.fetchall()]


def db_has_table(db, name):
    return bool(db.execute("select 1 from sqlite_master where type='table' and name=?", (name,)).fetchone())


def db_write_table(db, table, rows, fields):
    db.execute(f"DROP TABLE IF EXISTS {table}")
    cols = ", ".join(f'"{f}"' for f in fields)
    db.execute(f"CREATE TABLE {table} ({cols})")
    db.executemany(
        f"INSERT INTO {table} VALUES ({','.join('?' * len(fields))})",
        [[r.get(f, "") for f in fields] for r in rows],
    )


def file_sig(p):
    st = os.stat(p)
    return f"{Path(p).name}:{st.st_size}:{int(st.st_mtime)}"


def repeat_context(fa, chrom, pos, ref, alt):
    if len(ref) == len(alt):
        return ""
    seq = fa.fetch(chrom, pos + 1, pos + 40)
    if not seq:
        return ""
    run_len = len(seq) - len(seq.lstrip(seq[0]))
    if run_len >= 6:
        return "HOMOPOLYMER"
    for k in (2, 3, 4):
        unit, n = seq[:k], 1
        while seq[n * k:(n + 1) * k] == unit:
            n += 1
        if n >= 4:
            return "TANDEM_REPEAT"
    return ""


def vcf_name(chrom, pos, ref, alt):
    return f"{chrom}-{pos}-{ref}-{alt}"


def genomic_hgvs(chrom, pos, ref, alt):
    acc = D.NC_ACCESSION.get(chrom)
    if acc and len(ref) == 1 and len(alt) == 1:
        return f"{acc}:g.{pos}{ref}>{alt}"
    return f"GRCh38 {vcf_name(chrom, pos, ref, alt)}"


class TxIndex:
    """Maps positions onto MANE exons and coding splice-junction usage counts."""

    def __init__(self, tx_path, junctions_path=None):
        self.mane = {}
        for r in read_tsv(tx_path):
            if r["mane"] == "yes" and r["symbol"]:
                self.mane[r["symbol"]] = sorted(tuple(map(int, x.split("-"))) for x in r["exons"].split(",") if x)
        self.edges = {}
        if junctions_path and Path(junctions_path).exists():
            with gzip.open(junctions_path, "rt") as f:
                next(f)
                for line in f:
                    g, c, e, sd, n, nt = line.rstrip("\n").split("\t")
                    self.edges.setdefault(g, []).append((int(e), sd, int(n), int(nt)))

    def view(self, gene, pos, splice=False, end=None):
        end = end or pos
        ex = self.mane.get(gene)
        if not ex:
            where = "no MANE transcript"
        elif any(s <= pos <= e for s, e in ex):
            where = "MANE: exon"
        elif not (ex[0][0] <= pos <= ex[-1][1]):
            where = "MANE: outside the transcript"
        else:
            d = min(min(abs(pos - e), abs(s - pos)) for s, e in ex)
            where = "MANE: canonical splice site" if d <= 2 else f"MANE: intron, {d} bp from an exon"
        if not splice or gene not in self.edges:
            return where
        hits = [
            (n, nt) for e, sd, n, nt in self.edges[gene]
            if (sd == "L" and pos <= e + 2 and end >= e + 1) or (sd == "R" and pos <= e - 1 and end >= e - 2)
        ]
        if not hits:
            return f"{where}; no coding transcript has an exon edge here"
        n, nt = max(hits)
        return f"{where}; edge used by {n} of {nt} coding transcripts"
