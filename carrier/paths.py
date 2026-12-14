"""Central path and tool resolution for Carrier Scan.

All paths default to locations inside the repository root and can be overridden
via environment variables:
  CARRYSCAN_DATA           reference data root (default: <repo>/data)
  CARRYSCAN_STAGE3         stage-3 tables dir  (default: <data>/refdata/stage3)
  CARRYSCAN_OUT            outputs root        (default: <repo>/results)
  CARRYSCAN_CACHE          variant cache dir   (default: <out>/local/cache)
  CARRYSCAN_INPUT          input genome dir    (default: <repo>/input)
  CARRYSCAN_GVCF           explicit input gVCF path
  CARRYSCAN_FASTQ_R1       explicit input R1 FASTQ path
  CARRYSCAN_FASTQ_R2       explicit input R2 FASTQ path
  CARRYSCAN_SPLICEAI_VENV  local SpliceAI venv (default: <repo>/.venv-spliceai)

Run `python3 -m carrier.paths --sh` to emit shell exports.
"""
import os
import shlex
import shutil
import sys
from pathlib import Path

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parent

DATA_DIR = Path(os.environ.get("CARRYSCAN_DATA", REPO_ROOT / "data")).expanduser()
REF_DIR = DATA_DIR / "refdata"
DOWNLOADS = REF_DIR / "downloads"
BUILD = REF_DIR / "build"
STAGE3 = Path(os.environ.get("CARRYSCAN_STAGE3", REF_DIR / "stage3")).expanduser()
READSTAGE_REF = Path(os.environ.get("CARRYSCAN_READSTAGE_DATA", REF_DIR / "readstage")).expanduser()
READSTAGE_DATA = PKG_DIR / "readstage" / "data"
PARALOG_DATA = PKG_DIR / "paralogs"

RESULTS_DIR = Path(os.environ.get("CARRYSCAN_OUT", REPO_ROOT / "results")).expanduser()
LOCAL = RESULTS_DIR / "local"
SHARE = RESULTS_DIR / "share"
CACHE = Path(os.environ.get("CARRYSCAN_CACHE", LOCAL / "cache")).expanduser()

INPUT_DIR = Path(os.environ.get("CARRYSCAN_INPUT", REPO_ROOT / "input")).expanduser()
SPLICEAI_VENV = Path(os.environ.get("CARRYSCAN_SPLICEAI_VENV", REPO_ROOT / ".venv-spliceai")).expanduser()
READSTAGE_ENV = Path(os.environ.get("CARRYSCAN_READSTAGE_ENV", REPO_ROOT / ".readstage-env")).expanduser()

FASTA = DOWNLOADS / "GRCh38_no_alt_analysis_set.fna"
GFF_FILTERED = BUILD / "canonical_transcripts.gff3.gz"


def find_gvcf(explicit=None):
    if explicit:
        return Path(explicit).expanduser()
    env = os.environ.get("CARRYSCAN_GVCF")
    if env:
        return Path(env).expanduser()
    if INPUT_DIR.is_dir():
        hits = sorted(
            p for p in INPUT_DIR.iterdir()
            if p.is_file() and p.name.endswith((".gvcf.gz", ".g.vcf.gz"))
        )
        if len(hits) == 1:
            return hits[0]
    return None


def find_fastqs(r1=None, r2=None):
    if r1 and r2:
        return Path(r1).expanduser(), Path(r2).expanduser()
    e1, e2 = os.environ.get("CARRYSCAN_FASTQ_R1"), os.environ.get("CARRYSCAN_FASTQ_R2")
    if e1 and e2:
        return Path(e1).expanduser(), Path(e2).expanduser()
    if INPUT_DIR.is_dir():
        fq = sorted(
            p for p in INPUT_DIR.iterdir()
            if p.is_file() and p.name.endswith((".fastq.gz", ".fq.gz", ".fastq", ".fq"))
        )
        a = [p for p in fq if any(t in p.name for t in ("_R1", ".R1", "R1_", "_1.f", "_1.fq"))]
        b = [p for p in fq if any(t in p.name for t in ("_R2", ".R2", "R2_", "_2.f", "_2.fq"))]
        if len(a) == 1 and len(b) == 1:
            return a[0], b[0]
    return None, None


def tool(name):
    found = shutil.which(name)
    if found:
        return found
    for cand in (f"/opt/homebrew/bin/{name}", f"/usr/local/bin/{name}"):
        if os.access(cand, os.X_OK):
            return cand
    sys.exit(f"ERROR: {name} not found. Install it or run bin/setup.sh first.")


def newest(pattern, folder):
    folder = Path(folder)
    if not folder.is_dir():
        return None
    hits = sorted(folder.glob(pattern), key=lambda p: p.stat().st_mtime)
    return hits[-1] if hits else None


def newest_run(local_dir=None):
    base = Path(local_dir) if local_dir else LOCAL
    if not base.is_dir():
        return None
    runs = sorted(
        (p for p in base.glob("carrier_2*") if (p / "carrier.sqlite").exists()),
        key=lambda p: p.stat().st_mtime,
    )
    return runs[-1] if runs else None


if __name__ == "__main__" and "--sh" in sys.argv:
    gvcf = find_gvcf()
    r1, r2 = find_fastqs()
    pairs = {
        "CARRYSCAN_ROOT": REPO_ROOT,
        "CARRYSCAN_DATA": DATA_DIR,
        "CARRYSCAN_REF": REF_DIR,
        "CARRYSCAN_DOWNLOADS": DOWNLOADS,
        "CARRYSCAN_BUILD": BUILD,
        "CARRYSCAN_STAGE3": STAGE3,
        "CARRYSCAN_READSTAGE_DATA": READSTAGE_REF,
        "CARRYSCAN_READSTAGE_PKG_DATA": READSTAGE_DATA,
        "CARRYSCAN_READSTAGE_ENV": READSTAGE_ENV,
        "CARRYSCAN_OUT": RESULTS_DIR,
        "CARRYSCAN_LOCAL": LOCAL,
        "CARRYSCAN_SHARE": SHARE,
        "CARRYSCAN_CACHE": CACHE,
        "CARRYSCAN_INPUT": INPUT_DIR,
        "CARRYSCAN_FASTA": FASTA,
        "CARRYSCAN_GVCF": gvcf or "",
        "CARRYSCAN_FASTQ_R1": r1 or "",
        "CARRYSCAN_FASTQ_R2": r2 or "",
        "CARRYSCAN_SPLICEAI_VENV": SPLICEAI_VENV,
    }
    for k, v in pairs.items():
        print(f"export {k}={shlex.quote(str(v))}")
