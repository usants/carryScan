#!/usr/bin/env bash
# setup_readstage.sh — one-time setup for Stage 4 (FASTQ bait-and-align read stage). Resumable.
#   1. Creates an isolated micromamba environment (.readstage-env) with bwa, samtools,
#      ExpansionHunter 5.0.0, T1K, pigz, pysam/numpy/scipy/statsmodels, Cyrius 1.1.1, Gauchian 1.0.2
#   2. Builds a bwa index of GRCh38 no-alt (reuses FASTA downloaded by bin/setup.sh)
#   3. Downloads the IPD-IMGT/HLA T1K reference and NCBI MANE GTF (if missing)
#   4. Compiles bait.c and builds bait.kset + MANE exon capturability table
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-$(command -v python3)}"
cd "$ROOT"
eval "$("$PY" -m carrier.paths --sh)"

REFD="$CARRYSCAN_READSTAGE_DATA"
PKGDATA="$CARRYSCAN_READSTAGE_PKG_DATA"
ENV="$CARRYSCAN_READSTAGE_ENV"
REF="$CARRYSCAN_FASTA"
mkdir -p "$REFD" "$CARRYSCAN_CACHE"

LOG="$REFD/setup_log_$(date +%F_%H%M).txt"
exec > >(tee -a "$LOG") 2>&1
step() { echo; echo "== $*"; }

[ -s "$REF" ] && [ -s "$REF.fai" ] || { echo "ERROR: GRCh38 FASTA not found at $REF (run bin/setup.sh first)"; exit 1; }
FREE_GB="$(df -Pk "$REFD" | awk 'NR==2 {printf "%d", $4 / 1048576}')"
echo "free disk: ${FREE_GB} GB (setup needs ~12 GB; each run ~15-20 GB)"
[ "$FREE_GB" -ge 15 ] || { echo "ERROR: not enough free disk space."; exit 1; }

step "1/4 micromamba environment"
MM="$(command -v micromamba || true)"
[ -n "$MM" ] || { echo "ERROR: micromamba not found. Install micromamba (https://mamba.readthedocs.io/) first."; exit 1; }
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$ROOT/.mamba}"
if [ ! -x "$ENV/bin/cyrius" ]; then
  "$MM" create -y -p "$ENV" -c conda-forge -c bioconda \
    python=3.11 pysam numpy scipy statsmodels bwa samtools expansionhunter=5.0.0 t1k pigz pip
  "$ENV/bin/pip" install --quiet cyrius==1.1.1 gauchian==1.0.2
fi
for t in bwa samtools ExpansionHunter run-t1k t1k-build.pl cyrius gauchian pigz; do
  [ -x "$ENV/bin/$t" ] || { echo "ERROR: missing $t in $ENV"; exit 1; }
done
"$ENV/bin/python" -c "import pysam, numpy, statsmodels, cyrius, gauchian; print('python packages OK')"

step "2/4 bwa index of $(basename "$REF")"
mkdir -p "$REFD/bwa"
IDX="$REFD/bwa/$(basename "$REF")"
[ -e "$IDX" ] || ln -s "$REF" "$IDX"
[ -e "$IDX.fai" ] || ln -s "$REF.fai" "$IDX.fai"
if [ ! -s "$IDX.sa" ] || [ -e "$REFD/bwa/.building" ]; then
  touch "$REFD/bwa/.building"
  echo "building bwa index (~1 hour, ~5 GB RAM)..."
  if command -v caffeinate >/dev/null 2>&1; then
    caffeinate -i "$ENV/bin/bwa" index "$IDX"
  else
    "$ENV/bin/bwa" index "$IDX"
  fi
  rm -f "$REFD/bwa/.building"
fi

step "3/4 T1K HLA reference (IPD-IMGT/HLA) + MANE GTF"
if [ ! -s "$REFD/t1k/hlaidx_dna_seq.fa" ]; then
  mkdir -p "$REFD/t1k"
  (
    cd "$REFD/t1k"
    PATH="$ENV/bin:$PATH" "$ENV/bin/t1k-build.pl" -o hlaidx --download IPD-IMGT/HLA
    mv hlaidx/hlaidx_dna_seq.fa hlaidx/hlaidx_rna_seq.fa .
    rm -rf hlaidx
  )
fi
grep -c '^>' "$REFD/t1k/hlaidx_dna_seq.fa" | xargs echo "HLA allele sequences:"

MANE_GTF="$(ls "$REFD"/MANE.GRCh38.*.ensembl_genomic.gtf.gz 2>/dev/null | sort -V | tail -1 || true)"
if [ -z "$MANE_GTF" ]; then
  MURL="https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current"
  MF="$(curl -fsL "$MURL/" | grep -oE 'MANE\.GRCh38\.v[0-9.]+\.ensembl_genomic\.gtf\.gz' | sort -u | tail -1)"
  [ -n "$MF" ] || { echo "ERROR: could not locate MANE GTF at $MURL"; exit 1; }
  echo "  downloading $MF"
  curl -fsSL --retry 5 --retry-delay 10 -o "$REFD/$MF.part" "$MURL/$MF"
  mv "$REFD/$MF.part" "$REFD/$MF"
  MANE_GTF="$REFD/$MF"
fi
echo "  MANE GTF: $(basename "$MANE_GTF")"

step "4/4 compile bait and build bait.kset"
BAIT_BIN="$CARRYSCAN_CACHE/bait"
cc -O3 -o "$BAIT_BIN" "$ROOT/carrier/readstage/bait.c"
if [ ! -s "$REFD/bait.kset" ]; then
  PATH="$ENV/bin:$PATH" "$ENV/bin/python" "$ROOT/carrier/readstage/targets.py" \
    --ref "$REF" \
    --strchive "$PKGDATA/str_catalog.json" \
    --mane "$MANE_GTF" \
    --hla "$REFD/t1k/hlaidx_dna_seq.fa" \
    --out "$REFD" \
    --bait "$BAIT_BIN"
fi
"$BAIT_BIN" stats "$REFD/bait.kset"

echo
echo "Stage 4 setup finished. Run: bash bin/run_readstage.sh --r1 R1.fastq.gz --r2 R2.fastq.gz --gvcf sample.gvcf.gz"
