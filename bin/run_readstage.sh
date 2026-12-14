#!/usr/bin/env bash
# run_readstage.sh — run Stage 4 bait-and-align read stage on paired WGS FASTQs (no whole-genome CRAM kept).
# Usage:
#   bash bin/run_readstage.sh [--r1 R1.fastq.gz --r2 R2.fastq.gz] [--gvcf sample.gvcf.gz] \
#       [--sex XY|XX] [--resume DIR] [--only cyp2d6,gba,hba,str,hla,exon] [--share-pgx]
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-$(command -v python3)}"
cd "$ROOT"
eval "$("$PY" -m carrier.paths --sh)"

REFD="$CARRYSCAN_READSTAGE_DATA"
ENV="$CARRYSCAN_READSTAGE_ENV"
REF="$CARRYSCAN_FASTA"
IDX="$REFD/bwa/$(basename "$REF")"
BAIT_BIN="$CARRYSCAN_CACHE/bait"

R1_ARG=""; R2_ARG=""; GVCF_ARG=""
SEX="XY"; RUN=""; ONLY="cyp2d6,gba,hba,str,hla,exon"; REPORT_ARGS=()

while [ $# -gt 0 ]; do
  case "$1" in
    --r1) R1_ARG="$2"; shift 2 ;;
    --r2) R2_ARG="$2"; shift 2 ;;
    --gvcf) GVCF_ARG="$2"; shift 2 ;;
    --sex) SEX="$2"; shift 2 ;;
    --resume) RUN="$2"; shift 2 ;;
    --only) ONLY="$2"; shift 2 ;;
    --share-pgx) REPORT_ARGS+=(--share-pgx); shift ;;
    --live-api) REPORT_ARGS+=(--live-api); shift ;;
    --no-net) REPORT_ARGS+=(--no-net); shift ;;
    -h|--help)
      echo "Usage: bash bin/run_readstage.sh [--r1 FILE --r2 FILE] [--gvcf FILE] [--sex XY|XX] [--resume DIR] [--only LIST] [--share-pgx] [--live-api]"
      exit 0 ;;
    *) echo "Unknown option: $1"; exit 1 ;;
  esac
done

fail_tail() {
  echo "---- last lines of $1 (positions and sequences masked) ----"
  tail -n 25 "$1" | sed -E 's/[ACGTNacgtn]{8,}/<seq>/g; s/([^A-Za-z_0-9.])[0-9]{5,}/\1<n>/g'
}

for f in "$ENV/bin/bwa" "$ENV/bin/samtools" "$ENV/bin/python" "$BAIT_BIN" "$REFD/bait.kset" "$IDX.sa"; do
  [ -e "$f" ] || { echo "ERROR: missing $f — run bin/setup_readstage.sh first"; exit 1; }
done

R1="${R1_ARG:-$CARRYSCAN_FASTQ_R1}"
R2="${R2_ARG:-$CARRYSCAN_FASTQ_R2}"
GVCF="${GVCF_ARG:-$CARRYSCAN_GVCF}"
[ -n "$R1" ] && [ -s "$R1" ] && [ -n "$R2" ] && [ -s "$R2" ] || { echo "ERROR: R1/R2 FASTQs not found. Pass --r1 and --r2."; exit 1; }

mkdir -p "$CARRYSCAN_LOCAL" "$CARRYSCAN_SHARE"
FREE_GB="$(df -Pk "$CARRYSCAN_LOCAL" | awk 'NR==2 {printf "%d", $4 / 1048576}')"
[ "$FREE_GB" -ge 20 ] || { echo "ERROR: only ${FREE_GB} GB free; a run needs ~20 GB"; exit 1; }

if [[ "$R1" == *.gz ]]; then
  FIRST="$(set +o pipefail; gzip -dc "$R1" 2>/dev/null | head -2 | tail -1 | wc -c | tr -d ' ')"
else
  FIRST="$(set +o pipefail; head -2 "$R1" 2>/dev/null | tail -1 | wc -c | tr -d ' ')"
fi
[ "${FIRST:-0}" -gt 50 ] || { echo "ERROR: $R1 does not look like a FASTQ"; exit 1; }

NT="$(sysctl -n hw.ncpu 2>/dev/null || nproc 2>/dev/null || echo 4)"
STAMP="$(date +%Y-%m-%d_%H%M)"
[ -n "$RUN" ] || RUN="$CARRYSCAN_LOCAL/readstage_$STAMP"
mkdir -p "$RUN"
START=$(date +%s)
echo "Local run folder: $RUN"

if [ ! -s "$RUN/bait.done" ]; then
  echo "== 1/4 baiting FASTQs (single pass, $NT threads)"
  PATH="$ENV/bin:$PATH" "$BAIT_BIN" grab "$REFD/bait.kset" "$R1" "$R2" "$RUN/bait" "$NT" \
    2> "$RUN/bait.log" > "$RUN/bait.done" || { fail_tail "$RUN/bait.log"; rm -f "$RUN/bait.done"; exit 1; }
  cat "$RUN/bait.done"
fi

if [ ! -s "$RUN/readstage.bam.bai" ]; then
  echo "== 2/4 aligning baited pairs with bwa mem ($NT threads)"
  set -o pipefail
  ( "$ENV/bin/bwa" mem -t "$NT" -K 10000000 -R '@RG\tID:rs\tSM:SAMPLE' "$IDX" \
        "$RUN/bait_R1.fastq.gz" "$RUN/bait_R2.fastq.gz" 2> "$RUN/bwa.log" \
      | "$ENV/bin/samtools" fixmate -m -u - - \
      | "$ENV/bin/samtools" sort -@ 2 -m 768M -T "$RUN/sorttmp" -u - \
      | "$ENV/bin/samtools" markdup -@ 4 - "$RUN/readstage.bam" 2> "$RUN/markdup.log" ) \
    || { fail_tail "$RUN/bwa.log"; fail_tail "$RUN/markdup.log"; rm -f "$RUN/readstage.bam"; exit 1; }
  "$ENV/bin/samtools" index "$RUN/readstage.bam"
  "$ENV/bin/samtools" flagstat "$RUN/readstage.bam" > "$RUN/flagstat.txt"
fi

echo "== 3/4 callers: $ONLY (sex=$SEX)"
GVCF_OPT=()
[ -n "$GVCF" ] && [ -s "$GVCF" ] && GVCF_OPT=(--gvcf "$GVCF")
PATH="$ENV/bin:$PATH" "$ENV/bin/python" "$ROOT/carrier/readstage/call.py" \
  --run "$RUN" --bam "$RUN/readstage.bam" \
  --r1 "$RUN/bait_R1.fastq.gz" --r2 "$RUN/bait_R2.fastq.gz" \
  --ref "$IDX" --refdata "$REFD" "${GVCF_OPT[@]}" \
  --sex "$SEX" --threads "$NT" --only "$ONLY" || { fail_tail "$RUN/callers.log"; exit 1; }

echo "== 4/4 report"
"$ENV/bin/python" "$ROOT/carrier/readstage/report.py" \
  --run "$RUN" --share "$CARRYSCAN_SHARE" --local "$CARRYSCAN_LOCAL" "${REPORT_ARGS[@]}"
echo "Finished in $(( ($(date +%s) - START) / 60 )) min"
