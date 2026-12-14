#!/usr/bin/env bash
# run_scan.sh — run Carrier Scan on a GRCh38 gVCF (stages 1 -> 2 -> 3 -> QC checks -> report).
# Usage:
#   bash bin/run_scan.sh --gvcf /path/to/sample.gvcf.gz [--sex XY|XX] [--threads 4] [--panel kidney_stone] [--live-freq]
#   (or place one *.gvcf.gz in input/ or export CARRYSCAN_GVCF)
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-$(command -v python3)}"
cd "$ROOT"
eval "$("$PY" -m carrier.paths --sh)"

GVCF_ARG=""
SEX="XY"
THREADS=4
PANEL_ARGS=()
STAGE3_ARGS=()

while [ $# -gt 0 ]; do
  case "$1" in
    --gvcf) GVCF_ARG="$2"; shift 2 ;;
    --sex) SEX="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --panel) PANEL_ARGS+=(--panel "$2"); shift 2 ;;
    --live-freq) STAGE3_ARGS+=(--live-freq); shift ;;
    -h|--help)
      echo "Usage: bash bin/run_scan.sh [--gvcf FILE] [--sex XY|XX] [--threads N] [--panel NAME] [--live-freq]"
      exit 0
      ;;
    *) echo "Unknown option: $1"; exit 1 ;;
  esac
done

GVCF="${GVCF_ARG:-$CARRYSCAN_GVCF}"
[ -s "$CARRYSCAN_FASTA.fai" ] || { echo "ERROR: Reference FASTA missing. Run bin/setup.sh first."; exit 1; }
[ -n "$GVCF" ] && [ -s "$GVCF" ] || { echo "ERROR: gVCF not found. Pass --gvcf FILE or set CARRYSCAN_GVCF."; exit 1; }
[ -s "$CARRYSCAN_BUILD/build_info.json" ] || "$PY" -m carrier.stage1_genes

STAMP="$(date +%Y-%m-%d_%H%M)"
RUN="$CARRYSCAN_LOCAL/carrier_$STAMP"
mkdir -p "$RUN"
START=$(date +%s)

"$PY" -m carrier.stage2_small --run "$RUN" --gvcf "$GVCF" --sex "$SEX" --threads "$THREADS" 2>&1 | tee "$RUN/log.txt"

if [ -s "$CARRYSCAN_STAGE3/revel_disease_cds.tsv.gz.tbi" ] && [ -s "$CARRYSCAN_STAGE3/stage3_gnomad.tsv.gz.tbi" ]; then
  "$PY" -m carrier.stage3_predicted --run "$RUN" "${STAGE3_ARGS[@]}" 2>&1 | tee -a "$RUN/log.txt"
else
  echo "== stage 3 skipped: reference tables not prepared (see build_tools/stage3/README.md)"
fi

echo "== run QC checks"
"$PY" "$ROOT/tests/run_tests.py" --run "$RUN" 2>&1 | tee "$RUN/tests.txt" || true

"$PY" -m carrier.report --run "$RUN" "${PANEL_ARGS[@]}" 2>&1 | tee -a "$RUN/log.txt"

echo
echo "Finished in $(( ($(date +%s) - START) / 60 )) min"
echo "Local run folder:  $RUN"
echo "Share-safe QC log: $CARRYSCAN_SHARE/carrier_qc_$STAMP.share.txt"
