#!/usr/bin/env bash
# setup.sh — one-time public reference setup for Carrier Scan.
#   Downloads GRCh38 no-alt, ClinVar, GenCC, Ensembl GFF3 (and AlphaMissense/REVEL if
#   stage-3 tables are present), verifies published MD5 checksums, runs stage 1, and
#   executes the unit + synthetic test suite. Touches no personal genome files.
# Re-run with --refresh to pull newer ClinVar, GenCC, and Ensembl releases.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-$(command -v python3)}"
eval "$("$PY" -m carrier.paths --sh)"

REFRESH=0
[ "${1:-}" = "--refresh" ] && REFRESH=1

mkdir -p "$CARRYSCAN_DOWNLOADS" "$CARRYSCAN_BUILD"
LOG="$CARRYSCAN_REF/setup_log_$(date +%F_%H%M).txt"
exec > >(tee -a "$LOG") 2>&1

TODAY="$(date +%F)"
VERS="$CARRYSCAN_DOWNLOADS/versions.tsv"
[ -f "$VERS" ] || printf 'file\tsource\tdownloaded\tbytes\tmd5\n' > "$VERS"

md5of() {
  if command -v md5 >/dev/null 2>&1; then
    md5 -q "$1"
  else
    md5sum "$1" | cut -d' ' -f1
  fi
}

fetch() {
  local url="$1" out="$2"
  if [ -s "$CARRYSCAN_DOWNLOADS/$out" ]; then echo "  have $out"; return 0; fi
  echo "  downloading $out"
  local i ok=0
  for i in 1 2 3 4 5 6 7 8; do
    if curl -fsSL --retry 5 --retry-delay 15 -C - -o "$CARRYSCAN_DOWNLOADS/$out.part" "$url"; then
      ok=1; break
    fi
    echo "  transfer interrupted (attempt $i of 8); resuming in 15 s"
    sleep 15
  done
  [ "$ok" = 1 ] || { echo "ERROR: could not finish downloading $out; rerun setup to resume"; exit 1; }
  mv "$CARRYSCAN_DOWNLOADS/$out.part" "$CARRYSCAN_DOWNLOADS/$out"
  printf '%s\t%s\t%s\t%s\t%s\n' "$out" "$url" "$TODAY" "$(wc -c < "$CARRYSCAN_DOWNLOADS/$out" | tr -d ' ')" "$(md5of "$CARRYSCAN_DOWNLOADS/$out")" >> "$VERS"
}

want_md5() {
  local file="$1" expect="$2" got
  got="$(md5of "$CARRYSCAN_DOWNLOADS/$file")"
  if [ "$got" != "$expect" ]; then
    echo "ERROR: checksum mismatch for $file (got $got, expected $expect). Delete it and re-run."
    exit 1
  fi
  echo "  checksum OK: $file"
}

echo "== checking CLI tools"
for t in bcftools samtools bgzip tabix; do
  if ! command -v "$t" >/dev/null 2>&1; then
    echo "ERROR: $t not found in PATH. Install via Homebrew (brew install bcftools samtools htslib) or your package manager."
    exit 1
  fi
done
BV="$(bcftools --version | head -1 | awk '{print $2}')"
echo "  bcftools $BV, $(samtools --version | head -1), python $("$PY" -c 'import sys; print(sys.version.split()[0])')"
case "$BV" in 1.1[0-7]*|1.[0-9]) echo "ERROR: bcftools 1.18+ required"; exit 1;; esac

echo "== ClinVar (GRCh38 VCF + variant summary)"
CVURL=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38
CV="$(curl -fsL "$CVURL/" | grep -oE 'clinvar_[0-9]{8}\.vcf\.gz' | sort -u | tail -1)"
[ -n "$CV" ] || { echo "ERROR: could not list ClinVar releases"; exit 1; }
if [ "$REFRESH" = 1 ] || [ -z "$(ls "$CARRYSCAN_DOWNLOADS"/clinvar_2*.vcf.gz 2>/dev/null)" ]; then
  fetch "$CVURL/$CV" "$CV"
  fetch "$CVURL/$CV.tbi" "$CV.tbi"
  want_md5 "$CV" "$(curl -fsL "$CVURL/$CV.md5" | awk '{print $1}')"
fi
VS="variant_summary_$TODAY.txt.gz"
if [ "$REFRESH" = 1 ] || [ -z "$(ls "$CARRYSCAN_DOWNLOADS"/variant_summary_*.txt.gz 2>/dev/null)" ]; then
  VSURL=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
  fetch "$VSURL" "$VS"
  want_md5 "$VS" "$(curl -fsL "$VSURL.md5" | awk '{print $1}')"
fi

echo "== GenCC gene-disease submissions"
if [ "$REFRESH" = 1 ] || [ -z "$(ls "$CARRYSCAN_DOWNLOADS"/gencc_submissions_*.tsv 2>/dev/null)" ]; then
  fetch "https://thegencc.org/download/action/submissions-export-tsv" "gencc_submissions_$TODAY.tsv"
  head -c 5 "$CARRYSCAN_DOWNLOADS/gencc_submissions_$TODAY.tsv" | grep -q '^uuid' || { echo "ERROR: unexpected GenCC TSV header"; exit 1; }
fi

echo "== Ensembl gene annotation (GFF3)"
if [ "$REFRESH" = 1 ] || [ -z "$(ls "$CARRYSCAN_DOWNLOADS"/Homo_sapiens.GRCh38.*.gff3.gz 2>/dev/null)" ]; then
  EURL=https://ftp.ensembl.org/pub/current_gff3/homo_sapiens
  GFF="$(curl -fsL "$EURL/" | grep -oE 'Homo_sapiens\.GRCh38\.[0-9]+\.gff3\.gz' | sort -u | head -1)"
  [ -n "$GFF" ] || { echo "ERROR: could not list Ensembl GFF3"; exit 1; }
  fetch "$EURL/$GFF" "$GFF"
  gzip -t "$CARRYSCAN_DOWNLOADS/$GFF" && echo "  gzip integrity OK: $GFF"
fi

echo "== GRCh38 no-alt analysis set"
if [ ! -s "$CARRYSCAN_FASTA.fai" ]; then
  NURL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids
  FZ=GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
  fetch "$NURL/$FZ" "$FZ"
  want_md5 "$FZ" "$(curl -fsL "$NURL/md5checksums.txt" | awk -v f="./$FZ" '$2==f {print $1}')"
  echo "  unpacking (3.1 GB)"
  gunzip -c "$CARRYSCAN_DOWNLOADS/$FZ" > "$CARRYSCAN_FASTA.part" && mv "$CARRYSCAN_FASTA.part" "$CARRYSCAN_FASTA"
  samtools faidx "$CARRYSCAN_FASTA"
  rm -f "$CARRYSCAN_DOWNLOADS/$FZ"
fi
echo "  reference ready: $(cut -f1 "$CARRYSCAN_FASTA.fai" | grep -cE '^chr([0-9]+|X|Y|M)$') primary contigs"

echo "== stage 1: gene universe"
cd "$ROOT"
"$PY" -m carrier.stage1_genes

echo "== stage 3 reference data (optional; requires prebuilt gnomAD table in data/refdata/stage3/)"
S3OK=1
for f in stage3_regions.tsv stage3_gnomad.tsv.gz stage3_gnomad.tsv.gz.tbi gene_carrier_freq.tsv stage3_info.json; do
  [ -s "$CARRYSCAN_STAGE3/$f" ] || { echo "  missing $f (build via build_tools/stage3/ to enable stage 3)"; S3OK=0; }
done
if [ "$S3OK" = 1 ]; then
  fetch "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz" "AlphaMissense_hg38.tsv.gz"
  want_md5 "AlphaMissense_hg38.tsv.gz" "9fd167735f16a1b87da6eb3e4c25fcb5"
  fetch "https://zenodo.org/api/records/7072866/files/revel-v1.3_all_chromosomes.zip/content" "revel-v1.3_all_chromosomes.zip"
  want_md5 "revel-v1.3_all_chromosomes.zip" "3ea2bc33e6b5455fc7e9899da863b5fe"
  "$PY" -m carrier.stage3_prepare
fi

echo "== tests (unit + synthetic gVCF; no personal data read)"
"$PY" "$ROOT/tests/run_tests.py" --unit --synthetic --tables

echo
echo "Setup finished. Disk used by data/refdata: $(du -sh "$CARRYSCAN_REF" | cut -f1)"
echo "Log: $LOG"
