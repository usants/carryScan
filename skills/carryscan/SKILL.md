---
name: carryscan
description: Run and interpret Carrier Scan — a local-first 30x WGS carrier screening pipeline across ~5,100 disease genes (gVCF Stages 1-3, alignment-free FASTQ paralog callers, Stage 4 bait-and-align, pseudonymized digests, read QC, and partner/donor offspring risk modeling). Use when the user asks to screen a GRCh38 gVCF or WGS FASTQs locally, check coding callability, inspect paralogs or repeat expansions, generate a clinic request or share-safe digest, or compute joint carrier risk with a partner/donor report.
---

# Carrier Scan Skill

Operate Carrier Scan locally with zero cloud upload and strict privacy hygiene.

## Privacy & Clinical Guardrails

- **Local-only personal data:** Never upload, web-search, or commit anything from `input/` or `results/local/` (raw gVCFs, FASTQs, `report.txt`, `calls.csv`, `carrier.sqlite`, `*_digest_key_*.md`, `*.local.md`, `*_match_*`).
- **Prefer pseudonymized digests when reasoning aloud or sharing:** Use `python3 -m carrier digest` (`results/share/carrier_digest_<stamp>.md`, IDs `K1`/`P1`/`M1`/`S1` only) unless the user explicitly asks you to inspect their local report directly on-machine.
- **Offline by default:** Do not pass `--live-freq` or `--live-api` unless the user explicitly opts in.
- **Research-grade only:** Always note that findings require CLIA lab confirmation before clinical or reproductive decisions.

## Step 1: Check Environment First

Always start by checking tools, reference tables, and detected inputs:

```bash
python3 -m carrier doctor
```

- If core tools (`bcftools >= 1.18`, `samtools`, `bgzip`, `tabix`, `cc`) are missing on macOS: `brew install bcftools samtools htslib pigz micromamba`.
- If `GRCh38 FASTA` or `Stage 1 universe` is `not set`: run `python3 -m carrier setup` (public reference download + Stage 1 build + tests).
- If `Stage 3 tables` are `not set`: Stage 2 still runs cleanly; point the user to `build_tools/stage3/README.md` if they want calibrated missense/SpliceAI/gnomAD scoring.

## Step 2: Run the Requested Workflow

### Full gVCF carrier scan (Stages 1–3 + report)
```bash
python3 -m carrier scan --gvcf /path/to/sample.gvcf.gz --sex XY
```
Optional flags: `--sex XX`, `--threads 8`, `--panel kidney_stone`, `--live-freq`.

Outputs:
- Local full results: `results/local/carrier_<stamp>/` (`report.txt`, `calls.csv`, `calls_predicted.csv`, `founder_sites.csv`, `gene_callability.csv`, `clinic_request.txt/.csv`, `carrier.sqlite`)
- Share-safe QC: `results/share/carrier_qc_<stamp>.share.txt`

### Pseudonymized digest & read-level gVCF QC
```bash
python3 -m carrier digest
python3 -m carrier readcheck --gvcf /path/to/sample.gvcf.gz
```
Use `readcheck` to inspect `F1R2`/`F2R1` orientation and strand bias on low-fraction or review-flagged calls before treating them as germline.

### Partner / donor joint offspring risk
1. Generate a partner template pre-populated with proband findings, standing loci (`SMN1`, `HBA1/HBA2`, `FMR1`, `HBB`, `CFTR`), and X-linked panel genes:
   ```bash
   python3 -m carrier partner --template --label partnerA
   ```
2. Fill in the partner's clinical screening results (`negative`, `carrier`, `vus`, `method`, `detection_rate`, `lab_residual_risk`) and score joint offspring risk:
   ```bash
   python3 -m carrier partner \
     --partner results/local/partner_match/partnerA_template_<stamp>.csv \
     --label partnerA \
     --partner-pop nfe \
     --embryo-sex all
   ```
   Pass `--panel-genes FILE` if you have a plain gene list of every gene tested negative on the partner's panel, and `--embryo-sex XY|XX` when modeling sex-specific X-linked risk.

### Hard paralogs & Stage 4 (raw paired FASTQs, no whole-genome BAM needed)
- **Fast alignment-free paralogs (`SMN1`/`SMN2`, `CYP21A2`/`CYP21A1P` + V281L phasing):**
  ```bash
  python3 -m carrier paralogs cn --r1 R1.fastq.gz --r2 R2.fastq.gz
  python3 -m carrier paralogs cyp21a2 --r1 R1.fastq.gz --r2 R2.fastq.gz
  ```
- **Stage 4 bait-and-align (`CYP2D6`, `GBA1`, `HBA1`/`HBA2`, 82 repeat loci, `HLA`, MANE exon CNV):**
  ```bash
  bash bin/setup_readstage.sh   # one-time
  python3 -m carrier readstage --r1 R1.fastq.gz --r2 R2.fastq.gz --gvcf sample.gvcf.gz --sex XY
  ```

### Local SpliceAI scoring (for class `4u_splice_unscored` variants)
```bash
python3 -m carrier spliceai --install   # one-time isolated uv venv
python3 -m carrier spliceai
```

### Targeted `MT-RNR1` & `FUT2` panel
```bash
python3 -m carrier panel --gvcf /path/to/sample.gvcf.gz
```

## Troubleshooting

- **Contig mismatch (`1` vs `chr1`):** Carrier Scan expects GRCh38 `chr`-prefixed contigs (`chr1`..`chr22`, `chrX`, `chrY`, `chrM`). Rename contigs with `bcftools annotate --rename-chrs` before running.
- **Blind spots on gVCF alone:** Remind the user that `SMN1`, `HBA1`/`HBA2`, `CYP21A2`, `GBA1`, `CYP2D6`, and `FMR1` require the FASTQ paralog / Stage 4 callers or dedicated clinical assays (`SMN1` 2+0 silent carriers and `FMR1` AGG interruptions still require clinical testing).
- **Verify installation:** `python3 -m carrier test --unit` runs 70+ unit and stdlib property-based tests (including privacy non-interference checks) in ~1 second with no reference data required.
