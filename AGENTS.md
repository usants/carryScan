# AGENTS.md — Carrier Scan

Guidance for AI coding agents working in or using the Carrier Scan repository.

## Non-Negotiable Rules

1. **Privacy & local-only data boundary**
   - Never commit, log, or upload personal genomic inputs or results (`/input/`, `/results/`, `/data/`, `*.gvcf*`, `*.vcf*`, `*.fastq*`, `*.bam`, `*.cram`, `*.sqlite`, `*digest_key*`, `*.local.md`, `*_match_*`).
   - Do not read or paste raw variant calls, gene names, genomic coordinates, or sample IDs from `results/local/` into external tools, web searches, or commit messages.
   - When summarizing or sharing findings outside the user's machine, use only `results/share/` outputs produced by `python3 -m carrier digest`, `carrier.report` share-safe QC, or `carrier.readstage.report` share-safe QC.
   - Never add identifying fields (`gene`, `chrom`, `pos`, `ref`, `alt`, `vcf_id`, `clinvar_name`, `protein_change`, conditions, `transcript`, `rsid`, copy-number genotypes) to `ShareSafeRow`, `ShareSafeDigest`, `ShareSafeQC`, or `ReadstageShareQC`.

2. **Offline / zero-egress by default**
   - Core screening (`stage2_small`, `stage3_predicted`, `report`, `digest`, `readcheck`, `partner_match`, `paralogs`, `readstage/report.py`, `panels/mtrnr1_fut2.py`) must make zero network calls unless the user explicitly passes `--live-freq` or `--live-api` (or runs `bin/setup.sh` / `bin/setup_readstage.sh`).

3. **Lean, stdlib-only core**
   - Keep Stages 1–3, `report`, `digest`, `readcheck`, `partner_match`, `paralogs`, and `panels` strictly Python 3.10+ standard library only (`pyproject.toml` `dependencies = []`).
   - Third-party Python packages belong only inside optional isolated environments (`.readstage-env` for Stage 4, `.venv-spliceai` for local SpliceAI).

4. **Clinical disclaimer**
   - Always frame findings as research-grade and needing CLIA laboratory confirmation before clinical or reproductive decisions.

## Repository Map

- `carrier/__main__.py` — Unified CLI (`python3 -m carrier` / `carryscan`) + `doctor` environment check.
- `carrier/paths.py` — Env/repo-relative path resolution (`CARRYSCAN_*`); zero hardcoded user paths.
- `carrier/data.py` — Curated clinical reference lists, model priors, and single-source-of-truth call router (`route_call`).
- `carrier/lib.py` — Shared utilities: `IntervalSet`/`merge`, `Fasta`, masking, `bcftools` streaming, inline `F1R2`/`F2R1` orientation QC, SQLite helpers, `TxIndex`.
- `carrier/stage1_genes.py` — Single-pass Ensembl GFF3 + GenCC + ClinVar normalization + 52 resolved founders.
- `carrier/stage2_small.py` — ClinVar P/LP join, predicted LoF + NMD flags, founder status, single-pass gVCF coding callability & structural founder depth check.
- `carrier/stage3_predicted.py` — ClinGen-calibrated REVEL/AlphaMissense, SpliceAI, PM4 in-frame, BS2 homozygote penalties, BA1/unrated-LoF revisions, targeted indel cluster checks.
- `carrier/report.py` & `carrier/digest.py` — Local reports + typed share-safe outputs (`ShareSafeQC`, `ShareSafeRow`, `ShareSafeDigest`).
- `carrier/readcheck.py` — gVCF orientation/strand/low-AF read QC on digest findings.
- `carrier/partner_match.py` — Pure Bayesian residual-risk & joint offspring risk model (`residual_carrier_risk`, `combined_transmission_prob`, `joint_offspring_risk`).
- `carrier/paralogs/` — Alignment-free FASTQ 31-mer callers (`kcount.c`, `cn_kmer.py`, `cyp21a2_reads.py`).
- `carrier/readstage/` — Stage 4 single-pass FASTQ baiting (`bait.c`) + parallel callers (`call.py`) + typed share-safe QC (`report.py`) + compact public catalogs (`data/`).
- `tests/run_tests.py` — Unit, stdlib property-based fuzzing (`--properties`), synthetic DRAGEN-style gVCF end-to-end (`--synthetic`), and reference table (`--tables`) checks.

## Common Workflows

```bash
python3 -m carrier doctor                               # Check tools, references, detected inputs
python3 -m carrier setup                                # Download public refs + build Stage 1
python3 -m carrier scan --gvcf SAMPLE.gvcf.gz --sex XY  # Stages 1 -> 2 -> 3 -> report
python3 -m carrier digest                               # Pseudonymized share-safe digest + local key
python3 -m carrier readcheck --gvcf SAMPLE.gvcf.gz      # Orientation/strand read QC
python3 -m carrier partner --template --label partnerA  # Generate partner CSV template
python3 -m carrier partner --partner FILE --label partnerA
python3 -m carrier paralogs cn --r1 R1.fq.gz --r2 R2.fq.gz
python3 -m carrier readstage --r1 R1.fq.gz --r2 R2.fq.gz --gvcf SAMPLE.gvcf.gz --sex XY
```

## Verification Before Any Commit

Run these checks after code changes (all pass without large reference downloads):

```bash
python3 tests/run_tests.py --unit
python3 -m carrier.livefreq
python3 -m carrier.readcheck --selftest
python3 -m carrier.paralogs.cyp21a2_reads --selftest
cc -O3 -Wall -Wextra -Werror -o /tmp/bait carrier/readstage/bait.c && rm -f /tmp/bait
cc -O3 -Wall -Wextra -Werror -o /tmp/kcount carrier/paralogs/kcount.c && rm -f /tmp/kcount
bash -n bin/*.sh
```

When local GRCh38 + Stage 3 reference data is present, also run:

```bash
python3 tests/run_tests.py --unit --synthetic --tables
python3 -m carrier.paralogs.cn_kmer --selftest
```
