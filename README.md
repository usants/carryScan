# Carrier Scan

[![CI](https://github.com/usants/carryScan/actions/workflows/ci.yml/badge.svg)](https://github.com/usants/carryScan/actions/workflows/ci.yml)

**Local-first 30× WGS carrier screening across ~5,100 disease genes — straight from your GRCh38 gVCF and raw FASTQs, with zero cloud upload and no full-genome BAM/CRAM required.**

If you already have a 30× whole-genome gVCF (and optionally paired FASTQs), Carrier Scan runs a complete research-grade carrier screen on your own laptop or workstation. It pairs genome-wide ClinVar, predicted loss-of-function, and ClinGen-calibrated missense/splice scoring with per-gene coding callability, read-pair artifact filtering, alignment-free paralog callers (`SMN1`/`SMN2`, `CYP21A2`), a single-pass FASTQ Stage 4 (`HBA1`/`HBA2`, `GBA1`, `CYP2D6`, `HLA`, 82 repeat loci, MANE exon CNVs), and a Bayesian partner/donor offspring-risk model.

> **Disclaimer:** For research and educational use only. All findings are research-grade and must be confirmed in a CLIA-certified laboratory before any clinical, reproductive, or donor-selection decision.

## Why Carrier Scan? How It Compares

Most people with whole-genome sequencing either pay for a fixed clinical panel of 100–500 genes, upload their raw DNA to a third-party website, or stitch together generic annotation scripts that miss paralogs, unreadable regions, and sequencing artifacts. Carrier Scan is built to fill that gap locally and transparently:

| Capability | Carrier Scan (30× WGS, local) | Clinical Expanded Carrier Panel (e.g., Foresight, Horizon) | Consumer DTC Test (e.g., 23andMe) | Generic Cloud / Script Annotators (Promethease, raw VEP) |
|---|---|---|---|---|
| **Gene scope** | ~5,100 curated GenCC/ClinGen/Orphanet disease genes + ACMG SF v3.2 | ~100–550 common recessive/X-linked genes | ~40–60 genes (targeted SNPs only) | Varies; usually raw variant dumps without carrier triage |
| **Rare & novel variants** | ClinVar P/LP (any star, no AF floor) + LoF + ClinGen-calibrated missense/SpliceAI/in-frame | High-confidence sequencing + del/dup on panel genes | Misses >95% of rare variants | Often unfiltered VUS noise or missing frequency/BS2 calibration |
| **Hard paralogs & repeats** | `SMN1`/`SMN2`, `CYP21A2`, `HBA1`/`HBA2`, `GBA1`, `CYP2D6`, `HLA`, 82 repeat loci straight from FASTQs | Validated clinical assays for `SMN1`, `HBA`, `FMR1`, `CYP21A2` | Not covered (or partial SNP proxies) | Usually blind to paralogs and repeat expansions |
| **Per-gene callability & residual risk** | Exact coding-base readability (`DP`/`GQ` floors) + Bayesian residual risk | Lab-reported detection rates & residual risks | Not reported | Not computed |
| **Artifact & mosaic separation** | Uses gVCF `F1R2`/`F2R1` orientation tags to catch single-strand damage (8-oxoG) vs. possible mosaics | Lab-confirmed (Sanger/orthogonal) | N/A | Rarely checks read-pair orientation |
| **Partner / donor matching** | Joint offspring risk combining your WGS + partner's clinical CSV & residual risks | Available only if both partners use compatible clinical reports | Not supported | Not supported |
| **Privacy** | **100% local, offline by default**, typed pseudonymized digests (`local/` vs. `share/`) | HIPAA-regulated clinical lab | Cloud-hosted account | Requires uploading DNA or manual redaction |
| **Clinical actionability** | **Research-grade** (use to prepare & focus CLIA confirmation) | **CLIA-validated** (clinically actionable) | Limited / not comprehensive | Research-grade |

### What It's Great For
- **Getting full value out of 30× WGS you already own:** Screen ~5,100 disease genes instead of only a few hundred, without keeping a 60 GB BAM/CRAM on disk.
- **Knowing what was *actually* read vs. missed:** Every negative gene gets a coding callability score and unreadable-interval list rather than a false sense of security.
- **Preparing for partner / donor screening:** Automatically generates a concrete clinic request (`clinic_request.txt`/`.csv`) naming your findings, standing short-read blind spots (`SMN1`, `HBA1/HBA2`, `FMR1`), and exact recommended assays, then models joint offspring risk once a partner report comes back.
- **Working safely with advisors or AI tools:** `carrier.digest` outputs pseudonymized ID-only summaries (`K1`, `P1`, `M1`, `S1`) with zero gene names, coordinates, HGVS strings, or conditions, keeping the ID-to-gene key strictly local.

### What Still Needs a Clinical Lab
- Any actionable or reproductive finding must be confirmed in a CLIA lab.
- Standard 30× short-read sequencing cannot resolve `SMN1` 2+0 silent-carrier phasing, exact `FMR1` CGG sizes beyond read length with AGG interruptions, `F8` intron 1/22 inversions, or methylation/imprinting disorders (see [Known 30× Short-Read Limitations](#known-30-short-read-limitations)).

---

## Highlights

- **Zero-dependency core (Stages 1–3):** Pure Python 3.10+ standard library plus `bcftools`, `samtools`, `htslib`, and tiny C k-mer tools (`bait.c`, `kcount.c`, compiling warning-free under `-Wall -Wextra -Werror`).
- **Multi-class gVCF calling (Stages 1–3):**
  - Genome-wide ClinVar P/LP join at any star level with no frequency floor (conflicting records with P/LP votes tracked separately).
  - Predicted LoF (`stop_gained`, `frameshift`, canonical splice ±1/2, `start_lost`) via `bcftools csq -l` with LOFTEE-style NMD-escape flags and ClinVar LoF-mechanism counts.
  - ClinGen-calibrated rare missense (REVEL primary, AlphaMissense fallback), SpliceAI (precomputed + optional isolated local scoring), and PM4 in-frame indels with Orphanet age-of-onset BS2 homozygote penalties, BA1/unrated-LoF filtering, net in-frame indel cluster detection, and opt-in `--live-freq` Ensembl lookup for variants outside local coding tables.
  - Programmatically resolved multi-ancestry founder panels (52 SNV/indel founders + structural depth check).
- **Read-QC & low-fraction artifact filtering:** Streams DRAGEN `F1R2`/`F2R1` orientation tags directly from the gVCF, separating single-orientation library damage (e.g., 8-oxoG `G>T`) from dual-orientation possible mosaics.
- **No whole-genome BAM/CRAM required (Stage 4 + paralog callers):**
  - Alignment-free GC-normalized 31-mer counting directly on raw FASTQs resolves `SMN1`/`SMN2` and `CYP21A2`/`CYP21A1P` copy number, plus dual-anchor read phasing for `CYP21A2` V281L.
  - Single-pass FASTQ k-mer baiting (`carrier/readstage/bait.c`, ~6–7% of read pairs kept) + `bwa mem` against full GRCh38 no-alt runs **Cyrius** (`CYP2D6`), **Gauchian** (`GBA1`), 1000G-calibrated **alpha-globin** (`HBA1`/`HBA2`), **ExpansionHunter 5** (82 repeat loci), **T1K** (`HLA`), and **GC-corrected MANE exon CNV** with gVCF heterozygous refutation. See [docs/readstage_validation.md](docs/readstage_validation.md).
- **Strict privacy boundaries:** Network access occurs only during setup or when explicitly opted in (`--live-freq` / `--live-api`). Share-safe outputs (`carrier.digest`, `carrier.report` QC, `readstage.report` QC) pass through frozen, slotted dataclasses that physically exclude identifying fields and are verified by automated canary-leakage and non-interference fuzz tests.

---

## Requirements

- **Core (Stages 1–3 & paralog k-mer callers):** Python 3.10+ (stdlib only), `bcftools` ≥ 1.18, `samtools`, `bgzip`, `tabix` (`htslib`), `curl`, C compiler (`cc`/`clang`/`gcc`), and optionally `pigz`.
- **Optional Stage 4 (`readstage`):** `micromamba` (automatically builds an isolated `.readstage-env` with `bwa`, `samtools`, `ExpansionHunter 5.0.0`, `T1K`, `Cyrius 1.1.1`, `Gauchian 1.0.2`, `pysam`, `numpy`, `statsmodels`).
- **Optional local SpliceAI:** `uv` (creates an isolated Python 3.11 + TensorFlow 2.15 + SpliceAI 1.3 venv).

On macOS:
```bash
brew install bcftools samtools htslib pigz micromamba
```

Check your environment at any time:
```bash
python3 -m carrier doctor
```

---

## Quick Start

You can run every workflow through the unified CLI (`python3 -m carrier <command>`, or `carryscan <command>` after `pip install -e .`) or directly via `bin/*.sh` and `python3 -m carrier.<module>`.

### 1. One-time reference setup (Stages 1–3)

Downloads GRCh38 no-alt, ClinVar, GenCC, and Ensembl GFF3 into `data/refdata/downloads/`, builds the Stage 1 gene universe in `data/refdata/build/`, and runs the unit + property + synthetic gVCF test suite:

```bash
python3 -m carrier setup
# (equivalent to: bash bin/setup.sh)
```

Re-run with `--refresh` to pull newer ClinVar, GenCC, and Ensembl releases. To build the Stage 3 gnomAD v4.1 / Orphanet / Ensembl junction tables from public sources, see [build_tools/stage3/README.md](build_tools/stage3/README.md).

### 2. Run the gVCF carrier scan (Stages 1–3)

Pass your GRCh38 gVCF directly (or place one `*.gvcf.gz` in `input/` or export `CARRYSCAN_GVCF`):

```bash
python3 -m carrier scan --gvcf /path/to/sample.gvcf.gz --sex XY
# (equivalent to: bash bin/run_scan.sh --gvcf /path/to/sample.gvcf.gz --sex XY)
```

Options:
- `--sex XY|XX` — sets haploid vs. diploid depth floors on `chrX`/`chrY` and sex-linked transmission descriptions (default: `XY`).
- `--threads N` — `bcftools` worker threads (default: `4`).
- `--panel kidney_stone` — optionally appends a focused monogenic kidney-stone / urate / collagen IV summary section.
- `--live-freq` — opt-in Ensembl REST lookup (cached) for Stage-2 calls outside local Stage-3 tables.

Each run creates a timestamped local folder `results/local/carrier_<YYYY-MM-DD_HHMM>/` (`report.txt`, `calls.csv`, `calls_predicted.csv`, `founder_sites.csv`, `founder_deletions.csv`, `gene_callability.csv`, `gene_unreadable_intervals.csv`, `clinic_request.csv/.txt`, `carrier.sqlite`) plus a findings-free QC summary in `results/share/`.

### 3. Run Stage 4: FASTQ bait-and-align read stage

One-time setup (builds `.readstage-env`, `bwa` index, T1K IPD-IMGT/HLA reference, MANE GTF, and `bait.kset`):
```bash
bash bin/setup_readstage.sh
```

Run on paired WGS FASTQs (resumable with `--resume DIR`):
```bash
python3 -m carrier readstage \
  --r1 /path/to/sample_R1.fastq.gz \
  --r2 /path/to/sample_R2.fastq.gz \
  --gvcf /path/to/sample.gvcf.gz \
  --sex XY
```

Writes `results/local/readstage_<stamp>.local.md`, `pharmcat_outside_calls.tsv` (for `CYP2D6`, `HLA-A`, `HLA-B`), and a findings-free QC summary in `results/share/`.

### 4. Additional workflows & optional panels

**Alignment-free FASTQ paralog callers (`SMN1`/`SMN2`, `CYP21A2`/`CYP21A1P`):**
```bash
python3 -m carrier paralogs cn --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz
python3 -m carrier paralogs cyp21a2 --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz
```

**Local SpliceAI scoring** for class-`4u` rare splice-region variants:
```bash
python3 -m carrier spliceai --install   # one-time
python3 -m carrier spliceai             # scores newest run and updates report
```

**Pseudonymized digest & read-level gVCF QC:**
```bash
python3 -m carrier digest
python3 -m carrier readcheck --gvcf /path/to/sample.gvcf.gz
```

**Partner / donor joint risk matching:**
```bash
python3 -m carrier partner --template --label partnerA
python3 -m carrier partner \
  --partner results/local/partner_match/partnerA_template_<stamp>.csv \
  --label partnerA \
  --panel-genes partner_panel.txt \
  --partner-pop nfe \
  --embryo-sex all
```

**Targeted `MT-RNR1` (CPIC aminoglycoside ototoxicity) & `FUT2` secretor panel:**
```bash
python3 -m carrier panel --gvcf /path/to/sample.gvcf.gz
```

---

## Using with AI Coding Agents

This repository ships with [`AGENTS.md`](AGENTS.md) and a portable Agent Skill at [`skills/carryscan/SKILL.md`](skills/carryscan/SKILL.md) so AI coding assistants (Claude Code, Codex, Antigravity, Cursor, Gemini CLI) can help you set up references, run scans, check read QC, or model partner risk while respecting strict local-privacy rules (never echoing raw genotypes or local keys into external contexts and using `python3 -m carrier digest` whenever summarizing findings).

---

## Sample Outputs

The [`examples/`](examples/) directory contains real pipeline outputs generated directly from the synthetic DRAGEN-style test fixture (zero real or personal genome data):

- [`examples/sample_report.txt`](examples/sample_report.txt) — full Stages 2 + 3 report (ClinVar P/LP, LoF, calibrated missense/SpliceAI/in-frame, BA1 & artifact set-asides, founders, structural depth check, coding callability)
- [`examples/sample_digest.md`](examples/sample_digest.md) — pseudonymized ID-only digest (no gene names, coordinates, HGVS, or rsIDs)
- [`examples/sample_readcheck.md`](examples/sample_readcheck.md) — gVCF read-pair orientation (`F1R2`/`F2R1`) and strand-bias QC table
- [`examples/sample_partner_match.txt`](examples/sample_partner_match.txt) — joint offspring risk report against a synthetic partner screening CSV
- [`examples/sample_clinic_request.txt`](examples/sample_clinic_request.txt) — clinic hand-off screening request

---

## Verification & Testing

```bash
python3 -m carrier test --unit --synthetic --tables   # full suite (153 checks: unit, property, synthetic, tables)
python3 -m carrier test --properties                  # stdlib randomized interval, Bayes, routing & privacy fuzzing
python3 -m carrier doctor                             # check tools, references, and detected inputs
python3 -m carrier.livefreq
python3 -m carrier.readcheck --selftest
python3 -m carrier.paralogs.cyp21a2_reads --selftest
python3 -m carrier.paralogs.cn_kmer --selftest        # requires GRCh38 FASTA from setup.sh
```

---

## Repository Structure

```text
├── AGENTS.md              # Agent guardrails, privacy rules, and repo map
├── skills/carryscan/      # Portable Agent Skill (SKILL.md)
├── bin/                   # Shell entrypoints (setup.sh, run_scan.sh, run_spliceai.sh, setup_readstage.sh, run_readstage.sh)
├── carrier/               # Core Python package (stdlib-only for Stages 1-3)
│   ├── __main__.py        # Unified CLI (`python3 -m carrier` / `carryscan`) + `doctor`
│   ├── paths.py           # Environment & directory configuration
│   ├── data.py            # Curated clinical reference tables, priors & unified call router
│   ├── lib.py             # Shared bioinformatics, interval, masking, SQLite & QC utilities
│   ├── livefreq.py        # Opt-in cached Ensembl REST frequency lookup (--live-freq)
│   ├── stage1_genes.py    # Stage 1: single-pass Ensembl GFF3 + GenCC + ClinVar normalization
│   ├── stage2_small.py    # Stage 2: ClinVar P/LP, LoF, founders, single-pass gVCF callability
│   ├── stage3_prepare.py  # Local subsetting/indexing of AlphaMissense & REVEL
│   ├── stage3_predicted.py# Stage 3: Calibrated missense, SpliceAI, BS2/BA1/unrated LoF
│   ├── spliceai_local.py  # Local SpliceAI scorer for class-4u variants
│   ├── report.py          # Plain-text report, CSVs, clinic request & typed share-safe QC
│   ├── digest.py          # Typed pseudonymized ID-only digest + local key
│   ├── readcheck.py       # gVCF orientation/strand/low-AF read QC
│   ├── partner_match.py   # Joint offspring carrier-risk model
│   ├── paralogs/          # Alignment-free FASTQ 31-mer callers (SMN1/2, CYP21A2/1P)
│   ├── readstage/         # Stage 4: bait.c + parallel callers + typed QC report + public catalogs
│   └── panels/            # Optional targeted gVCF panels (MT-RNR1 & FUT2)
├── build_tools/           # Reproducible builders for public Stage-3 & paralog tables
├── docs/                  # Validation benchmarks (docs/readstage_validation.md)
├── examples/              # Real-format sample outputs generated from synthetic fixtures
├── tests/                 # Unit, stdlib property-based, synthetic gVCF, and reference table tests
└── .github/workflows/     # Cross-platform CI (Ubuntu + macOS)
```

---

## Configuration

All default paths live inside the repository and are gitignored. Override any of them via environment variables:

| Variable | Default | Purpose |
|---|---|---|
| `CARRYSCAN_DATA` | `<repo>/data` | Downloaded & built public reference tables |
| `CARRYSCAN_STAGE3` | `<data>/refdata/stage3` | Stage-3 gnomAD / predictor tables |
| `CARRYSCAN_READSTAGE_DATA` | `<data>/refdata/readstage` | Stage-4 `bwa` index, T1K HLA index, MANE GTF, `bait.kset` |
| `CARRYSCAN_READSTAGE_ENV` | `<repo>/.readstage-env` | Stage-4 isolated micromamba environment |
| `CARRYSCAN_OUT` | `<repo>/results` | Output root (`local/` and `share/`) |
| `CARRYSCAN_CACHE` | `<out>/local/cache` | Normalized alt-call VCF cache & compiled helpers |
| `CARRYSCAN_INPUT` | `<repo>/input` | Optional auto-discovery folder for gVCF / FASTQs |
| `CARRYSCAN_GVCF` | — | Default input gVCF path |
| `CARRYSCAN_FASTQ_R1`, `CARRYSCAN_FASTQ_R2` | — | Default paired FASTQ paths |

---

## Known 30× Short-Read Limitations

Even with Stage 4 bait-and-align and paralog k-mer callers, 30× short-read WGS cannot reliably resolve:
- `SMN1` 2+0 silent-carrier phase ambiguity (copy count cannot distinguish 1+1 from 2+0; `c.*3+80T>G` is flagged as a marker)
- Exact expansion sizes beyond read length and AGG interruptions in large repeat loci (`FMR1`, `DMPK`, `FXN`, `RFC1`, `C9orf72`)
- Complex repeat-mediated inversions (`F8` intron 22/1, Y-chromosome palindromes)
- Single-sample exon CNVs lack a panel of normals (high-homology segmental-duplication exons are excluded as low capture; balanced heterozygotes refute losses but absence does not prove a deletion)
- Methylation/imprinting disorders and low-level germline mosaicism

## License

Code is released under the [MIT License](LICENSE). External public reference datasets downloaded during setup retain their respective licenses (see `LICENSE`).
