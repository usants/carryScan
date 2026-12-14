# Stage 4 Read Stage — Validation Summary

All validation benchmarks below were run exclusively on public 1000 Genomes reference samples and synthetic reference-genome simulations.

## 1. Bait-and-Align Equivalence (1000 Genomes HG00436, NYGC 30× CRAM)

Reads overlapping non-exon targets plus chr17/chr22 exons and the MHC were extracted from the NYGC 30× alignment, converted back to FASTQ pairs, baited with `carrier/readstage/bait.c`, realigned with `bwa mem` to GRCh38 (no-alt), and scored with every caller alongside the original alignment:

| Caller | Original NYGC alignment | Bait + `bwa mem` | External truth |
|---|---|---|---|
| Cyrius (`CYP2D6`) | `*2x2/*71`, PASS, CN 5 (raw 4.959) | `*2x2/*71`, PASS, CN 5 (raw 4.952) | GeT-RM: `*2x2/*71` |
| Gauchian (`GBA1`) | `GBA+GBAP1` CN 4, no recombinant, no target variant | Identical | — |
| ExpansionHunter 5.0 | 94 repeat variants | 94/94 identical genotypes | — |
| Normalization depth | 0.2185 read starts/bp | 0.2170 (0.7% lower) | — |

T1K HLA calls vs. published 1000 Genomes HLA panel (20181129): `HLA-A*24:02` (homozygous; second allele quality 0 -> treated as unresolved), `HLA-B*48:01/B*54:01`, and `DRB1*09:01/14:05` matched. `HLA-C*08:03` was missed in the CRAM-slice test because NYGC aligned against HLA alt contigs (reducing primary-contig slice depth); raw-FASTQ baiting avoids primary-contig slicing, and the report enforces a quality ≥ 5 floor before exporting any second allele to PharmCAT.

## 2. Bait Selectivity

Across 1,000,000 read pairs simulated uniformly over `chr1–22` and `chrX`, **6.7%** of pairs were retained (~40M pairs for a 30× genome).

## 3. Alpha-Globin (`HBA1`/`HBA2`) Calibration (30 × 1000 Genomes 30× Genomes)

Tested across 10 CEU, 10 PUR, and 10 YRI 30× genomes using 31-mer self-aligned Z-blocks (~3.8 kb apart) and X-blocks (~4.2 kb apart) plus unique segments U1 (`-a4.2`) and U2 (`-a3.7`):
- Calls: YRI 5 `-a3.7/aa` + 1 `aaa(anti3.7)/aa`; PUR 3 `-a3.7/aa`; CEU 1 `-a4.2/aa` (`NA07037`); 20 `aa/aa`.
- Summed Z- and X-block depths shifted concordantly in every carrier (`Z` 2.83–3.33 vs. 3.70–4.23 in normals).
- The 21-normal-genome calibration ships in [`carrier/readstage/data/hba_cal.json`](../carrier/readstage/data/hba_cal.json).

## 4. ExpansionHunter Reference Calibration

Simulated 60× error-free reads from GRCh38 across all 82 loci (Illumina's 31 clinical loci + STRchive) were aligned with `bwa` and genotyped into [`carrier/readstage/data/eh_ref_calls.json`](../carrier/readstage/data/eh_ref_calls.json). STRchive benign/intermediate/pathogenic thresholds are applied only where the GRCh38 reference call itself falls inside STRchive's normal range (58 variants); remaining loci are reported as repeat-unit delta vs. GRCh38 reference.

## 5. Exon Copy Number

Single-sample GC-corrected MANE coding exon depth (no panel of normals). On HG00436 chr17 and chr22 (14,677 assessed exons), robust log₂ SD was 0.25. Candidate calls require ≥ 2 consecutive exons at |z| ≥ 5 or a single exon at |z| ≥ 7, followed by a gVCF balanced-heterozygote refutation test for losses.
