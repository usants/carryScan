# Carrier scan digest (pseudonymized) — run run

IDs only: no gene names, genomic coordinates, variant names, conditions, or rsIDs. Key is kept local.

Coverage: median disease-gene coding callability 0.000; 9 of 5,104 genes at >=99%.

## Known findings (ClinVar or loss of function)

| ID | group | zygosity | evidence | consequence | confidence | P(pathogenic) | gnomAD popmax | gnomAD filtering AF | gnomAD homozygotes | 1000G subpop | transcript | read QC flags | notes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| K1 | recessive | heterozygous | ClinVar P/LP, 4 star(s) | inframe_deletion | high |  | 1-5% | 1-5% | 10+ | not seen (0) | MANE: exon |  | needs lab assay |
| K2 | recessive | heterozygous | ClinVar P/LP, 2 star(s) | missense | high |  | 5% or more | 5% or more | 10+ | 1-5% (6 of 208) | MANE: exon |  | common in 1000G subpop; needs lab assay |
| K3 | X-linked | hemizygous | ClinVar P/LP, 2 star(s) | missense | high |  | below 0.001% or absent |  | 0 | not covered | MANE: exon |  |  |
| K4 | recessive | heterozygous | loss of function (gene has LoF disease alleles) | frameshift | high |  | below 0.001% or absent |  | 0 | not seen (0) | MANE: exon |  | indel pair nets in-frame |
| K5 | recessive | heterozygous | loss of function (gene has LoF disease alleles) | frameshift | high |  | below 0.001% or absent |  | 0 | not seen (0) | MANE: exon |  | indel pair nets in-frame |
| K6 | recessive | heterozygous | ClinVar P/LP, 3 star(s) | frameshift | review |  | below 0.001% or absent |  | 0 | not covered | MANE: exon | AB_OUTSIDE_0.30-0.70, HOMOPOLYMER |  |
| K7 | recessive, dominant | heterozygous | ClinVar conflicting (with P/LP votes), 1 star(s) [P4 LP2 VUS2] | missense | review |  | below 0.001% or absent |  | 0 | not covered | MANE: exon |  | carriers can be affected |
| K8 | recessive | heterozygous | loss of function (gene has LoF disease alleles) | frameshift | review |  | 0.1-1% | 0.01-0.1% | 2-9 | not seen (0) | MANE: exon |  | unrated LoF with 2+ gnomAD homozygotes: review; ACMG actionable gene |

## Predicted findings (stage 3), highest probability first

| ID | group | zygosity | evidence | consequence | confidence | P(pathogenic) | gnomAD popmax | gnomAD filtering AF | gnomAD homozygotes | 1000G subpop | transcript | read QC flags | notes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | recessive | heterozygous | predicted: rare missense (REVEL, 4 pt) | missense | high | 46% | below 0.001% or absent |  | 0 | not seen (0) | MANE: exon |  |  |
| P2 | recessive | heterozygous | predicted: splice (SpliceAI, 2 pt) | intron | high | 17% | 0.001-0.01% |  | 0 | not seen (0) | MANE: intron, 12 bp from an exon |  | needs lab assay |
| P3 | recessive | heterozygous | predicted: in-frame length change (PM4, 2 pt) | inframe_deletion | high | 17% | below 0.001% or absent |  | 0 | not seen (0) | MANE: exon |  | needs lab assay |
| P4 | recessive | heterozygous | predicted: rare missense (REVEL +4, homozygotes -4 [onset early] = 0 pt) | missense | review | 4% | 0.1-1% | 0.1-1% | 2-9 | not seen (0) | MANE: exon | GNOMAD_HOMOZYGOTES |  |

Rare splice-region variants lacking precomputed SpliceAI score (not listed): 1

## Possible mosaic calls (low fraction, alt reads in both orientations)

Low-fraction calls without single-orientation damage bias; confirm with deep amplicon sequencing.

| ID | group | zygosity | evidence | consequence | confidence | P(pathogenic) | gnomAD popmax | gnomAD filtering AF | gnomAD homozygotes | 1000G subpop | transcript | read QC flags | notes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| M1 | recessive | heterozygous | ClinVar P/LP, 2 star(s) | stop_gained | review |  | below 0.001% or absent |  | 0 | not covered | MANE: exon | LOW_GQ, AB_OUTSIDE_0.30-0.70, FILTER, LOW_FRACTION | 14% of reads; alt reads F1R2/F2R1 3/2; needs lab assay |

## Set aside

S rows are BA1 common variants (>=5% filtering AF), unrated LoF calls filtered by frequency/homozygotes, stage-3 calls common at gnomAD-filtered sites or in the optional supplemental population table, and single-orientation low-fraction library artifacts.

| ID | group | zygosity | evidence | consequence | confidence | P(pathogenic) | gnomAD popmax | gnomAD filtering AF | gnomAD homozygotes | 1000G subpop | transcript | read QC flags | notes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S1 | recessive | heterozygous | low-fraction call, alt reads on one orientation (library artifact) | stop_gained | set_aside |  | below 0.001% or absent |  | 0 | not covered | MANE: exon | LOW_GQ, AB_OUTSIDE_0.30-0.70, FILTER, LOW_FRACTION | 9% of reads; alt reads F1R2/F2R1 3/0 |
| S2 | recessive | homozygous | ClinVar conflicting (with P/LP votes), 1 star(s) [P1 B8] | missense | review |  | 5% or more | 5% or more | 10+ | not seen (0) | MANE: exon |  |  |
| S3 | recessive | heterozygous | loss of function (gene has LoF disease alleles) | frameshift | review |  | 1-5% | 1-5% | 2-9 | not seen (0) | MANE: exon |  | unrated LoF set aside on gnomAD frequency or homozygotes; ACMG actionable gene |
| S4 | recessive | heterozygous | would have scored, but common at a gnomAD-filtered site (was REVEL, 4 pt) | missense | set_aside |  | 5% or more | 5% or more | 10+ | not seen (0) | MANE: exon | GNOMAD_FILTERED_SITE, GNOMAD_HOMOZYGOTES | needs lab assay |
| S5 | recessive | heterozygous | would have scored, but too common in supplemental 1000G population (was REVEL, 4 pt) | missense | set_aside |  | below 0.001% or absent |  | 0 | 1-5% (7 of 208) | MANE: exon |  |  |

Probability scale: ClinGen prior (4.41%) updated by calibrated points: 1 pt ~9%, 2 pt ~17%, 3 pt ~29%, 4 pt ~46%; 0 stays at 4.4%, negative points fall below prior.
