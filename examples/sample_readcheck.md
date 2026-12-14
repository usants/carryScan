# Carrier read check — key sample_digest_key.md (IDs only)

| ID | change class | FILTER | GT | DP | ref/alt reads | allele balance | GQ | alt reads F1R2/F2R1 | alt reads fwd/rev | flags | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S1 | C>A (as G>T) | LowGQ | 0/1 | 36 | 30/6 | 0.17 | 9 | 6/0 | 3/3 | FILTER, LOW_GQ, AB_SKEW, ORIENTATION_BIAS, C>A_CLASS, LOW_FRACTION | library artifact (alt reads on one orientation) |
| K1 | C>T | PASS | 0/1 | 35 | 18/17 | 0.49 | 60 | 8/9 | 8/9 |  | reads look like a true het |
| S2 | C>A (as G>T) | MosaicLowAF | 0/1 | 32 | 30/2 | 0.06 | 8 | 2/0 | 1/1 | FILTER, LOW_GQ, AB_SKEW, C>A_CLASS, LOW_FRACTION | library artifact (alt reads on one orientation) |
| M1 | C>T | MosaicLowAF | 0/1 | 35 | 30/5 | 0.14 | 20 | 3/2 | 2/3 | FILTER, AB_SKEW, LOW_FRACTION | possible mosaic (alt reads both ways) |
| K2 | C>A | PASS | 1 | 20 | 0/20 | 1.00 | 51 | 9/11 | 14/6 | C>A_CLASS | reads clean (one copy) |

Low-fraction calls with 2+ alt reads: 3. All alt reads on one orientation: 2 of 3 (8 reads). Chance under unbiased orientation: ~1 in 64.

Orientation: F1R2/F2R1 count alt reads by read-pair orientation. True variants show alt reads in both orientations; library damage (e.g. 8-oxoG G>T / C>A) clusters in one orientation. Low-fraction calls (MosaicLowAF, or filtered with <20% alt reads) are classified as library artifacts when one-sided (>=2 reads for C>A, >=3 otherwise) and possible mosaics otherwise.
FORMAT tags available in this gVCF: AD, DP, F1R2, F2R1, GQ, GT, SB.
