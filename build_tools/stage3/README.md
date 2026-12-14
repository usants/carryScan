# Stage-3 reference table builders

These scripts rebuild `data/refdata/stage3/` strictly from public datasets (gnomAD v4.1 exomes,
Orphanet, Ensembl GFF3, and optionally 1000 Genomes NYGC 30x phased panel). No personal genome
data is read.

1. Run Stage 1 (`python3 -m carrier.stage1_genes`) to produce `data/refdata/build/universe_cds.regions.tsv`.
   Widen intervals by ±30 bp (to ±40 bp total around coding exons) and merge into `stage3_regions.tsv`.
2. Compile `xinfo`:
   ```bash
   cc -O3 -o xinfo xinfo.c
   ```
3. Fetch gnomAD v4.1 exome records over those regions via BGZF byte-range queries:
   ```bash
   python3 fetch_ranges.py stage3_regions.tsv \
     'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.{chrom}.vcf.bgz' \
     out_exomes 6 -- AF AF_grpmax grpmax fafmax_faf95_max nhomalt AF_nfe AF_amr AF_afr AN spliceai_ds_max pangolin_largest_ds revel_max
   ```
4. Build `stage3_gnomad.tsv.gz`, `gene_carrier_freq.tsv`, and `stage3_info.json`:
   ```bash
   python3 build_stage3.py --regions stage3_regions.tsv --exomes out_exomes --build ../../data/refdata/build --out ../../data/refdata/stage3
   ```
5. Build Orphanet recessive age-of-onset table (`gene_onset.tsv`) and Ensembl coding splice junctions (`coding_junctions.tsv.gz`):
   ```bash
   python3 build_onset.py en_product6.xml en_product9_ages.xml ../../data/refdata/stage3/gene_onset.tsv
   python3 build_junctions.py ../../data/refdata/downloads/Homo_sapiens.GRCh38.*.gff3.gz ../../data/refdata/build/genes.tsv ../../data/refdata/stage3/coding_junctions.tsv.gz
   ```
6. (Optional) Build a 1000 Genomes subpopulation frequency table (`stage3_pop.tsv.gz`):
   ```bash
   python3 build_pop_freqs.py stage3_regions.tsv integrated_call_samples_v3.20130502.ALL.panel out_pop --groups PUR,IBS
   ```
7. Prepare local AlphaMissense and REVEL tables via `bash bin/setup.sh` (or `python3 -m carrier.stage3_prepare`).

## External data licenses
- gnomAD v4.1: ODbL
- Orphanet: CC BY 4.0
- AlphaMissense: CC BY-NC-SA 4.0
- REVEL v1.3: free for non-commercial use
