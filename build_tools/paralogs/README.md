# Paralog 31-mer panel builder

Documents how `carrier/paralogs/cn_kmers.json.gz` was built from GRCh38 (no-alt):

1. `psv.py`: extracts SMN1 (`chr5:70924030-70954942`) vs. SMN2 (`chr5:70048635-70079522`) and
   CYP21A2 (`chr6:32037300-32043321`) vs. CYP21A1P (`chr6:32004689-32010399`), aligns each pair
   globally with `edlib`, and retains SNV paralogous sequence variants (PSVs) with no indel within 5 bp.
2. `build.py`: generates paralog-specific 31-mers spanning each PSV, every 7th shared 31-mer, and
   autosomal single-copy control 31-mers (400 random 5-kb windows outside MHC and SMN), each annotated
   with local 300-bp GC fraction.
3. `carrier/paralogs/kcount.c` counts candidate 31-mers across GRCh38 no-alt; retains gene/paralog and
   control k-mers occurring exactly once and shared k-mers occurring exactly twice (23,463 k-mers across
   81 PSV sites and 14,886 controls).
