#!/usr/bin/env python3
"""Automated verification suite for Carrier Scan.

  --unit         logic checks with toy inputs (no reference files required)
  --properties   stdlib randomized property-based tests (also included in --unit)
  --synthetic    constructs a DRAGEN-style synthetic gVCF from GRCh38 with planted variants
                 and runs stage 2, stage 3, report, digest, and partner_match end to end
  --tables       checks prepared public stage-3 reference tables against known benchmarks
  --run DIR      generic integrity & QC checks on a completed run directory

No personal genotype data is read or printed.
"""
import argparse
import csv
from dataclasses import FrozenInstanceError
import math
import os
import random
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail and not ok else ""))


def unit():
    from carrier import data as D
    from carrier import lib as L
    from carrier import partner_match as M
    from carrier import report as R
    from carrier import stage1_genes as G
    from carrier import stage2_small as S
    from carrier import stage3_predicted as P3

    print("Unit checks")
    check("ClinVar stars: expert panel = 3", L.stars("reviewed_by_expert_panel") == 3)
    check("ClinVar stars: single submitter = 1", L.stars("criteria_provided,_single_submitter") == 1)
    check("ClinVar stars: no criteria = 0", L.stars("no_assertion_criteria_provided") == 0)
    check("P/LP parsed", L.clinvar_class("Pathogenic/Likely_pathogenic", ".")[0] == "PLP")
    check("low-penetrance P parsed as P/LP", L.clinvar_class("Pathogenic,_low_penetrance", ".")[0] == "PLP")
    check("risk factor alone is not P/LP", L.clinvar_class("risk_factor", ".")[0] is None)
    check(
        "conflict with a P vote kept",
        L.clinvar_class("Conflicting_classifications_of_pathogenicity", "Pathogenic(1)|Uncertain_significance(2)")[0] == "CONFLICT_PLP",
    )
    check(
        "conflict without a P vote dropped",
        L.clinvar_class("Conflicting_classifications_of_pathogenicity", "Likely_benign(1)|Uncertain_significance(2)")[0] is None,
    )
    check("benign parsed", L.clinvar_class("Benign/Likely_benign", ".")[0] == "BENIGN")
    s = L.IntervalSet([(10, 20), (15, 30), (40, 50)])
    check("interval merge + overlap", s.overlap(1, 100) == 32 and s.overlap(25, 45) == 12)
    check("interval gaps", s.gaps(1, 55) == [(1, 9), (31, 39), (51, 55)])
    check("XY X outside PAR is haploid; inside PAR is diploid", L.haploid("chrX", 50_000_000, "XY") and not L.haploid("chrX", 20_000, "XY"))
    check("XX X outside PAR is diploid", not L.haploid("chrX", 50_000_000, "XX"))
    check("autosome is diploid", not L.haploid("chr7", 1000, "XY"))
    check(
        "zygosity",
        [L.zygosity(g) for g in ("0/1", "1/1", "1", "0/0", "./.", "1|0")]
        == ["heterozygous", "homozygous", "hemizygous", "ref", "ref", "heterozygous"],
    )
    check("allele balance", L.allele_balance("10,30")[2] == 0.75)
    b = L.parse_bcsq("frameshift&splice_region|RPE65|ENST1|protein_coding|-|100A>100X|123del,missense|X|ENST2|protein_coding|+|1A>1V|1A>G")
    check("BCSQ parse picks worst term", b[0]["worst"] == "frameshift" and b[1]["worst"] == "missense")

    T = {"strand": "+", "exons": [(100, 200), (300, 400), (500, 600)], "cds": [(150, 200), (300, 400), (500, 550)]}
    check("LoF in last exon flagged NMD escape", "NMD_ESCAPE_LAST_EXON" in S.lof_flags(T, 520, "stop_gained"))
    check("LoF near end of penultimate exon flagged", "NMD_ESCAPE_50BP_RULE" in S.lof_flags(T, 380, "frameshift"))
    check("LoF early in penultimate exon has no NMD flag", not any("NMD" in f for f in S.lof_flags(T, 310, "frameshift")))
    Tm = {"strand": "-", "exons": [(100, 200), (300, 400), (500, 600)], "cds": [(150, 200), (300, 400), (500, 550)]}
    check("minus strand: first genomic exon is last exon", "NMD_ESCAPE_LAST_EXON" in S.lof_flags(Tm, 160, "stop_gained"))
    check("minus strand: early CDS flagged", "WITHIN_FIRST_100BP_CDS" in S.lof_flags(Tm, 540, "stop_gained"))
    g = {"moi": "AR;AD"}
    check("AR+AD gene goes to both bins", S.bins_for("chr7", 1000, g) == ["recessive", "dominant"])
    check("X outside PAR goes to X bin", S.bins_for("chrX", 50_000_000, g) == ["X"])
    check("reach: autosomal het = 1 in 2", S.reaches("chr7", 1, "heterozygous", "XY") == "1 in 2 children")
    check("reach: XY chrX = daughters only", S.reaches("chrX", 50_000_000, "hemizygous", "XY") == "every daughter; no son")
    check("reach: XX chrX het = 1 in 2 children", "1 in 2 children" in S.reaches("chrX", 50_000_000, "heterozygous", "XX"))
    check("reach: XX chrM = every child", "every child" in S.reaches("chrM", 100, "hemizygous", "XX"))

    check("ACMG SF v3.2 has 81 genes", len(D.ACMG_SF) == 81, str(len(D.ACMG_SF)))

    pf = P3.points_from
    check("REVEL calibrated points", [pf(x, P3.REVEL_PP3, P3.REVEL_BP4) for x in (0.95, 0.90, 0.80, 0.65, 0.5, 0.25, 0.1, 0.01)] == [4, 3, 2, 1, 0, -1, -2, -4])
    check("AlphaMissense calibrated points", [pf(x, P3.AM_PP3, P3.AM_BP4) for x in (0.995, 0.98, 0.95, 0.80, 0.5, 0.15, 0.05)] == [4, 3, 2, 1, 0, -1, -2])
    check("posterior from points (prior 4.41%)", [round(P3.posterior(k), 3) for k in (0, 1, 2, 3, 4)] == [0.044, 0.088, 0.166, 0.293, 0.463])
    check("posterior below 0 points falls under prior", P3.posterior(-1) < P3.PRIOR and round(P3.posterior(-4), 4) == 0.0025)
    check("faf95 lower 95% bound", abs(P3.faf95(7, 208) - 0.0158) < 0.0005 and P3.faf95(0, 208) == 0.0 and P3.faf95(1, 208) < 0.0003)
    check(
        "BS2 points by homozygotes and onset",
        [P3.bs2_points(n, o) for n, o in ((0, "early"), (1, "early"), (2, "early"), (40, "early"), (1, "variable"), (5, "variable"), (5, "unknown"))]
        == [0, -1, -4, -4, 0, -1, -1],
    )
    check("marker variant note for SMN1 SNP", bool(D.marker_note("SMN1", "NM_000344.4(SMN1):c.*3+80T>G")) and not D.marker_note("SMN1", "c.840C>T"))
    T2 = {"strand": "+", "exons": [(100, 200), (300, 400)], "cds": [(150, 200), (300, 350)]}
    check("splice distance: intronic", P3.splice_distance(T2, 205) == (None, 5))
    check("splice distance: exonic near boundary", P3.splice_distance(T2, 198) == (2, None))

    check(
        "parse lab residual risk",
        [round(M.parse_risk(x), 7) for x in ("1 in 1,200", "1/1200", "<1 in 1000", "0.083%", "0.00083")]
        == [round(1 / 1200, 7), round(1 / 1200, 7), 0.001, 0.00083, 0.00083],
    )
    check("parse detection rate", [M.parse_dr(x) for x in ("95%", "0.95", ">99%", "99")] == [0.95, 0.95, 0.99, 0.99])
    check("risk text formatting", [M.one_in(x) for x in (0.25, 1 / 1200, 2e-7)] == ["1 in 4", "1 in 1,200", "< 1 in a million"])

    gmap = {"COL4A3": {"moi": "AD;AR;SD"}, "RPE65": {"moi": "AD;AR"}}
    check("het-affected COL4A3 listed in full under both", R.report_bins({"bins": "recessive;dominant", "gene": "COL4A3", "clinvar_disease": ""}, gmap) == (["recessive", "dominant"], False))
    check("RPE65 recessive variant only cross-referenced", R.report_bins({"bins": "recessive;dominant", "gene": "RPE65", "clinvar_disease": "Leber congenital amaurosis 2"}, gmap) == (["recessive"], True))

    out, _ = L.run(r"printf '\377\376 odd bytes\n' >&2; echo fine")
    check("non-UTF-8 stderr handled cleanly", out.strip() == "fine")
    try:
        L.run("false | cat")
        ok = False
    except SystemExit:
        ok = True
    check("pipefail stops failing pipeline stage", ok)
    m = L.mask("chr1_KI270760v1_alt at chr7:117559590 ACGTACGTTT bcftools 1.19")
    check("masking hides positions/sequences, keeps contigs", "117559590" not in m and "ACGTACGTTT" not in m and "chr1_KI270760v1_alt" in m and "1.19" in m, m)
    rx = G.founder_regex("GBA1", "c.1226A>G", "p.Asn409Ser")
    check("founder regex matches ClinVar name", bool(rx.search("NM_000157.4(GBA1):c.1226A>G (p.Asn409Ser)")))
    check("founder regex rejects wrong protein", not rx.search("NM_000157.4(GBA1):c.1226A>G (p.Asn409Thr)"))
    check("founder regex rejects longer cDNA", not G.founder_regex("CFTR", "c.35del", None).search("NM_1(CFTR):c.35delins"))

    from carrier import livefreq as LF
    from carrier.panels import mtrnr1_fut2 as MF
    from carrier.readstage import report as RR

    fake_pops = [
        {"population": "gnomADe:nfe", "allele": "A", "allele_count": 30},
        {"population": "gnomADe:nfe", "allele": "G", "allele_count": 970},
        {"population": "gnomADg:nfe", "allele": "A", "allele_count": 10},
        {"population": "gnomADg:nfe", "allele": "G", "allele_count": 990},
        {"population": "gnomADe:fin", "allele": "A", "allele_count": 500},
        {"population": "gnomADe:fin", "allele": "G", "allele_count": 500},
        {"population": "gnomADe:ALL", "allele": "A", "allele_count": 530},
        {"population": "gnomADe:ALL", "allele": "G", "allele_count": 2460},
    ]
    lf_sum = LF.summarize(fake_pops, "A")
    check("livefreq sums exome+genome and excludes Finnish from popmax",
          abs(lf_sum["gnomad_af_nfe"] - 0.02) < 1e-9 and lf_sum["gnomad_popmax_group"] == "nfe"
          and 0 < lf_sum["gnomad_faf95"] < lf_sum["gnomad_popmax"])
    check("readstage CYP2D6 activity score & phenotype",
          RR.hap_activity("*2x2", RR.CPIC_SNAPSHOT) == (2.0, [])
          and RR.hap_activity("*36+*10", RR.CPIC_SNAPSHOT) == (0.25, [])
          and RR.phenotype(0.0) == "poor metabolizer"
          and RR.phenotype(1.0) == "intermediate metabolizer"
          and RR.phenotype(2.0) == "normal metabolizer"
          and RR.phenotype(2.5) == "ultrarapid metabolizer")
    check("MT-RNR1 HGVS formatting",
          MF.hgvs_m({"pos": 1555, "ref": "A"}, "G") == "m.1555A>G"
          and MF.hgvs_m({"pos": 960, "ref": "CT"}, "C") == "m.961T>del")
    cc = shutil.which("cc") or shutil.which("clang") or shutil.which("gcc")
    if cc:
        with tempfile.TemporaryDirectory() as td:
            p_cc = subprocess.run(
                [cc, "-O3", "-Wall", "-Wextra", "-Werror", "-o", str(Path(td) / "bait"), str(REPO_ROOT / "carrier/readstage/bait.c")],
                capture_output=True, text=True,
            )
            check("readstage bait.c compiles with -Wall -Wextra -Werror", p_cc.returncode == 0, p_cc.stderr[-400:])
            p_kc = subprocess.run(
                [cc, "-O3", "-Wall", "-Wextra", "-Werror", "-o", str(Path(td) / "kcount"), str(REPO_ROOT / "carrier/paralogs/kcount.c")],
                capture_output=True, text=True,
            )
            check("paralogs kcount.c compiles with -Wall -Wextra -Werror", p_kc.returncode == 0, p_kc.stderr[-400:])

    check(
        "lowaf_inline parses orientation without subprocess",
        L.lowaf_inline("MosaicLowAF", "heterozygous", 0.09, "G", "T", "15,3", "15,0", has_orient=True) == ("lowaf_artifact", "3/0")
        and L.lowaf_inline("MosaicLowAF", "heterozygous", 0.14, "C", "A", "15,3", "15,2", has_orient=True) == ("possible_mosaic", "3/2")
        and L.lowaf_inline("MosaicLowAF", "heterozygous", 0.14, "C", "A", "", "", has_orient=False) == ("possible_mosaic", "not in gVCF")
        and L.lowaf_inline("PASS", "heterozygous", 0.48, "A", "G", "15,15", "15,15", has_orient=True) == ("germline", ""),
    )

    import gzip
    with tempfile.TemporaryDirectory() as td:
        gff_in = Path(td) / "toy.gff3.gz"
        gff_out = Path(td) / "out.gff3.gz"
        with gzip.open(gff_in, "wt") as f:
            f.write("##gff-version 3\n")
            f.write("7\tensembl\tgene\t100\t500\t.\t+\t.\tID=gene:ENSG1;Name=CFTR;biotype=protein_coding;description=test [Source:HGNC Symbol%3BAcc:HGNC:1884]\n")
            f.write("7\tensembl\tmRNA\t100\t500\t.\t+\t.\tID=transcript:ENST1;Parent=gene:ENSG1;biotype=protein_coding;tag=MANE_Select,Ensembl_canonical\n")
            f.write("7\tensembl\texon\t100\t200\t.\t+\t.\tParent=transcript:ENST1\n")
            f.write("7\tensembl\tCDS\t120\t200\t.\t+\t0\tParent=transcript:ENST1\n")
            f.write("7\tensembl\tmRNA\t100\t500\t.\t+\t.\tID=transcript:ENST_DROP;Parent=gene:ENSG1;biotype=protein_coding\n")
            f.write("###\n")
        gg, tt = G.build_gff(gff_in, gff_out)
        check(
            "single-pass build_gff keeps MANE/canonical and drops non-canonical",
            "gene:ENSG1" in gg and gg["gene:ENSG1"]["hgnc"] == "HGNC:1884"
            and "transcript:ENST1" in tt and "transcript:ENST_DROP" not in tt
            and tt["transcript:ENST1"]["exons"] == [(100, 200)] and tt["transcript:ENST1"]["cds"] == [(120, 200)],
        )
        vs_in = Path(td) / "summary.txt.gz"
        with gzip.open(vs_in, "wt") as f:
            f.write("#AlleleID\tName\tAssembly\tVariationID\tClinicalSignificance\n")
            f.write("1\tNM_000157.4(GBA):c.1226A>G (p.Asn409Ser)\tGRCh38\t4290\tPathogenic\n")
            f.write("2\tNM_000492.4(CFTR):c.1521_1523del (p.Phe508del)\tGRCh38\t7105\tPathogenic\n")
            f.write("3\tNM_000001.1(UNRELATED):c.10A>G (p.Met4Val)\tGRCh38\t9999\tBenign\n")
        vnames, fhits = G.read_summary(vs_in)
        matched_genes = {f[1] for f in fhits}
        check(
            "gene-indexed read_summary resolves founders including aliases",
            matched_genes == {"GBA1", "CFTR"} and "4290" in vnames and "7105" in vnames and "9999" not in vnames,
        )

        from carrier.readstage import targets as RT

        check(
            "readstage motif_kmers produces all 31-mer rotations and rejects non-ACGT",
            len(RT.motif_kmers("CGG")) == 3 and all(len(k) == 31 for k in RT.motif_kmers("CGG"))
            and RT.motif_kmers("A") == ["A" * 31] and RT.motif_kmers("CGN") == [],
        )
        gtf_in = Path(td) / "mane.gtf.gz"
        with gzip.open(gtf_in, "wt") as f:
            f.write("#header\n")
            f.write('7\tHAVANA\tCDS\t101\t200\t.\t+\t0\tgene_name "CFTR"; transcript_id "ENST1"; exon_number 1; tag "MANE_Select";\n')
            f.write('chr7\tHAVANA\texon\t101\t200\t.\t+\t.\tgene_name "CFTR"; transcript_id "ENST1"; exon_number 1; tag "MANE_Select";\n')
            f.write('chr7\tHAVANA\tCDS\t301\t400\t.\t+\t0\tgene_name "CFTR"; transcript_id "ENST2"; exon_number 2;\n')
            f.write('chrUn_1\tHAVANA\tCDS\t10\t50\t.\t+\t0\tgene_name "X"; transcript_id "ENST3"; exon_number 1; tag "MANE_Select";\n')
        check("readstage mane_exons filters to primary MANE_Select CDS (0-based)", RT.mane_exons(gtf_in) == [("chr7", 100, 200, "CFTR", "ENST1", "1")])

        mock_r4 = {
            "proband_sex": "XY",
            "norm": {"depth_est": 32.1, "mad": 0.08},
            "cyp2d6": {"genotype": "*4/*41", "filter": "PASS", "total_cn": 2, "spacer_cn": 2, "cnv_group": "2"},
            "hla": {
                "genes": {
                    "HLA-A": [{"allele": "HLA-A*02:01:01", "abundance": 30.0, "quality": 40}],
                    "HLA-B": [
                        {"allele": "HLA-B*57:01:01", "abundance": 25.0, "quality": 35},
                        {"allele": "HLA-B*07:02:01", "abundance": 24.0, "quality": 33},
                    ],
                },
                "cpic_flags": [{"allele": "HLA-B*57:01:01", "relevance": "abacavir hypersensitivity"}],
            },
            "str": [{"locus": "FMR1", "variant": "FMR1", "gene": "FMR1", "inheritance": ["XLR"], "genotype": "55/30", "ci": "54-56", "ref_call": 20, "class": ["premutation"], "ranges_apply": True, "ranges": {"normal": "<45", "intermediate": "45-54", "pathogenic_from": 55}, "tags": ["maternal_expansion"]}],
            "gba": {"tsv": {"Sample": "S", "CN(GBA+GBAP1)": "3", "L444P": "het"}},
            "hba": {"call": "-a3.7 heterozygous deletion", "confidence": "confident", "calibration": "1000G", "segments": {"U1": {"calibrated": 2.0, "sd": 0.1, "raw": 2.0, "reads": 50}}, "fit": [(0.2, "-a3.7")]},
            "exon": {"exons_total": 1000, "exons_assessed": 950, "exons_low_capture": 50, "sd_log2": 0.12, "pon": False, "candidates": [{"gene": "MYSECRETGENE", "state": "loss", "exons": ["3", "4"], "mean_log2": -0.95, "z": 8.1, "het_sites": 0, "balanced_het_sites": 0, "allelic": "consistent"}]},
        }
        sh_doc, loc_md, out_pgx = RR.render_reports(mock_r4, bait="6.5% kept", stamp="2026-01-01_0000", share_pgx=False)
        sh_txt = RR.render_share_qc(sh_doc)
        sh_pgx_doc, _, _ = RR.render_reports(mock_r4, bait="6.5% kept", stamp="2026-01-01_0000", share_pgx=True)
        sh_pgx_txt = RR.render_share_qc(sh_pgx_doc)
        non_pgx_secrets = ("FMR1", "55/30", "L444P", "CN 3", "-a3.7", "MYSECRETGENE")
        pgx_secrets = ("*4/*41", "B*57:01", "abacavir")
        try:
            RR.render_share_qc({"cyp2d6": "*4/*41"})
            rr_guard = False
        except TypeError:
            rr_guard = True
        check(
            "readstage share-safe report leaks no findings by default and guards types",
            rr_guard
            and not any(s in sh_txt for s in non_pgx_secrets + pgx_secrets)
            and all(s in loc_md for s in ("*4/*41", "B*57:01", "FMR1", "L444P", "-a3.7", "MYSECRETGENE"))
            and dict(out_pgx) == {"CYP2D6": "*4/*41", "HLA-A": "*02:01/*02:01", "HLA-B": "*57:01/*07:02"},
        )
        check(
            "readstage --share-pgx shares PGx only while keeping GBA1/HBA/STR/exon local",
            all(s in sh_pgx_txt for s in ("*4/*41", "B*57:01"))
            and not any(s in sh_pgx_txt for s in non_pgx_secrets),
        )


def synthetic():
    from carrier import lib as L
    from carrier import paths as CP

    print("Synthetic gVCF checks")
    if not (CP.BUILD / "genes.tsv").exists() or not CP.FASTA.exists():
        print("  reference data not built yet; skipped (run bin/setup.sh)")
        return None
    genes = {r["symbol"]: r for r in L.read_tsv(CP.BUILD / "genes.tsv")}
    txs = {r["transcript"]: r for r in L.read_tsv(CP.BUILD / "transcripts.tsv")}
    founders = {(f["gene"], f["cdna"]): f for f in L.read_tsv(CP.BUILD / "founders.tsv")}
    plp = {r["key"] for r in L.read_tsv(CP.BUILD / "clinvar_plp.tsv.gz")}
    fa = L.Fasta(CP.FASTA)
    work = Path(tempfile.mkdtemp(prefix="carrier_synth_"))

    cover = {}

    def add(c, s, e, d=32):
        cover.setdefault(c, []).append((s, e, d))

    for sym in ("CFTR", "HBB", "AGXT", "PAH", "G6PD", "RPE65", "GJB2"):
        g = genes[sym]
        add(g["chrom"], int(g["start"]) - 1500, int(g["end"]) + 1500, 4 if sym == "PAH" else (16 if sym == "G6PD" else 32))
    add("chr3", 149126714 - 25000, 149130632 + 25000)
    planted = []

    def plant(f_key, gt, ad, dp):
        f = founders[f_key]
        planted.append((f["chrom"], int(f["pos"]), f["ref"], f["alt"], gt, ad, dp))

    plant(("CFTR", "c.1521_1523del"), "0/1", "15,14", 29)
    plant(("HBB", "c.20A>T"), "0/1", "16,15", 31)
    plant(("G6PD", "c.292G>A"), "1", "0,16", 16)
    plant(("GJB2", "c.35del"), "0/1", "25,4", 29)
    lowaf = {("chr2", 44275617): ("MosaicLowAF", 3, 0), ("chr11", 5225678): ("MosaicLowAF", 3, 2)}
    planted.append(("chr2", 44275617, "G", "T", "0/1", "30,3", 33))
    planted.append(("chr11", 5225678, "C", "A", "0/1", "30,5", 35))

    tid = genes["RPE65"]["transcripts"].split(",")[0]
    T = txs[tid]
    cds = sorted((tuple(map(int, x.split("-"))) for x in T["cds"].split(",")), reverse=(T["strand"] == "-"))
    exons = sorted((tuple(map(int, x.split("-"))) for x in T["exons"].split(",")), reverse=(T["strand"] == "-"))

    def fs_at(seg):
        s, e = seg
        for p in range((s + e) // 2, e - 3):
            ref = fa.fetch(T["chrom"], p, p + 1)
            k = f"{T['chrom']}-{p}-{ref}-{ref[0]}"
            if ref[0] != ref[1] and k not in plp:
                return (T["chrom"], p, ref, ref[0], "0/1", "14,13", 27)

    mid = fs_at(cds[len(cds) // 2])
    last_cds = [c for c in cds if exons[-1][0] <= c[0] <= exons[-1][1]]
    last = fs_at(last_cds[0]) if last_cds else None
    planted += [mid] + ([last] if last else [])

    s3p = {}
    for sym in ("SLC3A1", "COL4A3"):
        g = genes[sym]
        add(g["chrom"], int(g["start"]) - 1500, int(g["end"]) + 1500, 32)
    plp_by_name = {}
    for r in L.read_tsv(CP.BUILD / "clinvar_plp.tsv.gz"):
        nm = r.get("name") or ""
        if "(SLC3A1):c.1854G>A" in nm or "(COL4A3):c.1096G>A" in nm:
            plp_by_name["SLC3A1" if "SLC3A1" in nm else "COL4A3"] = r
    r = plp_by_name["SLC3A1"]
    s3p["ba1"] = (r["chrom"], int(r["pos"]), r["ref"], r["alt"], "1/1", "0,30", 30)
    r = plp_by_name["COL4A3"]
    s3p["col4a3"] = (r["chrom"], int(r["pos"]), r["ref"], r["alt"], "0/1", "14,15", 29)

    def tx_of(sym):
        t = txs[genes[sym]["transcripts"].split(",")[0]]
        segs = sorted((tuple(map(int, x.split("-"))) for x in t["cds"].split(",")), reverse=(t["strand"] == "-"))
        exs = sorted(tuple(map(int, x.split("-"))) for x in t["exons"].split(","))
        return t, segs, exs

    COMP = str.maketrans("ACGT", "TGCA")
    CODE = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))

    def missense_alt(sym, frac):
        t, segs, _ = tx_of(sym)
        cpos = []
        for s_, e_ in segs:
            cpos += list(range(s_, e_ + 1)) if t["strand"] == "+" else list(range(e_, s_ - 1, -1))
        i0 = int(len(cpos) * frac) // 3 * 3
        for i in range(i0, len(cpos) - 3, 3):
            codon_pos = cpos[i:i + 3]
            bases = "".join(fa.fetch(t["chrom"], q, q) for q in codon_pos)
            if t["strand"] == "-":
                bases = bases.translate(COMP)
            for j in (1, 0):
                for nb in "ACGT":
                    if nb == bases[j]:
                        continue
                    mut = bases[:j] + nb + bases[j + 1:]
                    if CODE.get(bases) in (None, "*") or CODE.get(mut) in (None, "*") or CODE[mut] == CODE[bases]:
                        continue
                    gpos = codon_pos[j]
                    ref_g = fa.fetch(t["chrom"], gpos, gpos)
                    alt_g = nb if t["strand"] == "+" else nb.translate(COMP)
                    if f"{t['chrom']}-{gpos}-{ref_g}-{alt_g}" not in plp:
                        return (t["chrom"], gpos, ref_g, alt_g)
        raise RuntimeError("no missense site found")

    s3p["missense"] = (*missense_alt("PAH", 0.45), "0/1", "15,15", 30)
    s3p["common_missense"] = (*missense_alt("CFTR", 0.30), "0/1", "16,14", 30)
    s3p["bs2_missense"] = (*missense_alt("PAH", 0.70), "0/1", "14,15", 29)
    s3p["filtered_common"] = (*missense_alt("CFTR", 0.75), "0/1", "15,14", 29)
    s3p["pop_common"] = (*missense_alt("PAH", 0.20), "0/1", "15,15", 30)
    t, segs, exs = tx_of("CFTR")
    ex_mid = exs[len(exs) // 2]
    for tag, off in (("splice", 12), ("unscored", 5)):
        q = ex_mid[1] + off
        rb = fa.fetch(t["chrom"], q, q)
        ab = "A" if rb != "A" else "G"
        s3p[tag] = (t["chrom"], q, rb, ab, "0/1", "13,14", 27)
    seg = sorted(segs)[len(segs) // 2 + 2]
    for q in range((seg[0] + seg[1]) // 2, seg[1] - 6):
        rr = fa.fetch(t["chrom"], q, q + 3)
        if not L.repeat_context(fa, t["chrom"], q, rr, rr[0]) and len(set(rr)) > 2:
            s3p["inframe"] = (t["chrom"], q, rr, rr[0], "0/1", "12,13", 25)
            break
    ta, sa_, _ = tx_of("AGXT")
    seg = sorted(sa_)[2]
    q = (seg[0] + seg[1]) // 2
    r1 = fa.fetch(ta["chrom"], q, q + 1)
    r2 = fa.fetch(ta["chrom"], q + 5, q + 7)
    s3p["cluster1"] = (ta["chrom"], q, r1, r1[0], "0/1", "14,13", 27)
    s3p["cluster2"] = (ta["chrom"], q + 5, r2, r2[0], "0/1", "14,12", 26)
    planted += list(s3p.values())

    s_del, e_del = 149126714, 149130632
    lens = {}
    for line in open(str(CP.FASTA) + ".fai"):
        n, l = line.split("\t")[:2]
        lens[n] = int(l)
    contigs = [c for c in lens if re.fullmatch(r"chr([0-9]+|X|Y|M)", c)]
    pv = {(c, p): (r, a, gt, ad, dp) for c, p, r, a, gt, ad, dp in planted}
    lines = []
    for c in sorted(cover, key=L.chrom_sort_key):
        for s, e, d in sorted(cover[c]):
            p = s
            while p <= e:
                if (c, p) in pv:
                    r, a, gt, ad, dp = pv[(c, p)]
                    if (c, p) in lowaf:
                        flt, o1, o2 = lowaf[(c, p)]
                        rr = int(ad.split(",")[0])
                        lines.append(
                            f"{c}\t{p}\t.\t{r}\t{a},<NON_REF>\t5\t{flt}\t.\tGT:AD:DP:GQ:MIN_DP:PL:F1R2:F2R1\t"
                            f"{gt}:{ad},0:{dp}:9:.:0,0,0:{rr // 2},{o1},0:{rr - rr // 2},{o2},0"
                        )
                    else:
                        lines.append(f"{c}\t{p}\t.\t{r}\t{a},<NON_REF>\t50\tPASS\t.\tGT:AD:DP:GQ:MIN_DP:PL\t{gt}:{ad},0:{dp}:60:.:0,0,0")
                    p += len(r)
                    continue
                q = min(e, p + 199)
                nxt = [pp for (cc, pp) in pv if cc == c and p < pp <= q]
                if nxt:
                    q = min(nxt) - 1
                if c == "chr3" and p < s_del <= q:
                    q = s_del - 1
                if c == "chr3" and p <= e_del < q:
                    q = e_del
                dd = d // 2 if (c == "chr3" and s_del <= p <= e_del) else d
                gt = "0" if L.haploid(c, p, "XY") else "0/0"
                ref = fa.fetch(c, p, p)
                lines.append(f"{c}\t{p}\t.\t{ref}\t<NON_REF>\t.\tPASS\tEND={q}\tGT:AD:DP:GQ:MIN_DP:PL\t{gt}:{dd}:{dd}:60:{dd}:0,60,600")
                p = q + 1

    cg = genes["CFTR"]
    ctx = txs[cg["transcripts"].split(",")[0]]
    cseg = sorted(tuple(map(int, x.split("-"))) for x in ctx["cds"].split(","))[3]
    gap = (cseg[0], cseg[0] + 49)
    out_lines = []
    for ln in lines:
        f = ln.split("\t")
        if f[0] == cg["chrom"] and "END=" in f[7]:
            ps, pe = int(f[1]), int(f[7].split("=")[1])
            if pe >= gap[0] and ps <= gap[1]:
                pieces = []
                if ps < gap[0]:
                    pieces.append((ps, gap[0] - 1, "0/0:32:32:60:32"))
                pieces.append((max(ps, gap[0]), min(pe, gap[1]), "./.:0:0:0:0"))
                if pe > gap[1]:
                    pieces.append((gap[1] + 1, pe, "0/0:32:32:60:32"))
                for a_, b_, fmt in pieces:
                    g_, ad_, dp_, gq_, md_ = fmt.split(":")
                    out_lines.append(f"{f[0]}\t{a_}\t.\t{fa.fetch(f[0], a_, a_)}\t<NON_REF>\t.\tPASS\tEND={b_}\tGT:AD:DP:GQ:MIN_DP:PL\t{g_}:{ad_}:{dp_}:{gq_}:{md_}:0,0,0")
                continue
        out_lines.append(ln)

    extra_contigs = {
        "chr1_KI270706v1_random": lens.get("chr1_KI270706v1_random", 175055),
        "chr1_KI270760v1_alt": 109528,
        "chrUn_KI270302v1": lens.get("chrUn_KI270302v1", 2274),
        "chrEBV": lens.get("chrEBV", 171823),
    }
    for xc in extra_contigs:
        rb = fa.fetch(xc, 1000, 1000) or "A"
        out_lines.append(f"{xc}\t1000\t.\t{rb}\t{'C' if rb != 'C' else 'G'},<NON_REF>\t50\tPASS\t.\tGT:AD:DP:GQ:MIN_DP:PL\t0/1:10,10,0:20:50:.:0,0,0")

    vcf = work / "synthetic.gvcf"
    with open(vcf, "w", encoding="latin-1") as o:
        o.write("##fileformat=VCFv4.2\n##source=synthetic_DRAGEN_like\n")
        o.write("##DRAGENCommandLine=<ID=dragen,CommandLine=\"--sample-name caf\xe9 \xff\xfe run\">\n")
        o.write('##ALT=<ID=NON_REF,Description="any other allele">\n')
        o.write('##INFO=<ID=END,Number=1,Type=Integer,Description="block end">\n')
        for tag, num, typ in (
            ("GT", "1", "String"), ("AD", "R", "Integer"), ("DP", "1", "Integer"), ("GQ", "1", "Integer"),
            ("MIN_DP", "1", "Integer"), ("PL", "G", "Integer"), ("F1R2", "R", "Integer"), ("F2R1", "R", "Integer"),
        ):
            o.write(f'##FORMAT=<ID={tag},Number={num},Type={typ},Description="{tag}">\n')
        o.write('##FILTER=<ID=MosaicLowAF,Description="low allele fraction">\n')
        for c in contigs:
            o.write(f"##contig=<ID={c},length={lens[c]}>\n")
        for c, ln in extra_contigs.items():
            o.write(f"##contig=<ID={c},length={ln}>\n")
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH\n")
        for ln in out_lines:
            o.write(ln + "\n")
    bcf = CP.tool("bcftools")
    subprocess.run(f"'{bcf}' sort -Oz -o '{vcf}.gz' '{vcf}' 2>/dev/null && '{bcf}' index -t '{vcf}.gz'", shell=True, check=True)

    env = dict(os.environ, CARRYSCAN_CACHE=str(work / "cache"), PYTHONPATH=str(REPO_ROOT))
    run = work / "run"
    p = subprocess.run(
        [sys.executable, "-m", "carrier.stage2_small", "--run", str(run), "--gvcf", f"{vcf}.gz", "--sex", "XY"],
        env=env, capture_output=True, text=True, errors="replace",
    )
    check("stage 2 runs on synthetic gVCF", p.returncode == 0, p.stderr[-800:])
    if p.returncode != 0:
        return work

    calls = list(csv.DictReader(open(run / "calls_small.csv")))
    byk = {r["vcf_id"]: r for r in calls}
    k = lambda t: f"{t[0]}-{t[1]}-{t[2]}-{t[3]}"
    f508 = byk.get(k(planted[0]))
    check("F508del found as ClinVar P/LP, recessive, high confidence", f508 and f508["class"] == "1_clinvar_plp" and "recessive" in f508["bins"] and f508["confidence"] == "high")
    hbs = byk.get(k(planted[1]))
    check("HbS found with ClinVar name", hbs and "p.Glu7Val" in hbs["clinvar_name"])
    g6 = byk.get(k(planted[2]))
    check("G6PD on X: hemizygous, X bin, daughters only", g6 and g6["zygosity"] == "hemizygous" and g6["bins"] == "X" and g6["reaches"] == "every daughter; no son")
    gj = byk.get(k(planted[3]))
    check("skewed GJB2 call flagged for review", gj and "AB_OUTSIDE" in gj["qc_flags"] and gj["confidence"] == "review")
    la = byk.get("chr2-44275617-G-T")
    check("MosaicLowAF one-sided G>T = set aside as library artifact", la and la["call_type"] == "lowaf_artifact" and la["confidence"] == "set_aside" and la["alt_orientation"] == "3/0")
    mo = byk.get("chr11-5225678-C-A")
    check("MosaicLowAF dual-orientation C>A = possible mosaic", mo and mo["call_type"] == "possible_mosaic" and mo["confidence"] == "review" and mo["alt_orientation"] == "3/2")
    check("ordinary het stays germline", f508 and f508["call_type"] == "germline")
    m = byk.get(k(mid))
    check("novel RPE65 frameshift = class 2 LoF", m and m["class"] == "2_lof" and m["consequence"] == "frameshift")
    if last:
        lr = byk.get(k(last))
        check("last-exon frameshift flagged NMD escape", lr and "NMD_ESCAPE_LAST_EXON" in lr["lof_flags"])
    fs = {(r["gene"], r["cdna"]): r for r in csv.DictReader(open(run / "founder_sites.csv"))}
    check("F508del founder = CARRIER", fs[("CFTR", "c.1521_1523del")]["status"] == "CARRIER")
    check("AGXT founder = CONFIRMED_REFERENCE", fs[("AGXT", "c.731T>C")]["status"] == "CONFIRMED_REFERENCE")
    check("PAH founders at depth 4 = NOT_READABLE", all(r["status"] == "NOT_READABLE" for (g, _), r in fs.items() if g == "PAH"))
    check("G6PD on X at depth 16 = CONFIRMED_REFERENCE", fs[("G6PD", "c.466A>G")]["status"] == "CONFIRMED_REFERENCE")
    check("uncovered founder = NOT_READABLE", fs[("HEXA", "c.805G>A")]["status"] == "NOT_READABLE")
    sd = list(csv.DictReader(open(run / "founder_deletions.csv")))[0]
    check("HPS3 halved depth = POSSIBLE_HETEROZYGOUS_DELETION", sd["verdict"].startswith("POSSIBLE_HETEROZYGOUS_DELETION"))
    ca = {r["gene"]: r for r in csv.DictReader(open(run / "gene_callability.csv"))}
    check("CFTR callability reflects planted 50-bp gap", 0.95 < float(ca["CFTR"]["readable_fraction"]) < 1.0)
    check("PAH callability ~0 at depth 4", float(ca["PAH"]["readable_fraction"]) < 0.01)
    check("uncovered gene callability = 0", float(ca["SMPD1"]["readable_fraction"]) == 0)
    db = sqlite3.connect(run / "carrier.sqlite")
    check("SQLite holds all calls", db.execute("select count(*) from calls").fetchone()[0] == len(calls))
    db.close()

    rp = subprocess.run([sys.executable, "-m", "carrier.report", "--run", str(run)], env=env, capture_output=True, text=True, errors="replace")
    check("report builds (default, no optional panel)", rp.returncode == 0 and (run / "report.txt").exists(), rp.stderr[-800:])
    if rp.returncode == 0:
        txt = (run / "report.txt").read_text()
        rec = txt.split("RECESSIVE CARRIER FINDINGS")[1].split("DOMINANT —")[0]
        dom = txt.split("DOMINANT —")[1].split("X-LINKED —")[0]
        xl = txt.split("X-LINKED —")[1].split("Y CHROMOSOME —")[0]
        check("report lists F508del under recessive", "p.Phe508del" in rec)
        check("recessive-only CFTR stays out of dominant section", "CFTR" not in dom)
        check("AR+AD RPE65 cross-referenced under dominant", "RPE65" in dom and "see the recessive section" in dom)
        check("report lists G6PD under X-linked", "G6PD" in xl)
        check("optional kidney-stone panel omitted by default", "KIDNEY STONE, URATE" not in txt)
        cr = list(csv.DictReader(open(run / "clinic_request.csv")))
        check("clinic request names CFTR", any(r["gene"] == "CFTR" for r in cr))

    s3p["lof_hom"] = mid
    if last:
        s3p["lof_filtered"] = last
    stage3_synthetic(work, run, env, s3p)
    return work


def stage3_synthetic(work, run, env, s3p):
    from carrier import lib as L
    from carrier import paths as CP

    print("Synthetic stage-3 and partner-match checks")
    keys = [v[:2] for v in s3p.values()]
    check("stage-3 plants sit at distinct positions", len(set(keys)) == len(keys))
    s3 = work / "stage3"
    s3.mkdir()
    sym_set = {"CFTR", "PAH", "SLC3A1", "COL4A3", "AGXT", "HBB", "RPE65", "GJB2", "G6PD"}
    with open(s3 / "stage3_regions.tsv", "w") as f:
        for line in open(CP.BUILD / "universe_cds.regions.tsv"):
            c, a_, b_, sym = line.rstrip("\n").split("\t")
            if sym in sym_set:
                f.write(f"{c}\t{int(a_) - 30}\t{int(b_) + 30}\n")
    k = lambda t: (t[0], t[1], t[2], t[3])
    f508 = hbs = None
    for r in L.read_tsv(CP.BUILD / "founders.tsv"):
        if r["cdna"] == "c.1521_1523del":
            f508 = (r["chrom"], int(r["pos"]), r["ref"], r["alt"])
        if r["cdna"] == "c.20A>T":
            hbs = (r["chrom"], int(r["pos"]), r["ref"], r["alt"])
    gn = {
        k(s3p["ba1"]): ["0.30", "0.46", "afr", "0.40", "30000", "0.25", "0.31", "0.46", "1500000", "PASS", ".", "."],
        k(s3p["splice"]): ["1e-05", "2e-05", "nfe", ".", "0", "2e-05", "0", "0", "1500000", "PASS", "0.80", "0.70"],
        k(s3p["common_missense"]): ["0.15", "0.20", "amr", "0.18", "4000", "0.10", "0.20", "0.12", "1500000", "PASS", ".", "."],
        k(s3p["bs2_missense"]): ["0.001", "0.003", "amr", "0.002", "3", "0.0005", "0.003", "0.0", "1500000", "PASS", ".", "."],
        k(s3p["filtered_common"]): ["0.05", "0.08", "nfe", "0.07", "200", "0.08", "0.03", "0.02", "1500000", "AC0;RF", ".", "."],
        f508: ["0.008", "0.015", "nfe", "0.013", "40", "0.015", "0.004", "0.001", "1500000", "PASS", ".", "."],
        hbs: ["0.004", "0.06", "afr", "0.055", "31", "0.0", "0.002", "0.06", "1500000", "PASS", ".", "."],
        k(s3p["lof_hom"]): ["0.0005", "0.001", "nfe", "0.0008", "3", "0.0005", "0.001", "0", "1500000", "PASS", ".", "."],
    }
    if "lof_filtered" in s3p:
        gn[k(s3p["lof_filtered"])] = ["0.01", "0.02", "afr", "0.015", "4", "0.01", "0.01", "0.02", "1500000", "AC0;RF", ".", "."]
    am = {k(s3p["missense"]): ["0.995", "likely_pathogenic", "ENSTX"], k(s3p["common_missense"]): ["0.99", "likely_pathogenic", "ENSTX"]}
    rv = {
        k(s3p["missense"]): ["0.95", "ENSTX"], k(s3p["common_missense"]): ["0.95", "ENSTX"],
        k(s3p["bs2_missense"]): ["0.95", "ENSTX"], k(s3p["filtered_common"]): ["0.95", "ENSTX"],
        k(s3p["pop_common"]): ["0.95", "ENSTX"],
    }
    order = {**{f"chr{i}": i for i in range(1, 23)}, "chrX": 23, "chrY": 24}
    for name, tab in (("stage3_gnomad.tsv", gn), ("alphamissense_disease_cds.tsv", am), ("revel_disease_cds.tsv", rv)):
        with open(s3 / name, "w") as f:
            for key in sorted(tab, key=lambda x: (order[x[0]], x[1])):
                f.write("\t".join([key[0], str(key[1]), key[2], key[3]] + tab[key]) + "\n")
        subprocess.run(
            f"'{CP.tool('bgzip')}' -f '{s3 / name}' && '{CP.tool('tabix')}' -f -s1 -b2 -e2 '{s3 / name}.gz'",
            shell=True, check=True,
        )
    cf = {
        "PAH": 0.02, "CFTR": 0.04, "HBB": 0.002, "AGXT": 0.003, "RPE65": 0.003, "GJB2": 0.03,
        "SLC3A1": 0.01, "COL4A3": 0.01, "SMN1": 1 / 47, "DMD": 0.0003, "FMR1": 1 / 151, "G6PD": 0.001,
    }
    with open(s3 / "gene_carrier_freq.tsv", "w") as f:
        f.write("gene\thgnc\tmoi\tn_plp_variants_in_gnomad\tcf_nfe\tcf_amr\tcf_afr\tcf_all\ttop_variant_share_nfe\tsource\tnote\n")
        for g, v in cf.items():
            f.write(f"{g}\t\t\t1\t{v}\t{v}\t{v}\t{v}\t\tsynthetic\t\n")
    (s3 / "stage3_info.json").write_text('{"built": "synthetic"}')
    pr_tbl = {k(s3p["pop_common"]): ["7", "208", "0", "214"], hbs: ["6", "208", "0", "214"]}
    with open(s3 / "stage3_pop.tsv", "w") as f:
        for key in sorted(pr_tbl, key=lambda x: (order[x[0]], x[1])):
            f.write("\t".join([key[0], str(key[1]), key[2], key[3]] + pr_tbl[key]) + "\n")
    subprocess.run(
        f"'{CP.tool('bgzip')}' -f '{s3 / 'stage3_pop.tsv'}' && '{CP.tool('tabix')}' -f -s1 -b2 -e2 '{s3 / 'stage3_pop.tsv'}.gz'",
        shell=True, check=True,
    )
    with open(s3 / "gene_onset.tsv", "w") as f:
        f.write("gene\trecessive_onset\tonsets\trecessive_disorders\n")
        for g, o in (
            ("PAH", "early"), ("CFTR", "variable"), ("SLC3A1", "early"), ("COL4A3", "early"),
            ("AGXT", "variable"), ("HBB", "early"), ("RPE65", "variable"), ("GJB2", "early"),
        ):
            f.write(f"{g}\t{o}\t\t1\n")
    real_j = CP.STAGE3 / "coding_junctions.tsv.gz"
    if real_j.exists():
        shutil.copy(real_j, s3 / "coding_junctions.tsv.gz")
    env3 = dict(env, CARRYSCAN_STAGE3=str(s3), CARRYSCAN_PARTNER_OUT=str(work / "partner_match"))
    p3 = subprocess.run(
        [sys.executable, "-m", "carrier.stage3_predicted", "--run", str(run)],
        env=env3, capture_output=True, text=True, errors="replace",
    )
    check("stage 3 runs on synthetic run", p3.returncode == 0, p3.stderr[-800:])
    if p3.returncode != 0:
        return
    pr = {r["vcf_id"]: r for r in csv.DictReader(open(run / "calls_predicted.csv"))}
    rv_ = {r["vcf_id"]: r for r in csv.DictReader(open(run / "stage2_revisions.csv"))}
    vid = lambda t: f"{t[0]}-{t[1]}-{t[2]}-{t[3]}"
    m = pr.get(vid(s3p["missense"]))
    check("rare PAH missense (REVEL 0.95) = class 3, 4 pt, ~46%", m and m["class"] == "3_missense_predicted" and m["evidence_points"] == "4" and abs(float(m["p_pathogenic"]) - 0.463) < 0.002)
    check("common missense filtered out", vid(s3p["common_missense"]) not in pr)
    bm = pr.get(vid(s3p["bs2_missense"]))
    check("PAH missense with 3 homozygotes in early-onset gene: BS2 -4", bm and bm["raw_points"] == "4" and bm["bs2_points"] == "-4" and abs(float(bm["p_pathogenic"]) - 0.044) < 0.002)
    fc = pr.get(vid(s3p["filtered_common"]))
    check("damaging missense at gnomAD-filtered site (8%) = class 6s set_aside", fc and fc["class"] == "6s_common_at_filtered_site" and fc["confidence"] == "set_aside")
    sp = pr.get(vid(s3p["splice"]))
    check("intronic variant SpliceAI 0.80 = class 4, 2 pt", sp and sp["class"] == "4_splice_predicted" and sp["evidence_points"] == "2")
    un = pr.get(vid(s3p["unscored"]))
    check("unscored splice-region variant = class 4u", un and un["class"] == "4u_splice_unscored")
    lsf = Path(env3["CARRYSCAN_CACHE"]) / "spliceai_local.tsv"
    u = s3p["unscored"]
    lsf.write_text(f"chrom\tpos\tref\talt\tds_max\n{u[0]}\t{u[1]}\t{u[2]}\t{u[3]}\t0.61\n")
    subprocess.run([sys.executable, "-m", "carrier.stage3_predicted", "--run", str(run)], env=env3, capture_output=True, text=True, errors="replace")
    ul = {r["vcf_id"]: r for r in csv.DictReader(open(run / "calls_predicted.csv"))}.get(vid(u))
    check("local SpliceAI 0.61 promotes 4u to class 4, 2 pt", ul and ul["class"] == "4_splice_predicted" and ul["evidence_points"] == "2" and ul["evidence_tool"] == "SpliceAI (local)")
    lsf.unlink()
    subprocess.run([sys.executable, "-m", "carrier.stage3_predicted", "--run", str(run)], env=env3, capture_output=True, text=True, errors="replace")
    if "inframe" in s3p:
        inf = pr.get(vid(s3p["inframe"]))
        check("rare 3-bp CFTR deletion = class 5 in-frame (~17%)", inf and inf["class"] == "5_inframe" and abs(float(inf["p_pathogenic"]) - 0.166) < 0.002)
    pr_now = {r["vcf_id"]: r for r in csv.DictReader(open(run / "calls_predicted.csv"))}
    pc = pr_now.get(vid(s3p["pop_common"]))
    check("supplemental 1000G common missense (7/208) = class 6p set_aside", pc and pc["class"] == "6p_common_in_pop" and pc["confidence"] == "set_aside" and pc["pop_ac"] == "7")
    hbr = rv_.get(f"{hbs[0]}-{hbs[1]}-{hbs[2]}-{hbs[3]}", {})
    check("ClinVar HbS noted COMMON_IN_POP, never set aside", "COMMON_IN_POP" in hbr.get("revision", "") and "BA1_COMMON" not in hbr.get("revision", "") and "SET_ASIDE" not in hbr.get("revision", ""))
    b = rv_.get(vid(s3p["ba1"]), {})
    check("SLC3A1 M618I set aside as BA1_COMMON", "BA1_COMMON" in b.get("revision", ""))
    f508_id = next((r["vcf_id"] for r in csv.DictReader(open(run / "calls_small.csv")) if "p.Phe508del" in r["clinvar_name"]), "")
    f5 = rv_.get(f508_id, {})
    check("CFTR F508del not set aside", "BA1_COMMON" not in f5.get("revision", "") and "UNRATED_LOF" not in f5.get("revision", ""))
    lh = rv_.get(vid(s3p["lof_hom"]), {})
    check("unrated LoF with 3 homozygotes (variable onset): kept for review", "UNRATED_LOF_HOMOZYGOTES" in lh.get("revision", "") and "UNRATED_LOF_SET_ASIDE" not in lh.get("revision", ""))
    if "lof_filtered" in s3p:
        lf_ = rv_.get(vid(s3p["lof_filtered"]), {})
        check("unrated LoF at gnomAD-filtered site (2%): set aside", "UNRATED_LOF_SET_ASIDE" in lf_.get("revision", ""))
    agxt = [r for r in csv.DictReader(open(run / "calls_small.csv")) if r["gene"] == "AGXT" and r["class"] == "2_lof"]
    flagged = [r for r in agxt if "NET_INFRAME_CLUSTER" in rv_.get(r["vcf_id"], {}).get("revision", "")]
    check("AGXT 1-bp + 2-bp deletions flagged NET_INFRAME_CLUSTER", len(agxt) == 2 and len(flagged) == 2)

    rp = subprocess.run(
        [sys.executable, "-m", "carrier.report", "--run", str(run), "--panel", "kidney_stone"],
        env=env3, capture_output=True, text=True, errors="replace",
    )
    check("report builds with stage-3 + optional panel", rp.returncode == 0, rp.stderr[-800:])
    if rp.returncode == 0:
        txt = (run / "report.txt").read_text()
        dom = txt.split("DOMINANT —")[1].split("X-LINKED —")[0]
        rec = txt.split("RECESSIVE CARRIER FINDINGS")[1].split("DOMINANT —")[0]
        check("COL4A3 listed in full under DOMINANT", "COL4A3" in dom and "heterozygous carriers can be affected" in dom)
        check("HbS and GJB2 35delG stay out of DOMINANT", "c.20A>T (p.Glu7Val)" not in dom and "c.35del" not in dom)
        check("predicted PAH missense shown under RECESSIVE", "Predicted (stage 3)" in rec and "PAH" in rec and "46%" in rec)
        check("optional kidney-stone panel renders when requested", "KIDNEY STONE, URATE" in txt and "CYP24A1" in txt)
        mos = txt.split("POSSIBLE MOSAIC CALLS")[1].split("SET ASIDE")[0] if "POSSIBLE MOSAIC CALLS" in txt else ""
        check("possible mosaic listed with orientation", "HBB" in mos and "F1R2/F2R1 3/2" in mos)
        art = txt.split("SET ASIDE: LOW-FRACTION LIBRARY ARTIFACTS")[1].split("SET ASIDE: COMMON AT")[0] if "SET ASIDE: LOW-FRACTION LIBRARY ARTIFACTS" in txt else ""
        check("one-sided artifact set aside", "SLC3A1" in art and "3/0" in art)

    dg_out = work / "digest"
    dg_out.mkdir()
    dg = subprocess.run([sys.executable, "-m", "carrier.digest", "--run", str(run), "--out", str(dg_out)], env=env3, capture_output=True, text=True, errors="replace")
    check("pseudonymized digest builds", dg.returncode == 0, dg.stderr[-600:])
    if dg.returncode == 0:
        share = next(dg_out.glob("carrier_digest_2*.md")).read_text()
        key = next(dg_out.glob("carrier_digest_key_*.md")).read_text()
        leak = re.findall(r"\b(CFTR|PAH|COL4A3|HBB|AGXT|SLC3A1|GJB2|RPE65|G6PD|SMN1)\b|chr[0-9XY]+[-:]\d|p\.[A-Z][a-z]{2}\d|rs\d{3,}", share)
        check("digest leaks no gene, position, protein change, or rsID", not leak, str(leak[:5]))
        check("digest includes BS2 and MANE columns", "gnomAD filtering AF" in share and "MANE:" in share and "homozygotes -4 [onset early] = 0 pt" in share)
        check("digest separates possible mosaic and library artifacts", "## Possible mosaic" in share and "| M1 |" in share and "library artifact" in share.split("## Set aside")[1])
        check("key maps IDs back to genes", "| PAH |" in key and "| CFTR |" in key and "| M1 | HBB |" in key)

    dm = subprocess.run([sys.executable, "-m", "carrier.partner_match", "--template", "--label", "test", "--run", str(run)], env=env3, capture_output=True, text=True, errors="replace")
    check("partner template builds", dm.returncode == 0, dm.stderr[-600:])
    if dm.returncode != 0:
        return
    tpl = sorted((work / "partner_match").glob("test_template_*.csv"))[-1]
    tg = {r["gene"]: r for r in csv.DictReader(open(tpl))}
    check("template lists findings, standing genes, and X-linked panel genes", all(g in tg for g in ("PAH", "CFTR", "HBB", "SMN1", "FMR1", "DMD")) and "SLC3A1" not in tg)
    partner = work / "partner_test.csv"
    with open(partner, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "result", "variant", "method", "detection_rate", "lab_residual_risk"])
        w.writerow(["PAH", "negative", "", "sequencing", "99%", ""])
        w.writerow(["CFTR", "carrier", "c.1624G>T", "sequencing", "", ""])
        w.writerow(["SMN1", "negative", "", "copy_number", "", "1 in 1,200"])
        w.writerow(["DMD", "carrier", "exon 45 deletion", "sequencing+deldup", "", ""])
    dm = subprocess.run(
        [sys.executable, "-m", "carrier.partner_match", "--partner", str(partner), "--label", "test", "--run", str(run), "--embryo-sex", "XY"],
        env=env3, capture_output=True, text=True, errors="replace",
    )
    check("partner match runs", dm.returncode == 0, dm.stderr[-600:])
    if dm.returncode != 0:
        return
    res = {r["gene"]: r for r in csv.DictReader(open(sorted((work / "partner_match").glob("test_match_*.csv"))[-1]))}
    risk = lambda g: float(res[g]["child_risk"]) if g in res and res[g]["child_risk"] != "" else None
    q = 1 - 0.99 * 0.5
    for r in csv.DictReader(open(run / "calls_predicted.csv")):
        if r["gene"] == "CFTR" and r["p_pathogenic"]:
            q *= 1 - float(r["p_pathogenic"]) * 0.5
    check("CFTR joint risk matches expected", risk("CFTR") and abs(risk("CFTR") - (1 - q) * 0.5) < 1e-6)
    qp = 1.0
    for r in csv.DictReader(open(run / "calls_predicted.csv")):
        if r["gene"] == "PAH" and r["p_pathogenic"]:
            qp *= 1 - float(r["p_pathogenic"]) * (0.7 if r["qc_flags"] else 1.0) * 0.5
    exp_pah = (1 - qp) * (0.02 * 0.01 / (1 - 0.02 * 0.99)) * 0.5
    check("PAH joint risk with 99% negative residual matches expected", risk("PAH") and abs(risk("PAH") - exp_pah) / exp_pah < 0.01)
    check("DMD maternal carrier -> 0.5 risk for XY offspring", risk("DMD") == 0.5)
    exp_smn = (1 / 47) * 0.5 * (1 / 1200) * 0.5
    check("SMN1 uses lab residual risk", risk("SMN1") and abs(risk("SMN1") - exp_smn) / exp_smn < 0.01)

    cache = Path(env["CARRYSCAN_CACHE"])
    (cache / "alt_norm.sig.json").unlink()
    (cache / "alt_norm.vcf.gz").write_bytes(b"half-written")
    run2 = work / "run_after_kill"
    p2 = subprocess.run(
        [sys.executable, "-m", "carrier.stage2_small", "--run", str(run2), "--gvcf", str(work / "synthetic.gvcf.gz")],
        env=env, capture_output=True, text=True, errors="replace",
    )
    n1 = sum(1 for _ in open(run / "calls_small.csv"))
    n2 = sum(1 for _ in open(run2 / "calls_small.csv")) if p2.returncode == 0 else -1
    check("interrupted cache rebuilt cleanly with identical calls", p2.returncode == 0 and n1 == n2)

    bad = work / "bad_names.vcf"
    bad.write_text("##fileformat=VCFv4.2\n##contig=<ID=1,length=248956422>\n##contig=<ID=X,length=156040895>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    try:
        L.preflight_contigs(CP.tool("bcftools"), bad, CP.FASTA)
        msg = ""
    except SystemExit as e:
        msg = str(e)
    check("contig preflight catches 1-vs-chr1 mismatch", "chr-prefixed" in msg, msg[:200])


def check_run(run):
    run = Path(run)
    print("Run integrity checks")
    calls = list(csv.DictReader(open(run / "calls_small.csv")))
    check("run has calls_small.csv", True)
    fs = list(csv.DictReader(open(run / "founder_sites.csv")))
    resolved = [r for r in fs if r["status"] != "NOT_RESOLVED_IN_CLINVAR"]
    check("all founder sites resolved in ClinVar", len(resolved) == len(fs), f"{len(fs) - len(resolved)} unresolved")
    keys = {r["vcf_id"] for r in calls}
    bad = [r for r in fs if r["status"] == "CONFIRMED_REFERENCE" and f"{r['chrom']}-{r['pos']}-{r['ref']}-{r['alt']}" in keys]
    check("no founder is both confirmed reference and called", not bad)
    car = [r for r in fs if r["status"] == "CARRIER"]
    miss = [r for r in car if f"{r['chrom']}-{r['pos']}-{r['ref']}-{r['alt']}" not in keys]
    check("every founder carrier site appears in calls table", not miss)
    rd = sum(1 for r in fs if r["status"] in ("CARRIER", "CONFIRMED_REFERENCE"))
    print(f"  founder sites readable: {rd}/{len(fs)}")
    ca = list(csv.DictReader(open(run / "gene_callability.csv")))
    fr = sorted(float(r["readable_fraction"]) for r in ca)
    if fr:
        print(f"  coding callability: median {fr[len(fr)//2]:.3f}, {sum(1 for x in fr if x >= 0.99):,}/{len(fr):,} >=99%")
    check("median disease-gene coding callability >= 0.95", bool(fr and fr[len(fr) // 2] >= 0.95))
    db = sqlite3.connect(run / "carrier.sqlite")
    has3 = bool(db.execute("select 1 from sqlite_master where name='calls_predicted'").fetchone())
    db.close()
    print("  stage 3 present:" if has3 else "  stage 3 not run", has3)


def tables():
    from carrier import lib as L
    from carrier import paths as CP

    s3 = CP.STAGE3
    print("Stage-3 reference table checks")
    need = [s3 / f for f in ("stage3_gnomad.tsv.gz", "alphamissense_disease_cds.tsv.gz", "revel_disease_cds.tsv.gz", "gene_carrier_freq.tsv")]
    if not all(f.exists() for f in need) or not (CP.BUILD / "clinvar_plp.tsv.gz").exists():
        print("  stage-3 tables not prepared yet; skipped")
        return
    tabix = CP.tool("tabix")
    want = {"SLC3A1": "(SLC3A1):c.1854G>A", "CFTR": "(CFTR):c.1521_1523del", "HFE": "(HFE):c.845G>A", "PAH": "(PAH):c.1222C>T"}
    keys = {}
    for r in L.read_tsv(CP.BUILD / "clinvar_plp.tsv.gz"):
        for g, nm in want.items():
            if nm in (r.get("name") or ""):
                keys[g] = (r["chrom"], int(r["pos"]), r["ref"], r["alt"])

    def get(table, k):
        out = subprocess.run([tabix, str(table), f"{k[0]}:{k[1]}-{k[1]}"], capture_output=True, text=True, errors="replace").stdout.splitlines()
        for line in out:
            p = line.split("\t")
            if (p[0], int(p[1]), p[2], p[3]) == k:
                return p[4:]
        return None

    def f(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return None

    g = get(s3 / "stage3_gnomad.tsv.gz", keys["SLC3A1"]) if "SLC3A1" in keys else None
    check("SLC3A1 M618I filtering AF >= 5% in gnomAD", g and f(g[3]) is not None and f(g[3]) >= 0.05)
    g = get(s3 / "stage3_gnomad.tsv.gz", keys["CFTR"]) if "CFTR" in keys else None
    check("CFTR F508del NFE AF in 0.5%–2.5%", g and 0.005 <= (f(g[5]) or 0) <= 0.025)
    g = get(s3 / "stage3_gnomad.tsv.gz", keys["HFE"]) if "HFE" in keys else None
    check("HFE C282Y NFE AF >= 3% (BA1-exempt)", g and (f(g[5]) or 0) >= 0.03)
    r = get(s3 / "revel_disease_cds.tsv.gz", keys["PAH"]) if "PAH" in keys else None
    a = get(s3 / "alphamissense_disease_cds.tsv.gz", keys["PAH"]) if "PAH" in keys else None
    check("PAH R408W damaging in REVEL and AlphaMissense", r and a and f(r[0]) >= 0.644 and f(a[0]) >= 0.564)
    cf = {x["gene"]: x for x in L.read_tsv(s3 / "gene_carrier_freq.tsv")}
    v = float(cf.get("CFTR", {}).get("cf_nfe", 0) or 0)
    check("CFTR NFE carrier frequency 1/40–1/20", 1 / 40 <= v <= 1 / 20)
    v = float(cf.get("SMN1", {}).get("cf_nfe", 0) or 0)
    check("SMN1 NFE carrier frequency from literature (1/47)", abs(v - 1 / 47) < 1e-4)
    if (s3 / "gene_onset.tsv").exists():
        on = {x["gene"]: x["recessive_onset"] for x in L.read_tsv(s3 / "gene_onset.tsv")}
        check("Orphanet onset: PAH/COL4A3 early, CFTR/HFE variable", [on.get(g) for g in ("PAH", "COL4A3", "CFTR", "HFE")] == ["early", "early", "variable", "variable"])
    if (s3 / "coding_junctions.tsv.gz").exists():
        ix = L.TxIndex(CP.BUILD / "transcripts.tsv", s3 / "coding_junctions.tsv.gz")
        e = ix.mane["CFTR"][3][1]
        vw = ix.view("CFTR", e + 1, splice=True)
        check("MANE splice view on CFTR exon-4 donor", vw.startswith("MANE: canonical splice site; edge used by") and ix.view("CFTR", e + 30) == "MANE: intron, 30 bp from an exon")


def properties(seed=20260412):
    from carrier import data as D
    from carrier import digest as DG
    from carrier import lib as L
    from carrier import partner_match as M
    from carrier import report as R
    from carrier import stage3_predicted as P3

    rng = random.Random(seed)
    print(f"Property-based checks (seed={seed})")

    # 1. Interval arithmetic: merge, overlap, gaps
    ok_merge = ok_partition = ok_mono = True
    for _ in range(300):
        n = rng.randint(0, 12)
        ivs = []
        for _ in range(n):
            a = rng.randint(1, 80)
            b = rng.randint(a, a + rng.randint(0, 25))
            ivs.append((a, b))
        merged = L.merge(ivs)
        if L.merge(merged) != merged:
            ok_merge = False
            break
        shuf = list(ivs)
        rng.shuffle(shuf)
        if L.merge(shuf) != merged:
            ok_merge = False
            break
        if any(a > b for a, b in merged) or any(merged[i][1] + 1 >= merged[i + 1][0] for i in range(len(merged) - 1)):
            ok_merge = False
            break
        covered = set()
        for a, b in ivs:
            covered.update(range(a, b + 1))
        merged_pts = set()
        for a, b in merged:
            merged_pts.update(range(a, b + 1))
        if covered != merged_pts:
            ok_merge = False
            break

        iset = L.IntervalSet(ivs)
        qs = rng.randint(1, 90)
        qe = rng.randint(qs, qs + rng.randint(0, 40))
        ov = iset.overlap(qs, qe)
        gs = iset.gaps(qs, qe)
        gap_len = sum(b - a + 1 for a, b in gs)
        qset = set(range(qs, qe + 1))
        gap_pts = set()
        for a, b in gs:
            gap_pts.update(range(a, b + 1))
        if (
            ov + gap_len != qe - qs + 1
            or ov != len(qset & covered)
            or gap_pts != qset - covered
            or any(a > b or a < qs or b > qe for a, b in gs)
            or any(gs[i][1] + 1 >= gs[i + 1][0] for i in range(len(gs) - 1))
            or iset.overlap(qe + 1, qs) != 0
            or iset.gaps(qe + 1, qs) != []
        ):
            ok_partition = False
            break

        ea = rng.randint(1, 80)
        eb = rng.randint(ea, ea + 20)
        iset2 = L.IntervalSet(ivs + [(ea, eb)])
        gap_len2 = sum(b - a + 1 for a, b in iset2.gaps(qs, qe))
        if iset2.overlap(qs, qe) < ov or gap_len2 > gap_len:
            ok_mono = False
            break
    check("intervals: merge is sorted, disjoint, idempotent, order-invariant, exact (300 trials)", ok_merge)
    check("intervals: overlap(s,e) + sum(gaps(s,e)) == e-s+1 and exact gaps (300 trials)", ok_partition)
    check("intervals: overlap monotonic non-decreasing and gaps non-increasing (300 trials)", ok_mono)

    # 2. Read / allele helpers
    comp = str.maketrans("ACGT", "TGCA")
    valid_snv_classes = {"C>A", "C>G", "C>T", "T>A", "T>C", "T>G"}
    ok_sub = all(
        L.sub_class(r, a) in valid_snv_classes and L.sub_class(r, a) == L.sub_class(r.translate(comp), a.translate(comp))
        for r in "ACGT" for a in "ACGT" if r != a
    ) and L.sub_class("AT", "A") == "indel" and L.sub_class("A", "AT") == "indel"
    ok_orient = all(
        L.one_sided((a, b), r, alt) == L.one_sided((b, a), r, alt)
        for _ in range(300)
        for a, b in [(rng.randint(0, 30), rng.randint(0, 30))]
        for r, alt in [("G", "T"), ("C", "T"), ("AT", "A")]
    )
    ok_zyg = True
    for a in ("0", "1", "2", "."):
        for b in ("0", "1", "2", "."):
            if L.zygosity(f"{a}/{b}") != L.zygosity(f"{a}|{b}") or L.zygosity(f"{a}/{b}") != L.zygosity(f"{b}/{a}"):
                ok_zyg = False
    check("sub_class: 6-class closure and strand-complement invariance", ok_sub)
    check("one_sided: symmetric in F1R2/F2R1 orientation counts (300 trials)", ok_orient)
    check("zygosity: phase- and allele-order-invariant", ok_zyg)

    # 3. Stage 3 Bayesian pathogenicity & frequency math
    ok_post = True
    for _ in range(300):
        p1 = rng.uniform(-15.0, 15.0)
        p2 = p1 + rng.uniform(0.01, 10.0)
        y1, y2 = P3.posterior(p1), P3.posterior(p2)
        if not (0.0 < y1 < y2 < 1.0):
            ok_post = False
            break
        q = rng.uniform(-5.0, 5.0)
        ypq = P3.posterior(p1 + q)
        lhs = ypq / (1.0 - ypq)
        rhs = (y1 / (1.0 - y1)) * (P3.ODDS_PER_POINT ** q)
        if not math.isclose(lhs, rhs, rel_tol=1e-8):
            ok_post = False
            break
    check("posterior: in (0,1), strictly increasing, exact Bayes odds composition (300 trials)", ok_post and math.isclose(P3.posterior(0), P3.PRIOR, rel_tol=1e-12))

    ok_pts = P3.points_from(None, P3.REVEL_PP3, P3.REVEL_BP4) is None and P3.points_from(None, P3.AM_PP3, P3.AM_BP4) is None
    for pp3, bp4 in ((P3.REVEL_PP3, P3.REVEL_BP4), (P3.AM_PP3, P3.AM_BP4)):
        scores = sorted(rng.uniform(0.0, 1.0) for _ in range(250)) + [0.0, 1.0]
        scores.sort()
        vals = [P3.points_from(x, pp3, bp4) for x in scores]
        if any(v is None or not (-4 <= v <= 4) for v in vals) or any(vals[i] > vals[i + 1] for i in range(len(vals) - 1)):
            ok_pts = False
    check("points_from: bounded in [-4, 4] and monotonic in REVEL/AlphaMissense", ok_pts)

    ok_bs2 = True
    for onset in ("early", "variable", "late", "not_in_orphanet", "unknown"):
        if P3.bs2_points(0, onset) != 0:
            ok_bs2 = False
        prev = 0
        for nh in (0, 1, 2, 3, 5, 10, 50, 500):
            v = P3.bs2_points(nh, onset)
            if v > 0 or v > prev or P3.bs2_points(nh, "early") > v:
                ok_bs2 = False
            prev = v
    check("bs2_points: non-positive, monotonic in nhom, early-onset strictest", ok_bs2)

    ok_faf = True
    for _ in range(150):
        an = rng.randint(10, 10000)
        ac1 = rng.randint(0, min(150, an - 1))
        ac2 = rng.randint(ac1, min(160, an))
        f1, f2 = P3.faf95(ac1, an), P3.faf95(ac2, an)
        if not (0.0 <= f1 <= ac1 / an + 1e-12 and f1 <= f2 + 1e-12):
            ok_faf = False
            break
        if ac1 > 0 and P3.faf95(ac1, an + rng.randint(1, 5000)) > f1 + 1e-12:
            ok_faf = False
            break
    check("faf95: in [0, ac/an], monotonic in ac and 1/an (150 trials)", ok_faf and P3.faf95(0, 1000) == 0.0)

    ok_sd = True
    for _ in range(200):
        n_ex = rng.randint(1, 6)
        cur = rng.randint(100, 500)
        exons = []
        for _ in range(n_ex):
            w = rng.randint(10, 80)
            exons.append((cur, cur + w))
            cur += w + rng.randint(20, 100)
        T = {"exons": exons}
        pos = rng.randint(exons[0][0] - 20, exons[-1][1] + 20)
        exd, ind = P3.splice_distance(T, pos)
        if exd is not None and ind is not None:
            ok_sd = False
            break
        if (exd is not None and exd < 0) or (ind is not None and ind < 1):
            ok_sd = False
            break
        if n_ex == 1 and (exd is not None or ind is not None):
            ok_sd = False
            break
    check("splice_distance: exonic/intronic mutually exclusive and valid (200 trials)", ok_sd)

    # 4. Partner-risk & transmission math
    ok_res = True
    for _ in range(300):
        pr1 = rng.uniform(0.0, 0.999)
        pr2 = rng.uniform(pr1, 0.9999)
        s1 = rng.uniform(0.0, 1.0)
        s2 = rng.uniform(s1, 1.0)
        r1 = M.residual_carrier_risk(pr1, s1)
        r2 = M.residual_carrier_risk(pr1, s2)
        r_hi = M.residual_carrier_risk(pr2, s1)
        if not (0.0 <= r2 <= r1 <= pr1 + 1e-15 and r1 <= r_hi + 1e-15 and r_hi <= 1.0):
            ok_res = False
            break
    check(
        "residual_carrier_risk: in [0, prior], monotonic in sensitivity & prior (300 trials)",
        ok_res
        and M.residual_carrier_risk(0.0, 0.5) == 0.0
        and math.isclose(M.residual_carrier_risk(0.04, 0.0), 0.04, rel_tol=1e-12)
        and M.residual_carrier_risk(0.04, 1.0) == 0.0,
    )

    ok_tx = M.combined_transmission_prob([]) == 0.0
    for _ in range(200):
        hits = [(rng.uniform(0.0, 1.0), rng.uniform(0.0, 1.0)) for _ in range(rng.randint(1, 6))]
        c1 = M.combined_transmission_prob(hits)
        shuf = list(hits)
        rng.shuffle(shuf)
        c2 = M.combined_transmission_prob(shuf)
        extra = (rng.uniform(0.0, 1.0), rng.uniform(0.0, 1.0))
        c3 = M.combined_transmission_prob(hits + [extra])
        mx = max(p * t for p, t in hits)
        ub = min(1.0, sum(p * t for p, t in hits))
        if not (0.0 <= c1 <= 1.0 and math.isclose(c1, c2, abs_tol=1e-12) and mx - 1e-12 <= c1 <= ub + 1e-12 and c3 >= c1 - 1e-12):
            ok_tx = False
            break
    check("combined_transmission_prob: bounded, order-invariant, union-bounded, monotonic (200 trials)", ok_tx)

    ok_joint = True
    for _ in range(300):
        p1 = rng.uniform(0.0, 1.0)
        p2 = rng.uniform(p1, 1.0)
        q1 = rng.uniform(0.0, 1.0)
        q2 = rng.uniform(q1, 1.0)
        rr1 = M.joint_offspring_risk("recessive", p1, q1)
        rr2 = M.joint_offspring_risk("recessive", p2, q2)
        if not (0.0 <= rr1 <= 0.5 * min(p1, q1) + 1e-15 and rr1 <= rr2 + 1e-15):
            ok_joint = False
            break
        for psex in ("XY", "XX"):
            r_xy = M.joint_offspring_risk("X-linked", p1, q1, proband_sex=psex, embryo_sex="XY")
            r_xx = M.joint_offspring_risk("X-linked", p1, q1, proband_sex=psex, embryo_sex="XX")
            r_all = M.joint_offspring_risk("X-linked", p1, q1, proband_sex=psex, embryo_sex="all")
            r_hi = M.joint_offspring_risk("X-linked", p2, q2, proband_sex=psex, embryo_sex="all")
            if not (0.0 <= r_xy <= 1.0 and 0.0 <= r_xx <= 1.0 and math.isclose(r_all, (r_xy + r_xx) / 2.0, abs_tol=1e-15) and r_all <= r_hi + 1e-15):
                ok_joint = False
                break
        if M.joint_offspring_risk("X-linked", p1, q1, proband_sex="XY", embryo_sex="XY") != M.joint_offspring_risk("X-linked", p2, q1, proband_sex="XY", embryo_sex="XY"):
            ok_joint = False
            break
    check("joint_offspring_risk: bounded, monotonic, X-linked sex & paternal invariants (300 trials)", ok_joint)

    # 5. Classification state machine & count conservation
    s2_classes = ["1_clinvar_plp", "1c_clinvar_conflicting", "2_lof", "2b_lof_mechanism_unestablished", "2x_lof_clinvar_benign"]
    s3_classes = ["3_missense_predicted", "4_splice_predicted", "5_inframe", "4u_splice_unscored", "6s_common_at_filtered_site", "6p_common_in_pop"]
    call_types = ["germline", "", "possible_mosaic", "lowaf_artifact", "unexpected_type"]
    rev_pool = ["", "BA1_COMMON", "UNRATED_LOF_SET_ASIDE", "UNRATED_LOF_HOMOZYGOTES", "NET_INFRAME_CLUSTER", "VARIABLE_PENETRANCE", "BA1_COMMON;COMMON_IN_POP"]
    ok_sm = ok_fp = True
    for trial in range(150):
        calls, pred, revs = [], [], {}
        expected = {b: 0 for b in D.CALL_BUCKETS}
        for j in range(rng.randint(0, 10)):
            vid = f"chr1-{1000 + trial * 100 + j}-A-G"
            kl = rng.choice(s2_classes)
            ct = rng.choice(call_types)
            rv = rng.choice(rev_pool)
            bkt = D.route_call(kl, ct, rv, is_predicted=False)
            if bkt not in D.CALL_BUCKETS:
                ok_sm = False
            if kl == "2x_lof_clinvar_benign" and bkt != "filtered":
                ok_sm = False
            if kl != "2x_lof_clinvar_benign" and D.set_aside_rev(rv) and bkt != "set_aside":
                ok_sm = False
            expected[bkt] += 1
            row = {
                "vcf_id": vid, "class": kl, "call_type": ct, "bins": "recessive", "gene": f"GENE{j}",
                "zygosity": rng.choice(["heterozygous", "homozygous", "hemizygous"]),
                "confidence": rng.choice(["high", "review"]), "consequence": "missense",
                "clinvar_sig": "Pathogenic", "allele_balance": str(round(rng.uniform(0.05, 0.9), 3)),
                "pos": 1000 + j, "ref": "A", "alt": "G",
            }
            calls.append(row)
            if rv:
                revs[vid] = {"vcf_id": vid, "revision": rv, "gnomad_status": "present", "gnomad_popmax": "0.001"}
            p_eff, tx, _ = M.finding_prob(row, revs)
            if not (0.0 <= p_eff <= 1.0 and 0.0 <= tx <= 1.0):
                ok_fp = False
            if bkt in ("filtered", "unscored", "set_aside", "lowaf_artifact") and (p_eff != 0.0 or tx != 0.0):
                ok_fp = False
        for j in range(rng.randint(0, 10)):
            vid = f"chr2-{2000 + trial * 100 + j}-C-T"
            kl = rng.choice(s3_classes)
            ct = rng.choice(call_types)
            bkt = D.route_call(kl, ct, "", is_predicted=True)
            if bkt not in D.CALL_BUCKETS:
                ok_sm = False
            if kl == "4u_splice_unscored" and bkt != "unscored":
                ok_sm = False
            if kl in D.PRED_SET_ASIDE and bkt != "set_aside":
                ok_sm = False
            expected[bkt] += 1
            row = {
                "vcf_id": vid, "class": kl, "call_type": ct, "bins": "recessive", "gene": f"PGENE{j}",
                "zygosity": "heterozygous", "confidence": "high", "consequence": "missense",
                "evidence_tool": "REVEL", "raw_points": 3, "bs2_points": 0, "evidence_points": 3,
                "p_pathogenic": round(rng.uniform(0.0, 1.0), 3), "allele_balance": str(round(rng.uniform(0.05, 0.9), 3)),
                "pos": 2000 + j, "ref": "C", "alt": "T",
            }
            pred.append(row)
            p_eff, tx, _ = M.finding_prob(row, revs)
            if not (0.0 <= p_eff <= 1.0 and 0.0 <= tx <= 1.0):
                ok_fp = False
            if bkt in ("filtered", "unscored", "set_aside", "lowaf_artifact") and (p_eff != 0.0 or tx != 0.0):
                ok_fp = False
        dig, keys = DG.build_digest("prop_run", calls, pred, revs, [{"readable_fraction": 0.99}], None)
        total_out = len(dig.known) + len(dig.predicted) + len(dig.mosaic) + len(dig.set_aside) + dig.n_unscored + expected["filtered"]
        if (
            len(dig.known) != expected["known"]
            or len(dig.predicted) != expected["predicted"]
            or len(dig.mosaic) != expected["possible_mosaic"]
            or len(dig.set_aside) != expected["set_aside"] + expected["lowaf_artifact"]
            or dig.n_unscored != expected["unscored"]
            or total_out != len(calls) + len(pred)
            or len(keys) != len(dig.known) + len(dig.predicted) + len(dig.mosaic) + len(dig.set_aside)
        ):
            ok_sm = False
            break
    check("state machine: total mutual-exclusion partition & digest count conservation (150 batches)", ok_sm)
    check("finding_prob: probabilities in [0,1] and zeroed on all set-aside/filtered buckets", ok_fp)

    # 6. Typed privacy boundary & non-interference
    row_slots = set(DG.ShareSafeRow.__slots__)
    dig_slots = set(DG.ShareSafeDigest.__slots__)
    qc_slots = set(R.ShareSafeQC.__slots__)
    ok_types = (
        not (row_slots & DG.IDENTIFYING_FIELDS)
        and not (dig_slots & DG.IDENTIFYING_FIELDS)
        and not (qc_slots & DG.IDENTIFYING_FIELDS)
    )
    try:
        DG.render_share_digest({"gene": "CFTR"})
        ok_guard = False
    except TypeError:
        ok_guard = True
    try:
        R.render_share_qc({"gene": "CFTR"})
        ok_guard = False
    except TypeError:
        pass
    sample_row = DG.deidentify_call({"class": "1_clinvar_plp", "zygosity": "heterozygous", "confidence": "high"}, "K1", "K", "known", None)
    try:
        sample_row.confidence = "mutated"
        ok_frozen = False
    except (FrozenInstanceError, AttributeError):
        ok_frozen = True
    check("privacy types: ShareSafe dataclasses forbid identifying fields, are frozen, and reject raw dicts", ok_types and ok_guard and ok_frozen)

    ok_leak = ok_noninterf = True
    for i in range(200):
        tag = f"CANARY{i:04d}"
        gene_a, gene_b = f"FAKEGENE{tag}A", f"FAKEGENE{tag}B"
        pos_a, pos_b = 10_000_000 + i * 7, 20_000_000 + i * 11
        vid_a, vid_b = f"chr7-{pos_a}-ACGT-A", f"chr12-{pos_b}-TGCA-T"
        rsid_a, rsid_b = f"rs99{i:06d}1", f"rs88{i:06d}2"
        prot_a, prot_b = f"p.Trp{100 + i}Arg", f"p.Gly{200 + i}Ter"
        dis_a, dis_b = f"Secret Syndrome {tag} Alpha", f"Other Disorder {tag} Beta"
        kl = rng.choice(["1_clinvar_plp", "1c_clinvar_conflicting", "2_lof", "3_missense_predicted", "4_splice_predicted", "6s_common_at_filtered_site"])
        is_pred = kl in ("3_missense_predicted", "4_splice_predicted", "6s_common_at_filtered_site")
        ct = rng.choice(["germline", "possible_mosaic", "lowaf_artifact"])
        shared = {
            "class": kl, "call_type": ct, "bins": rng.choice(["recessive", "recessive;dominant", "X"]),
            "zygosity": rng.choice(["heterozygous", "homozygous", "hemizygous"]),
            "confidence": rng.choice(["high", "review", "set_aside"]),
            "consequence": rng.choice(["missense", "frameshift", "stop_gained", "splice_donor"]),
            "clinvar_stars": rng.choice(["", "1", "2", "3"]),
            "clinvar_conflict": f"Pathogenic(2)|{tag}(9)|Benign(1)",
            "qc_flags": f"LOW_DP;FILTER:{gene_a}_{pos_a};GNOMAD_HOMOZYGOTES_4;{tag}_LEAK",
            "allele_balance": "0.15",
            "alt_orientation": rng.choice(["3/2", "3/0", f"BAD_{tag}"]),
            "gnomad_status": "present", "gnomad_popmax": "0.002", "gnomad_faf95": "0.001", "gnomad_nhomalt": "2",
            "acmg_sf": rng.choice(["", "yes"]),
        }
        if is_pred:
            shared.update({
                "evidence_tool": rng.choice(["REVEL", "SpliceAI", f"POISON_{tag}"]),
                "raw_points": 3, "bs2_points": -1, "evidence_points": 2,
                "gene_onset": rng.choice(["early", "variable", f"ONSET_{tag}"]),
                "p_pathogenic": 0.166,
            })
        has_hl = rng.choice([True, False])
        call_a = {
            **shared, "gene": gene_a, "hgnc": f"HGNC:{10000 + i}", "chrom": "chr7", "pos": pos_a,
            "ref": "ACGT", "alt": "A", "vcf_id": vid_a, "genomic_name": f"NC_000007.14:g.{pos_a}A>G",
            "clinvar_id": str(500000 + i), "clinvar_name": f"NM_000001.1({gene_a}):c.100A>G ({prot_a}) {rsid_a}",
            "clinvar_disease": dis_a, "gene_diseases": f"AR: {dis_a}", "protein_change": prot_a,
            "transcript": f"ENST00000{i:06d}", "hard_locus": f"secret paralog {gene_a}" if has_hl else "",
            "revision_note": f"private note {tag}",
        }
        call_b = {
            **shared, "gene": gene_b, "hgnc": f"HGNC:{20000 + i}", "chrom": "chr12", "pos": pos_b,
            "ref": "TGCA", "alt": "T", "vcf_id": vid_b, "genomic_name": f"NC_000012.12:g.{pos_b}T>C",
            "clinvar_id": str(600000 + i), "clinvar_name": f"NM_000002.1({gene_b}):c.200T>C ({prot_b}) {rsid_b}",
            "clinvar_disease": dis_b, "gene_diseases": f"AR: {dis_b}", "protein_change": prot_b,
            "transcript": f"ENST00001{i:06d}", "hard_locus": f"different paralog {gene_b}" if has_hl else "",
            "revision_note": f"other note {tag}",
        }
        dig_a, keys_a = DG.build_digest("run_prop", [] if is_pred else [call_a], [call_a] if is_pred else [], {}, [{"readable_fraction": 0.995}], None)
        dig_b, _ = DG.build_digest("run_prop", [] if is_pred else [call_b], [call_b] if is_pred else [], {}, [{"readable_fraction": 0.995}], None)
        txt_a = DG.render_share_digest(dig_a)
        txt_b = DG.render_share_digest(dig_b)
        key_a = DG.render_digest_key("run_prop", keys_a)
        canaries = [tag, gene_a, str(pos_a), vid_a, rsid_a, prot_a, dis_a, f"ENST00000{i:06d}", f"HGNC:{10000 + i}"]
        if any(tok in txt_a for tok in canaries) or gene_a not in key_a or vid_a not in key_a:
            ok_leak = False
            break
        if dig_a != dig_b or txt_a != txt_b:
            ok_noninterf = False
            break
    check("privacy boundary: zero canary leakage into share-safe digest (200 adversarial trials)", ok_leak)
    check("privacy non-interference: mutating all identifying fields leaves share-safe digest bit-identical (200 trials)", ok_noninterf)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--unit", action="store_true")
    ap.add_argument("--properties", action="store_true")
    ap.add_argument("--seed", type=int, default=20260412)
    ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--tables", action="store_true")
    ap.add_argument("--run", help="run directory to validate")
    ap.add_argument("--keep", action="store_true", help="keep synthetic temporary work directory")
    a = ap.parse_args()
    if not (a.unit or a.properties or a.synthetic or a.run or a.tables):
        a.unit = a.properties = a.synthetic = a.tables = True
    if a.unit:
        unit()
    if a.properties or a.unit:
        properties(a.seed)
    if a.synthetic:
        w = synthetic()
        if w and not a.keep:
            shutil.rmtree(w, ignore_errors=True)
        elif w:
            print(f"  synthetic work folder kept: {w}")
    if a.tables:
        tables()
    if a.run:
        check_run(a.run)
    n_fail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS) - n_fail} passed, {n_fail} failed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
