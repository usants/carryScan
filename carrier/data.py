"""Static clinical reference lists and default model parameters (no genotype data).

Founder variants are specified by gene plus ClinVar cDNA (and optional protein)
notation. stage1_genes.py resolves them directly against ClinVar variant_summary
and refuses to resolve any entry unless both cDNA and protein match a single
VariationID.
"""

from typing import Literal

# (population_group, gene, cDNA, protein_or_None, label)
FOUNDERS = [
    # Caribbean / Puerto Rican
    ("Caribbean/Puerto Rican", "HPS1", "c.1472_1487dup", "p.His497fs", "HPS1 16-bp duplication (Hermansky-Pudlak type 1)"),
    # Canary Islands
    ("Canary Islands", "AGXT", "c.731T>C", "p.Ile244Thr", "AGXT I244T (primary hyperoxaluria type 1)"),
    # Iberian / Mediterranean
    ("Iberian/Mediterranean", "CFTR", "c.1521_1523del", "p.Phe508del", "CFTR F508del"),
    ("Iberian/Mediterranean", "CFTR", "c.1624G>T", "p.Gly542Ter", "CFTR G542X"),
    ("Iberian/Mediterranean", "CFTR", "c.3909C>G", "p.Asn1303Lys", "CFTR N1303K"),
    ("Iberian/Mediterranean", "CFTR", "c.1000C>T", "p.Arg334Trp", "CFTR R334W"),
    ("Iberian/Mediterranean", "CFTR", "c.1680-886A>G", None, "CFTR 1811+1.6kbA>G"),
    ("Iberian/Mediterranean", "CFTR", "c.579+1G>T", None, "CFTR 711+1G>T"),
    ("Iberian/Mediterranean", "CFTR", "c.2051_2052delinsG", "p.Lys684fs", "CFTR 2183AA>G"),
    ("Iberian/Mediterranean", "HBB", "c.118C>T", "p.Gln40Ter", "HBB codon 39 (beta0-thalassemia)"),
    ("Iberian/Mediterranean", "HBB", "c.93-21G>A", None, "HBB IVS-I-110 (beta+-thalassemia)"),
    ("Iberian/Mediterranean", "HBB", "c.92+1G>A", None, "HBB IVS-I-1 (beta0-thalassemia)"),
    ("Iberian/Mediterranean", "HBB", "c.92+6T>C", None, "HBB IVS-I-6 (beta+-thalassemia)"),
    ("Iberian/Mediterranean", "GJB2", "c.35del", "p.Gly12fs", "GJB2 35delG (hearing loss)"),
    ("Iberian/Mediterranean", "MEFV", "c.2080A>G", "p.Met694Val", "MEFV M694V (familial Mediterranean fever)"),
    ("Iberian/Mediterranean", "MEFV", "c.2040G>C", "p.Met680Ile", "MEFV M680I"),
    ("Iberian/Mediterranean", "MEFV", "c.2177T>C", "p.Val726Ala", "MEFV V726A"),
    ("Iberian/Mediterranean", "MEFV", "c.2082G>A", "p.Met694Ile", "MEFV M694I"),
    ("Iberian/Mediterranean", "ATP7B", "c.3207C>A", "p.His1069Gln", "ATP7B H1069Q (Wilson disease)"),
    ("Iberian/Mediterranean", "ATP7B", "c.1934T>G", "p.Met645Arg", "ATP7B M645R (Wilson disease)"),
    ("Iberian/Mediterranean", "PAH", "c.1222C>T", "p.Arg408Trp", "PAH R408W (phenylketonuria)"),
    ("Iberian/Mediterranean", "PAH", "c.1315+1G>A", None, "PAH IVS12+1G>A"),
    ("Iberian/Mediterranean", "PAH", "c.782G>A", "p.Arg261Gln", "PAH R261Q"),
    ("Iberian/Mediterranean", "PAH", "c.1066-11G>A", None, "PAH IVS10-11G>A"),
    ("Iberian/Mediterranean", "PAH", "c.1162G>A", "p.Val388Met", "PAH V388M"),
    ("Iberian/Mediterranean", "PAH", "c.754C>T", "p.Arg252Trp", "PAH R252W"),
    ("Iberian/Mediterranean", "G6PD", "c.653C>T", "p.Ser218Phe", "G6PD Mediterranean (S188F)"),
    # West African
    ("West African", "HBB", "c.20A>T", "p.Glu7Val", "HbS (sickle cell, E6V)"),
    ("West African", "HBB", "c.19G>A", "p.Glu7Lys", "HbC (E6K)"),
    ("West African", "G6PD", "c.292G>A", "p.Val98Met", "G6PD A- (V68M)"),
    ("West African", "G6PD", "c.466A>G", "p.Asn156Asp", "G6PD A (N126D; A- when in cis with V68M)"),
    # Ashkenazi
    ("Ashkenazi", "HEXA", "c.1274_1277dup", "p.Tyr427fs", "HEXA +TATC 1278 (Tay-Sachs)"),
    ("Ashkenazi", "HEXA", "c.1421+1G>C", None, "HEXA IVS12+1G>C (Tay-Sachs)"),
    ("Ashkenazi", "HEXA", "c.1073+1G>A", None, "HEXA IVS9+1G>A (Tay-Sachs)"),
    ("Ashkenazi", "HEXA", "c.805G>A", "p.Gly269Ser", "HEXA G269S (late-onset Tay-Sachs)"),
    ("Ashkenazi", "ASPA", "c.854A>C", "p.Glu285Ala", "ASPA E285A (Canavan)"),
    ("Ashkenazi", "ASPA", "c.693C>A", "p.Tyr231Ter", "ASPA Y231X (Canavan)"),
    ("Ashkenazi", "ELP1", "c.2204+6T>C", None, "ELP1 IVS20+6T>C (familial dysautonomia)"),
    ("Ashkenazi", "BLM", "c.2207_2212delinsTAGATTC", "p.Tyr736fs", "BLM blmAsh (Bloom syndrome)"),
    ("Ashkenazi", "FANCC", "c.456+4A>T", None, "FANCC IVS4+4A>T (Fanconi anemia C)"),
    ("Ashkenazi", "MCOLN1", "c.406-2A>G", None, "MCOLN1 IVS3-2A>G (mucolipidosis IV)"),
    ("Ashkenazi", "SMPD1", "c.1493G>T", "p.Arg498Leu", "SMPD1 R496L (Niemann-Pick A)"),
    ("Ashkenazi", "SMPD1", "c.996del", "p.Phe333fs", "SMPD1 fsP330 (Niemann-Pick A)"),
    ("Ashkenazi", "SMPD1", "c.911T>C", "p.Leu304Pro", "SMPD1 L302P (Niemann-Pick A)"),
    ("Ashkenazi", "GBA1", "c.1226A>G", "p.Asn409Ser", "GBA1 N370S (Gaucher)"),
    ("Ashkenazi", "GBA1", "c.84dup", "p.Leu29fs", "GBA1 84GG (Gaucher)"),
    ("Ashkenazi", "GBA1", "c.1448T>C", "p.Leu483Pro", "GBA1 L444P (Gaucher; pseudogene-derived)"),
    ("Ashkenazi", "GJB2", "c.167del", "p.Leu56fs", "GJB2 167delT (hearing loss)"),
    ("Ashkenazi", "TMEM216", "c.218G>T", "p.Arg73Leu", "TMEM216 R73L (Joubert 2)"),
    ("Ashkenazi", "BCKDHB", "c.548G>C", "p.Arg183Pro", "BCKDHB R183P (maple syrup urine disease 1B)"),
    ("Ashkenazi", "DLD", "c.685G>T", "p.Gly229Cys", "DLD G229C (DLD deficiency)"),
    ("Ashkenazi", "DLD", "c.104dup", "p.Tyr35Ter", "DLD Y35X (DLD deficiency)"),
]

GENE_ALIASES = {"GBA1": ["GBA"], "ELP1": ["IKBKAP"]}

# Structural founder deletions assessed via depth ratio vs. 20-kb flanks + internal hets (1-based inclusive, GRCh38)
STRUCTURAL_FOUNDERS = [
    ("Caribbean/Puerto Rican", "HPS3", "chr3", 149126714, 149130632,
     "NC_000003.12:g.149126714_149130632del",
     "HPS3 3.9-kb deletion (Hermansky-Pudlak type 3)"),
]

# Loci with homology, structural, or repeat features that standard short-read gVCFs cannot call cleanly
HARD_LOCI = {
    "SMN1": "copy number (SMN1/SMN2 near-identical); 2+0 silent carriers",
    "SMN2": "copy number (SMN1/SMN2 near-identical)",
    "HBA1": "alpha-globin deletions (-a3.7, -a4.2, --SEA, --MED, --FIL, --THAI, -(a)20.5) and triplications",
    "HBA2": "alpha-globin deletions and triplications",
    "CYP21A2": "RCCX module copy number, CYP21A1P chimeras and gene conversions",
    "TNXB": "RCCX module (TNXA pseudogene)",
    "C4A": "RCCX module copy number",
    "C4B": "RCCX module copy number",
    "GBA1": "GBAP1 pseudogene; recombinant alleles",
    "CYP2D6": "CYP2D7 pseudogene; hybrids and copy number",
    "STRC": "STRCP1 pseudogene; deletions",
    "OTOA": "OTOAP1 pseudogene; deletions",
    "PMS2": "PMS2CL pseudogene",
    "NEB": "triplicated exon block",
    "TTN": "very large gene; repetitive I-band region",
    "IKBKG": "IKBKGP1 pseudogene; exon 4-10 deletion",
    "NCF1": "NCF1B/NCF1C pseudogenes",
    "CHEK2": "pseudogene copies of exons 10-14",
    "PKD1": "six PKD1P pseudogenes over exons 1-33",
    "HBB": "large beta-cluster deletions (delta-beta thalassemia, HPFH)",
    "HBD": "beta-cluster homology",
    "GJB6": "309-kb deletion (with GJB2 in trans)",
    "F8": "intron 22 and intron 1 inversions",
    "CFTR": "poly-T/TG tract (5T) in intron 9",
    "CYP11B1": "CYP11B1/CYP11B2 chimera",
    "CYP11B2": "CYP11B1/CYP11B2 chimera",
    "FMR1": "CGG repeat size and AGG interruptions",
}

PARALOG_GENES = {
    "SMN1", "SMN2", "HBA1", "HBA2", "CYP21A2", "TNXB", "C4A", "C4B", "GBA1", "CYP2D6",
    "STRC", "OTOA", "PMS2", "NEB", "IKBKG", "NCF1", "CHEK2", "PKD1", "HBD",
    "CYP11B1", "CYP11B2",
}

GENERIC_CONDITIONS = (
    "not provided", "not specified", "inborn genetic diseases", "fetal anomalies",
    "paediatric disorders", "pediatric disorders", "diagnostic test", "see cases",
    "hereditary disease", "retinal disorder", "primary immunodeficiency",
    "multiple conditions", "carrier screening", "rare genetic", "neurodevelopmental disorder",
)

# ACMG Secondary Findings v3.2 (81 genes)
ACMG_SF = set("""
APC BRCA1 BRCA2 BMPR1A MAX MEN1 MLH1 MSH2 MSH6 MUTYH NF2 PALB2 PMS2 PTEN RB1 RET
SDHAF2 SDHB SDHC SDHD SMAD4 STK11 TMEM127 TP53 TSC1 TSC2 VHL WT1
ACTA2 ACTC1 APOB BAG3 CALM1 CALM2 CALM3 CASQ2 COL3A1 DES DSC2 DSG2 DSP FBN1 FLNC
KCNH2 KCNQ1 LDLR LMNA MYBPC3 MYH11 MYH7 MYL2 MYL3 PCSK9 PKP2 PRKAG2 RBM20 RYR2
SCN5A SMAD3 TGFBR1 TGFBR2 TMEM43 TNNC1 TNNI3 TNNT2 TPM1 TRDN TTN
BTD GAA GLA OTC
ACVRL1 ENG HFE HNF1A RPE65 RYR1 CACNA1S TTR ATP7B
""".split())

NC_ACCESSION = {
    **{f"chr{i}": acc for i, acc in enumerate([
        None, "NC_000001.11", "NC_000002.12", "NC_000003.12", "NC_000004.12", "NC_000005.10",
        "NC_000006.12", "NC_000007.14", "NC_000008.11", "NC_000009.12", "NC_000010.11",
        "NC_000011.10", "NC_000012.12", "NC_000013.11", "NC_000014.9", "NC_000015.10",
        "NC_000016.10", "NC_000017.11", "NC_000018.10", "NC_000019.10", "NC_000020.11",
        "NC_000021.9", "NC_000022.11"]) if acc},
    "chrX": "NC_000023.11",
    "chrY": "NC_000024.10",
    "chrM": "NC_012920.1",
}

# GRCh38 pseudoautosomal regions (1-based inclusive)
PAR = {
    "chrX": [(10001, 2781479), (155701383, 156030895)],
    "chrY": [(10001, 2781479), (56887903, 57217415)],
}

MIN_DP_DIPLOID = 10
MIN_DP_HAPLOID = 5
MIN_GQ = 20

# Curated genes where heterozygous carriers of recessive alleles also carry direct dominant risk.
# GenCC's "semidominant" tag is broader and would misclassify variant-specific AD genes (e.g., HBB).
HET_AFFECTED = {
    "COL4A3": "heterozygotes: autosomal dominant Alport syndrome / thin basement membrane nephropathy",
    "COL4A4": "heterozygotes: autosomal dominant Alport syndrome / thin basement membrane nephropathy",
    "GBA1": "heterozygotes: ~5-fold higher Parkinson disease risk",
}

# Optional targeted panel view (--panel kidney_stone): Halbritter et al. 2015 JASN 26:543 + urate/collagen IV
OPTIONAL_PANELS = {
    "kidney_stone": {
        "title": "KIDNEY STONE, URATE, AND COLLAGEN IV GENES",
        "description": (
            "Monogenic nephrolithiasis and nephrocalcinosis genes (Halbritter et al. 2015), "
            "urate-handling genes, and collagen IV genes associated with hematuria."
        ),
        "genes": {
            "SLC3A1": ("cystine stones (cystinuria A)", "AR"),
            "SLC7A9": ("cystine stones (cystinuria B)", "AR; carriers may excrete more cystine"),
            "AGXT": ("calcium oxalate (primary hyperoxaluria 1)", "AR"),
            "GRHPR": ("calcium oxalate (primary hyperoxaluria 2)", "AR"),
            "HOGA1": ("calcium oxalate (primary hyperoxaluria 3); heterozygotes raise stone risk", "AR"),
            "APRT": ("2,8-dihydroxyadenine stones", "AR"),
            "XDH": ("xanthine stones (xanthinuria 1)", "AR"),
            "SLC22A12": ("uric acid stones with renal hypouricemia (URAT1)", "AR; heterozygotes affected"),
            "SLC2A9": ("uric acid stones with renal hypouricemia (GLUT9)", "AR/AD"),
            "ABCG2": ("urate underexcretion (gout, uric acid stones)", "common risk alleles"),
            "CYP24A1": ("calcium stones, hypercalcemia (vitamin D catabolism)", "AR; heterozygotes possible"),
            "SLC34A1": ("calcium phosphate stones, hypophosphatemia (NaPi-IIa)", "AR/AD"),
            "SLC34A3": ("calcium stones, hypophosphatemic rickets with hypercalciuria (NaPi-IIc)", "AR; heterozygotes hypercalciuric"),
            "CASR": ("hypercalciuria (autosomal dominant hypocalcemia)", "AD"),
            "CLDN16": ("nephrocalcinosis, magnesium wasting (FHHNC)", "AR"),
            "CLDN19": ("nephrocalcinosis, magnesium wasting (FHHNC with eye findings)", "AR"),
            "SLC4A1": ("distal renal tubular acidosis, calcium phosphate stones", "AD/AR"),
            "ATP6V1B1": ("distal renal tubular acidosis with deafness", "AR"),
            "ATP6V0A4": ("distal renal tubular acidosis", "AR"),
            "CLCN5": ("Dent disease, hypercalciuria (X-linked)", "XLR"),
            "OCRL": ("Dent disease 2 / Lowe syndrome (X-linked)", "XLR"),
            "ADCY10": ("absorptive hypercalciuria (susceptibility)", "AD"),
            "SLC26A1": ("calcium oxalate stones", "AR"),
            "SLC26A6": ("calcium oxalate stones (oxalate secretion)", "AD susceptibility"),
            "VDR": ("hypercalciuria (susceptibility)", "AD/AR"),
            "SLC12A1": ("Bartter syndrome 1, nephrocalcinosis", "AR"),
            "KCNJ1": ("Bartter syndrome 2, nephrocalcinosis", "AR"),
            "CLDN2": ("calcium stones (X-linked)", "XL"),
            "COL4A3": ("hematuria / thin basement membrane", "AD and AR"),
            "COL4A4": ("hematuria / thin basement membrane", "AD and AR"),
            "COL4A5": ("X-linked Alport syndrome", "XL"),
        },
    },
}

# Common X-linked recessive genes on expanded carrier panels
XL_PANEL_GENES = {
    "FMR1": "Fragile X syndrome (premutation can expand on maternal transmission)",
    "DMD": "Duchenne/Becker muscular dystrophy",
    "OTC": "Ornithine transcarbamylase deficiency",
    "F8": "Hemophilia A",
    "F9": "Hemophilia B",
    "ABCD1": "X-linked adrenoleukodystrophy",
    "GLA": "Fabry disease",
    "IL2RG": "X-linked severe combined immunodeficiency",
    "RS1": "X-linked retinoschisis",
    "RPGR": "X-linked retinitis pigmentosa",
    "CHM": "Choroideremia",
    "NR0B1": "X-linked adrenal hypoplasia congenita",
    "OCRL": "Lowe syndrome",
    "SLC6A8": "Creatine transporter deficiency",
    "MTM1": "X-linked myotubular myopathy",
    "L1CAM": "L1 syndrome",
    "BTK": "X-linked agammaglobulinemia",
    "WAS": "Wiskott-Aldrich syndrome",
    "AVPR2": "Nephrogenic diabetes insipidus",
    "G6PD": "G6PD deficiency (drug- and fava-triggered hemolysis)",
}

# Partner-matching model priors (printed transparently in every match report)
FINDING_PROB = {
    "Pathogenic": 0.99,
    "Likely pathogenic": 0.90,
    "conflicting": 0.50,
    "2_lof": 0.90,
    "2_lof_nmd_escape": 0.50,
    "2b_lof_mechanism_unestablished": 0.30,
}
CALL_REAL = {"clean": 1.0, "qc": 0.7, "paralog": 0.5, "net_inframe": 0.1}
DEFAULT_DR = {
    "sequencing": 0.95,
    "sequencing+deldup": 0.98,
    "copy_number": 0.95,
    "repeat_sizing": 0.99,
    "targeted_genotyping": 0.50,
    "": 0.90,
}

VARIABLE_PENETRANCE = [
    ("CFTR", "c.1210-12T[5]", "5T poly-T tract: CBAVD or CFTR-related disorder with TG length; rarely classic CF"),
    ("CFTR", "c.1210-11T>G", "5T poly-T tract (alternate description): variable, CBAVD"),
    ("CFTR", "p.Arg117His", "R117H: CF only in cis with 5T; with 7T/9T usually CBAVD or no disease"),
    ("CFTR", "p.Asp1152His", "D1152H: mild, often CBAVD or pancreatitis"),
    ("GJB2", "p.Met34Thr", "M34T: mild, incompletely penetrant hearing loss"),
    ("GJB2", "p.Val37Ile", "V37I: mild, incompletely penetrant hearing loss (common in East Asians)"),
    ("HFE", "p.Cys282Tyr", "C282Y: iron overload in a minority of homozygotes"),
    ("HFE", "p.His63Asp", "H63D: low penetrance"),
    ("BTD", "p.Asp444His", "D444H: partial biotinidase deficiency"),
    ("MEFV", "p.Glu148Gln", "E148Q: low penetrance"),
    ("SERPINA1", "p.Glu288Val", "PI*S: mild unless with PI*Z"),
    ("GALT", "p.Asn314Asp", "Duarte allele: usually benign"),
]

# Base changes that tag a structural/copy-number haplotype (Luo et al. 2014; Chen et al. 2023)
MARKER_VARIANTS = [
    ("SMN1", "c.*3+80T>G", "SMN1 2+0 silent-carrier marker: requires SMN1 copy number assay"),
    ("SMN1", "c.*211_*212del", "SMN1 2+0 silent-carrier marker: requires SMN1 copy number assay"),
]


def marker_note(gene, name):
    for g, frag, note in MARKER_VARIANTS:
        if gene == g and frag in (name or ""):
            return note
    return ""


SET_ASIDE_REVISIONS = ("BA1_COMMON", "UNRATED_LOF_SET_ASIDE")


def set_aside_rev(rev: str | None) -> bool:
    return any(f in (rev or "") for f in SET_ASIDE_REVISIONS)


PRED_SET_ASIDE = ("6s_common_at_filtered_site", "6p_common_in_pop")

CallBucket = Literal[
    "filtered",
    "unscored",
    "set_aside",
    "lowaf_artifact",
    "possible_mosaic",
    "known",
    "predicted",
]
CALL_BUCKETS: tuple[CallBucket, ...] = (
    "filtered",
    "unscored",
    "set_aside",
    "lowaf_artifact",
    "possible_mosaic",
    "known",
    "predicted",
)


def route_call(
    klass: str | None,
    call_type: str | None = "",
    revision: str | None = "",
    *,
    is_predicted: bool = False,
) -> CallBucket:
    """Assign every Stage 2/3 call to one mutually exclusive bucket with fixed precedence."""
    if klass == "2x_lof_clinvar_benign":
        return "filtered"
    if klass == "4u_splice_unscored":
        return "unscored"
    if klass in PRED_SET_ASIDE or set_aside_rev(revision):
        return "set_aside"
    if call_type == "lowaf_artifact":
        return "lowaf_artifact"
    if call_type == "possible_mosaic":
        return "possible_mosaic"
    return "predicted" if is_predicted else "known"
