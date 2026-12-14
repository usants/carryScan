#!/usr/bin/env python3
"""Stage 2: ClinVar P/LP join, predicted LoF, founder checks, structural depth check, and coding callability.

All outputs stay in the local run folder. Console output emits progress and counts only.
"""
import argparse
import collections
import json
import sqlite3
import subprocess
import sys
import time
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import data as D
from carrier import lib as L
from carrier import paths as CP


def alt_cache(gvcf, fasta, bcf, threads):
    CP.CACHE.mkdir(parents=True, exist_ok=True)
    out = CP.CACHE / "alt_norm.vcf.gz"
    sig_path = CP.CACHE / "alt_norm.sig.json"
    sig = {"gvcf": L.file_sig(gvcf), "fasta": L.file_sig(fasta), "version": 2}
    if out.exists() and sig_path.exists() and json.loads(sig_path.read_text()) == sig:
        L.say("  normalized variant list: reusing cache")
        return out
    L.say("  extracting and normalizing non-reference calls from gVCF...")
    # Write signature last and remove first so an interrupted run never leaves a trusted partial cache.
    sig_path.unlink(missing_ok=True)
    for stale in (out, Path(str(out) + ".csi")):
        stale.unlink(missing_ok=True)
    tmp = CP.CACHE / "alt_norm.tmp.vcf.gz"
    warn = CP.CACHE / "norm_warnings.txt"
    regions = ",".join(L.PRIMARY_CONTIGS)
    cmd = (
        f"set -o pipefail; '{bcf}' view -a -r {regions} -i 'GT=\"alt\"' --threads {threads} '{gvcf}' -Ou"
        f" | '{bcf}' norm -f '{fasta}' -m -any -c w -Ou 2>'{warn}'"
        f" | '{bcf}' view -i 'GT=\"alt\" && ALT!=\"*\" && ALT!~\"<\"' -Oz --threads {threads} -o '{tmp}'"
        f" && '{bcf}' index -f '{tmp}'"
    )
    t = time.time()
    p = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True, errors="replace")
    if p.returncode != 0:
        tmp.unlink(missing_ok=True)
        Path(str(tmp) + ".csi").unlink(missing_ok=True)
        sys.exit(
            "ERROR: extracting variant calls failed.\n"
            f"  bcftools norm log (masked):\n{L.tail_masked(warn)}\n"
            f"  pipeline stderr (masked):\n    {L.mask(p.stderr[-800:])}"
        )
    secs = time.time() - t
    Path(str(tmp) + ".csi").rename(str(out) + ".csi")
    tmp.rename(out)
    sig_path.write_text(json.dumps(sig))
    L.say(f"    done in {secs / 60:.1f} min")
    return out


def coverage(bcf, gvcf, regions, label, has_min_dp, sex="XY", depth_windows=None):
    rf = CP.CACHE / f"regions_{label}.tsv"
    by = collections.defaultdict(list)
    for c, s, e in regions:
        by[c].append((s, e))
    with open(rf, "w") as f:
        for c in sorted(by, key=L.chrom_sort_key):
            for s, e in L.merge(by[c]):
                f.write(f"{c}\t{s}\t{e}\n")
    mdp = "%MIN_DP" if has_min_dp else "%DP"
    cmd = f"'{bcf}' query -R '{rf}' -f '%CHROM\\t%POS\\t%INFO/END\\t%REF\\t%ALT\\t[%GT\\t%DP\\t{mdp}\\t%GQ]\\n' '{gvcf}'"
    good = collections.defaultdict(list)
    depth = collections.defaultdict(list)
    n = 0
    try:
        for line in L.stream(cmd):
            n += 1
            c, pos, end, ref, alt, gt, dp, mindp, gq = line.split("\t")
            pos = int(pos)
            end = int(end) if end not in (".", "") else pos + len(ref) - 1
            z = L.zygosity(gt)
            missing = "." in gt.replace("|", "/").split("/")
            d = L.to_int(mindp) if (z == "ref" and L.to_int(mindp) is not None) else L.to_int(dp)
            q = L.to_int(gq)
            if depth_windows:
                dw = depth_windows.get(c)
                if dw and any(ws <= end and pos <= we for ws, we in dw):
                    depth[c].append((pos, end, d if d is not None else 0))
            if missing and z == "ref":
                continue
            if d is not None and q is not None and q >= D.MIN_GQ and d >= L.depth_floor(c, pos, sex=sex):
                good[c].append((pos, end))
    finally:
        rf.unlink(missing_ok=True)
    return {c: L.IntervalSet(v) for c, v in good.items()}, depth, n


def lof_flags(T, pos, term):
    flags = []
    exons = sorted(T["exons"], reverse=(T["strand"] == "-"))
    cds = sorted(T["cds"], reverse=(T["strand"] == "-"))
    if len(exons) == 1:
        flags.append("SINGLE_EXON")
    if not cds:
        return flags
    idx = next((i for i, (s, e) in enumerate(exons) if s <= pos <= e), None)
    if term in ("stop_gained", "frameshift") and idx is not None:
        if idx == len(exons) - 1:
            flags.append("NMD_ESCAPE_LAST_EXON")
        elif idx == len(exons) - 2:
            s, e = exons[idx]
            dist = (e - pos) if T["strand"] == "+" else (pos - s)
            if dist <= 50:
                flags.append("NMD_ESCAPE_50BP_RULE")
    total = sum(e - s + 1 for s, e in cds)
    before = 0
    for s, e in cds:
        if s <= pos <= e:
            before += (pos - s) if T["strand"] == "+" else (e - pos)
            break
        before += e - s + 1
    else:
        before = None
    if before is not None and total:
        frac = before / total
        if term in ("stop_gained", "frameshift") and frac > 0.95:
            flags.append("LAST_5PCT_OF_CDS")
        if before < 100 and term != "start_lost":
            flags.append("WITHIN_FIRST_100BP_CDS")
    return flags


def load_transcripts():
    tx = {}
    for r in L.read_tsv(CP.BUILD / "transcripts.tsv"):
        r["exons"] = [tuple(map(int, x.split("-"))) for x in r["exons"].split(",") if x]
        r["cds"] = [tuple(map(int, x.split("-"))) for x in r["cds"].split(",") if x]
        tx[r["transcript"]] = r
    return tx


def bins_for(chrom, pos, gene_row):
    if chrom == "chrM":
        return ["mito"]
    if chrom == "chrY" and not L.in_par(chrom, pos):
        return ["Y"]
    if chrom == "chrX" and not L.in_par(chrom, pos):
        return ["X"]
    if not gene_row:
        return ["unclassified"]
    moi = set(gene_row["moi"].split(";"))
    out = []
    if moi & {"AR", "SD", "DIG"}:
        out.append("recessive")
    if moi & {"AD", "SD"}:
        out.append("dominant")
    if moi & {"XL", "XLR", "XLD"}:
        out.append("X")
    if moi & {"YL"}:
        out.append("Y")
    return out or ["unclassified"]


def reaches(chrom, pos, zyg, sex="XY"):
    sex = sex.upper()
    if chrom == "chrM":
        return "every child (maternally inherited)" if sex == "XX" else "no child (mtDNA is maternally inherited)"
    if chrom == "chrY" and not L.in_par(chrom, pos):
        return "every son" if sex == "XY" else "not applicable"
    if chrom == "chrX" and not L.in_par(chrom, pos):
        if sex == "XY":
            return "every daughter; no son"
        return "every child" if zyg == "homozygous" else "1 in 2 children (all sons inheriting it express XLR)"
    if zyg == "homozygous":
        return "every child"
    return "1 in 2 children"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="output run folder")
    ap.add_argument("--gvcf", help="input GRCh38 gVCF (.gvcf.gz); defaults to CARRYSCAN_GVCF or input/*.gvcf.gz")
    ap.add_argument("--sex", choices=["XY", "XX"], default="XY", help="proband chromosomal sex (default: XY)")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    t0 = time.time()
    run = Path(a.run)
    run.mkdir(parents=True, exist_ok=True)
    bcf = CP.tool("bcftools")
    gvcf = CP.find_gvcf(a.gvcf)
    if not gvcf or not gvcf.exists():
        sys.exit("ERROR: no input gVCF found. Pass --gvcf PATH, set CARRYSCAN_GVCF, or place one *.gvcf.gz in input/.")
    fasta = CP.FASTA
    if not (CP.BUILD / "build_info.json").exists():
        sys.exit("ERROR: gene universe not built yet. Run bin/setup.sh or python3 -m carrier.stage1_genes.")
    build_info = json.loads((CP.BUILD / "build_info.json").read_text())
    L.say(f"Stage 2: ClinVar P/LP, loss of function, founders, callability (sex={a.sex})")

    genes = {r["symbol"]: r for r in L.read_tsv(CP.BUILD / "genes.tsv")}
    tx = load_transcripts()
    plp = {r["key"]: r for r in L.read_tsv(CP.BUILD / "clinvar_plp.tsv.gz")}
    benign = {r["key"] for r in L.read_tsv(CP.BUILD / "clinvar_benign.tsv.gz")}
    founders = [r for r in L.read_tsv(CP.BUILD / "founders.tsv")]
    fa = L.Fasta(fasta)
    n_prim, extra = L.preflight_contigs(bcf, gvcf, fasta)
    L.say(
        f"  contig check: {n_prim} primary chromosomes match reference"
        + (f"; {len(extra)} non-primary contigs will be skipped" if extra else "")
    )
    min_dp_tag = L.has_format(bcf, gvcf, "MIN_DP")

    altv = alt_cache(gvcf, fasta, bcf, a.threads)
    has_orient = L.has_format(bcf, altv, "F1R2") and L.has_format(bcf, altv, "F2R1")

    L.say("  matching non-reference calls against ClinVar...")
    fkeys = {L.vcf_name(f["chrom"], f["pos"], f["ref"], f["alt"]): f for f in founders if f["status"] == "RESOLVED"}
    near = collections.defaultdict(list)
    for f in fkeys.values():
        near[f["chrom"]].append(int(f["pos"]))
    hits, fcalls, fnear = {}, {}, collections.defaultdict(list)
    n_alt = 0
    for line in L.stream(f"'{bcf}' query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t[%GT\\t%AD\\t%DP\\t%GQ]\\n' '{altv}'"):
        n_alt += 1
        c, pos, ref, alt, filt, gt, ad, dp, gq = line.split("\t")
        k = f"{c}-{pos}-{ref}-{alt}"
        if k in plp:
            hits[k] = (c, int(pos), ref, alt, filt, gt, ad, dp, gq)
        if k in fkeys:
            fcalls[k] = (gt, ad, dp, gq, filt)
        elif c in near:
            p = int(pos)
            for fp in near[c]:
                if abs(p - fp) <= 10:
                    fnear[(c, fp)].append((p, f"{c}-{pos}-{ref}-{alt} {gt}"))
    L.say(f"    {n_alt:,} non-reference calls checked")

    L.say("  annotating calls in disease genes with bcftools csq...")
    regions = collections.defaultdict(list)
    with open(CP.BUILD / "universe_body.regions.tsv") as f:
        for line in f:
            c, s, e = line.split()
            regions[c].append((int(s), int(e)))
    for c, p, ref, *_ in hits.values():
        regions[c].append((p, p + len(ref)))
    rf = run / "csq_regions.tsv"
    with open(rf, "w") as f:
        for c in sorted(regions, key=L.chrom_sort_key):
            for s, e in L.merge(regions[c]):
                f.write(f"{c}\t{s}\t{e}\n")
    orient_fmt = "\\t%F1R2\\t%F2R1" if has_orient else ""
    cmd = (
        f"'{bcf}' view -R '{rf}' '{altv}' -Ou"
        f" | '{bcf}' csq -l -B 12 -s - -f '{fasta}' -g '{CP.GFF_FILTERED}' --force -Ou 2>'{run}/csq_warnings.txt'"
        f" | '{bcf}' query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/BCSQ\\t[%GT\\t%AD\\t%DP\\t%GQ{orient_fmt}]\\n'"
    )
    calls, seen, n_csq = [], set(), 0
    try:
        for line in L.stream(cmd):
            n_csq += 1
            parts = line.split("\t")
            c, pos, ref, alt, filt, bcsq, gt, ad, dp, gq = parts[:10]
            f1r2, f2r1 = (parts[10], parts[11]) if has_orient and len(parts) >= 12 else ("", "")
            key = f"{c}-{pos}-{ref}-{alt}"
            if key in seen:
                continue
            seen.add(key)
            pos = int(pos)
            csqs = [x for x in L.parse_bcsq(bcsq) if x["transcript"] in tx]
            cv = plp.get(key)

            def pick_key(x):
                return (genes.get(x["gene"]) is None, L.csq_rank(x["worst"]), tx[x["transcript"]]["mane"] != "yes")

            best = min(csqs, key=pick_key) if csqs else None
            gene = best["gene"] if best else (cv["genes"].split(",")[0] if cv else "")
            grow = genes.get(gene)
            term = best["worst"] if best else ""
            is_lof = term in L.LOF and grow is not None

            if not cv and not is_lof:
                continue
            zyg = L.zygosity(gt)
            hap = L.haploid(c, pos, sex=a.sex)
            if zyg == "homozygous" and hap:
                zyg = "hemizygous"
            r_, a_, ab = L.allele_balance(ad)
            dpi, gqi = L.to_int(dp), L.to_int(gq)
            qc = []
            if dpi is not None and dpi < L.depth_floor(c, pos, sex=a.sex):
                qc.append("LOW_DP")
            if gqi is not None and gqi < D.MIN_GQ:
                qc.append("LOW_GQ")
            if zyg == "heterozygous" and ab is not None and not (0.30 <= ab <= 0.70):
                qc.append("AB_OUTSIDE_0.30-0.70")
            if zyg == "homozygous" and ab is not None and ab < 0.85:
                qc.append("HOM_AB_LOW")
            if hap and zyg == "heterozygous":
                qc.append("HET_WHERE_ONE_COPY")
            if filt not in ("PASS", "."):
                qc.append(f"FILTER:{filt}")
            if gene in D.PARALOG_GENES:
                qc.append("PARALOG")
            downgrade = list(qc)
            rc = L.repeat_context(fa, c, pos, ref, alt)
            if rc:
                qc.append(rc)

            if cv:
                klass = "1_clinvar_plp" if cv["kind"] == "PLP" else "1c_clinvar_conflicting"
            elif key in benign:
                klass = "2x_lof_clinvar_benign"
            elif grow and int(grow["lof_evidence"]) > 0:
                klass = "2_lof"
            else:
                klass = "2b_lof_mechanism_unestablished"
            lf = lof_flags(tx[best["transcript"]], pos, term) if (best and term in L.LOF) else []

            call_type, orient = L.lowaf_inline(filt, zyg, ab, ref, alt, f1r2, f2r1, has_orient=has_orient)
            if call_type != "germline":
                qc.append("LOW_FRACTION")
                downgrade.append("LOW_FRACTION")

            conf = "high"
            if (
                downgrade
                or klass in ("1c_clinvar_conflicting", "2b_lof_mechanism_unestablished", "2x_lof_clinvar_benign")
                or (cv and int(cv["stars"]) == 0)
                or (not cv and (rc or any(f.startswith("NMD_ESCAPE") or f == "LAST_5PCT_OF_CDS" for f in lf)))
            ):
                conf = "review"
            if call_type == "lowaf_artifact":
                conf = "set_aside"

            b = bins_for(c, pos, grow)
            diseases = []
            if grow:
                for m in ("AR", "AD", "SD", "XL", "XLR", "XLD", "YL", "DIG"):
                    if grow.get(f"dis_{m}"):
                        diseases.append(f"{m}: {grow[f'dis_{m}']}")
            calls.append({
                "class": klass,
                "confidence": conf,
                "bins": ";".join(b),
                "reaches": reaches(c, pos, zyg, sex=a.sex),
                "gene": gene,
                "hgnc": grow["hgnc"] if grow else "",
                "in_universe": "yes" if grow else "",
                "moi": grow["moi"] if grow else "",
                "chrom": c,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "vcf_id": L.vcf_name(c, pos, ref, alt),
                "genomic_name": L.genomic_hgvs(c, pos, ref, alt),
                "gt": gt,
                "zygosity": zyg,
                "ad_ref": r_,
                "ad_alt": a_,
                "allele_balance": round(ab, 3) if ab is not None else "",
                "dp": dpi,
                "gq": gqi,
                "filter": filt,
                "call_type": call_type,
                "alt_orientation": orient,
                "qc_flags": ";".join(qc),
                "transcript": best["transcript"] if best else "",
                "consequence": term,
                "protein_change": best["aa"] if best else "",
                "lof_flags": ";".join(lf),
                "lof_evidence_clinvar": grow["lof_evidence"] if grow else "",
                "clinvar_id": cv["variation_id"] if cv else "",
                "clinvar_name": cv["name"] if cv else "",
                "clinvar_sig": cv["clnsig"] if cv else "",
                "clinvar_stars": cv["stars"] if cv else "",
                "clinvar_review": cv["revstat"].replace("_", " ").replace(",", ", ").replace("  ", " ") if cv else "",
                "clinvar_conflict": cv["conflict"] if cv else "",
                "clinvar_disease": cv["disease"] if cv else "",
                "low_penetrance": cv["low_penetrance"] if cv else "",
                "hard_locus": D.HARD_LOCI.get(gene, ""),
                "acmg_sf": "yes" if gene in D.ACMG_SF else "",
                "gene_diseases": " || ".join(diseases),
            })
    finally:
        rf.unlink(missing_ok=True)
        fa.close()

    for k, (c, pos, ref, alt, filt, gt, ad, dp, gq) in hits.items():
        if k in seen:
            continue
        cv = plp[k]
        zyg = L.zygosity(gt)
        if zyg == "homozygous" and L.haploid(c, pos, sex=a.sex):
            zyg = "hemizygous"
        r_, a_, ab = L.allele_balance(ad)
        calls.append({
            "class": "1_clinvar_plp" if cv["kind"] == "PLP" else "1c_clinvar_conflicting",
            "confidence": "review",
            "bins": "unclassified",
            "reaches": reaches(c, pos, zyg, sex=a.sex),
            "gene": cv["genes"].split(",")[0],
            "chrom": c,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "vcf_id": k,
            "genomic_name": L.genomic_hgvs(c, pos, ref, alt),
            "gt": gt,
            "zygosity": zyg,
            "ad_ref": r_,
            "ad_alt": a_,
            "allele_balance": round(ab, 3) if ab else "",
            "dp": L.to_int(dp),
            "gq": L.to_int(gq),
            "filter": filt,
            "call_type": "germline",
            "qc_flags": "NOT_ANNOTATED",
            "clinvar_id": cv["variation_id"],
            "clinvar_name": cv["name"],
            "clinvar_sig": cv["clnsig"],
            "clinvar_stars": cv["stars"],
            "clinvar_review": cv["revstat"],
            "clinvar_conflict": cv["conflict"],
            "clinvar_disease": cv["disease"],
        })
    L.say(f"    {n_csq:,} calls in disease-gene regions annotated")

    L.say("  measuring per-gene coding callability and founder coverage (single gVCF pass)...")
    gene_iv = collections.defaultdict(list)
    with open(CP.BUILD / "universe_cds.regions.tsv") as f:
        for line in f:
            c, s, e, sym = line.rstrip("\n").split("\t")
            gene_iv[sym].append((c, int(s), int(e)))
    regs = [(c, s, e) for v in gene_iv.values() for c, s, e in v]
    fregs = []
    for f in founders:
        if f["status"] == "RESOLVED":
            p = int(f["pos"])
            fregs.append((f["chrom"], p, p + max(len(f["ref"]), len(f["alt"]))))
    depth_windows = collections.defaultdict(list)
    for g in D.STRUCTURAL_FOUNDERS:
        win = (g[3] - 20000, g[4] + 20000)
        fregs.append((g[2], win[0], win[1]))
        depth_windows[g[2]].append(win)
    good, fdepth, n_rec = coverage(bcf, gvcf, regs + fregs, "cds_founders", min_dp_tag, sex=a.sex, depth_windows=depth_windows)
    callab, gaps_out = [], []
    for sym, ivs in gene_iv.items():
        c = ivs[0][0]
        merged = L.merge([(s, e) for _, s, e in ivs])
        tot = sum(e - s + 1 for s, e in merged)
        gs = good.get(c)
        ok = sum(gs.overlap(s, e) for s, e in merged) if gs else 0
        gaps = [g for s, e in merged for g in (gs.gaps(s, e) if gs else [(s, e)])]
        callab.append({
            "gene": sym,
            "chrom": c,
            "coding_bases_pad10": tot,
            "readable_bases": ok,
            "readable_fraction": round(ok / tot, 4) if tot else 0,
            "unreadable_bases": tot - ok,
            "gap_count": len(gaps),
            "hard_locus": D.HARD_LOCI.get(sym, ""),
        })
        for s, e in gaps:
            gaps_out.append({"gene": sym, "chrom": c, "start": s, "end": e, "bases": e - s + 1})
    L.say(f"    {n_rec:,} gVCF records over {len(gene_iv):,} genes + founder loci")

    L.say("  checking founder sites...")
    fgood = good
    frows = []
    for f in founders:
        row = {k: f[k] for k in ("group", "gene", "label", "cdna", "protein", "variation_id", "chrom", "pos", "ref", "alt")}
        if f["status"] != "RESOLVED":
            row.update(status="NOT_RESOLVED_IN_CLINVAR", detail=f["status"])
        else:
            k = L.vcf_name(f["chrom"], f["pos"], f["ref"], f["alt"])
            p = int(f["pos"])
            span = (p, p + max(len(f["ref"]), len(f["alt"])) - (1 if len(f["ref"]) == len(f["alt"]) else 0))
            if k in fcalls:
                gt, ad, dp, gq, filt = fcalls[k]
                row.update(status="CARRIER", detail=f"{L.zygosity(gt)} GT={gt} AD={ad} DP={dp} GQ={gq} FILTER={filt}")
            else:
                gs = fgood.get(f["chrom"])
                ok = gs.overlap(*span) if gs else 0
                nearby = fnear.get((f["chrom"], p), [])
                nb = "; ".join(t for _, t in nearby)
                if any(span[0] - 1 <= q <= span[1] for q, _ in nearby):
                    row.update(status="OTHER_CALL_AT_SITE", detail=f"different allele called here: {nb}")
                elif ok == span[1] - span[0] + 1:
                    row.update(
                        status="CONFIRMED_REFERENCE",
                        detail="all bases read at depth/GQ floor" + (f"; nearby call: {nb}" if nb else ""),
                    )
                else:
                    row.update(
                        status="NOT_READABLE",
                        detail=f"{ok}/{span[1]-span[0]+1} bases readable" + (f"; nearby call: {nb}" if nb else ""),
                    )
            if f["gene"] in D.HARD_LOCI:
                row["detail"] += " | paralog/hard locus: confirm via read stage or clinical assay"
        frows.append(row)

    srows = []
    for group, gene, c, s, e, name, label in D.STRUCTURAL_FOUNDERS:
        inside = flank = 0.0
        nin = nfl = 0
        for ps, pe, d in fdepth.get(c, []):
            a_, b_ = max(ps, s), min(pe, e)
            if b_ >= a_:
                inside += d * (b_ - a_ + 1)
                nin += b_ - a_ + 1
            for fs, fe in ((s - 20000, s - 1), (e + 1, e + 20000)):
                a2, b2 = max(ps, fs), min(pe, fe)
                if b2 >= a2:
                    flank += d * (b2 - a2 + 1)
                    nfl += b2 - a2 + 1
        ratio = (inside / nin) / (flank / nfl) if nin and nfl and flank else None
        hets = 0
        for line in L.stream(f"'{bcf}' query -r {c}:{s}-{e} -f '[%GT\\t%AD]\\n' '{altv}'"):
            gt, ad = line.split("\t")
            _, _, ab = L.allele_balance(ad)
            if L.zygosity(gt) == "heterozygous" and ab is not None and 0.3 <= ab <= 0.7:
                hets += 1
        if hets >= 1:
            verdict = "NO_DELETION (balanced heterozygous site inside proves two copies)"
        elif ratio is None:
            verdict = "NOT_READABLE (no depth data)"
        elif ratio < 0.65:
            verdict = "POSSIBLE_HETEROZYGOUS_DELETION (depth about half; confirm via read stage or lab)"
        elif ratio >= 0.8:
            verdict = "NO_DELETION_BY_DEPTH (no heterozygous site to confirm two copies)"
        else:
            verdict = "UNCLEAR (depth between one and two copies)"
        srows.append({
            "group": group,
            "gene": gene,
            "label": label,
            "clinvar_name": name,
            "region": f"{c}:{s}-{e}",
            "depth_ratio_vs_flanks": round(ratio, 3) if ratio else "",
            "balanced_het_sites_inside": hets,
            "verdict": verdict,
        })

    order = {
        "1_clinvar_plp": 0,
        "1c_clinvar_conflicting": 1,
        "2_lof": 2,
        "2b_lof_mechanism_unestablished": 3,
        "2x_lof_clinvar_benign": 4,
    }
    calls.sort(key=lambda r: (order.get(r["class"], 9), L.chrom_sort_key(r["chrom"]), r["pos"]))
    cfields = [
        "class", "confidence", "bins", "reaches", "gene", "hgnc", "in_universe", "moi",
        "chrom", "pos", "ref", "alt", "vcf_id", "genomic_name", "gt", "zygosity", "ad_ref", "ad_alt",
        "allele_balance", "dp", "gq", "filter", "call_type", "alt_orientation", "qc_flags", "transcript",
        "consequence", "protein_change", "lof_flags", "lof_evidence_clinvar", "clinvar_id", "clinvar_name",
        "clinvar_sig", "clinvar_stars", "clinvar_review", "clinvar_conflict", "clinvar_disease",
        "low_penetrance", "hard_locus", "acmg_sf", "gene_diseases",
    ]
    for r in calls:
        for k in cfields:
            r.setdefault(k, "")
    cal_fields = [
        "gene", "chrom", "coding_bases_pad10", "readable_bases",
        "readable_fraction", "unreadable_bases", "gap_count", "hard_locus",
    ]
    gap_fields = ["gene", "chrom", "start", "end", "bases"]
    founder_fields = [
        "group", "gene", "label", "cdna", "protein", "variation_id",
        "chrom", "pos", "ref", "alt", "status", "detail",
    ]
    sdel_fields = [
        "group", "gene", "label", "clinvar_name", "region",
        "depth_ratio_vs_flanks", "balanced_het_sites_inside", "verdict",
    ]
    L.write_csv(run / "calls_small.csv", calls, cfields)
    callab.sort(key=lambda r: r["readable_fraction"])
    L.write_csv(run / "gene_callability.csv", callab, cal_fields)
    L.write_csv(run / "gene_unreadable_intervals.csv", gaps_out, gap_fields)
    L.write_csv(run / "founder_sites.csv", frows, founder_fields)
    L.write_csv(run / "founder_deletions.csv", srows, sdel_fields)

    gl = L.read_tsv(CP.BUILD / "genes.tsv")
    info = {
        "stage2_finished": time.strftime("%Y-%m-%d %H:%M"),
        "gvcf": gvcf.name,
        "proband_sex": a.sex,
        "stage2_seconds": round(time.time() - t0),
        "nonref_calls_checked": n_alt,
        "gvcf_has_MIN_DP": min_dp_tag,
        **{f"build_{k}": v for k, v in build_info.items() if k != "inputs"},
        **{f"input_{k}": v for k, v in build_info["inputs"].items()},
    }
    with sqlite3.connect(run / "carrier.sqlite") as db:
        L.db_write_table(db, "calls", calls, cfields)
        L.db_write_table(db, "callability", callab, cal_fields)
        L.db_write_table(db, "unreadable_intervals", gaps_out, gap_fields)
        L.db_write_table(db, "founder_sites", frows, founder_fields)
        L.db_write_table(db, "founder_deletions", srows, sdel_fields)
        if gl:
            L.db_write_table(db, "genes", gl, list(gl[0].keys()))
        db.execute("CREATE TABLE IF NOT EXISTS run_info (key TEXT PRIMARY KEY, value TEXT)")
        db.executemany(
            "INSERT OR REPLACE INTO run_info VALUES (?, ?)",
            [(k, json.dumps(v) if not isinstance(v, str) else v) for k, v in info.items()],
        )
    L.say(f"  stage 2 done in {(time.time() - t0) / 60:.1f} min; results written to {run.name}/")


if __name__ == "__main__":
    main()
