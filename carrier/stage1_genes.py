#!/usr/bin/env python3
"""Stage 1: build the disease-gene universe and normalized ClinVar/founder reference tables.

Reads only public files in data/refdata/downloads/ and writes data/refdata/build/.
Touches no genome file.
"""
import argparse
import collections
import csv
import gzip
import json
import re
import sys
import time
from datetime import datetime
from pathlib import Path

if __package__ is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from carrier import data as D
from carrier import lib as L
from carrier import paths as CP

PRIMARY = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
CHR = {c: ("chrM" if c == "MT" else f"chr{c}") for c in PRIMARY}
KEEP_TAGS = ("Ensembl_canonical", "MANE_Select", "MANE_Plus_Clinical")
MOI_CODE = {
    "Autosomal recessive": "AR",
    "Autosomal dominant": "AD",
    "Semidominant": "SD",
    "X-linked": "XL",
    "X-linked recessive": "XLR",
    "X-linked dominant": "XLD",
    "Y-linked inheritance": "YL",
    "Mitochondrial": "MT",
    "Digenic inheritance": "DIG",
    "Unknown": "UNK",
}
CLASS_RANK = {"Definitive": 0, "Strong": 1, "Moderate": 2, "Supportive": 3}
LOF_MC = ("nonsense", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant")


def attrs(col9):
    out = {}
    for kv in col9.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def find_inputs():
    dl = CP.DOWNLOADS
    need = {
        "gff": CP.newest("Homo_sapiens.GRCh38.*.gff3.gz", dl),
        "clinvar": CP.newest("clinvar_2*.vcf.gz", dl),
        "summary": CP.newest("variant_summary_*.txt.gz", dl),
        "gencc": CP.newest("gencc_submissions_*.tsv", dl),
        "fasta": CP.FASTA if CP.FASTA.exists() else None,
    }
    missing = [k for k, v in need.items() if v is None]
    if missing:
        sys.exit(f"ERROR: missing downloads ({', '.join(missing)}). Run bin/setup.sh first.")
    return need


def build_gff(gff_path, out_path):
    L.say("  reading Ensembl GFF3 (single pass)...")
    genes, tx = {}, {}
    n_tx = 0

    def flush(block, out_fh):
        nonlocal n_tx
        if not block:
            return
        keep_tx, keep_gene = {}, set()
        for p, a in block:
            if "Parent=gene:" not in p[8]:
                continue
            tags = a.get("tag", "")
            if any(t in tags.split(",") for t in KEEP_TAGS):
                tid = a["ID"]
                keep_tx[tid] = {
                    "gene": a["Parent"],
                    "biotype": a.get("biotype", ""),
                    "mane": "MANE_Select" in tags,
                    "plus": "MANE_Plus_Clinical" in tags,
                    "canonical": "Ensembl_canonical" in tags,
                }
                keep_gene.add(a["Parent"])
        if not keep_tx:
            return
        n_tx += len(keep_tx)
        for p, a in block:
            fid, parent = a.get("ID", ""), a.get("Parent", "")
            keep = False
            if fid in keep_gene:
                keep = True
                m = re.search(r"Acc:(HGNC:\d+)", a.get("description", "").replace("%3B", ";"))
                genes[fid] = {
                    "ensg": fid.split(":", 1)[1],
                    "symbol": a.get("Name", ""),
                    "biotype": a.get("biotype", ""),
                    "hgnc": m.group(1) if m else "",
                    "chrom": CHR[p[0]],
                    "start": int(p[3]),
                    "end": int(p[4]),
                    "strand": p[6],
                }
            elif fid in keep_tx:
                keep = True
                tx[fid] = dict(
                    keep_tx[fid], chrom=CHR[p[0]], strand=p[6], exons=[], cds=[], tid=fid.split(":", 1)[1]
                )
            elif parent in keep_tx:
                keep = True
                if p[2] == "exon":
                    tx.setdefault(parent, {"exons": [], "cds": []})["exons"].append((int(p[3]), int(p[4])))
                elif p[2] == "CDS":
                    tx.setdefault(parent, {"exons": [], "cds": []})["cds"].append((int(p[3]), int(p[4])))
            if keep:
                p[0] = CHR[p[0]]
                out_fh.write("\t".join(p) + "\n")

    block = []
    with gzip.open(gff_path, "rt") as f, gzip.open(out_path, "wt") as o:
        o.write("##gff-version 3\n")
        for line in f:
            if line.startswith("###"):
                flush(block, o)
                block.clear()
                continue
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[0] not in CHR:
                continue
            block.append((p, attrs(p[8])))
        flush(block, o)
    L.say(f"  kept {n_tx:,} canonical/MANE transcripts in {len(genes):,} genes")
    return genes, tx


def build_gencc(path):
    per = collections.defaultdict(
        lambda: {"symbol": "", "classes": set(), "moi": set(), "dis": {}, "subs": set(), "all_classes": set()}
    )
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            h = r["gene_curie"].strip()
            if not h.startswith("HGNC:"):
                continue
            g = per[h]
            g["symbol"] = r["gene_symbol"].strip()
            cls = r["classification_title"].strip()
            g["all_classes"].add(cls)
            if cls not in CLASS_RANK:
                continue
            moi = MOI_CODE.get(r["moi_title"].strip(), "UNK")
            g["classes"].add(cls)
            g["moi"].add(moi)
            g["subs"].add(r["submitter_title"].strip())
            key = (r["disease_title"].strip(), moi)
            if key not in g["dis"] or CLASS_RANK[cls] < CLASS_RANK[g["dis"][key]]:
                g["dis"][key] = cls
    return per


def founder_regex(gene, cdna, prot):
    names = [gene] + D.GENE_ALIASES.get(gene, [])
    rx = r"\((?:%s)\):%s(?:\s|$)" % ("|".join(map(re.escape, names)), re.escape(cdna))
    if prot:
        rx += r".*\(%s\)" % re.escape(prot)
    return re.compile(rx)


def read_summary(path):
    L.say("  reading ClinVar variant summary...")
    by_gene = collections.defaultdict(list)
    for f in D.FOUNDERS:
        r = founder_regex(f[1], f[2], f[3])
        for sym in [f[1]] + D.GENE_ALIASES.get(f[1], []):
            by_gene[sym].append((f, r))
    hits = collections.defaultdict(set)
    names = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        head = fh.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(head)}
        iN, iA, iV, iS = ix["Name"], ix["Assembly"], ix["VariationID"], ix["ClinicalSignificance"]
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= iV or p[iA] != "GRCh38":
                continue
            name, sig, vid = p[iN], p[iS], p[iV]
            if "athogenic" in sig or "onflicting" in sig:
                names[vid] = name
            pos = name.find("):c.")
            while pos != -1:
                lp = name.rfind("(", 0, pos)
                if lp != -1:
                    cands = by_gene.get(name[lp + 1:pos])
                    if cands:
                        for f, r in cands:
                            if r.search(name):
                                hits[f].add((vid, name, sig))
                pos = name.find("):c.", pos + 4)
    return names, hits


def read_clinvar(path, fasta, universe_symbols, founder_ids, log):
    L.say("  normalizing ClinVar against GRCh38 (about a minute)...")
    rn = CP.BUILD / "clinvar_rename.txt"
    rn.write_text("".join(f"{c} {CHR[c]}\n" for c in PRIMARY))
    bcf = CP.tool("bcftools")
    cmd = (
        f"'{bcf}' view -t {','.join(PRIMARY)} '{path}' -Ou 2>/dev/null"
        f" | '{bcf}' annotate --rename-chrs '{rn}' -Ou"
        f" | '{bcf}' norm -f '{fasta}' -m -any -c x -Ou 2>>'{CP.BUILD}/clinvar_norm.log'"
        f" | '{bcf}' query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%ID\\t%INFO/CLNSIG\\t%INFO/CLNREVSTAT"
        f"\\t%INFO/CLNSIGCONF\\t%INFO/GENEINFO\\t%INFO/MC\\t%INFO/CLNDN\\n'"
    )
    plp, benign, lof_ev, fcoord = [], [], collections.Counter(), {}
    n = 0
    for line in L.stream(cmd):
        n += 1
        c, pos, ref, alt, vid, sig, rev, conf, gi, mc, dn = line.split("\t")
        if vid in founder_ids:
            fcoord.setdefault(vid, []).append((c, int(pos), ref, alt))
        kind, _ = L.clinvar_class(sig, conf)
        if kind is None:
            continue
        genes = [g.split(":")[0] for g in gi.split("|")] if gi != "." else []
        if kind == "BENIGN":
            if any(g in universe_symbols for g in genes):
                benign.append({"key": L.vcf_name(c, pos, ref, alt)})
            continue
        rec = {
            "key": L.vcf_name(c, pos, ref, alt),
            "chrom": c,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "variation_id": vid,
            "clnsig": sig.replace("_", " "),
            "kind": kind,
            "conflict": conf.replace("_", " ") if conf != "." else "",
            "revstat": rev,
            "stars": L.stars(rev),
            "genes": ",".join(genes),
            "mc": ",".join(sorted({m.split("|")[-1] for m in mc.split(",") if "|" in m})),
            "disease": "|".join(
                d.replace("_", " ") for d in dn.split("|") if d not in (".", "not_provided", "not_specified")
            ),
            "low_penetrance": "yes" if "low_penetrance" in sig else "",
        }
        plp.append(rec)
        if kind == "PLP" and any(t in mc for t in LOF_MC):
            for g in genes:
                lof_ev[g] += 1
    log.write(f"clinvar records read after normalization: {n}\n")
    return plp, benign, lof_ev, fcoord


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()
    t0 = time.time()
    CP.BUILD.mkdir(parents=True, exist_ok=True)
    src = find_inputs()
    log = open(CP.BUILD / "build_log.txt", "w")
    L.say("Stage 1: gene universe")

    genes, tx = build_gff(src["gff"], CP.GFF_FILTERED)
    by_hgnc = {g["hgnc"]: gid for gid, g in genes.items() if g["hgnc"]}
    by_symbol = {g["symbol"]: gid for gid, g in genes.items()}

    L.say("  reading GenCC submissions...")
    gencc = build_gencc(src["gencc"])

    universe, unmatched = {}, []
    for h, g in gencc.items():
        if not g["classes"]:
            continue
        gid = by_hgnc.get(h) or by_symbol.get(g["symbol"])
        if not gid:
            unmatched.append(g["symbol"])
            continue
        tier = "A" if g["classes"] & {"Definitive", "Strong", "Moderate"} else "B"
        best = min(g["classes"], key=CLASS_RANK.get)
        universe[gid] = (h, g, tier, best)

    tx_by_gene = collections.defaultdict(list)
    for tid, t in tx.items():
        if "gene" in t:
            tx_by_gene[t["gene"]].append(tid)

    names, fhits = read_summary(src["summary"])
    founder_ids = {vid for hs in fhits.values() for vid, _, _ in hs}

    usyms = {genes[gid]["symbol"] for gid in universe}
    plp, benign, lof_ev, fcoord = read_clinvar(src["clinvar"], src["fasta"], usyms, founder_ids, log)
    for r in plp:
        r["name"] = names.get(r["variation_id"], "")

    gene_rows, tx_rows, body_regions, cds_regions = [], [], [], []
    for gid, (h, g, tier, best) in universe.items():
        G = genes[gid]
        tids = sorted(tx_by_gene.get(gid, []), key=lambda t: (not tx[t]["mane"], not tx[t]["canonical"]))
        cds_len, n_ex = 0, 0
        if tids:
            t = tx[tids[0]]
            cds_len = sum(e - s + 1 for s, e in t["cds"])
            n_ex = len(t["exons"])
        dis_by_moi = collections.defaultdict(list)
        for (title, moi), cls in sorted(g["dis"].items(), key=lambda kv: CLASS_RANK[kv[1]]):
            dis_by_moi[moi].append(f"{title} [{cls}]")
        row = {
            "hgnc": h,
            "symbol": G["symbol"],
            "ensg": G["ensg"],
            "chrom": G["chrom"],
            "start": G["start"],
            "end": G["end"],
            "strand": G["strand"],
            "biotype": G["biotype"],
            "transcripts": ",".join(tx[t]["tid"] for t in tids),
            "mane": "yes" if tids and tx[tids[0]]["mane"] else "",
            "cds_len": cds_len,
            "n_exons": n_ex,
            "tier": tier,
            "best_class": best,
            "moi": ";".join(sorted(g["moi"])),
            "n_submitters": len(g["subs"]),
            "lof_evidence": lof_ev.get(G["symbol"], 0),
            "hard_locus": D.HARD_LOCI.get(G["symbol"], ""),
            "acmg_sf": "yes" if G["symbol"] in D.ACMG_SF else "",
        }
        for moi in ("AR", "AD", "SD", "XL", "XLR", "XLD", "YL", "MT", "DIG", "UNK"):
            row[f"dis_{moi}"] = " | ".join(dis_by_moi.get(moi, [])[:4])
        gene_rows.append(row)
        body_regions.append((G["chrom"], max(1, G["start"] - 1000), G["end"] + 1000))
        for t in tids:
            T = tx[t]
            for s, e in T["cds"] or T["exons"]:
                cds_regions.append((G["chrom"], max(1, s - 10), e + 10, G["symbol"]))

    for tid, T in tx.items():
        if "gene" not in T or T["gene"] not in genes:
            continue
        G = genes[T["gene"]]
        tx_rows.append({
            "transcript": T["tid"],
            "symbol": G["symbol"],
            "hgnc": G["hgnc"],
            "chrom": T["chrom"],
            "strand": T["strand"],
            "biotype": T["biotype"],
            "mane": "yes" if T["mane"] else "",
            "plus_clinical": "yes" if T["plus"] else "",
            "exons": ",".join(f"{s}-{e}" for s, e in sorted(T["exons"])),
            "cds": ",".join(f"{s}-{e}" for s, e in sorted(T["cds"])),
        })

    gene_rows.sort(key=lambda r: (L.chrom_sort_key(r["chrom"]), int(r["start"])))
    L.write_tsv(CP.BUILD / "genes.tsv", gene_rows, list(gene_rows[0].keys()))
    L.write_tsv(CP.BUILD / "transcripts.tsv", tx_rows, list(tx_rows[0].keys()))

    by_chr = collections.defaultdict(list)
    for c, s, e in body_regions:
        by_chr[c].append((s, e))
    with open(CP.BUILD / "universe_body.regions.tsv", "w") as f:
        for c in sorted(by_chr, key=L.chrom_sort_key):
            for s, e in L.merge(by_chr[c]):
                f.write(f"{c}\t{s}\t{e}\n")
    cds_regions.sort(key=lambda r: (L.chrom_sort_key(r[0]), r[1]))
    with open(CP.BUILD / "universe_cds.regions.tsv", "w") as f:
        for c, s, e, sym in cds_regions:
            f.write(f"{c}\t{s}\t{e}\t{sym}\n")

    pfields = [
        "key", "chrom", "pos", "ref", "alt", "variation_id", "kind", "clnsig", "conflict",
        "revstat", "stars", "genes", "mc", "disease", "low_penetrance", "name",
    ]
    L.write_tsv(CP.BUILD / "clinvar_plp.tsv.gz", plp, pfields)
    L.write_tsv(CP.BUILD / "clinvar_benign.tsv.gz", benign, ["key"])

    with L.Fasta(src["fasta"]) as fa:
        frows, unresolved = [], []
        for f in D.FOUNDERS:
            group, gene, cdna, prot, label = f
            hs = {(vid, nm, sig) for vid, nm, sig in fhits.get(f, set())}
            vids = sorted({h[0] for h in hs})
            status, coord, name, sig = "UNRESOLVED", None, "", ""
            if len(vids) == 1 and vids[0] in fcoord and len(fcoord[vids[0]]) == 1:
                coord = fcoord[vids[0]][0]
                name = next(h[1] for h in hs)
                sig = next(h[2] for h in hs)
                ref_ok = fa.fetch(coord[0], coord[1], coord[1] + len(coord[2]) - 1) == coord[2]
                status = "RESOLVED" if ref_ok else "REF_MISMATCH"
            if status != "RESOLVED":
                unresolved.append(f"{gene} {cdna} ({len(vids)} ClinVar matches)")
            frows.append({
                "group": group,
                "gene": gene,
                "cdna": cdna,
                "protein": prot or "",
                "label": label,
                "status": status,
                "variation_id": vids[0] if len(vids) == 1 else ";".join(vids),
                "chrom": coord[0] if coord else "",
                "pos": coord[1] if coord else "",
                "ref": coord[2] if coord else "",
                "alt": coord[3] if coord else "",
                "clinvar_name": name,
                "clinvar_sig": sig,
            })
    L.write_tsv(CP.BUILD / "founders.tsv", frows, list(frows[0].keys()))

    tiers = collections.Counter(r["tier"] for r in gene_rows)
    moi_ct = collections.Counter(m for r in gene_rows for m in r["moi"].split(";"))
    info = {
        "built": datetime.now().isoformat(timespec="seconds"),
        "inputs": {k: Path(v).name for k, v in src.items()},
        "genes_tier_A": tiers["A"],
        "genes_tier_B": tiers["B"],
        "moi_counts": dict(moi_ct),
        "gencc_genes_without_ensembl_match": len(unmatched),
        "clinvar_plp_records": sum(1 for r in plp if r["kind"] == "PLP"),
        "clinvar_conflicting_with_plp": sum(1 for r in plp if r["kind"] == "CONFLICT_PLP"),
        "founders_resolved": sum(1 for r in frows if r["status"] == "RESOLVED"),
        "founders_total": len(frows),
        "founders_unresolved": unresolved,
        "seconds": round(time.time() - t0),
    }
    (CP.BUILD / "build_info.json").write_text(json.dumps(info, indent=2))
    log.write("unmatched GenCC symbols: " + ", ".join(sorted(unmatched)) + "\n")
    log.close()

    L.say(
        f"  disease genes: {tiers['A']:,} tier A (definitive/strong/moderate), "
        f"{tiers['B']:,} tier B (supportive only)"
    )
    L.say(
        "  inheritance modes: "
        + ", ".join(f"{k} {v:,}" for k, v in sorted(moi_ct.items(), key=lambda kv: -kv[1]))
    )
    L.say(
        f"  ClinVar: {info['clinvar_plp_records']:,} P/LP, "
        f"{info['clinvar_conflicting_with_plp']:,} conflicting with P/LP vote"
    )
    L.say(f"  founder sites resolved: {info['founders_resolved']}/{info['founders_total']}")
    for u in unresolved:
        L.say(f"    UNRESOLVED: {u}")
    L.say(f"  done in {info['seconds']} s")


if __name__ == "__main__":
    main()
