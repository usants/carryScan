#!/usr/bin/env python3
"""Build coding_junctions.tsv.gz from the full Ensembl GFF3: for each disease gene, every exon
edge that starts or ends an intron in a protein-coding transcript, and how many of the gene's
coding transcripts use it. A canonical splice variant at an edge that few transcripts use may
only hit a minor isoform.

Usage: python3 build_junctions.py Homo_sapiens.GRCh38.116.gff3.gz genes.tsv out.tsv.gz
"""
import collections
import csv
import gzip
import sys


def attrs(s):
    return dict(x.split("=", 1) for x in s.strip().split(";") if "=" in x)


def main(gff, genes_tsv, out):
    want = {r["symbol"] for r in csv.DictReader(open(genes_tsv), delimiter="\t")}
    gene_name, tx_gene, exons = {}, {}, collections.defaultdict(list)
    chrom_of = {}
    with gzip.open(gff, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            t, a = p[2], p[8]
            if t in ("gene", "ncRNA_gene"):
                A = attrs(a)
                gene_name[A.get("ID", "")] = A.get("Name", "")
            elif t == "mRNA":
                A = attrs(a)
                if A.get("biotype") == "protein_coding":
                    g = gene_name.get(A.get("Parent", ""), "")
                    if g in want:
                        tx_gene[A["ID"]] = g
                        chrom_of[A["ID"]] = p[0] if p[0].startswith("chr") else "chr" + p[0]
            elif t == "exon":
                par = attrs(a).get("Parent", "")
                if par in tx_gene:
                    exons[par].append((int(p[3]), int(p[4])))
    ntx = collections.Counter(tx_gene.values())
    edges = collections.Counter()
    for t, ex in exons.items():
        ex.sort()
        g, c = tx_gene[t], chrom_of[t]
        for (s1, e1), (s2, e2) in zip(ex, ex[1:]):
            edges[(g, c, e1, "L")] += 1      # intron starts at e1+1
            edges[(g, c, s2, "R")] += 1      # intron ends at s2-1
    with gzip.open(out, "wt") as f:
        f.write("gene\tchrom\tedge\tside\tn_tx\tn_coding_tx\n")
        for (g, c, e, sd), n in sorted(edges.items(), key=lambda kv: (kv[0][1], kv[0][2])):
            f.write(f"{g}\t{c.replace('chrMT', 'chrM')}\t{e}\t{sd}\t{n}\t{ntx[g]}\n")
    print(f"{len(ntx)} genes, {sum(ntx.values())} coding transcripts, {len(edges)} edges")


if __name__ == "__main__":
    main(*sys.argv[1:4])
