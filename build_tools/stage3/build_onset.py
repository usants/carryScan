#!/usr/bin/env python3
"""Build gene_onset.tsv from Orphanet (CC BY 4.0): for each gene, the age of onset of the
recessive disorders it causes. Used by stage 3 to weigh gnomAD homozygotes (ClinGen BS2).

  early     every recessive disorder of the gene starts by childhood (antenatal, neonatal,
            infancy, childhood)
  variable  at least one starts in adolescence, adulthood, old age, or at all ages
  unknown   no onset data for its recessive disorders

Usage: python3 build_onset.py en_product6.xml en_product9_ages.xml out.tsv
"""
import collections
import sys
import xml.etree.ElementTree as ET

EARLY = {"Antenatal", "Neonatal", "Infancy", "Childhood"}
LATE = {"Adolescent", "Adult", "Elderly", "All ages"}
CAUSAL = ("Disease-causing germline mutation(s) in", "Disease-causing germline mutation(s) (loss of function) in",
          "Disease-causing germline mutation(s) (gain of function) in", "Role in the phenotype of")


def main(p6, p9, out):
    onset, inh, name = {}, {}, {}
    for d in ET.parse(p9).getroot().iter("Disorder"):
        code = d.findtext("OrphaCode")
        onset[code] = {x.findtext("Name") for x in d.iter("AverageAgeOfOnset")}
        inh[code] = {x.findtext("Name") for x in d.iter("TypeOfInheritance")}
        name[code] = d.findtext("Name")
    genes = collections.defaultdict(list)
    for d in ET.parse(p6).getroot().iter("Disorder"):
        code = d.findtext("OrphaCode")
        for a in d.iter("DisorderGeneAssociation"):
            t = a.findtext("DisorderGeneAssociationType/Name") or ""
            st = a.findtext("DisorderGeneAssociationStatus/Name") or ""
            if not t.startswith(CAUSAL) or (st and st != "Assessed"):
                continue
            sym = a.findtext("Gene/Symbol")
            if sym:
                genes[sym].append(code)
    n = collections.Counter()
    with open(out, "w") as f:
        f.write("gene\trecessive_onset\tonsets\trecessive_disorders\n")
        for g in sorted(genes):
            rec = [c for c in genes[g] if inh.get(c, set()) & {"Autosomal recessive", "X-linked recessive"}]
            ons = set().union(*[onset.get(c, set()) for c in rec]) if rec else set()
            known = ons & (EARLY | LATE)
            if not known:
                cls = "unknown"
            elif known & LATE:
                cls = "variable"
            else:
                cls = "early"
            n[cls] += 1
            f.write(f"{g}\t{cls}\t{','.join(sorted(known))}\t{len(rec)}\n")
    print(dict(n))


if __name__ == "__main__":
    main(*sys.argv[1:4])
