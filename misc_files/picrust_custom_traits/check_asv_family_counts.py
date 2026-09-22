#!/usr/bin/env python3
"""How many GTDB families do the 17,831 placed Liao ASVs map to, via their
closest reference genome? Used to pick a sensible threshold for the plot."""
import gzip
import re
from collections import Counter

TAXCMP = "/Volumes/XavierLab/Joao/picrust2_liao_full/qc/taxonomy_sanity_check/ASV_taxonomy_comparison.tsv.gz"
GTDB = "/Users/pardodc/projects/bsi_prediction/analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv"

asv_to_genome = {}
with gzip.open(TAXCMP, "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    i_asv = hdr.index("ASV")
    i_gen = hdr.index("closest_reference_genome")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) > max(i_asv, i_gen):
            asv_to_genome[p[i_asv]] = p[i_gen]

print("ASVs with a closest reference genome:", len(asv_to_genome))
print("example:", list(asv_to_genome.items())[:3])

gen_to_fam = {}
with open(GTDB) as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 2:
            continue
        acc = re.sub(r"^(RS_|GB_)", "", p[0])
        fam = [x for x in p[1].split(";") if x.startswith("f__")]
        if fam:
            gen_to_fam[acc] = fam[0][3:]

matched = {a: gen_to_fam[g] for a, g in asv_to_genome.items() if g in gen_to_fam}
print("ASVs matched to a GTDB family:", len(matched))

counts = Counter(matched.values())
print("distinct families:", len(counts))
print()
for thresh in [1, 5, 10, 20, 30, 50]:
    kept = [f for f, c in counts.items() if c >= thresh]
    n = sum(c for f, c in counts.items() if c >= thresh)
    print("  >=%3d ASVs/family: %4d families, %5d ASVs (%.1f%%)"
          % (thresh, len(kept), n, 100.0 * n / len(matched)))
print()
print("top families by ASV count:")
for f, c in counts.most_common(15):
    print("  %-30s %5d" % (f, c))
