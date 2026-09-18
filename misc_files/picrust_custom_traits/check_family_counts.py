#!/usr/bin/env python3
import re
from collections import Counter

genome_list = "/Users/pardodc/projects/bsi_prediction/misc_files/picrust_custom_traits/bacteria_genomes.txt"
taxonomy_path = "/Users/pardodc/projects/bsi_prediction/analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv"

with open(genome_list) as f:
    our_accessions = set(l.strip() for l in f if l.strip())

acc_to_fam = {}
with open(taxonomy_path) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        acc = re.sub(r"^(RS_|GB_)", "", parts[0])
        if acc in our_accessions:
            fam = [x for x in parts[1].split(";") if x.startswith("f__")]
            if fam:
                acc_to_fam[acc] = fam[0][3:]

families = set(acc_to_fam.values())
print("Matched genomes with a family call:", len(acc_to_fam))
print("Distinct families:", len(families))

counts = Counter(acc_to_fam.values())
print("Top 10 families by genome count:")
for fam, n in counts.most_common(10):
    print(" ", fam, n)
print("Families with only 1 genome:", sum(1 for c in counts.values() if c == 1))
print("Families with < 5 genomes:", sum(1 for c in counts.values() if c < 5))
