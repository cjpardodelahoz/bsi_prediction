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

counts = Counter(acc_to_fam.values())
for thresh in [5, 10, 20, 30, 50]:
    kept = [f for f, c in counts.items() if c >= thresh]
    n_genomes = sum(c for f, c in counts.items() if c >= thresh)
    print("threshold >=", thresh, ":", len(kept), "families,", n_genomes, "genomes covered")
