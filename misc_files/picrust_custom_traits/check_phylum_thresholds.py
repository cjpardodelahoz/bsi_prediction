#!/usr/bin/env python3
import re
from collections import Counter

genome_list = "/Users/pardodc/projects/bsi_prediction/misc_files/picrust_custom_traits/bacteria_genomes.txt"
taxonomy_path = "/Users/pardodc/projects/bsi_prediction/analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv"

with open(genome_list) as f:
    our_accessions = set(l.strip() for l in f if l.strip())

acc_to_phylum = {}
with open(taxonomy_path) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        acc = re.sub(r"^(RS_|GB_)", "", parts[0])
        if acc in our_accessions:
            fields = parts[1].split(";")
            phylum = [x for x in fields if x.startswith("p__")]
            if phylum:
                acc_to_phylum[acc] = phylum[0][3:]

counts = Counter(acc_to_phylum.values())
total = sum(counts.values())
for thresh in [2, 3, 5, 10]:
    kept = [p for p, c in counts.items() if c >= thresh]
    n_genomes = sum(c for p, c in counts.items() if c >= thresh)
    print("threshold >=", thresh, ":", len(kept), "phyla,", n_genomes, "/", total, "genomes covered (%.1f%%)" % (100*n_genomes/total))
