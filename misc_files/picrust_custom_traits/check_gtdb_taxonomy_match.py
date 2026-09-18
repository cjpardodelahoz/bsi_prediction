#!/usr/bin/env python3
"""Check how many of our 26,868 bac_ref genome accessions match directly
against the existing local GTDB r226 bac120 taxonomy file."""
import re

genome_list = "/Users/pardodc/projects/bsi_prediction/misc_files/picrust_custom_traits/bacteria_genomes.txt"
taxonomy_path = "/Users/pardodc/projects/bsi_prediction/analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv"

with open(genome_list) as f:
    our_accessions = set(line.strip() for line in f if line.strip())

print("Our accessions:", len(our_accessions))

acc_to_lineage = {}
with open(taxonomy_path) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        raw_id = parts[0]
        acc = re.sub(r"^(RS_|GB_)", "", raw_id)
        acc_to_lineage[acc] = parts[1]

print("Taxonomy file entries:", len(acc_to_lineage))

matched = our_accessions & set(acc_to_lineage.keys())
print("Direct matches:", len(matched), "(%.1f%%)" % (100 * len(matched) / len(our_accessions)))

unmatched = our_accessions - matched
print("Unmatched:", len(unmatched))
print("Sample unmatched:", list(unmatched)[:10])

# check family extraction for a few matches
sample = list(matched)[:5]
for acc in sample:
    lineage = acc_to_lineage[acc]
    fam = [x for x in lineage.split(";") if x.startswith("f__")]
    print(acc, "->", fam)
