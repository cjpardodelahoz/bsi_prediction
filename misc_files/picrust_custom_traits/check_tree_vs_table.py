#!/usr/bin/env python3
"""Check the reference placed tree's tips against our custom trait table, to
confirm reference-genome coverage before running hsp.py."""
import re
import sys

tree_path = "/Volumes/XavierLab/Joao/picrust2_liao_full/predictions/out.tre"
table_path = "/Users/pardodc/projects/bsi_prediction/analyses/picrust_custom_traits/custom_trait_table.tsv"

with open(tree_path) as f:
    tree = f.read()

# newick tip labels sit after '(' or ',' and before ':'
tips = set(re.findall(r"[(,]([^(),:]+):", tree))
print("total tips in out.tre:", len(tips))

ref_tips = set(t for t in tips if re.match(r"^(GCA|GCF)_", t))
asv_tips = tips - ref_tips
print("  reference (GCA/GCF) tips:", len(ref_tips))
print("  study/ASV tips          :", len(asv_tips))
print("  example ASV tips        :", sorted(asv_tips)[:5])

with open(table_path) as f:
    header = f.readline()
    table_ids = set(line.split("\t", 1)[0] for line in f)
print("\nassemblies in trait table:", len(table_ids))

missing = ref_tips - table_ids
extra = table_ids - ref_tips
print("reference tips NOT in trait table:", len(missing))
if missing:
    print("  e.g.", sorted(missing)[:10])
print("trait table entries not in tree  :", len(extra))
if extra:
    print("  e.g.", sorted(extra)[:10])

if not missing:
    print("\nOK: every reference tip in the tree has a trait table row.")
