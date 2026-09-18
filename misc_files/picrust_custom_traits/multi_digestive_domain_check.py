#!/usr/bin/env python3
"""How often does a single CAZyme gene carry >1 DISTINCT digestive
(GH/PL/CE) family, vs. just repeats of the same family? Scans the full
compiled_cgcs.tsv (one row per gene)."""
import re

path = "/data1/xavierj/carlos/bsi_prediction/analyses/picrust_custom_traits/compiled_cgcs.tsv"

digestive_re = re.compile(r"^(GH|PL|CE)\d+")

n_genes = 0
n_zero_digestive = 0
n_one_digestive = 0
n_multi_digestive = 0
multi_examples = []

with open(path) as f:
    header = f.readline().rstrip("\n").split("\t")
    gt_idx = header.index("Gene Type")
    ga_idx = header.index("Gene Annotation")
    pid_idx = header.index("Protein ID")

    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= max(gt_idx, ga_idx, pid_idx):
            continue
        if parts[gt_idx] != "CAZyme":
            continue
        n_genes += 1
        ga = parts[ga_idx]
        # drop the "CAZyme" prefix field
        fields = ga.split("|")[1:]
        distinct_fams = set()
        for field in fields:
            # truncate anything from a "+" (fused TC/etc annotation) onward
            token = field.split("+")[0]
            m = digestive_re.match(token)
            if m:
                distinct_fams.add(m.group(0))
        if len(distinct_fams) == 0:
            n_zero_digestive += 1
        elif len(distinct_fams) == 1:
            n_one_digestive += 1
        else:
            n_multi_digestive += 1
            if len(multi_examples) < 15:
                multi_examples.append((parts[pid_idx], ga, sorted(distinct_fams)))

print("Total CAZyme gene rows:", n_genes)
print("  0 distinct digestive (GH/PL/CE) families:", n_zero_digestive)
print("  1 distinct digestive family:", n_one_digestive)
print("  >=2 DIFFERENT digestive families in same gene:", n_multi_digestive)
print("  fraction of digestive-family-carrying genes that are multi:",
      n_multi_digestive / (n_one_digestive + n_multi_digestive) if (n_one_digestive + n_multi_digestive) else 0)
print()
print("Examples of genes with >=2 distinct digestive families:")
for pid, ga, fams in multi_examples:
    print(" ", pid, "|", ga, "->", fams)
