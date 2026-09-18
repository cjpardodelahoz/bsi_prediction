#!/usr/bin/env python3
"""Sample distinct Gene Annotation formats for CAZyme rows to understand
multi-domain encoding before writing the real parser."""
import random

path = "/data1/xavierj/carlos/bsi_prediction/analyses/picrust_custom_traits/compiled_cgcs.tsv"

seen = set()
examples = []
with open(path) as f:
    header = f.readline().rstrip("\n").split("\t")
    gt_idx = header.index("Gene Type")
    ga_idx = header.index("Gene Annotation")
    for i, line in enumerate(f):
        if i > 2_000_000:
            break
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= max(gt_idx, ga_idx):
            continue
        if parts[gt_idx] != "CAZyme":
            continue
        ga = parts[ga_idx]
        n_pipe = ga.count("|")
        n_plus = ga.count("+")
        key = (n_pipe, n_plus)
        if key not in seen:
            seen.add(key)
            examples.append(ga)

print("Distinct (pipe_count, plus_count) shapes and one example each:")
for ga in examples:
    print(f"  pipes={ga.count('|')} plus={ga.count('+')}  ->  {ga}")
