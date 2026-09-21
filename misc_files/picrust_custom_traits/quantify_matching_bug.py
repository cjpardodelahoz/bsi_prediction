#!/usr/bin/env python3
"""Find genomes where the exact-name vs family-level EC matching actually
changes the trait table row (i.e. the bug bites on a gene that survives the
signal-peptide filter), and quantify the impact across all genomes."""
import os
import re
import sys
from collections import defaultdict, Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audit_trait_table import (
    PUL_DIR, load_signalp_positive, load_dbcan_sub, parse_ec_field,
    gene_domain_tokens, resolve_family_ec, DIGESTIVE_RE,
)

GENOME_LIST = "misc_files/picrust_custom_traits/bacteria_genomes.txt"

limit = int(sys.argv[1]) if len(sys.argv) > 1 else 0
with open(GENOME_LIST) as f:
    genomes = [l.strip() for l in f if l.strip()]
if limit:
    genomes = genomes[:limit]

n_genes_diff = 0
n_genes_kept = 0
genomes_with_diff = []
transitions = Counter()

for acc in genomes:
    gdir = os.path.join(PUL_DIR, acc)
    cgc_path = os.path.join(gdir, "cgc_standard_out.tsv")
    if not os.path.isfile(cgc_path):
        continue
    sp_pos, _ = load_signalp_positive(os.path.join(gdir, "signalp", "prediction_results.txt"))
    if not sp_pos:
        continue
    sub = load_dbcan_sub(os.path.join(gdir, "dbCANsub_hmm_results.tsv"))

    genome_diff = 0
    with open(cgc_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        gt_idx = header.index("Gene Type")
        pid_idx = header.index("Protein ID")
        ga_idx = header.index("Gene Annotation")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(gt_idx, pid_idx, ga_idx):
                continue
            if parts[gt_idx] != "CAZyme":
                continue
            pid, ga = parts[pid_idx], parts[ga_idx]
            if pid not in sp_pos:
                continue
            tokens = gene_domain_tokens(ga)
            fam_tokens = defaultdict(list)
            for t in tokens:
                m = DIGESTIVE_RE.match(t)
                if m:
                    fam_tokens[m.group(0)].append(t)
            if not fam_tokens:
                continue
            rows = sub.get(pid, [])
            for fam, toks in fam_tokens.items():
                n_genes_kept += 1
                tok_set = set(toks)
                merged, merged_f = {}, {}
                for name, ecf in rows:
                    if name in tok_set:
                        for ec, c in parse_ec_field(ecf):
                            merged[ec] = merged.get(ec, 0) + c
                    if name.split("_")[0] == fam:
                        for ec, c in parse_ec_field(ecf):
                            merged_f[ec] = merged_f.get(ec, 0) + c
                s, _r = resolve_family_ec(list(merged.items()))
                sf, _rf = resolve_family_ec(list(merged_f.items()))
                if s != sf:
                    n_genes_diff += 1
                    genome_diff += 1
                    transitions["%s_%s -> %s_%s" % (fam, s, fam, sf)] += 1
    if genome_diff:
        genomes_with_diff.append((acc, genome_diff))

print("counted family-instances that reach the trait table:", n_genes_kept)
print("of those, exact-match vs family-match DIFFER       :", n_genes_diff,
      "(%.1f%%)" % (100.0 * n_genes_diff / n_genes_kept if n_genes_kept else 0))
print("genomes affected:", len(genomes_with_diff))
print()
print("top genomes by affected gene count:")
for acc, n in sorted(genomes_with_diff, key=lambda x: -x[1])[:10]:
    print("  %s  %d" % (acc, n))
print()
print("most common changes (current -> family-level):")
for k, v in transitions.most_common(15):
    print("  %6d  %s" % (v, k))
