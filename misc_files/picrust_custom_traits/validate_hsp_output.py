#!/usr/bin/env python3
"""Validate the custom-trait hsp.py output against the reference workspace's
original CAZy predictions (same placed tree, so the ASV set must match)."""
import gzip
import sys

CUSTOM = "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
REF = sys.argv[1] if len(sys.argv) > 1 else None


def load_ids(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        ids = [line.split("\t", 1)[0] for line in f]
    return header, ids


hdr, ids = load_ids(CUSTOM)
print("custom prediction table")
print("  trait columns :", len(hdr) - 1)
print("  ASVs predicted:", len(ids))
print("  id column name:", hdr[0])
print("  first ASVs    :", ids[:3])

# sanity: value distribution
op = gzip.open(CUSTOM, "rt")
op.readline()
n_nonzero = 0
n_cells = 0
row_sums = []
for line in op:
    vals = line.rstrip("\n").split("\t")[1:]
    fv = [float(v) for v in vals]
    row_sums.append(sum(fv))
    n_nonzero += sum(1 for v in fv if v > 0)
    n_cells += len(fv)
op.close()

print("  nonzero cells : %d / %d (%.1f%%)" % (n_nonzero, n_cells, 100.0 * n_nonzero / n_cells))
print("  per-ASV predicted total: min=%.2f median=%.2f max=%.2f"
      % (min(row_sums), sorted(row_sums)[len(row_sums) // 2], max(row_sums)))

if REF:
    rhdr, rids = load_ids(REF)
    print("\nreference (original CAZy) table")
    print("  trait columns :", len(rhdr) - 1)
    print("  ASVs predicted:", len(rids))
    print("\nASV set identical:", set(ids) == set(rids))
    only_custom = set(ids) - set(rids)
    only_ref = set(rids) - set(ids)
    print("  only in custom:", len(only_custom))
    print("  only in ref   :", len(only_ref))
