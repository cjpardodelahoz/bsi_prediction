#!/usr/bin/env python3
"""Compare the old (pre-fix) and new (post-fix) trait tables."""
import csv

OLD = "/tmp/custom_trait_table_OLD.tsv"
NEW = "analyses/picrust_custom_traits/custom_trait_table.tsv"


def load(path):
    with open(path) as f:
        r = csv.reader(f, delimiter="\t")
        hdr = next(r)
        rows = {}
        for row in r:
            rows[row[0]] = {hdr[i]: int(row[i]) for i in range(1, len(row)) if int(row[i]) != 0}
    return hdr[1:], rows


old_cols, old = load(OLD)
new_cols, new = load(NEW)

old_total = sum(sum(v.values()) for v in old.values())
new_total = sum(sum(v.values()) for v in new.values())


def unresolved_total(rows):
    return sum(c for v in rows.values() for k, c in v.items() if k.endswith("_unresolved"))


ou, nu = unresolved_total(old), unresolved_total(new)

print("columns      : %d -> %d" % (len(old_cols), len(new_cols)))
print("total counts : %d -> %d  (+%d, +%.1f%%)"
      % (old_total, new_total, new_total - old_total, 100.0 * (new_total - old_total) / old_total))
print("unresolved   : %d (%.1f%%) -> %d (%.1f%%)"
      % (ou, 100.0 * ou / old_total, nu, 100.0 * nu / new_total))
print("resolved     : %d (%.1f%%) -> %d (%.1f%%)"
      % (old_total - ou, 100.0 * (old_total - ou) / old_total,
         new_total - nu, 100.0 * (new_total - nu) / new_total))

n_zero_old = sum(1 for v in old.values() if not v)
n_zero_new = sum(1 for v in new.values() if not v)
print("all-zero rows: %d -> %d" % (n_zero_old, n_zero_new))

changed = sum(1 for a in old if old[a] != new.get(a, {}))
print("genomes with a changed row: %d / %d (%.1f%%)"
      % (changed, len(old), 100.0 * changed / len(old)))

print("\nnew columns that did not exist before: %d" % len(set(new_cols) - set(old_cols)))
print("  e.g.", sorted(set(new_cols) - set(old_cols))[:12])
