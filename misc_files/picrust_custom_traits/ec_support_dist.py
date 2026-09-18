#!/usr/bin/env python3
"""Sample dbCAN-sub raw output to characterize EC support-count distributions
for digestive-family (GH/PL/CE) domains. Exploratory only, not part of the
trait-table pipeline."""
import os
import random
import re

PUL_DIR = "/data1/xavierj/carlos/bsi_prediction/analyses/picrust_custom_traits/bacref_pul_prediction"
GENOME_LIST = "/data1/xavierj/carlos/bsi_prediction/misc_files/picrust_custom_traits/bacteria_genomes.txt"

with open(GENOME_LIST) as f:
    genomes = [l.strip() for l in f if l.strip()]

random.seed(42)
sample = random.sample(genomes, 500)

digestive_prefix = re.compile(r"^(GH|PL|CE)\d")

totals = []
top_fracs = []
single_totals = []
n_single = 0
n_multi = 0
n_no_ec = 0
n_rows_digestive = 0

for acc in sample:
    path = os.path.join(PUL_DIR, acc, "dbCANsub_hmm_results.tsv")
    if not os.path.isfile(path):
        continue
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            hmm_name = parts[0]
            ec_field = parts[2]
            if not digestive_prefix.match(hmm_name):
                continue
            n_rows_digestive += 1
            if ec_field in ("-", ""):
                n_no_ec += 1
                continue
            pairs = []
            for item in ec_field.split("|"):
                if ":" in item:
                    ec, cnt = item.rsplit(":", 1)
                    try:
                        pairs.append((ec, int(cnt)))
                    except ValueError:
                        pass
            if not pairs:
                n_no_ec += 1
                continue
            total = sum(c for _, c in pairs)
            top = max(c for _, c in pairs)
            totals.append(total)
            top_fracs.append(top / total if total > 0 else 0)
            if len(pairs) == 1:
                n_single += 1
                single_totals.append(total)
            else:
                n_multi += 1

print("Sampled genomes:", len(sample))
print("Digestive-family (GH/PL/CE) domain rows:", n_rows_digestive)
print("  no EC data at all:", n_no_ec)
print("  single EC candidate:", n_single)
print("  multi EC candidate:", n_multi)
print()


def pct(values, p):
    s = sorted(values)
    k = min(int(len(s) * p), len(s) - 1)
    return s[k]


if totals:
    print("--- total support count distribution (rows with >=1 EC candidate) ---")
    for p in [0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99]:
        print("  p%d: %s" % (int(p * 100), pct(totals, p)))
    print("  min=%s max=%s mean=%.2f" % (min(totals), max(totals), sum(totals) / len(totals)))
    print()
    print("--- top-candidate fraction distribution ---")
    for p in [0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99]:
        print("  p%d: %.3f" % (int(p * 100), pct(top_fracs, p)))
    print("  min=%.3f max=%.3f mean=%.3f" % (min(top_fracs), max(top_fracs), sum(top_fracs) / len(top_fracs)))
    print()
    multi_rows = [(t, f) for t, f in zip(totals, top_fracs) if f < 1.0]
    print("Multi-candidate-with-disagreement rows (top_frac<1.0):", len(multi_rows))
    buckets = [(0, 5, "total<5"), (5, 10, "5<=total<10"), (10, 50, "10<=total<50"), (50, 10**9, "total>=50")]
    for lo, hi, label in buckets:
        bucket = [f for t, f in multi_rows if lo <= t < hi]
        if bucket:
            resolved = sum(1 for f in bucket if f >= 0.8)
            print("  %s: n=%d, frac_would_resolve_at_0.8=%.2f, mean_top_frac=%.3f" % (
                label, len(bucket), resolved / len(bucket), sum(bucket) / len(bucket)))

print()
print("--- single-EC-candidate rows (trivially ratio=1.0; only a count FLOOR affects these) ---")
print("n single-candidate rows:", len(single_totals))
for floor in [1, 2, 3, 5, 10]:
    below = sum(1 for t in single_totals if t < floor)
    print("  total < %d: %d rows (%.1f%% of single-candidate rows) would flip to unresolved" % (
        floor, below, 100 * below / len(single_totals)))
for p in [0.1, 0.25, 0.5, 0.75, 0.9]:
    print("  p%d: %s" % (int(p * 100), pct(single_totals, p)))
