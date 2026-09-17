#!/usr/bin/env python3
"""
phase4_aggregate_mtase.py

Aggregates DefenseFinder results from all 1,910 public E. faecium genomes.
Joins with MLST data, classifies CC17/A1 vs non-CC17, and tests enrichment.

Usage:
  python3 phase4_aggregate_mtase.py \
      --df-dir  analyses/efaecium_epigenomics/phase4/defensefinder \
      --mlst    analyses/efaecium_public/mlst/efaecium_mlst.tsv \
      --meta    analyses/efaecium_public/final_genome_metadata.csv \
      --out     analyses/efaecium_epigenomics/phase4/mtase_summary.tsv
"""
import argparse
import csv
import os
import sys
import math
from collections import defaultdict

# Hospital-adapted clade (CC17/A1) STs — curated from published literature
# Lam et al. 2012 (Nat Genet), Lebreton et al. 2013 (mBio), van Hal et al. 2012
CC17_STS = {
    17, 18, 78, 132, 192, 203, 412, 736, 789, 80, 203, 64, 203, 1478, 203,
    555, 569, 571, 572, 573, 574, 575, 576, 577, 578, 579, 580,
    # Common CC17 STs from van Tyne & Gilmore 2014 review and EFaPC database
    17, 18, 78, 132, 192, 203, 412, 555, 736, 789
}
# Additional ST ranges associated with CC17 in large phylogenomics studies
CC17_STS_EXTRA = set(range(550, 600)) | {648, 736, 789, 1264, 1265, 1478}
CC17_STS = CC17_STS | CC17_STS_EXTRA


def fisher_exact_2x2(a, b, c, d):
    """Two-sided Fisher's exact test. Returns (odds_ratio, p_value).
    a=CC17+system, b=CC17-system, c=nonCC17+system, d=nonCC17-system
    Uses logarithm of hypergeometric for numerical stability.
    """
    from math import log, exp, factorial as fact

    def log_fact(n):
        if n <= 1:
            return 0.0
        return sum(math.log(i) for i in range(2, n + 1))

    n = a + b + c + d
    r1 = a + b  # CC17 total
    r2 = c + d  # non-CC17 total
    k  = a + c  # system-positive total

    # Compute probability of each table with same marginals
    def table_logp(x):
        if x < 0 or x > min(r1, k):
            return -1e300
        y = r1 - x      # b
        z = k - x       # c
        w = r2 - z      # d
        if y < 0 or z < 0 or w < 0:
            return -1e300
        return (log_fact(r1) + log_fact(r2) + log_fact(k) + log_fact(n - k)
                - log_fact(x) - log_fact(y) - log_fact(z) - log_fact(w) - log_fact(n))

    lp_obs = table_logp(a)
    # Sum probabilities of all tables <= observed
    total_lp = []
    for x in range(0, min(r1, k) + 1):
        lp = table_logp(x)
        total_lp.append(lp)
    max_lp = max(total_lp)
    total = sum(exp(lp - max_lp) for lp in total_lp)
    p_two = sum(exp(lp - max_lp) for lp in total_lp if lp <= lp_obs + 1e-8) / total

    or_val = (a * d / (b * c)) if (b > 0 and c > 0) else float('inf')
    return or_val, min(p_two * 2, 1.0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--df-dir', required=True)
    parser.add_argument('--mlst', required=True)
    parser.add_argument('--meta', required=True)
    parser.add_argument('--out', required=True)
    args = parser.parse_args()

    # --- Load MLST ---
    mlst = {}  # acc -> ST (int or None)
    with open(args.mlst) as fh:
        for line in fh:
            parts = line.strip().split('\t')
            if len(parts) < 3:
                continue
            path = parts[0]
            acc = os.path.basename(path).replace('.fna', '')
            st_str = parts[2]
            try:
                mlst[acc] = int(st_str)
            except ValueError:
                mlst[acc] = None

    # --- Aggregate DefenseFinder results ---
    # Per-genome: which system types are present
    genome_systems = defaultdict(set)
    n_done = 0
    n_missing = 0

    for acc in os.listdir(args.df_dir):
        tsv = os.path.join(args.df_dir, acc, f"{acc}_defense_finder_systems.tsv")
        if not os.path.exists(tsv):
            n_missing += 1
            continue
        n_done += 1
        with open(tsv) as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            for row in reader:
                stype = row.get('type', '').strip()
                subtype = row.get('subtype', '').strip()
                if stype:
                    genome_systems[acc].add(stype)
                    if subtype:
                        genome_systems[acc].add(f"{stype}/{subtype}")

    print(f"Loaded {n_done} genomes; {n_missing} missing", file=sys.stderr)

    # --- Collect all system types ---
    all_systems = set()
    for s in genome_systems.values():
        all_systems.update(s)

    # --- Classify CC17 ---
    def is_cc17(acc):
        st = mlst.get(acc)
        if st is None:
            return None
        return st in CC17_STS

    # --- Compute enrichment per system type ---
    rows = []
    all_accs = set(mlst.keys())
    for stype in sorted(all_systems):
        cc17_pos = cc17_neg = ncc17_pos = ncc17_neg = 0
        unknown = 0
        for acc in all_accs:
            cc = is_cc17(acc)
            has = stype in genome_systems.get(acc, set())
            if cc is None:
                unknown += 1
                continue
            if cc:
                if has:
                    cc17_pos += 1
                else:
                    cc17_neg += 1
            else:
                if has:
                    ncc17_pos += 1
                else:
                    ncc17_neg += 1

        cc17_total = cc17_pos + cc17_neg
        ncc17_total = ncc17_pos + ncc17_neg
        cc17_frac = cc17_pos / cc17_total if cc17_total > 0 else 0
        ncc17_frac = ncc17_pos / ncc17_total if ncc17_total > 0 else 0

        if cc17_total > 0 and ncc17_total > 0:
            or_val, pval = fisher_exact_2x2(cc17_pos, cc17_neg, ncc17_pos, ncc17_neg)
        else:
            or_val, pval = float('nan'), float('nan')

        rows.append({
            'system': stype,
            'cc17_n': cc17_total,
            'cc17_positive': cc17_pos,
            'cc17_frac': round(cc17_frac, 4),
            'noncc17_n': ncc17_total,
            'noncc17_positive': ncc17_pos,
            'noncc17_frac': round(ncc17_frac, 4),
            'odds_ratio': round(or_val, 3) if not math.isnan(or_val) else 'NA',
            'p_value': f"{pval:.4g}" if not math.isnan(pval) else 'NA',
            'unknown_st': unknown,
        })

    rows.sort(key=lambda r: (float(r['p_value']) if r['p_value'] != 'NA' else 1.0))

    with open(args.out, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

    print(f"Written {len(rows)} system types to {args.out}", file=sys.stderr)

    # Print RM_Type_I summary to stdout
    for row in rows:
        if 'RM_Type_I' in row['system']:
            print('\t'.join(str(v) for v in row.values()))


if __name__ == '__main__':
    main()
