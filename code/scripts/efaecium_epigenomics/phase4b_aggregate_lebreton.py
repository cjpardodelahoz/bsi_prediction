#!/usr/bin/env python3
"""
phase4b_aggregate_lebreton.py

Aggregates DefenseFinder results for the 73 Lebreton et al. 2013 genomes.
Uses the authoritative Clade column from the Lebreton CSV as ground-truth
CC17 labels: A1 (and Rec/Reca recombinants) = CC17; B and A2 = non-CC17.

Usage:
  python3 phase4b_aggregate_lebreton.py \
      --df-dir  analyses/efaecium_epigenomics/phase4b/defensefinder \
      --lebreton-csv data/lebreton_et_al_2013_genomes.csv \
      --out     analyses/efaecium_epigenomics/phase4b/lebreton_mtase_summary.tsv
"""
import argparse
import csv
import os
import sys
import math
from collections import defaultdict


def fisher_exact_2x2(a, b, c, d):
    """Two-sided Fisher's exact test. Returns (odds_ratio, p_value)."""
    def log_fact(n):
        if n <= 1:
            return 0.0
        return sum(math.log(i) for i in range(2, n + 1))

    n = a + b + c + d
    r1 = a + b   # CC17 total
    r2 = c + d   # non-CC17 total
    k  = a + c   # system-positive total

    def table_logp(x):
        if x < 0 or x > min(r1, k):
            return -1e300
        y = r1 - x
        z = k - x
        w = r2 - z
        if y < 0 or z < 0 or w < 0:
            return -1e300
        return (log_fact(r1) + log_fact(r2) + log_fact(k) + log_fact(n - k)
                - log_fact(x) - log_fact(y) - log_fact(z) - log_fact(w) - log_fact(n))

    lp_obs = table_logp(a)
    total_lp = [table_logp(x) for x in range(0, min(r1, k) + 1)]
    max_lp = max(total_lp)
    total = sum(math.exp(lp - max_lp) for lp in total_lp)
    p_two = sum(math.exp(lp - max_lp) for lp in total_lp if lp <= lp_obs + 1e-8) / total

    or_val = (a * d / (b * c)) if (b > 0 and c > 0) else float('inf')
    return or_val, min(p_two * 2, 1.0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--df-dir', required=True,
                        help='Directory of DefenseFinder per-genome outputs')
    parser.add_argument('--lebreton-csv', required=True,
                        help='data/lebreton_et_al_2013_genomes.csv')
    parser.add_argument('--out', required=True,
                        help='Output TSV path')
    args = parser.parse_args()

    # --- Load Lebreton metadata ---
    # Columns: Order on tree, Clade, Strain designation, Year, Country,
    #          STb, CCc, Source, Isolation site, Category, Reference, Accession
    # Clade values: A1, A2, B, Rec, Reca
    # CC17 = A1 + Rec + Reca  (Rec/Reca are CC17-derived recombinants)
    # non-CC17 = A2 + B

    lebreton = {}   # acc_base (no version) -> {'clade': str, 'cc17': bool}
    with open(args.lebreton_csv) as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            acc_full = row['Accession'].strip()
            if not acc_full:
                continue
            # Strip version suffix: GCF_000321865.1 -> GCF_000321865
            acc_base = acc_full.rsplit('.', 1)[0]
            clade = row['Clade'].strip()
            is_cc17 = clade in ('A1', 'Rec', 'Reca')
            lebreton[acc_base] = {'clade': clade, 'cc17': is_cc17}

    print(f"Loaded {len(lebreton)} Lebreton genomes from CSV", file=sys.stderr)
    cc17_n    = sum(1 for v in lebreton.values() if v['cc17'])
    noncc17_n = sum(1 for v in lebreton.values() if not v['cc17'])
    print(f"CC17 (A1+Rec+Reca): {cc17_n}  |  non-CC17 (A2+B): {noncc17_n}", file=sys.stderr)

    # --- Aggregate DefenseFinder results ---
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
                stype   = row.get('type', '').strip()
                subtype = row.get('subtype', '').strip()
                if stype:
                    genome_systems[acc].add(stype)
                    if subtype:
                        genome_systems[acc].add(f"{stype}/{subtype}")

    print(f"DefenseFinder: {n_done} done, {n_missing} missing", file=sys.stderr)

    # Warn about accessions in DF output not in Lebreton metadata
    df_accs  = set(os.listdir(args.df_dir))
    leb_accs = set(lebreton.keys())
    unmatched = df_accs - leb_accs
    if unmatched:
        print(f"WARNING: {len(unmatched)} DF accessions not in Lebreton CSV: {sorted(unmatched)[:5]}",
              file=sys.stderr)

    # --- Collect all system types ---
    all_systems = set()
    for s in genome_systems.values():
        all_systems.update(s)

    # --- Compute enrichment per system type ---
    rows = []
    for stype in sorted(all_systems):
        cc17_pos = cc17_neg = ncc17_pos = ncc17_neg = 0
        for acc_base, meta in lebreton.items():
            has = stype in genome_systems.get(acc_base, set())
            if meta['cc17']:
                if has:
                    cc17_pos += 1
                else:
                    cc17_neg += 1
            else:
                if has:
                    ncc17_pos += 1
                else:
                    ncc17_neg += 1

        cc17_total  = cc17_pos + cc17_neg
        ncc17_total = ncc17_pos + ncc17_neg
        cc17_frac   = cc17_pos / cc17_total  if cc17_total  > 0 else 0
        ncc17_frac  = ncc17_pos / ncc17_total if ncc17_total > 0 else 0

        if cc17_total > 0 and ncc17_total > 0:
            or_val, pval = fisher_exact_2x2(cc17_pos, cc17_neg, ncc17_pos, ncc17_neg)
        else:
            or_val, pval = float('nan'), float('nan')

        rows.append({
            'system':          stype,
            'cc17_n':          cc17_total,
            'cc17_positive':   cc17_pos,
            'cc17_frac':       round(cc17_frac,  4),
            'noncc17_n':       ncc17_total,
            'noncc17_positive': ncc17_pos,
            'noncc17_frac':    round(ncc17_frac, 4),
            'odds_ratio':      round(or_val, 3) if not math.isnan(or_val) else 'NA',
            'p_value':         f"{pval:.4g}"    if not math.isnan(pval)   else 'NA',
        })

    # Sort by p-value
    def sort_key(r):
        try:
            return float(r['p_value'])
        except (ValueError, TypeError):
            return 1.0
    rows.sort(key=sort_key)

    # --- Write output ---
    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)
    fieldnames = ['system', 'cc17_n', 'cc17_positive', 'cc17_frac',
                  'noncc17_n', 'noncc17_positive', 'noncc17_frac',
                  'odds_ratio', 'p_value']
    with open(args.out, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

    print(f"Written {len(rows)} system types to {args.out}", file=sys.stderr)

    # Print top hits
    print(f"\n{'System':<40} {'CC17':>12} {'non-CC17':>12} {'OR':>8} {'p':>10}")
    for r in rows[:20]:
        print(f"{r['system']:<40} "
              f"{r['cc17_positive']}/{r['cc17_n']} ({r['cc17_frac']:.2f})  "
              f"{r['noncc17_positive']}/{r['noncc17_n']} ({r['noncc17_frac']:.2f})  "
              f"{str(r['odds_ratio']):>8}  {r['p_value']:>10}")


if __name__ == '__main__':
    main()
