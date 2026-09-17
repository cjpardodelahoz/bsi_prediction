#!/usr/bin/env python3
"""
phase6_is_intersection.py

Intersects GACNNNNNGTA m6A motif sites (from Phase V) with IS element TIR
and body positions from ISEScan, for the 1179I and 1179C ST736 chromosomes.

Outputs:
  {out_prefix}_is_intersection.tsv  -- per-motif-site: IS family + region overlap
  {out_prefix}_tir_enrichment.tsv   -- TIR motif density vs background
  {out_prefix}_is_summary.tsv       -- IS elements with motif count per element

Usage:
  python3 phase6_is_intersection.py \
      --ref       analyses/efaecium_epigenomics/phase1/refs/patient1179_combined.fasta \
      --isescan   analyses/enterococcus_diversity_III/isescan/1179I__hifiasm_meta__s1_ctg000002c/tmp.948VmBxvm7/s1_ctg000002c.fasta.csv \
      --contig    s1.ctg000002c \
      --out       analyses/efaecium_epigenomics/phase6/1179I_ST736
"""
import argparse
import csv
import re
import sys
import os
import math

MOTIF_FWD = re.compile(r'GAC.{5}GTA')
MOTIF_REV = re.compile(r'TAC.{5}GTC')


def scan_motifs(seq, contig):
    sites = []
    for m in MOTIF_FWD.finditer(seq):
        sites.append((contig, m.start() + 1, '+', m.group()))
    for m in MOTIF_REV.finditer(seq):
        sites.append((contig, m.start() + 9, '-', m.group()))
    return sites


def read_fasta(path):
    seqs = {}
    name = None
    buf = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                if name:
                    seqs[name] = ''.join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.upper())
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def normalize_seqid(seqid):
    """Convert ISEScan underscored seqid to dot notation used by hifiasm.
    e.g. s1_ctg000002c -> s1.ctg000002c
    """
    return seqid.replace('_ctg', '.ctg', 1)


def read_isescan_csv(path, target_contig):
    """Parse ISEScan CSV. Returns list of IS element dicts."""
    elements = []
    with open(path) as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            seqid = normalize_seqid(row['seqID'])
            if seqid != target_contig:
                continue
            el = {
                'seqid':    seqid,
                'family':   row['family'],
                'cluster':  row['cluster'],
                'is_start': int(row['isBegin']) - 1,  # to 0-based
                'is_end':   int(row['isEnd']),
                'tir1_s':   int(row['start1']) - 1,
                'tir1_e':   int(row['end1']),
                'tir2_s':   int(row['start2']) - 1,
                'tir2_e':   int(row['end2']),
                'strand':   row['strand'],
                'tir_seq':  row.get('tir', ''),
            }
            elements.append(el)
    return elements


def classify_motif_vs_is(pos, elements):
    """Return (region, family, cluster) for overlap with IS elements.
    region: 'TIR1', 'TIR2', 'IS_body', 'non-IS'
    """
    for el in elements:
        # TIR1
        if el['tir1_s'] <= pos < el['tir1_e']:
            return 'TIR', el['family'], el['cluster']
        # TIR2
        if el['tir2_s'] <= pos < el['tir2_e']:
            return 'TIR', el['family'], el['cluster']
        # IS body (excluding TIRs)
        if el['is_start'] <= pos < el['is_end']:
            return 'IS_body', el['family'], el['cluster']
    return 'non-IS', '', ''


def permutation_pval(obs, total_sites, total_tir_bp, genome_len, n_perm=10000):
    """One-sided permutation p-value: P(random ≥ obs) under Bernoulli model."""
    import random
    p_tir = total_tir_bp / genome_len if genome_len > 0 else 0
    expected = total_sites * p_tir
    # Binomial tail probability (approximate)
    # P(X >= obs) where X ~ Binom(total_sites, p_tir)
    count_ge = 0
    for _ in range(n_perm):
        sim = sum(1 for _ in range(total_sites) if random.random() < p_tir)
        if sim >= obs:
            count_ge += 1
    return (count_ge + 1) / (n_perm + 1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--ref',      required=True)
    parser.add_argument('--isescan',  required=True)
    parser.add_argument('--contig',   required=True)
    parser.add_argument('--out',      required=True)
    args = parser.parse_args()

    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)

    print(f"[phase6] Loading reference: {args.ref}", file=sys.stderr)
    seqs = read_fasta(args.ref)
    if args.contig not in seqs:
        sys.exit(f"Contig {args.contig} not found. Available: {list(seqs.keys())}")
    seq = seqs[args.contig]
    genome_len = len(seq)
    print(f"[phase6] Contig {args.contig}: {genome_len:,} bp", file=sys.stderr)

    print(f"[phase6] Scanning motifs...", file=sys.stderr)
    motif_sites = scan_motifs(seq, args.contig)
    print(f"[phase6] Found {len(motif_sites)} motif sites", file=sys.stderr)

    print(f"[phase6] Loading ISEScan: {args.isescan}", file=sys.stderr)
    elements = read_isescan_csv(args.isescan, args.contig)
    print(f"[phase6] Loaded {len(elements)} IS elements for {args.contig}", file=sys.stderr)

    # Compute total TIR and IS body bp
    tir_intervals = set()
    isbody_intervals = set()
    for el in elements:
        for bp in range(el['tir1_s'], el['tir1_e']):
            tir_intervals.add(bp)
        for bp in range(el['tir2_s'], el['tir2_e']):
            tir_intervals.add(bp)
        for bp in range(el['is_start'], el['is_end']):
            isbody_intervals.add(bp)
    total_tir_bp   = len(tir_intervals)
    total_isbody_bp = len(isbody_intervals)

    # --- Per-site classification ---
    inter_out = args.out + '_is_intersection.tsv'
    region_counts = {'TIR': 0, 'IS_body': 0, 'non-IS': 0}
    el_motif_counts = {(el['family'], el['cluster'], el['is_start'], el['is_end']): 0
                       for el in elements}

    with open(inter_out, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(['contig', 'pos_0based', 'strand', 'motif_match',
                         'region', 'IS_family', 'IS_cluster'])
        for (contig, pos, strand, match) in motif_sites:
            region, family, cluster = classify_motif_vs_is(pos, elements)
            region_counts[region] += 1
            if region != 'non-IS':
                key = next(((el['family'], el['cluster'], el['is_start'], el['is_end'])
                            for el in elements
                            if el['is_start'] <= pos < el['is_end']), None)
                if key:
                    el_motif_counts[key] += 1
            writer.writerow([contig, pos, strand, match, region, family, cluster])

    print(f"[phase6] Wrote {len(motif_sites)} sites to {inter_out}", file=sys.stderr)

    # --- TIR enrichment ---
    total_sites = len(motif_sites)
    tir_obs = region_counts['TIR']
    isbody_obs = region_counts['IS_body']
    noIS_obs = region_counts['non-IS']

    def enrichment(obs, bg_bp):
        obs_frac = obs / total_sites if total_sites > 0 else 0
        exp_frac = bg_bp / genome_len if genome_len > 0 else 0
        ratio = obs_frac / exp_frac if exp_frac > 0 else float('nan')
        return obs_frac, exp_frac, ratio

    tir_of, tir_ef, tir_ratio   = enrichment(tir_obs, total_tir_bp)
    ib_of,  ib_ef,  ib_ratio    = enrichment(isbody_obs, total_isbody_bp)
    nIS_of, nIS_ef, nIS_ratio   = enrichment(noIS_obs, genome_len - total_isbody_bp)

    # Permutation p-value for TIR enrichment
    print(f"[phase6] Computing TIR permutation p-value...", file=sys.stderr)
    pval_tir = permutation_pval(tir_obs, total_sites, total_tir_bp, genome_len)

    enrich_out = args.out + '_tir_enrichment.tsv'
    with open(enrich_out, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(['region', 'n_sites', 'obs_frac', 'exp_frac', 'enrichment_ratio',
                         'region_bp', 'perm_pval'])
        writer.writerow(['TIR',      tir_obs,   f"{tir_of:.4f}",  f"{tir_ef:.4f}",
                         f"{tir_ratio:.3f}", total_tir_bp, f"{pval_tir:.4g}"])
        writer.writerow(['IS_body',  isbody_obs, f"{ib_of:.4f}",  f"{ib_ef:.4f}",
                         f"{ib_ratio:.3f}", total_isbody_bp, 'NA'])
        writer.writerow(['non-IS',   noIS_obs,  f"{nIS_of:.4f}", f"{nIS_ef:.4f}",
                         f"{nIS_ratio:.3f}", genome_len - total_isbody_bp, 'NA'])

    print(f"[phase6] Wrote TIR enrichment to {enrich_out}", file=sys.stderr)

    # --- IS element summary ---
    is_summary_out = args.out + '_is_summary.tsv'
    with open(is_summary_out, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(['IS_family', 'IS_cluster', 'is_start', 'is_end', 'is_len',
                         'strand', 'n_motif_sites'])
        for el in elements:
            key = (el['family'], el['cluster'], el['is_start'], el['is_end'])
            n = el_motif_counts.get(key, 0)
            writer.writerow([el['family'], el['cluster'],
                             el['is_start'], el['is_end'],
                             el['is_end'] - el['is_start'],
                             el['strand'], n])

    print(f"[phase6] Wrote IS summary to {is_summary_out}", file=sys.stderr)

    # --- Print summary to stdout ---
    print(f"\n{'Region':<15} {'Sites':>8} {'Obs%':>8} {'Exp%':>8} {'Ratio':>8}")
    print(f"{'TIR':<15} {tir_obs:>8} {tir_of*100:>7.2f}% {tir_ef*100:>7.2f}% {tir_ratio:>8.3f}  perm_pval={pval_tir:.3g}")
    print(f"{'IS_body':<15} {isbody_obs:>8} {ib_of*100:>7.2f}% {ib_ef*100:>7.2f}% {ib_ratio:>8.3f}")
    print(f"{'non-IS':<15} {noIS_obs:>8} {nIS_of*100:>7.2f}% {nIS_ef*100:>7.2f}% {nIS_ratio:>8.3f}")
    print(f"\nTotal IS elements: {len(elements)}")
    print(f"Total TIR bp: {total_tir_bp:,}")
    print(f"IS elements with >=1 motif site: {sum(1 for v in el_motif_counts.values() if v > 0)}")


if __name__ == '__main__':
    main()
