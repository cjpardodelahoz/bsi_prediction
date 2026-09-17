#!/usr/bin/env python3
"""
phase5_motif_annotation.py

Scans the patient E. faecium chromosomes for GACNNNNNGTA / TACNNNNNGTC m6A motif sites,
looks up per-site methylation fraction from the modkit bedMethyl pileup, and intersects
with Prokka GFF gene annotations to assign gene context.

Outputs:
  {out_prefix}_sites.tsv      -- one row per motif site with methylation fraction + gene context
  {out_prefix}_enrichment.tsv -- upstream / intragenic / intergenic enrichment summary

Usage:
  python3 phase5_motif_annotation.py \
      --ref   analyses/efaecium_epigenomics/phase1/refs/patient1179_combined.fasta \
      --bed   analyses/efaecium_epigenomics/phase1/pileup/1179I/1179I_m6A_mapq0.bed \
      --gff   analyses/efaecium_epigenomics/phase3/prokka/1179I_hifiasm_ST736/1179I_hifiasm_ST736.gff \
      --contig s1.ctg000002c \
      --out   analyses/efaecium_epigenomics/phase5/1179I_ST736_motif_annotation \
      --upstream-bp 200
"""
import argparse
import csv
import gzip
import re
import sys
import os
from collections import defaultdict


MOTIF_FWD = re.compile(r'GAC.{5}GTA')  # m6A at position 1 (0-indexed)
MOTIF_REV = re.compile(r'TAC.{5}GTC')  # m6A at position 9 (0-indexed), strand=-


def scan_motifs(seq, contig):
    """Yield (contig, pos_0based, strand) for each motif hit."""
    for m in MOTIF_FWD.finditer(seq):
        yield (contig, m.start() + 1, '+')  # A at index 1
    for m in MOTIF_REV.finditer(seq):
        yield (contig, m.start() + 9, '-')  # A at index 9 (complement strand)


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


def read_bedmethyl(path, contig, mod_type='a'):
    """Return dict (pos_0based, strand) -> (frac_mod, n_valid) for given contig."""
    data = {}
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as fh:
        for line in fh:
            parts = line.rstrip().split('\t')
            if len(parts) < 11:
                continue
            chrom = parts[0]
            if chrom != contig:
                continue
            if parts[3] != mod_type:
                continue
            pos  = int(parts[1])   # 0-based start
            strand = parts[5]
            n_valid = int(parts[9])
            frac    = float(parts[10])
            data[(pos, strand)] = (frac, n_valid)
    return data


def read_gff_cds(path, contig):
    """Return list of (start_0based, end_0based, strand, product) for CDS features."""
    genes = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            parts = line.rstrip().split('\t')
            if len(parts) < 9:
                continue
            if parts[0] != contig:
                continue
            if parts[2] != 'CDS':
                continue
            start = int(parts[3]) - 1  # convert 1-based to 0-based
            end   = int(parts[4])      # GFF end is inclusive 1-based → exclusive 0-based
            strand = parts[6]
            attrs = parts[8]
            product = ''
            for tok in attrs.split(';'):
                if tok.startswith('product='):
                    product = tok[8:]
            genes.append((start, end, strand, product))
    genes.sort()
    return genes


def classify_site(pos, genes, upstream_bp):
    """Return gene context for position pos."""
    for (gstart, gend, gstrand, product) in genes:
        if gstart <= pos < gend:
            return 'intragenic', product
        # upstream of + gene
        if gstrand == '+' and gstart - upstream_bp <= pos < gstart:
            return f'upstream_{upstream_bp}bp', product
        # upstream of - gene (downstream end)
        if gstrand == '-' and gend <= pos < gend + upstream_bp:
            return f'upstream_{upstream_bp}bp', product
    return 'intergenic', ''


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--ref', required=True)
    parser.add_argument('--bed', required=True)
    parser.add_argument('--gff', required=True)
    parser.add_argument('--contig', required=True)
    parser.add_argument('--out', required=True)
    parser.add_argument('--upstream-bp', type=int, default=200)
    parser.add_argument('--min-cov', type=int, default=5)
    parser.add_argument('--min-frac', type=float, default=0.5,
                        help='Min methylation fraction to call a site methylated')
    args = parser.parse_args()

    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)

    print(f"[phase5] Loading reference: {args.ref}", file=sys.stderr)
    seqs = read_fasta(args.ref)
    if args.contig not in seqs:
        sys.exit(f"Contig {args.contig} not found in {args.ref}. Available: {list(seqs.keys())}")
    seq = seqs[args.contig]
    print(f"[phase5] Contig {args.contig}: {len(seq):,} bp", file=sys.stderr)

    print(f"[phase5] Scanning for GACNNNNNGTA motifs...", file=sys.stderr)
    motif_sites = list(scan_motifs(seq, args.contig))
    print(f"[phase5] Found {len(motif_sites)} motif sites (both strands)", file=sys.stderr)

    print(f"[phase5] Loading bedMethyl: {args.bed}", file=sys.stderr)
    meth = read_bedmethyl(args.bed, args.contig)
    print(f"[phase5] Loaded {len(meth):,} methylation positions for {args.contig}", file=sys.stderr)

    print(f"[phase5] Loading GFF: {args.gff}", file=sys.stderr)
    genes = read_gff_cds(args.gff, args.contig)
    print(f"[phase5] Loaded {len(genes):,} CDS features", file=sys.stderr)

    # --- Write per-site table ---
    sites_out = args.out + '_sites.tsv'
    counts = defaultdict(lambda: {'total': 0, 'methylated': 0, 'covered': 0})

    with open(sites_out, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(['contig', 'pos_0based', 'strand', 'frac_mod', 'n_valid',
                         'methylated', 'gene_context', 'product'])
        for (contig, pos, strand) in motif_sites:
            frac, n_valid = meth.get((pos, strand), (float('nan'), 0))
            covered = n_valid >= args.min_cov
            methylated = covered and frac >= args.min_frac
            context, product = classify_site(pos, genes, args.upstream_bp)

            counts[context]['total'] += 1
            if covered:
                counts[context]['covered'] += 1
            if methylated:
                counts[context]['methylated'] += 1

            writer.writerow([contig, pos, strand,
                             f"{frac:.4f}" if not isinstance(frac, float) or not __import__('math').isnan(frac) else 'NA',
                             n_valid, int(methylated), context, product])

    print(f"[phase5] Wrote {len(motif_sites)} sites to {sites_out}", file=sys.stderr)

    # --- Genome context background (expected if motif sites were random) ---
    # Use proper interval merging to handle overlapping CDS and upstream windows,
    # and to clamp GFF coordinates that may extend beyond the reference contig.
    genome_len = len(seq)

    def merge_intervals(intervals):
        """Merge a list of (start, end) intervals; coords are clamped to [0, genome_len]."""
        merged = []
        for raw_s, raw_e in sorted(intervals):
            s = max(0, min(raw_s, genome_len))
            e = max(0, min(raw_e, genome_len))
            if s >= e:
                continue
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append([s, e])
        return merged

    def subtract_intervals(base, subtract):
        """Remove 'subtract' intervals from 'base'; both are sorted non-overlapping."""
        result = []
        si = 0
        for bs, be in base:
            cur_s = bs
            while si < len(subtract) and subtract[si][1] <= cur_s:
                si += 1
            j = si
            while j < len(subtract) and subtract[j][0] < be:
                if subtract[j][0] > cur_s:
                    result.append((cur_s, subtract[j][0]))
                cur_s = max(cur_s, subtract[j][1])
                j += 1
            if cur_s < be:
                result.append((cur_s, be))
        return result

    cds_intervals_raw = [(s, e) for s, e, _, _ in genes]
    merged_cds = merge_intervals(cds_intervals_raw)
    total_cds_bp = sum(e - s for s, e in merged_cds)

    upstream_intervals_raw = []
    for s, e, strand, _ in genes:
        s_c = max(0, min(s, genome_len))
        e_c = max(0, min(e, genome_len))
        if strand == '+':
            win_s = max(0, s_c - args.upstream_bp)
            win_e = s_c
        else:
            win_s = e_c
            win_e = min(genome_len, e_c + args.upstream_bp)
        if win_s < win_e:
            upstream_intervals_raw.append((win_s, win_e))
    merged_upstream_raw = merge_intervals(upstream_intervals_raw)
    # Remove CDS overlap from upstream windows
    merged_upstream = subtract_intervals(merged_upstream_raw, merged_cds)
    upstream_bp_total = sum(e - s for s, e in merged_upstream)

    intergenic_bp = max(0, genome_len - total_cds_bp - upstream_bp_total)

    total_sites = len(motif_sites)
    expected = {
        'intragenic': total_cds_bp / genome_len if genome_len > 0 else 0,
        f'upstream_{args.upstream_bp}bp': upstream_bp_total / genome_len if genome_len > 0 else 0,
        'intergenic': intergenic_bp / genome_len if genome_len > 0 else 0,
    }

    # --- Fisher's exact test for upstream enrichment ---
    def fisher2x2(obs_a, obs_b, exp_frac):
        n = obs_a + obs_b
        exp_a = round(n * exp_frac)
        exp_b = n - exp_a
        # Simple odds ratio
        if exp_b > 0 and obs_b > 0:
            or_val = (obs_a * exp_b) / (obs_b * exp_a) if exp_a > 0 else float('inf')
        else:
            or_val = float('nan')
        return or_val

    enrichment_out = args.out + '_enrichment.tsv'
    with open(enrichment_out, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(['context', 'observed_sites', 'covered_sites', 'methylated_sites',
                         'genome_frac_expected', 'observed_frac', 'enrichment_ratio',
                         'genome_bp'])
        for context in ['intragenic', f'upstream_{args.upstream_bp}bp', 'intergenic']:
            obs = counts[context]['total']
            obs_frac = obs / total_sites if total_sites > 0 else 0
            exp_frac = expected.get(context, 0)
            enrich = obs_frac / exp_frac if exp_frac > 0 else float('nan')
            genome_bp = {
                'intragenic': total_cds_bp,
                f'upstream_{args.upstream_bp}bp': upstream_bp_total,
                'intergenic': intergenic_bp,
            }.get(context, 0)
            writer.writerow([context, obs, counts[context]['covered'],
                             counts[context]['methylated'],
                             f"{exp_frac:.4f}", f"{obs_frac:.4f}",
                             f"{enrich:.3f}", genome_bp])

    print(f"[phase5] Wrote enrichment to {enrichment_out}", file=sys.stderr)

    # Print summary
    print(f"\n{'Context':<25} {'Sites':>8} {'Methylated':>10} {'Obs%':>8} {'Exp%':>8} {'Enrichment':>10}")
    for context in ['intragenic', f'upstream_{args.upstream_bp}bp', 'intergenic']:
        obs = counts[context]['total']
        methylated = counts[context]['methylated']
        obs_frac = obs / total_sites if total_sites > 0 else 0
        exp_frac = expected.get(context, 0)
        enrich = obs_frac / exp_frac if exp_frac > 0 else float('nan')
        print(f"{context:<25} {obs:>8} {methylated:>10} {obs_frac*100:>7.1f}% {exp_frac*100:>7.1f}% {enrich:>10.3f}")


if __name__ == '__main__':
    main()
