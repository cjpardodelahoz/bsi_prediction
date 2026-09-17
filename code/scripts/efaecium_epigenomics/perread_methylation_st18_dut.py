#!/usr/bin/env python3
"""
Per-read m6A probability at the GACNNNNNGTA sites upstream of the dtd (D-aminoacyl-tRNA
deacylase) gene in the ST18 (1179C) assembly.

Reference: s0.ctg000001c in 1179C_efaecium.bam (patient1179_combined.fasta, ST18 contig)

FWD motif:  GACGGTTGGTA at 0-based 809521–809531
  methylated A (GAC half-site, pos 1): 0-based 809522 → POS1=809523 (1-based)

REV motif:  TACCTGATGTC at 0-based 809580–809590
  minus-strand A (GAC half-site of complement): ref-T at 0-based 809589 → POS2=809590 (1-based)

Both positions are in FORWARD reads (jasmine annotates minus-strand m6A as T-a in
forward reads, not in reverse reads).
"""

import sys
import os
import pysam

# ── Configuration ──────────────────────────────────────────────────────────────
PROJECT_ROOT = "/data1/xavierj/carlos/bsi_prediction"

BAM_PATH = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase1/bams/1179C/1179C_efaecium.bam")

CONTIG  = "s0.ctg000001c"
POS1    = 809523   # 1-based; FWD strand A in GACGGTTGGTA (0-based 809522)
POS2    = 809590   # 1-based; REV strand A (ref T at 0-based 809589)
MAPQ_MIN = 20


# ── MM/ML parsing (same logic as perread_methylation_dut.py) ──────────────────

def parse_mm_ml_A_probs(seq, mm_str, ml_vals):
    """
    Parse MM/ML tags for m6A calls on A bases (A+a) and complement-strand
    m6A called on T bases in forward reads (T-a).

    Returns dict: {read_pos (0-based): probability 0.0–1.0}
    """
    probs = {}
    ml_idx = 0

    for mod_block in mm_str.rstrip(';').split(';'):
        mod_block = mod_block.strip()
        if not mod_block:
            continue

        parts = mod_block.split(',')
        if len(parts) < 1:
            continue
        header = parts[0]

        # Only process A+a (fwd m6A) and T-a (rev m6A in fwd reads)
        if header not in ('A+a', 'A+a.', 'T-a', 'T-a.'):
            # Skip past the ML values for this block
            n_skips = len(parts) - 1
            ml_idx += n_skips
            continue

        base_char = header[0]           # 'A' or 'T'
        skip_counts = [int(x) for x in parts[1:] if x.strip() != '']

        # Walk the read to find base positions
        base_positions = []
        read_pos = -1
        remaining_skip = 0

        for i, ch in enumerate(seq):
            if ch.upper() == base_char:
                if remaining_skip == 0 and skip_counts:
                    skip = skip_counts.pop(0)
                    if skip < 0:
                        continue
                    remaining_skip = skip
                    base_positions.append(i)
                elif remaining_skip > 0:
                    remaining_skip -= 1
                elif not skip_counts:
                    break

        # Fallback: re-walk cleanly using skip counts as deltas
        # (the above logic is wrong for >1 modification per block; use proper delta walk)
        base_positions = []
        skip_counts = [int(x) for x in parts[1:] if x.strip() != '']
        pos_in_bases = -1
        base_idx = [i for i, ch in enumerate(seq) if ch.upper() == base_char]

        current = -1
        for skip in skip_counts:
            current += skip + 1
            if current < len(base_idx):
                base_positions.append(base_idx[current])

        for bp in base_positions:
            if ml_idx < len(ml_vals):
                prob = ml_vals[ml_idx] / 255.0
                probs[bp] = prob
                ml_idx += 1

    return probs


def analyze_position(bam_path, contig, ref_pos_1based, strand, mapq_min=MAPQ_MIN):
    """
    Collect per-read methylation probabilities at a single reference position.

    strand: '+' → look for A+a; '-' → look for T-a (both in FORWARD reads only).
    ref_pos_1based: 1-based reference coordinate.
    """
    ref_pos_0 = ref_pos_1based - 1   # convert to 0-based
    expected_base = 'A' if strand == '+' else 'T'

    probs = []
    n_no_mm   = 0
    n_no_base = 0
    n_lowmapq = 0

    bam = pysam.AlignmentFile(bam_path, 'rb')
    for read in bam.fetch(contig, ref_pos_0, ref_pos_0 + 1):
        # Forward reads only (jasmine annotates both strands in forward reads)
        if read.is_reverse:
            continue
        if read.is_supplementary or read.is_secondary:
            continue
        if read.mapping_quality < mapq_min:
            n_lowmapq += 1
            continue

        # Find this reference position in the read
        ref_positions = read.get_reference_positions(full_length=True)
        if ref_pos_0 not in ref_positions:
            continue

        read_pos = ref_positions.index(ref_pos_0)
        seq = read.query_sequence
        if seq is None or read_pos >= len(seq):
            continue
        if seq[read_pos].upper() != expected_base:
            n_no_base += 1
            continue

        # Parse MM/ML tags
        mm_str = None
        ml_vals = []
        if read.has_tag('MM'):
            mm_str = read.get_tag('MM')
        elif read.has_tag('Mm'):
            mm_str = read.get_tag('Mm')
        if read.has_tag('ML'):
            ml_vals = list(read.get_tag('ML'))
        elif read.has_tag('Ml'):
            ml_vals = list(read.get_tag('Ml'))

        if mm_str is None:
            n_no_mm += 1
            continue

        mod_probs = parse_mm_ml_A_probs(seq, mm_str, ml_vals)

        if read_pos in mod_probs:
            probs.append(mod_probs[read_pos])
        else:
            # Annotated as unmodified (not in the skip list means prob=0)
            probs.append(0.0)

    bam.close()
    return probs, n_no_mm, n_no_base, n_lowmapq


def report(probs, label, ref_pos_1based, strand):
    if not probs:
        print(f"{label}: NO READS")
        return

    n       = len(probs)
    low     = sum(1 for p in probs if p < 0.1)
    mid     = sum(1 for p in probs if 0.1 <= p <= 0.9)
    high    = sum(1 for p in probs if p > 0.9)
    mean_p  = sum(probs) / n
    median  = sorted(probs)[n // 2]
    pct_mod = 100.0 * high / n

    print(f"\n{'='*60}")
    print(f"{label}")
    print(f"  Position (1-based): {ref_pos_1based}  Strand: {strand}")
    print(f"  Reads analyzed (fwd, mapq≥{MAPQ_MIN}): {n}")
    print(f"  Prob < 0.1 (unmodified): {low}  ({100*low/n:.1f}%)")
    print(f"  Prob 0.1-0.9 (intermediate): {mid}  ({100*mid/n:.1f}%)")
    print(f"  Prob > 0.9 (modified): {high}  ({100*high/n:.1f}%)")
    print(f"  % methylated (>0.9): {pct_mod:.1f}%")
    print(f"  Mean probability: {mean_p:.3f}   Median: {median:.3f}")
    print(f"  Distribution: BIMODAL" if mid == 0 and (low > 0 and high > 0)
          else f"  Distribution: INTERMEDIATE (mid={mid})" if mid > 0
          else f"  Distribution: ALL-UNMETHYLATED" if high == 0
          else f"  Distribution: ALL-METHYLATED")


if __name__ == '__main__':
    print(f"BAM:    {BAM_PATH}")
    print(f"Contig: {CONTIG}")
    print(f"Checking two GACNNNNNGTA sites upstream of dtd gene in ST18 (1179C)\n")

    # Site 1: FWD strand A at position 809523 (1-based)
    probs1, no_mm1, no_base1, lowmq1 = analyze_position(
        BAM_PATH, CONTIG, POS1, strand='+')
    report(probs1, "Site 1: FWD motif A (GACGGTTGGTA pos 1, + strand)", POS1, '+')
    print(f"  [skipped: no MM tag={no_mm1}, wrong base={no_base1}, low mapq={lowmq1}]")

    # Site 2: REV strand A (ref T at 809590, 1-based)
    probs2, no_mm2, no_base2, lowmq2 = analyze_position(
        BAM_PATH, CONTIG, POS2, strand='-')
    report(probs2, "Site 2: REV motif A (TACCTGATGTC pos 9 complement, - strand)", POS2, '-')
    print(f"  [skipped: no MM tag={no_mm2}, wrong base={no_base2}, low mapq={lowmq2}]")
