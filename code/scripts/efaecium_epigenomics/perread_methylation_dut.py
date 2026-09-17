#!/usr/bin/env python3
"""
Per-read methylation analysis at DUT upstream positions (861039 and 861106 on s1.ctg000002c).

Distinguishes bimodal (phase variation) from unimodal-intermediate (kinetic competition)
methylation at the two GACNNNNNGTA sites flanking the DUT gene.

Usage:
    python3 perread_methylation_dut.py [BAM] [CONTIG] [POS1_1BASED] [POS2_1BASED]
"""

import sys
import pysam
from collections import Counter
import statistics


def parse_mm_ml_A_probs(seq, mm_str, ml_vals):
    """
    Parse MM/ML tags for m6A modifications.
    Returns a dict of {read_pos: probability}.

    Handles:
      A+a  — m6A on A bases (forward strand reads, or any A in the stored read sequence)
      T-a  — m6A on the complement strand (appears as T in reverse-complemented reads stored in BAM)
    """
    mod_probs = {}
    ml_offset = 0

    for record in mm_str.split(';'):
        record = record.strip()
        if not record:
            continue

        comma_idx = record.find(',')
        if comma_idx == -1:
            continue

        header = record[:comma_idx]
        rest = record[comma_idx + 1:]

        if len(header) < 3:
            skip_count = len(rest.split(',')) if rest else 0
            ml_offset += skip_count
            continue

        rec_base   = header[0]   # A, T, C, G
        rec_strand = header[1]   # + or -
        rec_mod    = header[2]   # a, m, h, ...

        skip_strs = [x for x in rest.split(',') if x]
        n_mods = len(skip_strs)

        # We handle A+a (m6A in forward reads) and T-a (m6A in reverse/complement reads)
        if rec_mod == 'a' and rec_base in ('A', 'T'):
            base_positions = [i for i, c in enumerate(seq) if c == rec_base]
            skips = [int(x) for x in skip_strs]
            base_idx = 0

            for i, skip in enumerate(skips):
                base_idx += skip
                if base_idx >= len(base_positions):
                    break
                read_pos = base_positions[base_idx]
                if ml_offset + i < len(ml_vals):
                    prob = ml_vals[ml_offset + i] / 255.0
                    mod_probs[read_pos] = prob
                base_idx += 1

            ml_offset += n_mods
        else:
            ml_offset += n_mods

    return mod_probs


def analyze_position(bam_path, contig, ref_pos_1based, strand, mapq_min=0):
    """
    Extract per-read m6A probabilities.

    PacBio jasmine convention (empirically confirmed):
      strand '+': forward reads; ref base A; detect in A+a section of MM tag
      strand '-': forward reads; ref base T; jasmine annotates complement-strand m6A
                  in T-a section of MM tag for forward reads at T positions

    Returns list of (prob, read_name)
    """
    ref_pos_0based = ref_pos_1based - 1
    expected_base = 'A' if strand == '+' else 'T'

    results = []

    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        for read in bam.fetch(contig, ref_pos_0based, ref_pos_0based + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < mapq_min:
                continue
            if read.is_reverse:
                continue  # use forward reads only for both strands

            ref_positions = read.get_reference_positions(full_length=True)
            try:
                qpos = ref_positions.index(ref_pos_0based)
            except ValueError:
                continue

            seq = read.query_sequence
            if seq is None:
                continue

            if seq[qpos] != expected_base:
                continue

            try:
                tags = dict(read.get_tags())
            except Exception:
                continue

            if 'MM' not in tags or 'ML' not in tags:
                continue

            mod_probs = parse_mm_ml_A_probs(seq, tags['MM'], list(tags['ML']))

            if qpos in mod_probs:
                results.append((mod_probs[qpos], read.query_name))
            else:
                results.append((0.0, read.query_name))

    return results


def describe_distribution(label, probs, prob_threshold=0.5):
    print(f"\n=== {label} ===")
    print(f"  N reads with A at this position: {len(probs)}")
    if not probs:
        print("  (no reads found)")
        return

    n_high = sum(1 for p in probs if p >= prob_threshold)
    n_low = sum(1 for p in probs if p < prob_threshold)
    frac_mod = n_high / len(probs) * 100

    print(f"  frac_mod (prob >= {prob_threshold}): {n_high}/{len(probs)} = {frac_mod:.1f}%")
    print(f"  Min={min(probs):.3f}  Max={max(probs):.3f}  "
          f"Median={statistics.median(probs):.3f}  Mean={statistics.mean(probs):.3f}")

    # Histogram in 10% bins
    print(f"\n  Probability histogram (10% bins):")
    bins = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    counts = Counter()
    for p in probs:
        for i in range(len(bins) - 1):
            if bins[i] <= p < bins[i+1]:
                counts[i] += 1
                break
        else:
            counts[len(bins) - 2] += 1  # p == 1.0 -> last bin

    for i in range(len(bins) - 1):
        lo, hi = bins[i], bins[i+1]
        c = counts[i]
        bar = '#' * (c // max(1, len(probs) // 40))
        print(f"  [{lo:.1f}-{hi:.1f}): {c:3d}  {bar}")

    # Bimodality assessment
    low_frac = sum(1 for p in probs if p < 0.2) / len(probs)
    high_frac = sum(1 for p in probs if p > 0.8) / len(probs)
    mid_frac = sum(1 for p in probs if 0.2 <= p <= 0.8) / len(probs)
    print(f"\n  low (<0.2): {low_frac*100:.1f}%  mid (0.2-0.8): {mid_frac*100:.1f}%  high (>0.8): {high_frac*100:.1f}%")

    if low_frac + high_frac > 0.7:
        interpretation = "BIMODAL (consistent with phase variation / on-off switching)"
    elif mid_frac > 0.6:
        interpretation = "UNIMODAL INTERMEDIATE (consistent with kinetic competition or slow methylation)"
    else:
        interpretation = "AMBIGUOUS"

    print(f"  Interpretation: {interpretation}")


if __name__ == '__main__':
    if len(sys.argv) >= 5:
        BAM = sys.argv[1]
        CONTIG = sys.argv[2]
        POS1 = int(sys.argv[3])
        POS2 = int(sys.argv[4])
    else:
        BAM = "analyses/efaecium_epigenomics/phase1/bams/1179I/1179I_efaecium.bam"
        CONTIG = "s1.ctg000002c"
        # bedMethyl positions (0-based): 861039 (+) and 861106 (-)
        # Script takes 1-based input -> convert by adding 1
        POS1 = 861040   # 0-based 861039: A on + strand in FWD GACGGTTGGTA motif
        POS2 = 861107   # 0-based 861106: T on + strand (= A on - strand) in REV TACCTGATGTC motif

    MAPQ = 20

    print(f"BAM: {BAM}")
    print(f"Contig: {CONTIG}")
    print(f"Position 1 (+ strand): {POS1} (1-based)")
    print(f"Position 2 (- strand): {POS2} (1-based)")
    print(f"MAPQ filter: >= {MAPQ}")
    print(f"DUT gene: s1.ctg000002c:861161-861688")

    # Position 1: + strand (forward reads have A here)
    probs1 = [p for p, _ in analyze_position(BAM, CONTIG, POS1, '+', MAPQ)]
    describe_distribution(f"Position {POS1} (+strand, mapq>={MAPQ})", probs1)

    # Also check without MAPQ filter
    probs1_all = [p for p, _ in analyze_position(BAM, CONTIG, POS1, '+', 0)]
    describe_distribution(f"Position {POS1} (+strand, all mapq)", probs1_all)

    # Position 2: - strand (reverse reads have A here, complement of reference T/A)
    probs2 = [p for p, _ in analyze_position(BAM, CONTIG, POS2, '-', MAPQ)]
    describe_distribution(f"Position {POS2} (-strand, mapq>={MAPQ})", probs2)

    probs2_all = [p for p, _ in analyze_position(BAM, CONTIG, POS2, '-', 0)]
    describe_distribution(f"Position {POS2} (-strand, all mapq)", probs2_all)

    # Summary comparison with non-DUT sites
    print("\n=== Summary ===")
    print(f"DUT upstream site 1 (0-based 861039, +): {sum(1 for p in probs1 if p>=0.5)}/{len(probs1)} methylated = "
          f"{sum(1 for p in probs1 if p>=0.5)/max(1,len(probs1))*100:.1f}%")
    print(f"DUT upstream site 2 (0-based 861106, -): {sum(1 for p in probs2 if p>=0.5)}/{len(probs2)} methylated = "
          f"{sum(1 for p in probs2 if p>=0.5)/max(1,len(probs2))*100:.1f}%")
    print("(Phase V aggregate showed 63.5% and 49.9% frac_mod for these sites)")
    print("Compare with typical upstream sites: most show 100% methylation (frac_mod=1.0)")
