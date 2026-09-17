#!/usr/bin/env python3
"""
Co-occurrence analysis: for PacBio reads that span BOTH DUT upstream positions
(861039 and 861106, 0-based), check whether the methylation states are correlated
or independent.

If regulated by a single switch, we expect:
  - ~24% both methylated
  - ~76% both unmethylated
  - ~0% discordant (one yes, one no)

If the two sites switch independently (competition by different proteins):
  - ~50% * ~25% = ~12% both methylated
  - ~38% site1 only
  - ~12% site2 only
  - ~38% neither

Also checks 3 additional "control" GACNNNNNGTA sites from the ST736 genome
(sites not upstream of DUT) to confirm they are constitutively methylated.
"""

import os
import pysam

PROJECT_ROOT = "/data1/xavierj/carlos/bsi_prediction"
BAM_PATH = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase1/bams/1179I/1179I_efaecium.bam")
CONTIG = "s1.ctg000002c"

# DUT upstream sites (0-based)
POS_FWD_0  = 861039   # + strand A in GACGGTTGGTA
POS_REV_0  = 861106   # - strand A (ref T on + strand) in TACCTGATGTC

# Control sites: 3 other GACNNNNNGTA sites elsewhere in the genome
# We'll pick sites with high aggregate frac_mod from bedMethyl.
# From the motif distribution, we'll use a few well-covered sites
# far from DUT (we'll identify them from the BAM directly using pysam motif scan).
# For now, define by 0-based position (+ strand A in GACNNNNNGTA):
# These will be identified dynamically below using the FASTA.
MAPQ_MIN = 20


# ── Reuse parse_mm_ml_A_probs from perread_methylation_dut.py ─────────────────

def parse_mm_ml_A_probs(seq, mm_str, ml_vals):
    """Parse A+a and T-a MM/ML tags. Returns {read_pos_0based: probability}."""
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
        if header not in ('A+a', 'A+a.', 'T-a', 'T-a.'):
            ml_idx += len(parts) - 1
            continue
        base_char = header[0]
        skip_counts = [int(x) for x in parts[1:] if x.strip() != '']
        base_idx = [i for i, ch in enumerate(seq) if ch.upper() == base_char]
        current = -1
        base_positions = []
        for skip in skip_counts:
            current += skip + 1
            if current < len(base_idx):
                base_positions.append(base_idx[current])
        for bp in base_positions:
            if ml_idx < len(ml_vals):
                probs[bp] = ml_vals[ml_idx] / 255.0
                ml_idx += 1
    return probs


def get_mod_prob(read, ref_pos_0, expected_base):
    """
    Get the m6A probability for a specific 0-based reference position in a read.
    Returns float probability, or None if position not covered / wrong base.
    """
    ref_positions = read.get_reference_positions(full_length=True)
    if ref_pos_0 not in ref_positions:
        return None
    read_pos = ref_positions.index(ref_pos_0)
    seq = read.query_sequence
    if seq is None or read_pos >= len(seq):
        return None
    if seq[read_pos].upper() != expected_base:
        return None

    mm_str = None
    ml_vals = []
    for tag in ('MM', 'Mm'):
        if read.has_tag(tag):
            mm_str = read.get_tag(tag)
            break
    for tag in ('ML', 'Ml'):
        if read.has_tag(tag):
            ml_vals = list(read.get_tag(tag))
            break
    if mm_str is None:
        return None

    mod_probs = parse_mm_ml_A_probs(seq, mm_str, ml_vals)
    return mod_probs.get(read_pos, 0.0)


def classify(prob, threshold=0.5):
    """Classify a probability as methylated (True) or unmethylated (False)."""
    return prob >= threshold


# ── Co-occurrence analysis ────────────────────────────────────────────────────

def cooccurrence_analysis(bam_path, contig, pos1_0, pos2_0,
                          strand1, strand2, label="DUT sites"):
    """
    Find forward reads spanning both positions, record methylation at each.
    """
    exp1 = 'A' if strand1 == '+' else 'T'
    exp2 = 'A' if strand2 == '+' else 'T'

    both_meth   = 0   # both methylated
    only1       = 0   # pos1 methylated, pos2 not
    only2       = 0   # pos1 unmethylated, pos2 methylated
    neither     = 0   # both unmethylated
    incomplete  = 0   # read covers only one position

    # Fetch reads spanning the leftmost position; filter for those also covering right
    left  = min(pos1_0, pos2_0)
    right = max(pos1_0, pos2_0)

    bam = pysam.AlignmentFile(bam_path, 'rb')
    for read in bam.fetch(contig, left, right + 1):
        if read.is_reverse or read.is_supplementary or read.is_secondary:
            continue
        if read.mapping_quality < MAPQ_MIN:
            continue

        p1 = get_mod_prob(read, pos1_0, exp1)
        p2 = get_mod_prob(read, pos2_0, exp2)

        if p1 is None or p2 is None:
            incomplete += 1
            continue

        m1 = classify(p1)
        m2 = classify(p2)

        if m1 and m2:
            both_meth += 1
        elif m1 and not m2:
            only1 += 1
        elif not m1 and m2:
            only2 += 1
        else:
            neither += 1

    bam.close()

    n = both_meth + only1 + only2 + neither
    print(f"\n{'='*65}")
    print(f"Co-occurrence analysis: {label}")
    print(f"  Pos1 (0-based {pos1_0}, strand {strand1}), Pos2 (0-based {pos2_0}, strand {strand2})")
    print(f"  Reads spanning BOTH positions (mapq≥{MAPQ_MIN}): {n}")
    print(f"  Reads covering only one position (skipped): {incomplete}")
    if n == 0:
        print("  No spanning reads found.")
        return

    print(f"\n  Co-occurrence table:")
    print(f"    Both methylated:              {both_meth:5d}  ({100*both_meth/n:.1f}%)")
    print(f"    Pos1 only methylated:         {only1:5d}  ({100*only1/n:.1f}%)")
    print(f"    Pos2 only methylated:         {only2:5d}  ({100*only2/n:.1f}%)")
    print(f"    Neither methylated:           {neither:5d}  ({100*neither/n:.1f}%)")

    # Compare with independence expectation
    frac1 = (both_meth + only1) / n
    frac2 = (both_meth + only2) / n
    exp_both = frac1 * frac2 * n
    exp_only1 = frac1 * (1 - frac2) * n
    exp_only2 = (1 - frac1) * frac2 * n
    exp_neither = (1 - frac1) * (1 - frac2) * n

    print(f"\n  Expected under independence (pos1={frac1:.2f}, pos2={frac2:.2f}):")
    print(f"    Both methylated:              {exp_both:6.1f}  ({100*frac1*frac2:.1f}%)")
    print(f"    Pos1 only:                    {exp_only1:6.1f}  ({100*frac1*(1-frac2):.1f}%)")
    print(f"    Pos2 only:                    {exp_only2:6.1f}  ({100*(1-frac1)*frac2:.1f}%)")
    print(f"    Neither:                      {exp_neither:6.1f}  ({100*(1-frac1)*(1-frac2):.1f}%)")

    # Concordance ratio: observed both / expected both
    if exp_both > 0:
        concordance = both_meth / exp_both
        print(f"\n  Concordance ratio (obs_both / exp_both): {concordance:.2f}x")
        if concordance > 1.5:
            print("  → CORRELATED: sites tend to switch TOGETHER")
        elif concordance < 0.7:
            print("  → ANTI-CORRELATED")
        else:
            print("  → INDEPENDENT: sites switch independently")


# ── Control site per-read analysis ────────────────────────────────────────────

def perread_at_pos(bam_path, contig, ref_pos_0, strand, label):
    """Quick per-read summary at a single control position."""
    exp_base = 'A' if strand == '+' else 'T'
    probs = []
    bam = pysam.AlignmentFile(bam_path, 'rb')
    for read in bam.fetch(contig, ref_pos_0, ref_pos_0 + 1):
        if read.is_reverse or read.is_supplementary or read.is_secondary:
            continue
        if read.mapping_quality < MAPQ_MIN:
            continue
        p = get_mod_prob(read, ref_pos_0, exp_base)
        if p is not None:
            probs.append(p)
    bam.close()

    if not probs:
        print(f"  {label}: NO READS")
        return

    n     = len(probs)
    low   = sum(1 for p in probs if p < 0.1)
    mid   = sum(1 for p in probs if 0.1 <= p <= 0.9)
    high  = sum(1 for p in probs if p > 0.9)
    mean  = sum(probs) / n

    print(f"  {label} (pos {ref_pos_0}, strand {strand}): "
          f"n={n}, <0.1:{low}({100*low/n:.0f}%), 0.1-0.9:{mid}({100*mid/n:.0f}%), "
          f">0.9:{high}({100*high/n:.0f}%), mean={mean:.3f}")


# ── Find control sites from FASTA ─────────────────────────────────────────────

def find_control_gacnnnnngta_sites(fasta_path, contig, n_sites=5,
                                    exclude_range=(860000, 862000)):
    """
    Find GACNNNNNGTA motif positions in the reference (+ strand A positions),
    excluding the DUT upstream region.
    """
    import re
    ref = pysam.FastaFile(fasta_path)
    seq = ref.fetch(contig)
    ref.close()

    sites = []
    for m in re.finditer(r'GAC.{5}GTA', seq, re.IGNORECASE):
        a_pos = m.start() + 1  # 0-based A position (pos 1 of motif)
        if not (exclude_range[0] <= a_pos <= exclude_range[1]):
            sites.append(a_pos)
        if len(sites) >= n_sites * 10:
            break

    # Pick sites from different parts of the genome (spread out)
    if len(sites) < n_sites:
        return sites
    step = len(sites) // n_sites
    return [sites[i * step] for i in range(n_sites)]


# ── Main ─────────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    fasta_path = os.path.join(PROJECT_ROOT,
        "analyses/efaecium_epigenomics/phase1/refs/patient1179_combined.fasta")

    print(f"BAM:  {BAM_PATH}")
    print(f"REF:  {fasta_path}")
    print(f"\nCo-occurrence analysis at two DUT upstream GACNNNNNGTA sites")
    print(f"(67 bp apart, opposite strands)\n")

    # ── 1. Co-occurrence at the two DUT sites ─────────────────────────────────
    cooccurrence_analysis(
        BAM_PATH, CONTIG,
        pos1_0=POS_FWD_0, pos2_0=POS_REV_0,
        strand1='+', strand2='-',
        label=f"DUT upstream: pos {POS_FWD_0}(+) vs {POS_REV_0}(-)"
    )

    # ── 2. Control sites (should be constitutively methylated) ────────────────
    print(f"\n\n{'='*65}")
    print("Control sites: per-read methylation at 5 other GACNNNNNGTA sites")
    print("(random selection, not near DUT; expect ~100% methylated)")
    ctrl_sites = find_control_gacnnnnngta_sites(fasta_path, CONTIG, n_sites=5)
    for pos0 in ctrl_sites:
        perread_at_pos(BAM_PATH, CONTIG, pos0, '+', f"ctrl pos {pos0}")
