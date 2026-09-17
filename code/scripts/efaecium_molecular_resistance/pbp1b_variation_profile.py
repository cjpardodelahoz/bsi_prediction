#!/usr/bin/env python3
"""
pbp1b_variation_profile.py

Full-length, per-residue pbp1B amino acid variation profile across the public
E. faecium genome collection (Phase IV of efaecium_molecular_resistance.qmd).
Tests whether deviation from the 1179C_ST18 ("fast"-type) reference is
concentrated at the 23 diagnostic positions identified in Phase I (i.e. a
clean, biallelic fast/slow lineage-allele pattern) or is more broadly
distributed across the protein.

Unlike call_pbp1b_genotypes.py (which only records the amino acid at the 23
diagnostic positions), this script tallies match/mismatch at EVERY reference
position, using the identical pairwise-alignment procedure (global, BLOSUM62,
open_gap_score=-10, extend_gap_score=-0.5) so per-position numbers are
directly comparable to the classifier's diagnostic-position calls.

Two filters are applied before tallying, to avoid inflating position-level
mismatch frequencies with noise unrelated to true allelic variation:

  1. Species filter: genome must be called "Enterococcus faecium" in
     document/tables/efaecium_public_genome_manifest.csv (`species` column).
     Excludes the 176 non-E. faecium genomes documented in Phase IV's
     "species composition caveat" (contaminating Grieshop/Behr isolates,
     which would otherwise look like extreme, genome-wide "variation").
  2. Quality filter: genome's pbp1B hit must be full-length/high-identity
     (partial_hit == False in public_pbp1b_genotypes.tsv, i.e. hit_pident
     >= 90 and hit_qcovhsp >= 90). Excludes fragmented/truncated ORF calls
     that would otherwise look like spurious "variation" at whatever
     positions they happen to cover.

At each reference position, n_covered only counts genomes whose alignment has
a non-gap residue on both sides at that column, so the per-position
denominator is dynamic and correctly handles indels (in particular the
~92-residue slow-type insertion) without any fixed-length assumption or
off-by-one risk. The most common non-reference (alternate) residue at each
position is also tracked, along with the fraction of that position's
mismatches it accounts for, to distinguish a clean two-state (biallelic)
substitution from scattered/multi-state noise.

Output columns: pos, ref_aa, n_covered, n_mismatch, frac_mismatch,
top_alt_aa, top_alt_frac, is_diagnostic, diagnostic_shared

Usage:
  python3 pbp1b_variation_profile.py \\
      --faa analyses/efaecium_molecular_resistance/public_survey/pbp1B.faa \\
      --genotypes analyses/efaecium_molecular_resistance/public_survey/public_pbp1b_genotypes.tsv \\
      --manifest document/tables/efaecium_public_genome_manifest.csv \\
      --out analyses/efaecium_molecular_resistance/public_survey/pbp1b_variation_profile.tsv
"""

import argparse
import csv
from collections import Counter

REFERENCE_FAA = "analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa"
REFERENCE_ID = "1179C_ST18"

# Same 23 diagnostic positions as call_pbp1b_genotypes.py's POSITIONS dict
# (kept in sync manually; see that script's header for full provenance
# notes on the two patient-private positions, 189 and 218).
DIAGNOSTIC_SHARED = {
    41: True, 68: True, 177: True, 185: True, 189: False, 193: True,
    218: False, 341: True, 366: True, 372: True, 446: True, 463: True,
    604: True, 613: True, 623: True, 665: True, 685: True, 687: True,
    696: True, 714: True, 771: True, 772: True, 778: True,
}


def read_fasta(path):
    seqs = {}
    header = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    seqs[header] = "".join(chunks)
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        seqs[header] = "".join(chunks)
    return seqs


def load_accepted_genome_ids(genotypes_tsv, manifest_csv):
    """Genomes must be (a) confirmed E. faecium by the manifest's `species`
    column and (b) have a non-partial (full-length, high-identity) pbp1B hit
    per public_pbp1b_genotypes.tsv."""
    species = {}
    with open(manifest_csv) as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            species[row["accession"]] = row["species"]

    accepted = set()
    n_not_efm = 0
    n_partial = 0
    with open(genotypes_tsv) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            gid = row["genome_id"]
            if species.get(gid) != "Enterococcus faecium":
                n_not_efm += 1
                continue
            if row["partial_hit"] != "False":
                n_partial += 1
                continue
            accepted.add(gid)
    print(f"[info] excluded {n_not_efm} non-E. faecium genomes, "
          f"{n_partial} additional partial/low-quality hits")
    return accepted


def aligned_strings(aln, tseq, qseq):
    """Reconstruct full-length gapped alignment strings from a Biopython
    Alignment object's coordinate path (same logic as
    call_pbp1b_genotypes.py's call_from_faa)."""
    path_ = aln.path
    t_aln, q_aln = [], []
    for k in range(len(path_) - 1):
        ti0, qi0 = path_[k]
        ti1, qi1 = path_[k + 1]
        dt, dq = ti1 - ti0, qi1 - qi0
        if dt > 0 and dq > 0:
            t_aln.extend(list(tseq[ti0:ti1]))
            q_aln.extend(list(qseq[qi0:qi1]))
        elif dt > 0:
            t_aln.extend(list(tseq[ti0:ti1]))
            q_aln.extend(["-"] * dt)
        elif dq > 0:
            t_aln.extend(["-"] * dq)
            q_aln.extend(list(qseq[qi0:qi1]))
    return "".join(t_aln), "".join(q_aln)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--faa", required=True, help="Multi-FASTA of full-length pbp1B protein sequences")
    ap.add_argument("--genotypes", required=True, help="public_pbp1b_genotypes.tsv (for partial_hit filter)")
    ap.add_argument("--manifest", required=True, help="efaecium_public_genome_manifest.csv (for species filter)")
    ap.add_argument("--out", required=True, help="Output TSV path")
    args = ap.parse_args()

    from Bio import Align

    ref_seqs = read_fasta(REFERENCE_FAA)
    ref_seq = None
    for hid, seq in ref_seqs.items():
        if hid.startswith(REFERENCE_ID):
            ref_seq = seq
            break
    if ref_seq is None:
        raise SystemExit(f"Reference sequence {REFERENCE_ID} not found in {REFERENCE_FAA}")
    ref_len = len(ref_seq)

    accepted_ids = load_accepted_genome_ids(args.genotypes, args.manifest)
    print(f"[info] {len(accepted_ids)} genomes pass species + quality filters")

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    n_covered = [0] * (ref_len + 1)     # 1-based; index 0 unused
    n_mismatch = [0] * (ref_len + 1)
    alt_counts = [None] * (ref_len + 1)  # Counter of alternate residues, per position

    query_seqs = read_fasta(args.faa)
    n_used = 0
    n_missing = 0
    for genome_id in accepted_ids:
        seq = query_seqs.get(genome_id)
        if seq is None:
            n_missing += 1
            continue
        n_used += 1
        aln = aligner.align(ref_seq, seq)[0]
        ra, sa = aligned_strings(aln, ref_seq, seq)

        ref_pos = 0
        for r_aa, s_aa in zip(ra, sa):
            if r_aa != "-":
                ref_pos += 1
            if r_aa == "-" or s_aa == "-":
                continue
            n_covered[ref_pos] += 1
            if s_aa != r_aa:
                n_mismatch[ref_pos] += 1
                if alt_counts[ref_pos] is None:
                    alt_counts[ref_pos] = Counter()
                alt_counts[ref_pos][s_aa] += 1

    if n_missing:
        print(f"[warn] {n_missing} accepted genome IDs not found in {args.faa}")
    print(f"[info] aligned {n_used} genomes against {REFERENCE_ID} ({ref_len} aa)")

    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow([
            "pos", "ref_aa", "n_covered", "n_mismatch", "frac_mismatch",
            "top_alt_aa", "top_alt_frac", "is_diagnostic", "diagnostic_shared",
        ])
        for pos in range(1, ref_len + 1):
            ref_aa = ref_seq[pos - 1]
            cov = n_covered[pos]
            mis = n_mismatch[pos]
            frac = (mis / cov) if cov else 0.0
            counter = alt_counts[pos]
            if counter:
                top_alt_aa, top_alt_n = counter.most_common(1)[0]
                top_alt_frac = f"{top_alt_n / mis:.3f}"
            else:
                top_alt_aa, top_alt_frac = "", ""
            is_diag = pos in DIAGNOSTIC_SHARED
            diag_shared = DIAGNOSTIC_SHARED.get(pos, "")
            writer.writerow([
                pos, ref_aa, cov, mis, f"{frac:.5f}",
                top_alt_aa, top_alt_frac, is_diag, diag_shared,
            ])

    print(f"Wrote per-position variation profile ({ref_len} positions) to {args.out}")


if __name__ == "__main__":
    main()
