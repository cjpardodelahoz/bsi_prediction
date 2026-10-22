#!/usr/bin/env python3
"""Compute pairwise alignment-aware Pbp1B identity for the four patient strains.

Identity is calculated over alignment columns where both sequences have a
residue; gap columns are reported separately so the ST736 N-terminal extension
does not artificially depress amino-acid identity across the shared protein.
"""

import argparse
import csv
from itertools import combinations_with_replacement
from pathlib import Path

from Bio import Align, SeqIO

PROJECT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_FASTA = PROJECT_ROOT / "analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa"
DEFAULT_OUT = PROJECT_ROOT / "analyses/efaecium_molecular_resistance/four_strain_heatmap/pbp1b_pairwise_identity.tsv"
STRAINS = {
    "1179C_ST18": "Patient 1179 — ST18 (fast)",
    "1044E_novelST": "Patient 1044 — novel ST (fast)",
    "1179C_ST736": "Patient 1179 — ST736 (slow)",
    "1044N_ST789": "Patient 1044 — ST789 (slow)",
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()

    records = {record.id.split("__", 1)[0]: str(record.seq) for record in SeqIO.parse(args.fasta, "fasta")}
    missing = set(STRAINS) - records.keys()
    if missing:
        raise SystemExit(f"Missing required FASTA records: {', '.join(sorted(missing))}")

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    rows = []
    for strain_a, strain_b in combinations_with_replacement(STRAINS, 2):
        seq_a, seq_b = records[strain_a], records[strain_b]
        alignment = aligner.align(seq_a, seq_b)[0]
        aligned_a, aligned_b = [], []
        for (a0, b0), (a1, b1) in zip(alignment.path, alignment.path[1:]):
            da, db = a1 - a0, b1 - b0
            if da and db:
                aligned_a.extend(seq_a[a0:a1])
                aligned_b.extend(seq_b[b0:b1])
            elif da:
                aligned_a.extend(seq_a[a0:a1])
                aligned_b.extend("-" * da)
            elif db:
                aligned_a.extend("-" * db)
                aligned_b.extend(seq_b[b0:b1])

        residue_pairs = [(a, b) for a, b in zip(aligned_a, aligned_b) if a != "-" and b != "-"]
        identical = sum(a == b for a, b in residue_pairs)
        substitutions = len(residue_pairs) - identical
        gap_columns = sum(a == "-" or b == "-" for a, b in zip(aligned_a, aligned_b))
        identity = 100 * identical / len(residue_pairs)
        rows.append({
            "strain_a": strain_a,
            "strain_a_label": STRAINS[strain_a],
            "strain_b": strain_b,
            "strain_b_label": STRAINS[strain_b],
            "identity_pct": f"{identity:.4f}",
            "identical_residue_pairs": identical,
            "aligned_residue_pairs": len(residue_pairs),
            "amino_acid_substitutions": substitutions,
            "gap_columns": gap_columns,
            "length_a": len(seq_a),
            "length_b": len(seq_b),
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} pairwise comparisons to {args.out}")
    for row in rows:
        print(
            f"{row['strain_a']} vs {row['strain_b']}: "
            f"{row['identity_pct']}% identity over {row['aligned_residue_pairs']} residue pairs; "
            f"{row['amino_acid_substitutions']} substitutions, {row['gap_columns']} gap columns"
        )


if __name__ == "__main__":
    main()
