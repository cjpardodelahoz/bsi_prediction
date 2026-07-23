#!/usr/bin/env python3
"""
call_pbp1b_genotypes.py

Genotype caller for the pbp1B lineage-allele survey (Phase II / Phase III of
efaecium_molecular_resistance.qmd). Reads off the amino acid at each of the
23 diagnostic positions identified in Phase I (ST18/novel-ST-type vs
ST736/ST789-type pbp1B alleles) and classifies each input genome/MAG
accordingly.

Two input modes (mutually exclusive):

  --blast-tsv   tblastn output from tblastn_pbp1b_mags.sh, with outfmt:
                "6 qseqid sseqid pident length qstart qend sstart send
                 evalue bitscore qcovhsp qlen slen sseq qseq"
                sseqid headers are expected as "{MAG_NAME}::{contig_id}".
                Best hit (max bitscore) per MAG is used; genotypes are read
                directly from the already-aligned sseq/qseq HSP strings.

  --faa         A multi-FASTA of full-length pbp1B protein sequences (one
                per genome, e.g. the public genome collection extracted with
                extract_gene_aa.py). Each sequence is pairwise-aligned to the
                1179C_ST18 reference (same aligner settings as
                analyze_pbp1b_mismatches.py: global, BLOSUM62,
                open_gap_score=-10, extend_gap_score=-0.5) to read off
                genotypes.

Output: one row per genome/MAG with the AA at each of the 23 positions, the
number of the 21 "shared" positions covered, the fraction matching each of
the two known consensus alleles (frac_fast_match, frac_slow_match), and a
classification:
  fast_type | slow_type | intermediate | insufficient_coverage

Classification uses two independent match fractions (vs. the fast-type
ST18/novel-ST consensus and vs. the slow-type ST736/ST789 consensus) rather
than a single fraction and its complement, so that a genome carrying a
genuinely different (third-state) residue at a diagnostic position isn't
silently counted as evidence for the other allele. A genome is called
fast_type/slow_type only if it matches that allele's consensus at >=80% of
its covered shared positions; otherwise it's intermediate.

Usage:
  python3 call_pbp1b_genotypes.py --blast-tsv pbp1b_mag_tblastn.tsv --out mag_pbp1b_genotypes.tsv
  python3 call_pbp1b_genotypes.py --faa pbp1B.faa --out public_pbp1b_genotypes.tsv
"""

import argparse
import csv
from collections import defaultdict

REFERENCE_FAA = "analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa"
REFERENCE_ID = "1179C_ST18"

# 23 diagnostic positions from Phase I (1-based, relative to 1179C_ST18 pbp1B).
# Values: (ST18_novelST, ST736, ST789). "shared" positions (21) have a
# genuinely distinct ST18/novel-ST allele vs. both ST736 and ST789; the two
# private positions (189, 218) are near-invariant except in one patient pair.
#
# NOTE: the ST736 values below were corrected (18 of 21 shared positions) from
# an earlier stale, non-gap-aware readout — 1179C_ST736 carries a genuine
# 92-residue insertion relative to 1179C_ST18 (873 vs. 781 aa), so absolute
# position lookups without re-aligning around that insertion pulled the wrong
# residue. Re-derived via proper global BLOSUM62 alignment, cross-checked
# against analyze_pbp1b_mismatches.py's pbp1b_mismatch_detail.tsv output (both
# agree). This is a display/documentation-only correction: `classify()` below
# never reads POSITIONS[p][1] or [2], only the reference allele [0] and the
# shared flag [3], so this correction does not change any classification
# results already computed for the MAG/public-genome surveys.
#
# NOTE 2: position 218's row was also wrong, in a different way. ST18 and
# novel-ST are colinear everywhere EXCEPT at this one position, where ST18 =
# ST736 = ST789 = "R" and only novel-ST itself carries "K" (confirmed via
# pbp1b_mismatch_detail.tsv's "NovelST vs ST789" pair: ref_aa=K, alt_aa=R, and
# via direct realignment). The private divergence at 218 is therefore in
# novel-ST (the patient-1044 fast strain), NOT in ST789 as the previous row
# ("A","A","R") implied. Below, ref/st736/st789 are all set to "R" (the value
# shared by ST18/ST736/ST789); novel-ST's private "K" isn't representable in
# this 4-column schema and is documented here instead. shared=False is
# unaffected either way (still excluded from SHARED_POSITIONS/classify()).
POSITIONS = {
    41:  ("M", "L", "L", True),
    68:  ("A", "E", "E", True),
    177: ("I", "V", "V", True),
    185: ("Y", "H", "H", True),
    189: ("D", "N", "D", False),   # 1179-only (ST736 private divergence)
    193: ("A", "T", "T", True),
    218: ("R", "R", "R", False),   # 1044-only (novel-ST private divergence: novel-ST=K, others=R)
    341: ("D", "E", "E", True),
    366: ("V", "I", "I", True),
    372: ("N", "T", "T", True),
    446: ("I", "V", "V", True),
    463: ("E", "K", "K", True),
    604: ("A", "E", "E", True),
    613: ("A", "V", "V", True),
    623: ("K", "N", "N", True),
    665: ("K", "Q", "Q", True),
    685: ("K", "N", "N", True),
    687: ("D", "E", "E", True),
    696: ("E", "D", "D", True),
    714: ("P", "A", "A", True),
    771: ("Q", "P", "P", True),
    772: ("A", "E", "E", True),
    778: ("E", "D", "D", True),
}
SHARED_POSITIONS = sorted(p for p, v in POSITIONS.items() if v[3])
ALL_POSITIONS = sorted(POSITIONS.keys())

MIN_SHARED_COVERAGE = 11  # >=11 of 21 shared positions must be covered to classify
FAST_SLOW_THRESHOLD = 0.8  # >=80% match to a single allele's consensus -> that type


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


def classify(genotype_at_shared):
    """genotype_at_shared: dict pos -> aa (only covered shared positions).

    Computes two independent match fractions -- one against the fast-type
    (ST18/novel-ST) consensus (POSITIONS[p][0]), one against the slow-type
    (ST736/ST789) consensus (POSITIONS[p][1], identical to [2] at every
    corrected shared position) -- so that frac_fast + frac_slow <= 1, with
    equality only when every covered position matches one of the two known
    consensus alleles. This correctly falls through to `intermediate` for a
    genome carrying a third, unrelated residue at a diagnostic position,
    rather than counting a non-fast match as automatic evidence of slow-type.
    """
    covered = len(genotype_at_shared)
    if covered < MIN_SHARED_COVERAGE:
        return covered, None, None, "insufficient_coverage"
    n_fast = sum(1 for p, aa in genotype_at_shared.items() if aa == POSITIONS[p][0])
    n_slow = sum(1 for p, aa in genotype_at_shared.items() if aa == POSITIONS[p][1])
    frac_fast = n_fast / covered
    frac_slow = n_slow / covered
    if frac_fast >= FAST_SLOW_THRESHOLD:
        label = "fast_type"
    elif frac_slow >= FAST_SLOW_THRESHOLD:
        label = "slow_type"
    else:
        label = "intermediate"
    return covered, frac_fast, frac_slow, label


def call_from_blast_tsv(path):
    """Group tblastn hits by MAG name (sseqid prefix before '::'), keep best
    hit per MAG by bitscore, and read genotypes directly from the aligned
    sseq/qseq HSP strings."""
    cols = [
        "qseqid", "sseqid", "pident", "length", "qstart", "qend",
        "sstart", "send", "evalue", "bitscore", "qcovhsp", "qlen", "slen",
        "sseq", "qseq",
    ]
    best_by_mag = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, fieldnames=cols, delimiter="\t")
        for row in reader:
            sseqid = row["sseqid"]
            mag = sseqid.split("::", 1)[0]
            bitscore = float(row["bitscore"])
            if mag not in best_by_mag or bitscore > float(best_by_mag[mag]["bitscore"]):
                best_by_mag[mag] = row

    results = []
    for mag, row in best_by_mag.items():
        qstart = int(row["qstart"])
        qseq = row["qseq"]  # reference (query) alignment string, may contain '-'
        sseq = row["sseq"]  # subject alignment string (translated AA), may contain '-'
        pident = float(row["pident"])
        qcovhsp = float(row["qcovhsp"])
        partial = pident < 90.0 or qcovhsp < 90.0

        pos_to_aa = {}
        ref_pos = qstart - 1  # will be incremented to 1-based on first non-gap query char
        for qc, sc in zip(qseq, sseq):
            if qc != "-":
                ref_pos += 1
                if ref_pos in POSITIONS and sc != "-":
                    pos_to_aa[ref_pos] = sc
            # if qc == '-', subject insertion relative to query: does not
            # consume a reference position, skip.

        shared_geno = {p: a for p, a in pos_to_aa.items() if POSITIONS[p][3]}
        covered, frac_fast, frac_slow, label = classify(shared_geno)

        results.append({
            "genome_id": mag,
            "source": "mag",
            "hit_pident": f"{pident:.2f}",
            "hit_qcovhsp": f"{qcovhsp:.2f}",
            "partial_hit": str(partial),
            "n_shared_positions_covered": covered,
            "frac_fast_match": "" if frac_fast is None else f"{frac_fast:.3f}",
            "frac_slow_match": "" if frac_slow is None else f"{frac_slow:.3f}",
            "classification": label,
            **{f"pos_{p}": pos_to_aa.get(p, "") for p in ALL_POSITIONS},
        })
    return results


def call_from_faa(path):
    """Pairwise-align each full-length protein to the 1179C_ST18 reference
    (same aligner settings as analyze_pbp1b_mismatches.py) and read off
    genotypes."""
    from Bio import Align

    ref_seqs = read_fasta(REFERENCE_FAA)
    # Reference headers in pbp1b.faa look like "1179C_ST18__EFM005_01282__chromosome ..."
    ref_seq = None
    for hid, seq in ref_seqs.items():
        if hid.startswith(REFERENCE_ID):
            ref_seq = seq
            break
    if ref_seq is None:
        raise SystemExit(f"Reference sequence {REFERENCE_ID} not found in {REFERENCE_FAA}")

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    def aligned_strings(aln, qseq, sseq):
        path_ = aln.path
        t_aln, q_aln = [], []
        for k in range(len(path_) - 1):
            ti0, qi0 = path_[k]
            ti1, qi1 = path_[k + 1]
            dt, dq = ti1 - ti0, qi1 - qi0
            if dt > 0 and dq > 0:
                t_aln.extend(list(qseq[ti0:ti1]))
                q_aln.extend(list(sseq[qi0:qi1]))
            elif dt > 0:
                t_aln.extend(list(qseq[ti0:ti1]))
                q_aln.extend(["-"] * dt)
            elif dq > 0:
                t_aln.extend(["-"] * dq)
                q_aln.extend(list(sseq[qi0:qi1]))
        return "".join(t_aln), "".join(q_aln)

    query_seqs = read_fasta(path)
    results = []
    for genome_id, seq in query_seqs.items():
        aln = aligner.align(ref_seq, seq)[0]
        ra, sa = aligned_strings(aln, ref_seq, seq)

        pos_to_aa = {}
        ref_pos = 0
        n_mismatch_total = 0
        n_aligned_total = 0
        for r_aa, s_aa in zip(ra, sa):
            if r_aa != "-":
                ref_pos += 1
            if r_aa == "-" or s_aa == "-":
                continue
            n_aligned_total += 1
            if r_aa != s_aa:
                n_mismatch_total += 1
            if ref_pos in POSITIONS:
                pos_to_aa[ref_pos] = s_aa

        pident = 100.0 * (1 - n_mismatch_total / n_aligned_total) if n_aligned_total else 0.0
        qcov = 100.0 * n_aligned_total / len(ref_seq)
        partial = pident < 90.0 or qcov < 90.0

        shared_geno = {p: a for p, a in pos_to_aa.items() if POSITIONS[p][3]}
        covered, frac_fast, frac_slow, label = classify(shared_geno)

        results.append({
            "genome_id": genome_id,
            "source": "public",
            "hit_pident": f"{pident:.2f}",
            "hit_qcovhsp": f"{qcov:.2f}",
            "partial_hit": str(partial),
            "n_shared_positions_covered": covered,
            "frac_fast_match": "" if frac_fast is None else f"{frac_fast:.3f}",
            "frac_slow_match": "" if frac_slow is None else f"{frac_slow:.3f}",
            "classification": label,
            **{f"pos_{p}": pos_to_aa.get(p, "") for p in ALL_POSITIONS},
        })
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--blast-tsv", help="tblastn output TSV from tblastn_pbp1b_mags.sh")
    mode.add_argument("--faa", help="Multi-FASTA of full-length pbp1B protein sequences")
    ap.add_argument("--out", required=True, help="Output TSV path")
    args = ap.parse_args()

    if args.blast_tsv:
        results = call_from_blast_tsv(args.blast_tsv)
    else:
        results = call_from_faa(args.faa)

    fieldnames = [
        "genome_id", "source", "hit_pident", "hit_qcovhsp", "partial_hit",
        "n_shared_positions_covered", "frac_fast_match", "frac_slow_match", "classification",
    ] + [f"pos_{p}" for p in ALL_POSITIONS]

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(results)

    n = len(results)
    counts = defaultdict(int)
    for r in results:
        counts[r["classification"]] += 1
    print(f"Wrote {n} genotype calls to {args.out}")
    for label, c in sorted(counts.items()):
        print(f"  {label}: {c}")


if __name__ == "__main__":
    main()
