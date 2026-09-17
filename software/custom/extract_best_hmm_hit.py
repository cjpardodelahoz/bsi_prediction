#!/usr/bin/env python3
"""
extract_best_hmm_hit.py

Generic reusable wrapper that complements hmmer_detect.sh: given (1) an
e-values TSV produced by hmmer_detect.sh (rows = sequence IDs, one column per
HMM profile searched) and (2) the same multi-FASTA of candidate sequences
that was searched, pick the single best (lowest e-value) hit per "genome"
group and extract its FULL sequence into a combined output FASTA (one entry
per genome).

Designed for the common pattern: many genomes' worth of candidate sequences
(e.g. Prodigal-called ORFs) are concatenated into one FASTA with headers of
the form "{genome_id}::{candidate_id}" (same convention already used
elsewhere in this project for combined BLAST databases), searched ONCE
against an HMM profile with hmmer_detect.sh, and then the winning ORF per
genome is pulled out here. Using the HMM only to *identify* which candidate
is the gene of interest (rather than to delineate its boundaries) means the
extracted sequence is the candidate's full predicted sequence exactly as
called upstream (e.g. by Prodigal) -- including any insertions/indels -- not
just the HMM's own aligned envelope.

Usage:
  python3 extract_best_hmm_hit.py \
      --evalues mag_orf_evalues.tsv \
      --candidates all_orfs.faa \
      --hmm-column pbp1b \
      --out pbp1B.faa \
      [--delimiter "::"] [--max-evalue 1e-10]

Output FASTA headers are the bare genome_id (text before the first
delimiter occurrence). Genomes with no hit at or below --max-evalue are
skipped and reported to stderr.
"""

import argparse
import csv
import sys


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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--evalues", required=True, help="E-values TSV from hmmer_detect.sh")
    ap.add_argument("--candidates", required=True, help="Multi-FASTA of candidate sequences that was searched")
    ap.add_argument("--hmm-column", required=True, help="Column name (HMM basename) to use from the e-values TSV")
    ap.add_argument("--out", required=True, help="Output FASTA path (one entry per genome)")
    ap.add_argument("--delimiter", default="::", help="Genome/candidate ID delimiter (default '::')")
    ap.add_argument("--max-evalue", type=float, default=1e-10, help="Max e-value to accept as a real hit (default 1e-10)")
    args = ap.parse_args()

    best_by_genome = {}  # genome_id -> (evalue, candidate_id)
    with open(args.evalues) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if args.hmm_column not in reader.fieldnames:
            raise SystemExit(f"Column '{args.hmm_column}' not found in {args.evalues} (columns: {reader.fieldnames})")
        for row in reader:
            seq_id = row["sequence"]
            evalue = float(row[args.hmm_column])
            if evalue > args.max_evalue:
                continue
            genome_id = seq_id.split(args.delimiter, 1)[0]
            if genome_id not in best_by_genome or evalue < best_by_genome[genome_id][0]:
                best_by_genome[genome_id] = (evalue, seq_id)

    candidates = read_fasta(args.candidates)

    n_written = 0
    n_missing_seq = 0
    with open(args.out, "w") as out_fh:
        for genome_id, (evalue, seq_id) in sorted(best_by_genome.items()):
            seq = candidates.get(seq_id)
            if seq is None:
                n_missing_seq += 1
                print(f"[WARN] best hit '{seq_id}' for genome '{genome_id}' not found in {args.candidates}", file=sys.stderr)
                continue
            out_fh.write(f">{genome_id}\n{seq}\n")
            n_written += 1

    n_all_genomes = len({sid.split(args.delimiter, 1)[0] for sid in read_evalue_ids(args.evalues)})
    n_no_hit = n_all_genomes - len(best_by_genome)
    print(f"Wrote {n_written} sequences to {args.out}")
    print(f"Genomes searched: {n_all_genomes}; no hit <= {args.max_evalue}: {n_no_hit}; missing from candidates FASTA: {n_missing_seq}")


def read_evalue_ids(path):
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            yield row["sequence"]


if __name__ == "__main__":
    main()
