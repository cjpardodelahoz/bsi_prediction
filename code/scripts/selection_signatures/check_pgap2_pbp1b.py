#!/usr/bin/env python3
"""Locate canonical Pbp1B proteins and test their PGAP2 group membership."""

import argparse
import csv
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

from prepare_selection_cohort import sha256


def write_table(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run(project):
    sys.path.insert(0, str(project / "code/scripts/efaecium_molecular_resistance"))
    from call_pbp1b_genotypes import POSITIONS, classify

    root = project / "analyses/selection_signatures/pgap2_default"
    output = root / "pbp1b_check"
    output.mkdir(exist_ok=True)
    if (output / "summary.json").exists():
        raise FileExistsError("Completed Pbp1B check already exists")
    hmm = project / "analyses/efaecium_molecular_resistance/hmm/pbp1b.hmm"
    reference_file = project / "analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa"
    reference = next(str(record.seq).removesuffix("*")
                     for record in SeqIO.parse(reference_file, "fasta")
                     if record.id.startswith("1179C_ST18"))
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    with (root / "cohort.tsv").open() as handle:
        cohort = list(csv.DictReader(handle, delimiter="\t"))
    membership = {}
    group_counts = Counter()
    with (root / "result/pgap2.partition.gene_content.csv").open() as handle:
        reader = csv.reader(handle)
        header = next(reader)
        for row in reader:
            for accession, cell in zip(header[1:], row[1:]):
                for gene_id in cell.split(";") if cell else []:
                    key = (accession, gene_id)
                    if key in membership:
                        raise ValueError(f"Duplicate assignment: {key}")
                    membership[key] = row[0]
                    group_counts[row[0]] += 1
    records, all_hits = [], []
    with (output / "best_hits.faa").open("w") as fasta:
        for row in cohort:
            accession = row["accession"]
            faa = Path(row["faa_path"])
            if sha256(faa) != row["faa_sha256"]:
                raise ValueError(f"Canonical FAA changed: {accession}")
            table = output / f"{accession}.tbl"
            subprocess.run(
                ["hmmsearch", "--cpu", "1", "-E", "1e-10", "--tblout", str(table),
                 str(hmm), str(faa)], check=True, stdout=subprocess.DEVNULL,
            )
            hits = []
            with table.open() as handle:
                for line in handle:
                    if not line.startswith("#"):
                        fields = line.split()
                        hits.append((float(fields[5]), float(fields[4]), fields[0]))
            hits.sort(reverse=True)
            if not hits:
                raise ValueError(f"No Pbp1B HMM hit: {accession}")
            proteins = SeqIO.to_dict(SeqIO.parse(faa, "fasta"))
            for rank, (score, evalue, protein_id) in enumerate(hits, 1):
                record = proteins[protein_id]
                gene_id = re.search(r"(?:;| )ID=([^; ]+)", record.description)[1]
                all_hits.append(dict(accession=accession, gene_id=gene_id, rank=rank,
                                     bitscore=score, evalue=evalue,
                                     group=membership.get((accession, gene_id), "excluded"),
                                     length=len(str(record.seq).removesuffix("*"))))
            score, evalue, protein_id = hits[0]
            record = proteins[protein_id]
            gene_id = re.search(r"(?:;| )ID=([^; ]+)", record.description)[1]
            sequence = str(record.seq).removesuffix("*")
            alignment = aligner.align(reference, sequence)[0]
            positions, identical, aligned = {}, 0, 0
            for (ref_start, ref_end), (seq_start, seq_end) in zip(*alignment.aligned):
                for ref_pos, seq_pos in zip(range(ref_start, ref_end), range(seq_start, seq_end)):
                    aligned += 1
                    identical += reference[ref_pos] == sequence[seq_pos]
                    if ref_pos + 1 in POSITIONS:
                        positions[ref_pos + 1] = sequence[seq_pos]
            shared = {position: aa for position, aa in positions.items()
                      if POSITIONS[position][3]}
            covered, fast, slow, label = classify(shared)
            records.append(dict(
                accession=accession, gene_id=gene_id, protein_id=protein_id,
                group=membership.get((accession, gene_id), "excluded"),
                length=len(sequence), bitscore=score, evalue=evalue,
                second_bitscore=hits[1][0] if len(hits) > 1 else "",
                score_margin=score - hits[1][0] if len(hits) > 1 else "",
                reference_coverage=aligned / len(reference),
                identity=identical / aligned, shared_positions=covered,
                frac_fast_match=fast, frac_slow_match=slow, classification=label,
                **{f"pos_{position}": positions.get(position, "") for position in POSITIONS},
            ))
            fasta.write(f">{accession} gene_id={gene_id}\n{sequence}\n")
            print(accession, gene_id, records[-1]["group"], label, flush=True)
    write_table(output / "best_hits.tsv", records)
    write_table(output / "all_hmm_hits.tsv", all_hits)
    groups = sorted({row["group"] for row in records})
    cross = Counter((row["group"], row["classification"]) for row in records)
    summary = dict(
        genomes=len(records), groups=groups,
        group_by_class=[dict(group=group, classification=label, genomes=count)
                        for (group, label), count in sorted(cross.items())],
        best_hit_counts=dict(Counter(row["group"] for row in records)),
        total_group_members={group: group_counts[group] for group in groups},
        min_reference_coverage=min(row["reference_coverage"] for row in records),
        min_identity=min(row["identity"] for row in records),
        lengths=dict(Counter(row["length"] for row in records)),
        min_shared_positions=min(row["shared_positions"] for row in records),
        min_score_margin=min((row["score_margin"] for row in records
                              if row["score_margin"] != ""), default=None),
        genomes_without_second_hit=sum(row["second_bitscore"] == "" for row in records),
        cohort_sha256=sha256(root / "cohort.tsv"), hmm_sha256=sha256(hmm),
        reference_sha256=sha256(reference_file),
    )
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    run(parser.parse_args().project)
