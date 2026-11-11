#!/usr/bin/env python3
"""Verify exact audited-gene coverage in PGAP2 annotations, membership, and PAV."""

import argparse
import csv
import json
import re
from itertools import zip_longest
from pathlib import Path

from prepare_selection_cohort import sha256


def validate(root):
    with (root / "cohort.tsv").open() as handle:
        cohort = list(csv.DictReader(handle, delimiter="\t"))
    expected = {}
    for row in cohort:
        for label in ("assembly", "gff", "faa", "fna", "complete.tsv"):
            if sha256(Path(row[f"{label}_path"])) != row[f"{label}_sha256"]:
                raise ValueError(f"Frozen input changed: {row['accession']} {label}")
        with open(row["faa_path"]) as handle:
            ids = []
            for line in handle:
                if line.startswith(">"):
                    match = re.search(r"(?:;| )ID=([^; ]+)", line)
                    if match is None:
                        raise ValueError("Missing canonical gene ID")
                    ids.append(match[1])
        if len(set(ids)) != len(ids):
            raise ValueError("Duplicate canonical gene IDs")
        expected[row["accession"]] = set(ids)
    with (root / "excluded_genes.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            expected[row["accession"]].remove(row["gene_id"])

    result = root / "result"
    annotated = {accession: set() for accession in expected}
    indices = set()
    with (result / "total.involved_annot.tsv").open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            index, accession, gene_id = fields[0], fields[1], fields[5]
            if accession not in expected or gene_id not in expected[accession]:
                raise ValueError(f"Unexpected output annotation: {accession} {gene_id}")
            if index in indices or gene_id in annotated[accession]:
                raise ValueError("Duplicate output annotation")
            indices.add(index)
            annotated[accession].add(gene_id)
    if annotated != expected:
        raise ValueError("Output annotation coverage differs from audited genes")
    with (result / "total.involved_prot.fa").open() as handle:
        protein_ids = [line[1:].split()[0] for line in handle if line.startswith(">")]
    if len(protein_ids) != len(indices) or set(protein_ids) != indices:
        raise ValueError("Protein FASTA and annotation indices disagree")

    observed = {accession: set() for accession in expected}
    groups = set()
    with (result / "pgap2.partition.gene_content.csv").open() as membership, \
            (result / "pgap2.partition.gene_content.pav").open() as presence:
        members = csv.reader(membership)
        pav = csv.reader(presence, delimiter="\t")
        header = next(members)
        if (header != next(pav) or len(header) != len(expected) + 1
                or set(header[1:]) != set(expected)):
            raise ValueError("Membership/PAV genomes differ from the frozen cohort")
        for member_row, pav_row in zip_longest(members, pav):
            if (member_row is None or pav_row is None
                    or len(member_row) != len(header) or len(pav_row) != len(header)
                    or member_row[0] != pav_row[0] or member_row[0] in groups):
                raise ValueError("Malformed/duplicate/misaligned partition rows")
            groups.add(member_row[0])
            for accession, cell, count in zip(header[1:], member_row[1:], pav_row[1:]):
                ids = cell.split(";") if cell else []
                if len(ids) != int(count) or len(set(ids)) != len(ids):
                    raise ValueError("PAV copy counts disagree with membership")
                if set(ids) - expected[accession] or observed[accession].intersection(ids):
                    raise ValueError(f"Unexpected or multiply assigned genes: {accession}")
                observed[accession].update(ids)
    if observed != expected or not groups:
        raise ValueError("Partition does not assign every audited gene exactly once")
    summary = {"genomes": len(expected), "genes": len(indices), "groups": len(groups),
               "cohort_sha256": sha256(root / "cohort.tsv")}
    (root / "output_validation.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    validate(parser.parse_args().root)
