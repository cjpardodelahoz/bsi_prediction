#!/usr/bin/env python3
"""Audit provisional PGAP2 loci and extract callable canonical proteins."""

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO

from pgap2_grid import read_table
from prepare_selection_cohort import sha256

RUN = "moderate_orth0.95_hconf1.00"
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def membership_rows(path, accessions):
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        if header[1:] != accessions or len(set(accessions)) != len(accessions):
            raise ValueError("Membership columns do not match the frozen cohort")
        seen = set()
        for row in reader:
            if len(row) != len(header) or row[0] in seen:
                raise ValueError(f"Malformed or duplicate membership row: {row[0]}")
            seen.add(row[0])
            cells = [cell.split(";") if cell else [] for cell in row[1:]]
            if any(len(genes) != len(set(genes)) or "" in genes for genes in cells):
                raise ValueError(f"Invalid gene IDs in group {row[0]}")
            yield row[0], cells


def eligibility(cells):
    counts = Counter(len(cell) for cell in cells)
    n = len(cells)
    present = n - counts[0]
    multi = sum(value for copies, value in counts.items() if copies > 1)
    reasons = []
    if present < math.ceil(0.99 * n):
        reasons.append("presence_below_99_percent")
    if counts[1] < math.ceil(0.95 * n):
        reasons.append("single_copy_below_95_percent")
    if multi > math.floor(0.01 * n):
        reasons.append("multicopy_above_1_percent")
    return present, counts[1], multi, reasons


def protein_call(sequence, partial):
    sequence = sequence.removesuffix("*").upper()
    if partial != "00":
        return "partial", sequence
    if not sequence:
        return "empty", sequence
    if "*" in sequence:
        return "internal_stop", sequence
    if set(sequence) - AMINO_ACIDS:
        return "ambiguous_residues", sequence
    return "callable", sequence


def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(project):
    base = project / "analyses/selection_signatures/pgap2_default"
    grid = project / "analyses/selection_signatures/pgap2_grid"
    selected = grid / "runs" / RUN
    output = project / "analyses/selection_signatures/family_discovery_audit"
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite {output}")
    if not (selected / "complete.tsv").is_file():
        raise ValueError("Selected partition is not complete")
    cohort = read_table(base / "cohort.tsv")
    provenance = json.loads((grid / "provenance.json").read_text())
    validated = json.loads((selected / "output_validation.json").read_text())
    cohort_hash = sha256(base / "cohort.tsv")
    if (cohort_hash != provenance["cohort_sha256"]
            or cohort_hash != validated["cohort_sha256"]
            or sha256(grid / "configurations.tsv") != provenance["configurations_sha256"]):
        raise ValueError("Selected partition provenance mismatch")
    accessions = [row["accession"] for row in cohort]
    if validated["genomes"] != len(accessions):
        raise ValueError("Validated genome count does not match cohort")
    membership = selected / "result/pgap2.partition.gene_content.csv"
    audits, eligible, targets = [], {}, defaultdict(dict)
    for group, cells in membership_rows(membership, accessions):
        present, single, multi, reasons = eligibility(cells)
        audits.append(dict(group=group, genomes=len(cells), present=present,
                           single_copy=single, multicopy=multi, absent=len(cells)-present,
                           presequence_eligible=int(not reasons), reasons=";".join(reasons)))
        if not reasons:
            eligible[group] = cells
            for accession, genes in zip(accessions, cells):
                if len(genes) == 1:
                    if genes[0] in targets[accession]:
                        raise ValueError(f"Gene assigned to multiple groups: {accession} {genes[0]}")
                    targets[accession][genes[0]] = group
    if len(audits) != validated["groups"]:
        raise ValueError("Membership group count does not match validated partition")
    calls = {}
    sequences = defaultdict(Counter)
    for row in cohort:
        accession = row["accession"]
        if sha256(Path(row["faa_path"])) != row["faa_sha256"]:
            raise ValueError(f"Canonical FAA changed: {accession}")
        found = set()
        for record in SeqIO.parse(row["faa_path"], "fasta"):
            gene = re.search(r"(?:;| )ID=([^; ]+)", record.description)
            partial = re.search(r"(?:;| )partial=([01]{2})", record.description)
            if gene is None or partial is None:
                raise ValueError(f"Invalid Prodigal header: {accession} {record.description}")
            gene_id = gene[1]
            if gene_id not in targets[accession]:
                continue
            if gene_id in found:
                raise ValueError(f"Duplicate FAA gene: {accession} {gene_id}")
            found.add(gene_id)
            status, sequence = protein_call(str(record.seq), partial[1])
            group = targets[accession][gene_id]
            digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
            calls[(group, accession)] = (gene_id, status, partial[1], len(sequence), digest)
            if status == "callable":
                sequences[group][sequence] += 1
        if found != set(targets[accession]):
            raise ValueError(f"Missing canonical proteins in {accession}: {len(set(targets[accession])-found)}")
    output.mkdir()
    write_table(output / "locus_audit.tsv",
                ("group", "genomes", "present", "single_copy", "multicopy", "absent",
                 "presequence_eligible", "reasons"), audits)
    summaries = []
    with (output / "genome_calls.tsv").open("w", newline="") as handle:
        fields = ("group", "accession", "st", "gene_id", "status", "partial", "length", "protein_sha256")
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for group, cells in eligible.items():
            status_counts = Counter()
            for metadata, genes in zip(cohort, cells):
                accession = metadata["accession"]
                if len(genes) == 0:
                    values = ("", "absent_or_unassigned", "", "", "")
                elif len(genes) > 1:
                    values = (";".join(genes), "multicopy", "", "", "")
                else:
                    values = calls[(group, accession)]
                gene, status, partial, length, digest = values
                status_counts[status] += 1
                writer.writerow(dict(group=group, accession=accession, st=metadata["st"],
                                     gene_id=gene, status=status, partial=partial,
                                     length=length, protein_sha256=digest))
            callable_count = status_counts["callable"]
            summaries.append(dict(group=group, callable=callable_count,
                                  postsequence_eligible=int(callable_count >= math.ceil(0.95 * len(cohort))),
                                  unique_proteins=len(sequences[group]),
                                  status_counts=json.dumps(status_counts, sort_keys=True)))
    write_table(output / "eligible_loci.tsv",
                ("group", "callable", "postsequence_eligible", "unique_proteins", "status_counts"),
                summaries)
    with (output / "unique_proteins.faa").open("w") as handle:
        for group in sorted(sequences):
            for sequence, count in sorted(sequences[group].items()):
                digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
                handle.write(f">{group}|{digest} count={count}\n{sequence}\n")
    (output / "provenance.json").write_text(json.dumps({
        "run_id": RUN, "cohort_sha256": cohort_hash, "membership_sha256": sha256(membership),
        "script_sha256": sha256(Path(__file__)), "genomes": len(cohort),
        "groups": len(audits), "presequence_eligible": len(eligible),
        "postsequence_eligible": sum(row["postsequence_eligible"] for row in summaries),
        "ambiguous_residue_policy": "exclude any non-standard residue",
    }, indent=2) + "\n")
    (output / "complete.tsv").write_text("status\ncomplete\n")
    print(f"Audited {len(audits)} groups; {len(eligible)} eligible before protein QC")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    run(parser.parse_args().project)
