#!/usr/bin/env python3
"""Audit the installed PGAP2 GFF parser against canonical Prodigal proteins."""

import argparse
import csv
import json
import re
import tempfile
from importlib.metadata import version
from pathlib import Path

from Bio import SeqIO
from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq
from loguru import logger
from pgap2.utils.data_loader import gffa_parser

from prepare_selection_cohort import sha256


def read_cohort(root):
    with (root / "cohort.tsv").open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def audit(row, index, temporary):
    accession = row["accession"]
    for label in ("assembly", "gff", "faa", "fna", "complete.tsv"):
        if sha256(Path(row[f"{label}_path"])) != row[f"{label}_sha256"]:
            raise ValueError(f"Input changed after cohort freeze: {accession} {label}")
    canonical, partials = {}, {}
    for record in SeqIO.parse(row["faa_path"], "fasta"):
        match = re.search(r"(?:;| )ID=([^; ]+)", record.description)
        if match is None or match[1] in canonical:
            raise ValueError(f"Missing/duplicate Prodigal ID: {record.description}")
        canonical[match[1]] = str(record.seq).removesuffix("*")
        partial = re.search(r"(?:;| )partial=([01]{2})", record.description)
        if partial is None:
            raise ValueError(f"Missing Prodigal partial flag: {record.description}")
        partials[match[1]] = partial[1]
    if not canonical:
        raise ValueError(f"No canonical proteins: {accession}")
    good, bad, annotation, _ = gffa_parser(
        row["gff_path"], row["assembly_path"], accession, str(temporary),
        index, annot=False, retrieve=False, falen=20, gcode=11,
    )
    retained, translation_changes = {}, []
    with open(annotation) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            gene_id, protein = fields[5], fields[9]
            if gene_id in retained or gene_id not in canonical:
                raise ValueError(f"Duplicate/unknown parsed ID: {accession} {gene_id}")
            if protein != canonical[gene_id]:
                if len(protein) != len(canonical[gene_id]):
                    raise ValueError(f"Protein length mismatch: {accession} {gene_id}")
                start_partial = partials[gene_id][1 if fields[3].endswith("(-)") else 0] == "1"
                for position, (original, translated) in enumerate(zip(canonical[gene_id], protein)):
                    if original == translated:
                        continue
                    codon = fields[8][position * 3:position * 3 + 3]
                    unforced = str(Seq(codon).translate(table=11))
                    if position == 0 and start_partial and translated == "M" and original == unforced:
                        reason = "partial_start_recoded_to_M"
                    elif (original == "X" and set(codon.upper()) - set("ACGT")
                          and translated == unforced):
                        reason = "ambiguous_codon_resolved_by_pgap2"
                    else:
                        raise ValueError(
                            f"Unexplained protein translation mismatch: {accession} {gene_id} "
                            f"position {position + 1}, {codon}, {original}->{translated}"
                        )
                    translation_changes.append({
                        "accession": accession, "gene_id": gene_id,
                        "position": position + 1, "codon": codon,
                        "canonical_aa": original, "pgap2_aa": translated, "reason": reason,
                    })
            retained[gene_id] = protein

    assemblies = SeqIO.to_dict(SeqIO.parse(row["assembly_path"], "fasta"))
    rejected = []
    seen = set()
    with open(row["gff_path"]) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "CDS":
                continue
            attributes = dict(value.split("=", 1) for value in fields[8].split(";") if "=" in value)
            gene_id = attributes["ID"]
            if gene_id in seen:
                raise ValueError(f"Duplicate GFF ID: {accession} {gene_id}")
            seen.add(gene_id)
            if attributes.get("partial") != partials[gene_id]:
                raise ValueError(f"GFF/FAA partial flags disagree: {accession} {gene_id}")
            if gene_id in retained:
                continue
            sequence = assemblies[fields[0]].seq[int(fields[3]) - 1:int(fields[4])]
            if fields[6] == "-":
                sequence = sequence.reverse_complement()
            # PGAP2 discards CDSs that fail complete-CDS translation or its length cutoff.
            try:
                protein = sequence.translate(table=11, cds=True)
            except TranslationError as error:
                reason = str(error)
            else:
                if len(protein) >= 20:
                    raise ValueError(f"Unexplained PGAP2 exclusion: {accession} {gene_id}")
                reason = "protein_shorter_than_20_aa"
            rejected.append({"accession": accession, "gene_id": gene_id,
                             "partial": attributes.get("partial", ""), "reason": reason})
    if (seen != set(canonical) or len(retained) != sum(good)
            or len(rejected) != bad or not retained):
        raise ValueError(f"Parser/canonical gene coverage mismatch: {accession}")
    return {"accession": accession, "canonical": len(canonical),
            "retained": len(retained), "excluded": bad,
            "translation_changes": len(translation_changes)}, rejected, translation_changes


def run(root, task, batch_size):
    rows = read_cohort(root)
    start = (task - 1) * batch_size
    if task < 1 or start >= len(rows):
        raise ValueError("Task outside frozen cohort")
    output = root / "audit"
    output.mkdir(exist_ok=True)
    summaries, exclusions, translation_changes = [], [], []
    logger.remove()
    with tempfile.TemporaryDirectory(prefix=f"pgap2_audit_{task}_") as temporary:
        for index in range(start, min(start + batch_size, len(rows))):
            summary, rejected, changes = audit(rows[index], index, Path(temporary))
            summaries.append(summary)
            exclusions.extend(rejected)
            translation_changes.extend(changes)
            print(summary, flush=True)
    result = {"pgap2_version": version("pgap2"), "cohort_sha256": sha256(root / "cohort.tsv"),
              "audit_script_sha256": sha256(Path(__file__)),
              "genomes": summaries, "exclusions": exclusions,
              "translation_changes": translation_changes}
    path = output / f"{task}.json"
    temporary_path = path.with_suffix(".tmp")
    temporary_path.write_text(json.dumps(result, indent=2) + "\n")
    temporary_path.replace(path)


def finalize(root, batch_size):
    rows = read_cohort(root)
    expected_tasks = (len(rows) + batch_size - 1) // batch_size
    summaries, exclusions, translation_changes = [], [], []
    for task in range(1, expected_tasks + 1):
        result = json.loads((root / f"audit/{task}.json").read_text())
        if (result["pgap2_version"] != version("pgap2")
                or result["cohort_sha256"] != sha256(root / "cohort.tsv")
                or result.get("audit_script_sha256") != sha256(Path(__file__))):
            raise ValueError("Audit provenance mismatch")
        summaries.extend(result["genomes"])
        exclusions.extend(result["exclusions"])
        translation_changes.extend(result["translation_changes"])
    if [item["accession"] for item in summaries] != [row["accession"] for row in rows]:
        raise ValueError("Audit coverage does not match frozen cohort")
    for filename, records, fields in (
        ("input_audit.tsv", summaries,
         ("accession", "canonical", "retained", "excluded", "translation_changes")),
        ("excluded_genes.tsv", exclusions, ("accession", "gene_id", "partial", "reason")),
        ("translation_changes.tsv", translation_changes,
         ("accession", "gene_id", "position", "codon", "canonical_aa", "pgap2_aa", "reason")),
    ):
        with (root / filename).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(records)
    print(f"Validated {len(summaries)} genomes; "
          f"{sum(item['retained'] for item in summaries)} retained proteins; "
          f"{len(exclusions)} exclusions; {len(translation_changes)} explained residue changes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--task", type=int)
    parser.add_argument("--batch-size", type=int, default=25)
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    if args.finalize:
        finalize(args.root, args.batch_size)
    elif args.task is not None:
        run(args.root, args.task, args.batch_size)
    else:
        parser.error("Provide --task or --finalize")
