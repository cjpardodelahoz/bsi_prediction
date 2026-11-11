#!/usr/bin/env python3
"""Freeze the complete, QC-passing E. faecium panel and PGAP2 input pairs."""

import argparse
import csv
import hashlib
import re
from pathlib import Path


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def prepare(project):
    root = project / "analyses/selection_signatures/pgap2_default"
    manifest = project / "document/tables/efaecium_public_genome_manifest.csv"
    with manifest.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    accessions = [row["accession"] for row in rows]
    if len(set(accessions)) != len(accessions):
        raise ValueError("Duplicate manifest accessions")
    selected = sorted(
        (row for row in rows if row["species"] == "Enterococcus faecium"
         and row["assembly_status"] == "complete"
         and row["checkm2_qc_status"] == "pass"),
        key=lambda row: row["accession"],
    )
    if not selected:
        raise ValueError("No genomes satisfy the cohort criteria")
    if (root / "cohort.tsv").exists() or (root / "input").exists():
        raise FileExistsError("Frozen cohort/input already exists; use a new run directory")

    inventory = []
    for row in selected:
        accession = row["accession"]
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", accession):
            raise ValueError(f"Invalid accession: {accession}")
        if not (float(row["checkm2_completeness"]) >= 90
                and float(row["checkm2_contamination"]) <= 10):
            raise ValueError(f"QC status and metrics disagree: {accession}")
        assembly = Path(row["assembly_fasta_path"])
        if not assembly.is_absolute():
            raise ValueError(f"Expected absolute assembly path: {assembly}")
        paths = {"assembly": assembly}
        for extension in ("gff", "faa", "fna", "complete.tsv"):
            paths[extension] = project / f"analyses/efaecium_public/prodigal/{accession}.{extension}"
        for path in paths.values():
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError(f"Missing/nonempty input required: {path}")
        with paths["complete.tsv"].open(newline="") as handle:
            records = list(csv.DictReader(handle, delimiter="\t"))
        if (len(records) != 1 or records[0]["accession"] != accession
                or records[0]["assembly"] != str(assembly)
                or records[0]["translation_table"] != "11"):
            raise ValueError(f"Invalid Prodigal completion record: {accession}")
        item = dict(row)
        for label, path in paths.items():
            item[f"{label}_path"] = str(path)
            item[f"{label}_sha256"] = sha256(path)
        inventory.append(item)

    root.mkdir(parents=True, exist_ok=True)
    input_dir = root / "input"
    input_dir.mkdir()
    for item in inventory:
        accession = item["accession"]
        (input_dir / f"{accession}.gff").symlink_to(item["gff_path"])
        (input_dir / f"{accession}.fna").symlink_to(item["assembly_path"])
    snapshot = root / "manifest_snapshot.csv"
    snapshot.write_bytes(manifest.read_bytes())
    with (root / "cohort.tsv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(inventory[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(inventory)
    (root / "manifest.sha256").write_text(f"{sha256(snapshot)}  manifest_snapshot.csv\n")
    print(f"Frozen {len(inventory)} genomes in {root}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    prepare(parser.parse_args().project)
