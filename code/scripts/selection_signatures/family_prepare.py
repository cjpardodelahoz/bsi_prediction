#!/usr/bin/env python3
"""Freeze family-discovery inputs and collect canonical CDS sequences."""

import csv
import hashlib
import json
import re
import shutil
import sqlite3
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Data.CodonTable import TranslationError

from pgap2_grid import read_table
from prepare_selection_cohort import sha256

PROJECT = Path("/data1/xavierj/carlos/bsi_prediction")
BASE = PROJECT / "analyses/selection_signatures/pgap2_default"
AUDIT = PROJECT / "analyses/selection_signatures/family_discovery_audit"
OUT = PROJECT / "analyses/selection_signatures/family_discovery"


def main():
    if OUT.exists():
        raise FileExistsError(f"Refusing to overwrite {OUT}")
    if not (AUDIT / "complete.tsv").is_file():
        raise ValueError("Locus audit is incomplete")
    audit_provenance = json.loads((AUDIT / "provenance.json").read_text())
    if sha256(BASE / "cohort.tsv") != audit_provenance["cohort_sha256"]:
        raise ValueError("Cohort differs from locus audit")
    cohort = read_table(BASE / "cohort.tsv")
    eligible = [r for r in read_table(AUDIT / "eligible_loci.tsv")
                if r["postsequence_eligible"] == "1"]
    groups = {r["group"] for r in eligible}
    if len(groups) != len(eligible) or len(groups) != audit_provenance["postsequence_eligible"]:
        raise ValueError("Eligible locus count does not match audit")
    OUT.mkdir()
    temporary = tempfile.TemporaryDirectory(prefix="selection_family_prepare_")
    local_database = Path(temporary.name) / "inputs.sqlite"
    db = sqlite3.connect(local_database)
    db.execute("PRAGMA journal_mode=OFF")
    db.execute("PRAGMA synchronous=OFF")
    db.executescript("""
        CREATE TABLE proteins (grp TEXT NOT NULL, digest TEXT NOT NULL, sequence TEXT NOT NULL,
                               PRIMARY KEY (grp, digest));
        CREATE TABLE calls (accession TEXT NOT NULL, gene TEXT NOT NULL, grp TEXT NOT NULL,
                            st TEXT NOT NULL, digest TEXT NOT NULL, cds TEXT, cds_status TEXT,
                            PRIMARY KEY (accession, gene));
        CREATE INDEX calls_group ON calls(grp);
    """)
    for record in SeqIO.parse(AUDIT / "unique_proteins.faa", "fasta"):
        group, digest = record.id.split("|")
        sequence = str(record.seq)
        if hashlib.sha256(sequence.encode("ascii")).hexdigest() != digest:
            raise ValueError(f"Protein checksum mismatch: {record.id}")
        if group in groups:
            db.execute("INSERT INTO proteins VALUES (?, ?, ?)", (group, digest, sequence))
    with (AUDIT / "genome_calls.tsv").open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        batch = []
        for row in reader:
            if row["group"] in groups and row["status"] == "callable":
                batch.append((row["accession"], row["gene_id"], row["group"],
                              row["st"], row["protein_sha256"]))
                if len(batch) == 10000:
                    db.executemany("INSERT INTO calls (accession,gene,grp,st,digest) VALUES (?,?,?,?,?)", batch)
                    batch.clear()
        db.executemany("INSERT INTO calls (accession,gene,grp,st,digest) VALUES (?,?,?,?,?)", batch)
    db.commit()
    missing_protein = db.execute("""SELECT count(*) FROM calls c LEFT JOIN proteins p
        ON c.grp=p.grp AND c.digest=p.digest WHERE p.digest IS NULL""").fetchone()[0]
    if missing_protein:
        raise ValueError(f"{missing_protein} calls lack their exact protein")
    for row in cohort:
        accession = row["accession"]
        path = Path(row["fna_path"])
        if sha256(path) != row["fna_sha256"]:
            raise ValueError(f"Canonical CDS file changed: {accession}")
        targets = {gene: (group, sequence) for gene, group, sequence in db.execute("""
            SELECT c.gene,c.grp,p.sequence FROM calls c JOIN proteins p
            ON c.grp=p.grp AND c.digest=p.digest WHERE c.accession=?""", (accession,))}
        found = set()
        updates = []
        for record in SeqIO.parse(path, "fasta"):
            match = re.search(r"(?:;| )ID=([^; ]+)", record.description)
            if match is None:
                raise ValueError(f"Missing CDS ID: {accession} {record.description}")
            gene = match[1]
            if gene not in targets:
                continue
            if gene in found:
                raise ValueError(f"Duplicate CDS ID: {accession} {gene}")
            found.add(gene)
            sequence = str(record.seq).upper()
            try:
                translation = str(record.seq.translate(table=11, cds=True))
            except TranslationError:
                status = "invalid_complete_cds"
            else:
                status = "valid" if translation == targets[gene][1] else "translation_mismatch"
            updates.append((sequence, status, accession, gene))
        if found != set(targets):
            raise ValueError(f"Missing canonical CDS in {accession}: {len(set(targets)-found)}")
        db.executemany("UPDATE calls SET cds=?,cds_status=? WHERE accession=? AND gene=?", updates)
        db.commit()
        print(f"{accession}: {len(found)} CDS checked", flush=True)
    statuses = dict(db.execute("SELECT cds_status,count(*) FROM calls GROUP BY cds_status"))
    if None in statuses:
        raise ValueError("Some CDSs were not checked")
    with (OUT / "loci.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["task", "group", "callable", "unique_proteins"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for i, row in enumerate(eligible):
            writer.writerow(dict(task=i // 20 + 1, group=row["group"], callable=row["callable"],
                                 unique_proteins=row["unique_proteins"]))
    db.close()
    shutil.copyfile(local_database, OUT / "inputs.sqlite")
    temporary.cleanup()
    (OUT / "provenance.json").write_text(json.dumps({
        "cohort_sha256": sha256(BASE / "cohort.tsv"),
        "audit_provenance_sha256": sha256(AUDIT / "provenance.json"),
        "audit_calls_sha256": sha256(AUDIT / "genome_calls.tsv"),
        "audit_proteins_sha256": sha256(AUDIT / "unique_proteins.faa"),
        "loci_sha256": sha256(OUT / "loci.tsv"),
        "cds_status": statuses, "loci": len(groups), "batch_size": 20,
    }, indent=2) + "\n")
    (OUT / "prepared.tsv").write_text("status\ncomplete\n")
    print(f"Prepared {len(groups)} loci; CDS statuses: {statuses}")


if __name__ == "__main__":
    main()
