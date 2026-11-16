#!/usr/bin/env python3
"""Prepare public reference proteins and top-ranked family representatives."""

import gzip
import json
import sqlite3
from collections import Counter
from pathlib import Path

from Bio import SeqIO

from family_screen import ROOT, write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256

OUT = ROOT / "reference_candidates"
PROJECT = Path("/data1/xavierj/carlos/bsi_prediction")


def main():
    if (OUT / "prepared.tsv").exists():
        raise FileExistsError("Reference inputs already prepared")
    reference = []
    with (OUT / "reference.faa").open("w") as proteins:
        source = PROJECT / "analyses/selection_signatures/reference_inputs/GCA_001594345.1_genomic.gbff.gz"
        with gzip.open(source, "rt") as handle:
            records = list(SeqIO.parse(handle, "genbank"))
        if {r.id for r in records} != {
                "CP014449.1", "CP014450.1", "CP014451.1", "CP014452.1"}:
            raise ValueError("Unexpected assembly replicons")
        for record in records:
            accession = record.id.split(".")[0]
            if accession == "CP014449" and len(record) != 2859123:
                raise ValueError(f"Unexpected reference record: {record.id}")
            replicon = "chromosome" if accession == "CP014449" else "plasmid"
            for feature in record.features:
                if feature.type != "CDS" or "translation" not in feature.qualifiers:
                    continue
                q = feature.qualifiers
                tag = q.get("locus_tag", [""])[0]
                if not tag or any(row["target"] == tag for row in reference):
                    raise ValueError(f"Missing/duplicate reference locus tag: {tag}")
                sequence = q["translation"][0].replace(" ", "").removesuffix("*")
                if not sequence:
                    raise ValueError(f"Empty translation: {tag}")
                proteins.write(f">{tag}\n{sequence}\n")
                reference.append(dict(target=tag, replicon=record.id, replicon_type=replicon,
                                      replicon_length=len(record), start=int(feature.location.start)+1,
                                      end=int(feature.location.end), strand=feature.location.strand,
                                      gene=q.get("gene", [""])[0], product=q.get("product", [""])[0],
                                      protein_id=q.get("protein_id", [""])[0], aa_length=len(sequence)))
    write_rows(OUT / "reference_cds.tsv", list(reference[0]), reference)
    ranked = read_table(ROOT / "discrete_ranking_1pct/ranking_st.tsv")
    top = [r for r in ranked if int(r["rank"]) <= 20]
    db = sqlite3.connect(f"file:{ROOT / 'inputs.sqlite'}?mode=ro", uri=True)
    representatives = []
    with (OUT / "top_families.faa").open("w") as handle:
        for row in top:
            group = row["group"]
            locus = next(r for r in read_table(ROOT / "loci.tsv") if r["group"] == group)
            calls = [r for r in read_table(ROOT / "tasks" / locus["task"] / group / "assignments.tsv")
                     if r["method"] == "complete" and float(r["threshold"]) == .01]
            for family in ("1", "2"):
                counts = Counter(r["protein_sha256"] for r in calls if r["family"] == family)
                digest = min(counts, key=lambda d: (-counts[d], d))
                protein = db.execute("SELECT sequence FROM proteins WHERE grp=? AND digest=?",
                                     (group, digest)).fetchone()
                if protein is None:
                    raise ValueError(f"Missing canonical protein: {group} {digest}")
                query = f"{group}__family{family}"
                handle.write(f">{query}\n{protein[0]}\n")
                representatives.append(dict(query=query, group=group, rank=row["rank"], family=family,
                                             protein_sha256=digest, modal_genomes=counts[digest],
                                             family_genomes=sum(counts.values()), aa_length=len(protein[0])))
    db.close()
    write_rows(OUT / "representatives.tsv", list(representatives[0]), representatives)
    # Use every unique canonical protein from eligible loci, not one allele per locus.
    audit = PROJECT / "analyses/selection_signatures/family_discovery_audit"
    expected = {r["group"] for r in read_table(ROOT / "loci.tsv")}
    with (OUT / "all_loci.faa").open("w") as handle:
        for record in SeqIO.parse(audit / "unique_proteins.faa", "fasta"):
            if record.id.split("|")[0] in expected:
                handle.write(f">{record.id}\n{record.seq}\n")
    (OUT / "preparation.json").write_text(json.dumps({
        "reference_assembly": "GCA_001594345.1", "chromosome": "CP014449.1",
        "reference_source": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/594/345/GCA_001594345.1_ASM159434v1/GCA_001594345.1_ASM159434v1_genomic.gbff.gz",
        "reference_gbff_sha256": sha256(source),
        "ranking_sha256": sha256(ROOT / "discrete_ranking_1pct/ranking_st.tsv"),
        "top_rank_limit": 20, "top_loci_including_boundary_ties": len(top),
        "locus_queries_sha256": sha256(OUT / "all_loci.faa"),
        "representatives_sha256": sha256(OUT / "top_families.faa"),
        "script_sha256": sha256(Path(__file__)),
    }, indent=2) + "\n")
    (OUT / "prepared.tsv").write_text("status\ncomplete\n")
    print(f"Prepared {len(reference)} reference CDSs and {len(representatives)} family representatives")


if __name__ == "__main__":
    main()
