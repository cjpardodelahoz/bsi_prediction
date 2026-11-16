#!/usr/bin/env python3
"""Summarize alignment gap runs relative to each locus's modal protein."""

from Bio import SeqIO

from family_screen import ROOT, write_rows
from pgap2_grid import read_table


def gap_events(anchor, sequence):
    if len(anchor) != len(sequence):
        raise ValueError("Aligned proteins have different lengths")
    inserted = deleted = insertions = deletions = 0
    previous = ""
    for reference, observed in zip(anchor, sequence):
        event = ("insertion" if reference == "-" and observed != "-"
                 else "deletion" if reference != "-" and observed == "-" else "")
        if event == "insertion":
            inserted += 1
            insertions += event != previous
        elif event == "deletion":
            deleted += 1
            deletions += event != previous
        previous = event
    return inserted, deleted, insertions, deletions


def main():
    report = ROOT / "report"
    if not (report / "complete.tsv").is_file():
        raise ValueError("Screen report is incomplete")
    paths = [report / "indel_variants.tsv", report / "indel_loci.tsv",
             report / "indel_complete.tsv"]
    if any(path.exists() for path in paths):
        raise FileExistsError("Indel report already exists or is incomplete")
    metrics = {row["group"]: row for row in read_table(report / "locus_metrics.tsv")}
    variants, summaries = [], []
    for locus in read_table(ROOT / "loci.tsv"):
        group = locus["group"]
        directory = ROOT / "tasks" / locus["task"] / group
        aligned = {r.id: str(r.seq) for r in SeqIO.parse(directory / "aligned.faa", "fasta")}
        anchor = metrics[group]["anchor_sha256"]
        if anchor not in aligned:
            raise ValueError(f"Missing anchor for {group}")
        calls = read_table(directory / "exact_variants.tsv")
        family_by_digest = {}
        for row in read_table(directory / "assignments.tsv"):
            if row["method"] == "complete" and float(row["threshold"]) == .01:
                previous = family_by_digest.setdefault(row["protein_sha256"], row["family"])
                if previous != row["family"]:
                    raise ValueError(f"One exact protein assigned to multiple families: {group}")
        total, carrying, states = 0, 0, set()
        for call in calls:
            digest = call["protein_sha256"]
            if digest not in aligned:
                raise ValueError(f"Missing exact protein alignment for {group} {digest}")
            n = int(call["genomes"])
            ins, dele, iruns, druns = gap_events(aligned[anchor], aligned[digest])
            total += n
            carrying += n if ins or dele else 0
            states.add((ins, dele, iruns, druns))
            variants.append(dict(group=group, protein_sha256=digest, genomes=n,
                                 fraction=call["fraction"], complete_family_1pct=family_by_digest.get(digest, ""),
                                 inserted_residues=ins, deleted_residues=dele,
                                 insertion_gap_runs=iruns, deletion_gap_runs=druns))
        if total != int(metrics[group]["callable"]):
            raise ValueError(f"Variant counts do not match callable genomes: {group}")
        summaries.append(dict(group=group, callable=total, anchor_sha256=anchor,
                              with_anchor_relative_gaps=carrying,
                              fraction_with_anchor_relative_gaps=carrying/total,
                              distinct_event_summaries=len(states)))
    if len(summaries) != len(metrics):
        raise ValueError("Incomplete indel summary")
    write_rows(paths[0], list(variants[0]), variants)
    write_rows(paths[1], list(summaries[0]), summaries)
    paths[2].write_text("status\ncomplete\n")
    print(f"Summarized anchor-relative gaps for {len(summaries)} loci and {len(variants)} proteins")


if __name__ == "__main__":
    main()
