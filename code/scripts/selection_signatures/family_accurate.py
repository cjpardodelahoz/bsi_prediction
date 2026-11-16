#!/usr/bin/env python3
"""Re-align Pbp1B and highly ranked candidates and compare family assignments."""

import argparse
import csv
import json
import sqlite3
import subprocess
from pathlib import Path

from Bio import SeqIO

from family_screen import ROOT, adjusted_rand, classify, protein_distances, write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256


def main(task):
    report = ROOT / "report"
    if not (report / "complete.tsv").is_file():
        raise ValueError("Discovery report is incomplete")
    ranking = read_table(report / "candidate_ranking.tsv")
    selected = [r["group"] for r in ranking
                if r["group"] != "clust_2771" and r["clustering_status"] == "ok"
                and int(r["stable_2_to_4_thresholds"]) >= 2][:10]
    groups = ["clust_2771", *selected]
    out = ROOT / "accurate" / str(task)
    if out.exists():
        raise FileExistsError(f"Refusing to overwrite {out}")
    if task < 1 or task > 11:
        raise ValueError("Task must be in 1..11")
    out.mkdir(parents=True)
    if task > len(groups):
        (out / "result.json").write_text(json.dumps({"status": "no_candidate", "task": task}) + "\n")
        (out / "complete.tsv").write_text("status\ncomplete\n")
        return
    group = groups[task - 1]
    locus_row = next(r for r in read_table(ROOT / "loci.tsv") if r["group"] == group)
    original = ROOT / "tasks" / locus_row["task"] / group
    if not (original / "complete.tsv").is_file():
        raise ValueError(f"Original locus incomplete: {group}")
    metric = json.loads((original / "metrics.json").read_text())
    with (out / "aligned.faa").open("w") as handle, (out / "mafft.log").open("w") as log:
        subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--thread", "1",
                        str(original / "unique.faa")], stdout=handle, stderr=log, check=True)
    original_seqs = {r.id: str(r.seq) for r in SeqIO.parse(original / "unique.faa", "fasta")}
    records = list(SeqIO.parse(out / "aligned.faa", "fasta"))
    aligned = {r.id: str(r.seq).upper() for r in records}
    if (len(records) != len(original_seqs) or set(aligned) != set(original_seqs)
            or any(aligned[k].replace("-", "") != v for k, v in original_seqs.items())
            or len({len(v) for v in aligned.values()}) != 1):
        raise ValueError("Accurate alignment sequence or identifier mismatch")
    digests = sorted(aligned)
    all_distances, overlap, _ = protein_distances([aligned[d] for d in digests])
    anchor_index = digests.index(metric["anchor_sha256"])
    kept_indices = [i for i in range(len(digests)) if overlap[anchor_index, i] >= .8]
    kept = [digests[i] for i in kept_indices]
    kept_set = set(kept)
    distances = all_distances[kept_indices][:, kept_indices]
    min_overlap = float(overlap[kept_indices][:, kept_indices].min())
    db = sqlite3.connect(f"file:{ROOT / 'inputs.sqlite'}?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    calls = [dict(r) for r in db.execute(
        "SELECT accession,gene,st,digest,cds,cds_status FROM calls WHERE grp=? ORDER BY accession", (group,))
             if r["digest"] in kept_set]
    db.close()
    status = ("insufficient_coverage_calls" if len(calls) < 607
              else "insufficient_pairwise_overlap" if min_overlap < .8 else "ok")
    comparisons = []
    if status == "ok":
        new_assignments, _, _ = classify(distances, kept, calls, group)
        old = read_table(original / "assignments.tsv")
        old_index = {(r["method"], r["threshold"], r["accession"]): int(r["family"]) for r in old}
        grouped = {}
        for row in new_assignments:
            key = (row["method"], str(row["threshold"]))
            old_label = old_index.get((key[0], key[1], row["accession"]))
            if old_label is not None:
                grouped.setdefault(key, ([], []))
                grouped[key][0].append(old_label)
                grouped[key][1].append(row["family"])
        comparisons = [dict(group=group, method=key[0], threshold=key[1], shared_genomes=len(a),
                            adjusted_rand=adjusted_rand(a, b))
                       for key, (a, b) in sorted(grouped.items())]
        if len(comparisons) != 12:
            raise ValueError(f"Expected 12 comparable clustering configurations: {group}")
    write_rows(out / "comparisons.tsv",
               ("group", "method", "threshold", "shared_genomes", "adjusted_rand"), comparisons)
    result = dict(task=task, group=group, status=status, callable=len(calls),
                  minimum_pairwise_overlap=min_overlap,
                  original_callable=metric["callable"], original_status=metric["clustering_status"],
                  ranking_sha256=sha256(report / "candidate_ranking.tsv"),
                  source_sha256=sha256(Path(__file__)))
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    (out / "complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task", type=int, required=True)
    main(parser.parse_args().task)
