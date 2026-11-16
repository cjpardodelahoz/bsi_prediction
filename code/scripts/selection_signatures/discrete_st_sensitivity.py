#!/usr/bin/env python3
"""Recompute top-two-family separation in one-genome-per-ST subsamples."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio import SeqIO

from discrete_ranking import OUT
from family_screen import ROOT, known_st
from pgap2_grid import read_table
from prepare_selection_cohort import sha256


def compute(calls, alignment, group, draws=100):
    known = [r for r in calls if known_st(r["st"])]
    by_st = defaultdict(list)
    for i, call in enumerate(known):
        by_st[call["st"].strip()].append(i)
    digests = sorted({r["protein_sha256"] for r in known if r["family"] in ("1", "2")})
    seqs = {digest: np.frombuffer(alignment[digest].encode("ascii"), dtype=np.uint8)
            for digest in digests}
    distance = np.zeros((len(digests), len(digests)))
    for i, d1 in enumerate(digests):
        for j in range(i + 1, len(digests)):
            a, b = seqs[d1], seqs[digests[j]]
            valid = (a != ord("-")) & (b != ord("-"))
            n = int(valid.sum())
            if not n:
                raise ValueError(f"No comparable residues: {group}")
            distance[i, j] = distance[j, i] = ((a != b) & valid).sum() / n
    digest_index = {digest: i for i, digest in enumerate(digests)}
    seed = int(hashlib.sha256(("st_structure:" + group).encode()).hexdigest()[:16], 16)
    rng = np.random.default_rng(seed)
    gaps, f1_counts, f2_counts = [], [], []
    for _ in range(draws):
        chosen = [known[int(rng.choice(indices))] for indices in by_st.values()]
        f1 = [digest_index[c["protein_sha256"]] for c in chosen if c["family"] == "1"]
        f2 = [digest_index[c["protein_sha256"]] for c in chosen if c["family"] == "2"]
        f1_counts.append(len(f1))
        f2_counts.append(len(f2))
        if len(f1) < 2 or len(f2) < 2:
            continue
        within1 = distance[np.ix_(f1, f1)][np.triu_indices(len(f1), 1)]
        within2 = distance[np.ix_(f2, f2)][np.triu_indices(len(f2), 1)]
        between = distance[np.ix_(f1, f2)].ravel()
        gaps.append(float(np.quantile(between, .1)
                          - max(np.quantile(within1, .9), np.quantile(within2, .9))))
    return dict(group=group, st_count=len(by_st), draws=draws, valid_draws=len(gaps),
                median_top_family1_st_genomes=float(np.median(f1_counts)) if f1_counts else None,
                median_top_family2_st_genomes=float(np.median(f2_counts)) if f2_counts else None,
                st_gap_median=float(np.median(gaps)) if gaps else None,
                st_gap_low=float(np.quantile(gaps, .025)) if gaps else None,
                st_gap_high=float(np.quantile(gaps, .975)) if gaps else None,
                st_gap_positive_fraction=sum(gap > 0 for gap in gaps)/len(gaps) if gaps else None)


def task(number):
    rows = [r for r in read_table(ROOT / "loci.tsv") if int(r["task"]) == number]
    if not rows:
        raise ValueError(f"No loci for task {number}")
    output = OUT / "st_tasks" / str(number)
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite {output}")
    output.mkdir(parents=True)
    relevant = {r["group"] for r in read_table(OUT / "all_loci.tsv")}
    results = []
    for row in rows:
        group = row["group"]
        if group not in relevant:
            continue
        directory = ROOT / "tasks" / str(number) / group
        calls = [r for r in read_table(directory / "assignments.tsv")
                 if r["method"] == "complete" and float(r["threshold"]) == .01]
        align = {r.id: str(r.seq).upper() for r in SeqIO.parse(directory / "aligned.faa", "fasta")}
        results.append(compute(calls, align, group))
    (output / "results.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    (output / "provenance.json").write_text(json.dumps({
        "task": number, "ranking_sha256": sha256(OUT / "all_loci.tsv"),
        "script_sha256": sha256(Path(__file__)),
    }, indent=2) + "\n")
    (output / "complete.tsv").write_text("status\ncomplete\n")
    print(f"Task {number}: {len(results)} loci")


def collect():
    target = OUT / "ranking_st.tsv"
    if target.exists() or (OUT / "st_complete.tsv").exists():
        raise FileExistsError("ST sensitivity results already exist")
    all_loci = read_table(OUT / "all_loci.tsv")
    results = []
    for number in sorted({int(r["task"]) for r in read_table(ROOT / "loci.tsv")}):
        path = OUT / "st_tasks" / str(number)
        if not (path / "complete.tsv").is_file():
            raise ValueError(f"Incomplete ST task {number}")
        provenance = json.loads((path / "provenance.json").read_text())
        if (provenance["task"] != number or provenance["ranking_sha256"] != sha256(OUT / "all_loci.tsv")
                or provenance["script_sha256"] != sha256(Path(__file__))):
            raise ValueError(f"ST provenance mismatch: {number}")
        results.extend(json.loads((path / "results.json").read_text()))
    lookup = {row["group"]: row for row in results}
    if len(lookup) != len(results) or set(lookup) != {r["group"] for r in all_loci}:
        raise ValueError("ST results do not cover the expected loci")
    ranking = read_table(OUT / "ranking.tsv")
    fields = list(ranking[0]) + [k for k in results[0] if k != "group"]
    with target.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in ranking:
            writer.writerow({**row, **{k: v for k, v in lookup[row["group"]].items() if k != "group"}})
    with (OUT / "st_sensitivity.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    (OUT / "st_complete.tsv").write_text("status\ncomplete\n")
    print(f"Collected ST sensitivity for {len(results)} loci")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--task", type=int)
    mode.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    if args.collect:
        collect()
    else:
        task(args.task)
