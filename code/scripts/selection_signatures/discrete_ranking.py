#!/usr/bin/env python3
"""Rank 1%-cutoff protein families using genome-weighted pairwise distances."""

import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import SeqIO

from family_screen import ROOT, known_st
from pgap2_grid import read_table
from prepare_selection_cohort import sha256

OUT = ROOT / "discrete_ranking_1pct"


def quantile(values, q):
    if not values:
        raise ValueError("Cannot calculate a quantile without pairs")
    return float(np.quantile(np.asarray(values), q))


def family_metrics(calls, alignment):
    counts = Counter((c["family"], c["protein_sha256"]) for c in calls)
    sequences = {digest: np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
                 for digest, sequence in alignment.items()}
    if len({len(v) for v in sequences.values()}) != 1:
        raise ValueError("Inconsistent alignment length")
    digests = {family: sorted(digest for fam, digest in counts if fam == family)
               for family in ("1", "2")}
    if not all(digests.values()):
        raise ValueError("Missing one of the two largest families")
    within = {family: [] for family in ("1", "2")}
    between_fraction, between_count, between_comparable = [], [], []

    def compare(first, second):
        x, y = sequences[first], sequences[second]
        both = (x != ord("-")) & (y != ord("-"))
        comparable = int(both.sum())
        if not comparable:
            raise ValueError("Pair has no comparable amino acids")
        differences = int(((x != y) & both).sum())
        return differences / comparable, differences, comparable

    for family in ("1", "2"):
        for i, first in enumerate(digests[family]):
            n = counts[(family, first)]
            within[family].extend([0.0] * (n * (n - 1) // 2))
            for second in digests[family][i + 1:]:
                fraction, _, _ = compare(first, second)
                within[family].extend([fraction] * (n * counts[(family, second)]))
    for first in digests["1"]:
        for second in digests["2"]:
            fraction, differences, comparable = compare(first, second)
            weight = counts[("1", first)] * counts[("2", second)]
            between_fraction.extend([fraction] * weight)
            between_count.extend([differences] * weight)
            between_comparable.extend([comparable] * weight)
    within1 = quantile(within["1"], .9)
    within2 = quantile(within["2"], .9)
    between10 = quantile(between_fraction, .1)
    lengths = [len(alignment[c["protein_sha256"]].replace("-", "")) for c in calls]
    return dict(within_f1_p90=within1, within_f2_p90=within2,
                between_f1_f2_p10=between10,
                separation_gap=between10 - max(within1, within2),
                median_between_residue_differences=quantile(between_count, .5),
                between_residue_differences_min=min(between_count),
                between_residue_differences_max=max(between_count),
                top_two_aa_length_min=min(lengths), top_two_aa_length_max=max(lengths),
                comparable_length_min=min(between_comparable),
                comparable_length_median=quantile(between_comparable, .5),
                comparable_length_max=max(between_comparable),
                between_pairs=len(between_count))


def task(number):
    loci = [r for r in read_table(ROOT / "loci.tsv") if int(r["task"]) == number]
    if not loci:
        raise ValueError(f"No loci for task {number}")
    path = OUT / "tasks" / str(number)
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite {path}")
    path.mkdir(parents=True)
    summaries = []
    for locus in loci:
        group = locus["group"]
        directory = ROOT / "tasks" / str(number) / group
        if not (directory / "complete.tsv").is_file():
            raise ValueError(f"Incomplete screen locus: {group}")
        stats = [r for r in read_table(directory / "stability.tsv")
                 if r["method"] == "complete" and float(r["threshold"]) == .01]
        if not stats:
            continue
        if len(stats) != 1:
            raise ValueError(f"Unexpected number of stability rows: {group}")
        row = stats[0]
        if int(row["major_families"]) < 2:
            continue
        calls = [r for r in read_table(directory / "assignments.tsv")
                 if r["method"] == "complete" and float(r["threshold"]) == .01
                 and r["family"] in ("1", "2")]
        counts = Counter(r["family"] for r in calls)
        if not counts or len({r["accession"] for r in calls}) != len(calls):
            raise ValueError(f"Invalid assignments: {group}")
        callable_count = int(row["callable"])
        if not math.isclose(counts["2"] / callable_count, float(row["f2"]), abs_tol=1e-12):
            raise ValueError(f"Second-family frequency mismatch: {group}")
        align = {r.id: str(r.seq).upper() for r in SeqIO.parse(directory / "aligned.faa", "fasta")}
        if not {c["protein_sha256"] for c in calls}.issubset(align):
            raise ValueError(f"Missing aligned sequence: {group}")
        stats_for_pair = family_metrics(calls, align)
        retained = read_table(directory / "exact_variants.tsv")
        lengths = [int(item["length"]) for item in retained]
        if not lengths or sum(int(item["genomes"]) for item in retained) != callable_count:
            raise ValueError(f"Exact variant lengths do not match call counts: {group}")
        st_sets = [{c["st"].strip() for c in calls if c["family"] == family and known_st(c["st"])}
                   for family in ("1", "2")]
        full = dict(group=group, callable=callable_count, major_families=int(row["major_families"]),
                    family1_genomes=counts["1"], family2_genomes=counts["2"],
                    f1=float(row["f1"]), f2=float(row["f2"]),
                    f1_st_count=len(st_sets[0]), f2_st_count=len(st_sets[1]),
                    shared_st_count=len(st_sets[0] & st_sets[1]),
                    known_st_genomes=int(row["known_st_genomes"]), known_st_count=int(row["st_count"]),
                    st_balanced_second_family_median=(float(row["st_balanced_f2_median"])
                                                       if row["st_balanced_f2_median"] else None),
                    st_balanced_second_family_low=(float(row["st_balanced_f2_low"])
                                                    if row["st_balanced_f2_low"] else None),
                    st_balanced_second_family_high=(float(row["st_balanced_f2_high"])
                                                     if row["st_balanced_f2_high"] else None),
                    linkage_ari=float(row["linkage_ari"]),
                    aa_length_min=min(lengths), aa_length_max=max(lengths),
                    **stats_for_pair)
        full["passes_raw_frequency"] = full["f2"] >= .1
        full["passes_st_frequency"] = (full["st_balanced_second_family_median"] is not None
                                       and full["st_balanced_second_family_median"] >= .1)
        full["passes_gap"] = full["separation_gap"] > 0
        full["eligible"] = all(full[k] for k in ("passes_raw_frequency", "passes_st_frequency", "passes_gap"))
        summaries.append(full)
    (path / "results.json").write_text(json.dumps(summaries, indent=2, allow_nan=False) + "\n")
    (path / "provenance.json").write_text(json.dumps({
        "task": number, "loci_sha256": sha256(ROOT / "loci.tsv"),
        "script_sha256": sha256(Path(__file__)), "groups": [r["group"] for r in loci],
    }, indent=2) + "\n")
    (path / "complete.tsv").write_text("status\ncomplete\n")
    print(f"Task {number}: evaluated {len(summaries)} loci")


def collect():
    if (OUT / "complete.tsv").exists():
        raise FileExistsError("Ranking already complete")
    loci = read_table(ROOT / "loci.tsv")
    rows = []
    for number in sorted({int(r["task"]) for r in loci}):
        path = OUT / "tasks" / str(number)
        if not (path / "complete.tsv").is_file():
            raise ValueError(f"Incomplete task {number}")
        provenance = json.loads((path / "provenance.json").read_text())
        expected = [r["group"] for r in loci if int(r["task"]) == number]
        if (provenance["groups"] != expected or provenance["loci_sha256"] != sha256(ROOT / "loci.tsv")
                or provenance["script_sha256"] != sha256(Path(__file__))):
            raise ValueError(f"Task provenance mismatch: {number}")
        task_rows = json.loads((path / "results.json").read_text())
        if len({r["group"] for r in task_rows}) != len(task_rows) or any(r["group"] not in expected for r in task_rows):
            raise ValueError(f"Invalid task results: {number}")
        rows.extend(task_rows)
    source = [r for r in read_table(ROOT / "report/stability.tsv")
              if r["method"] == "complete" and float(r["threshold"]) == .01
              and int(r["major_families"]) >= 2]
    if {r["group"] for r in source} != {r["group"] for r in rows} or len(source) != len(rows):
        raise ValueError("Ranking results do not cover all applicable 1% loci")
    eligible = sorted((r for r in rows if r["eligible"]),
                      key=lambda r: (-r["median_between_residue_differences"], r["group"]))
    last_score = None
    for index, row in enumerate(eligible, 1):
        score = row["median_between_residue_differences"]
        if score != last_score:
            rank = index
            last_score = score
        row["rank"] = rank
    fields = ["rank"] + list(rows[0])
    for name, data in (("all_loci.tsv", sorted(rows, key=lambda x: x["group"])),
                       ("ranking.tsv", eligible)):
        with (OUT / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    pbp = next(r for r in rows if r["group"] == "clust_2771")
    summary = dict(evaluated=len(rows), eligible=len(eligible), pbp1b=pbp,
                   ranking="median_between_residue_differences descending; competition ranks for ties",
                   note="ST-balanced second-family frequency is reranked within each draw across all families")
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    (OUT / "complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--task", type=int)
    group.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    if args.collect:
        collect()
    else:
        task(args.task)
