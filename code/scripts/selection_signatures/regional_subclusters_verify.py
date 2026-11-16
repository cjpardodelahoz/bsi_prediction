#!/usr/bin/env python3
"""Verify exported subclusters against independent regional pair/profile tables."""

import json
import math
from collections import Counter
from itertools import combinations
from pathlib import Path

from pgap2_grid import read_table
from prepare_selection_cohort import sha256
from regional_subclusters import ALGORITHMS, CUTS, OUT, REGIONAL, SOURCE
from family_screen import write_rows


def main():
    if not (OUT / "complete.tsv").exists() or (OUT / "verification.json").exists():
        raise ValueError("Require completed, not already verified subclusters")
    loci = read_table(SOURCE / "loci.tsv")
    index = {r["group"]: i for i, r in enumerate(loci)}
    families = read_table(SOURCE / "families.tsv")
    pairs = {frozenset((r["group1"], r["group2"])): r
             for r in read_table(REGIONAL / "all_pairs.tsv") if r["region"] == "1900_2100kb"}
    checked_groups = checked_profiles = checked_boundaries = 0
    counts = []
    for metric in ("ari", "r2"):
        directory = OUT / metric
        memberships = read_table(directory / "memberships.tsv")
        co = {(r["algorithm"], r["threshold"], frozenset((r["group1"], r["group2"]))): r
              for r in read_table(directory / "coclustering.tsv")}
        clusters = read_table(directory / "clusters.tsv")
        for algorithm in ALGORITHMS:
            for cut in CUTS:
                subset = [r for r in memberships if r["algorithm"] == algorithm and float(r["threshold"]) == cut]
                if len(subset) != len(loci) or {r["group"] for r in subset} != set(index):
                    raise ValueError("Membership coverage mismatch")
        for row in clusters:
            members = row["members"].split(";")
            locations = [index[g] for g in members]
            if locations != sorted(locations):
                raise ValueError("Members not coordinate ordered")
            if row["algorithm"] == "contiguous" and locations != list(range(min(locations), max(locations)+1)):
                raise ValueError("Constrained segment not contiguous")
            raw_values = []
            co_values = []
            for first, second in combinations(members, 2):
                pair = pairs[frozenset((first, second))]
                if pair[metric] == "" or float(pair[metric]) < float(row["threshold"])-1e-10:
                    raise ValueError("Unsupported internal association")
                raw_values.append(float(pair[metric]))
                support = co[(row["algorithm"], row["threshold"], frozenset((first, second)))]
                if support["same_raw_group"] != "1":
                    raise ValueError("Coclustering table contradicts memberships")
                co_values.append(float(support["st_coclustering_fraction"]))
            if raw_values:
                if not math.isclose(min(raw_values), float(row[f"{metric}_min"])):
                    raise ValueError("Cluster minimum mismatch")
                if not math.isclose(min(co_values), float(row["st_coclustering_min"])):
                    raise ValueError("Cluster stability minimum mismatch")
            checked_groups += 1
        lookup = {r["cluster"]: r for r in clusters}
        exported = {}
        for row in read_table(directory / "profiles.tsv"):
            exported.setdefault((row["cluster"], row["mode"]), Counter())[row["family_pattern"]] = int(row["genomes"])
        for row in read_table(directory / "profile_summary.tsv"):
            members = lookup[row["cluster"]]["members"].split(";")
            complete = [r for r in families if all(r[g] != "" and
                        (row["mode"] == "all_families" or r[g] in ("1", "2")) for g in members)]
            expected = Counter(";".join(r[g] for g in members) for r in complete)
            if expected != exported.get((row["cluster"], row["mode"]), Counter()):
                raise ValueError("Profile counts mismatch")
            if sum(expected.values()) != int(row["joint_genomes"]) or len(expected) != int(row["distinct_profiles"]):
                raise ValueError("Profile summary mismatch")
            checked_profiles += 1
        boundaries = read_table(directory / "boundaries.tsv")
        for row in boundaries:
            a, b = index[row["left_group"]], index[row["right_group"]]
            if b != a+1 or int(row["left_cds_end"]) != int(loci[a]["end"]) or int(row["right_cds_start"]) != int(loci[b]["start"]):
                raise ValueError("Boundary endpoints do not bracket neighboring reference loci")
            if pairs[frozenset((row["left_group"], row["right_group"]))][metric] == "":
                if row["boundary_evidence"] != "undefined_pair_no_independence_claim":
                    raise ValueError("Unknown boundary mislabeled")
            checked_boundaries += 1
        primary = [r for r in clusters if r["algorithm"] == "contiguous" and float(r["threshold"]) == .8 and int(r["loci"]) > 1]
        counts.append(dict(metric=metric, threshold=.8, multi_locus_segments=len(primary),
                           loci_in_segments=sum(int(r["loci"]) for r in primary),
                           exact_membership_all_100_draws=sum(float(r["st_exact_membership_fraction"]) == 1 for r in primary),
                           internal_min_coclustering_ge_095=sum(float(r["st_coclustering_min"]) >= .95 for r in primary)))
    write_rows(OUT / "stability_summary_08.tsv", list(counts[0]), counts)
    result = dict(verified_clusters=checked_groups, verified_profile_summaries=checked_profiles,
                  verified_boundary_rows=checked_boundaries, primary_stability=counts,
                  script_sha256=sha256(Path(__file__)))
    (OUT / "verification.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
