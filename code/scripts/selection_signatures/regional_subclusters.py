#!/usr/bin/env python3
"""Exploratory complete-linkage subregions from existing 1% protein families."""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from family_screen import write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256
from regional_linkage import OUT as REGIONAL, partition_metrics

SOURCE = REGIONAL / "1900_2100kb"
OUT = REGIONAL / "subclusters_1900_2100kb"
CUTS = (.6, .7, .8, .9)
ALGORITHMS = ("unconstrained", "contiguous")


def partition(similarity, threshold, algorithm):
    """Unknown pairs prohibit supported merges, without declaring independence."""
    n = len(similarity)
    if similarity.shape != (n, n) or not np.allclose(similarity, similarity.T, equal_nan=True):
        raise ValueError("Similarity matrix must be square and symmetric")
    if not 0 < threshold <= 1 or algorithm not in ALGORITHMS:
        raise ValueError("Invalid clustering configuration")
    if n == 1:
        return [[0]]
    if algorithm == "unconstrained":
        distance = np.where(np.isfinite(similarity), 1-similarity, 2.0)
        np.fill_diagonal(distance, 0)
        tree = linkage(squareform(distance, checks=True), method="complete")
        labels = fcluster(tree, 1-threshold+1e-12, criterion="distance")
        groups = [np.flatnonzero(labels == label).tolist() for label in np.unique(labels)]
    else:
        # Adjacent-segment complete linkage. Update the worst cross-pair
        # association after each merge; ties resolve leftmost in reference order.
        score = np.where(np.isfinite(similarity), similarity, -np.inf).copy()
        groups = [[i] for i in range(n)]
        active = list(range(n))
        while len(active) > 1:
            adjacent = [score[a, b] for a, b in zip(active, active[1:])]
            position = int(np.argmax(adjacent))
            if adjacent[position] < threshold-1e-12:
                break
            left, right = active[position:position+2]
            groups[left].extend(groups[right])
            score[left, :] = np.minimum(score[left, :], score[right, :])
            score[:, left] = score[left, :]
            del active[position+1]
        groups = [groups[i] for i in active]
    return sorted(groups, key=lambda g: min(g))


def labels_for(groups, n):
    labels = np.zeros(n, dtype=int)
    for label, members in enumerate(groups, 1):
        labels[members] = label
    return labels


def stats(values, prefix):
    a = np.asarray(list(values), dtype=float)
    a = a[np.isfinite(a)]
    return {f"{prefix}_defined": len(a),
            **{f"{prefix}_{name}": float(fn(a)) if len(a) else None
               for name, fn in (("min", np.min), ("median", np.median), ("max", np.max))}}


def value(row, key):
    return float(row[key]) if row[key] != "" else np.nan


def load():
    if not (REGIONAL / "verification.json").exists():
        raise ValueError("Verified regional inputs required")
    loci = read_table(SOURCE / "loci.tsv")
    families = read_table(SOURCE / "families.tsv")
    index = {r["group"]: i for i, r in enumerate(loci)}
    by_accession = {r["accession"]: i for i, r in enumerate(families)}
    matrix = np.array([[int(r[g["group"]]) if r[g["group"]] else 0 for g in loci]
                       for r in families], dtype=int)
    pairs = {}
    for row in read_table(REGIONAL / "all_pairs.tsv"):
        if row["region"] == "1900_2100kb":
            key = tuple(sorted((index[row["group1"]], index[row["group2"]])))
            if key in pairs:
                raise ValueError("Repeated pair")
            pairs[key] = row
    if len(pairs) != len(loci)*(len(loci)-1)//2:
        raise ValueError("Incomplete pair matrix")
    draws = {}
    for r in read_table(SOURCE / "st_draws.tsv"):
        draws.setdefault(int(r["draw"]), []).append(by_accession[r["accession"]])
    if len(draws) != 100:
        raise ValueError("Expected 100 common ST draws")
    return loci, families, matrix, pairs, np.array([draws[d] for d in sorted(draws)])


def analyze(metric):
    loci, families, matrix, pairs, draws = load()
    directory = OUT / metric
    directory.mkdir(parents=True, exist_ok=False)
    n = len(loci)
    raw = np.eye(n)
    sampled = np.tile(np.eye(n), (len(draws), 1, 1))
    for (i, j), row in pairs.items():
        raw[i, j] = raw[j, i] = value(row, metric)
        computed = partition_metrics(matrix[draws, i], matrix[draws, j])[metric]
        sampled[:, i, j] = sampled[:, j, i] = computed
        defined = computed[np.isfinite(computed)]
        expected = value(row, f"st_{metric}_median")
        if not (np.isnan(expected) and not len(defined)):
            if not len(defined) or not np.isclose(np.median(defined), expected):
                raise ValueError("Resampling does not reproduce existing regional metrics")
    memberships, summaries, boundaries, cross_rows, profiles, profile_summary = [], [], [], [], [], []
    co_rows, draw_rows = [], []
    for algorithm in ALGORITHMS:
        for threshold in CUTS:
            groups = partition(raw, threshold, algorithm)
            raw_labels = labels_for(groups, n)
            draw_groups = [partition(s, threshold, algorithm) for s in sampled]
            draw_labels = np.array([labels_for(g, n) for g in draw_groups])
            co = np.mean(draw_labels[:, :, None] == draw_labels[:, None, :], axis=0)
            for d, g in enumerate(draw_groups, 1):
                draw_rows.append(dict(metric=metric, algorithm=algorithm, threshold=threshold, draw=d,
                                      groups=len(g), nonsingleton_groups=sum(len(x) > 1 for x in g)))
            for i, j in combinations(range(n), 2):
                co_rows.append(dict(metric=metric, algorithm=algorithm, threshold=threshold,
                                    group1=loci[i]["group"], group2=loci[j]["group"],
                                    same_raw_group=int(raw_labels[i] == raw_labels[j]),
                                    st_coclustering_fraction=float(co[i, j]),
                                    st_metric_defined_fraction=float(np.isfinite(sampled[:, i, j]).mean()),
                                    st_pair_threshold_support=float(np.mean(
                                        np.isfinite(sampled[:, i, j]) & (sampled[:, i, j] >= threshold-1e-12)))))
            base = dict(metric=metric, algorithm=algorithm, threshold=threshold)
            for number, members in enumerate(groups, 1):
                cluster = f"{metric}_{algorithm}_{threshold:.1f}_{number:03}"
                subpairs = [(i, j) for i, j in combinations(members, 2)]
                internal = [pairs[tuple(sorted(key))] for key in subpairs]
                span = range(min(members), max(members)+1)
                runs = 1+sum(b != a+1 for a, b in zip(members, members[1:]))
                exact = np.mean([any(g == members for g in dg) for dg in draw_groups])
                row = dict(base, cluster=cluster, loci=len(members),
                           candidates=sum(int(loci[i]["passes_criteria"]) for i in members),
                           first_group=loci[min(members)]["group"], last_group=loci[max(members)]["group"],
                           start=min(int(loci[i]["start"]) for i in members),
                           end=max(int(loci[i]["end"]) for i in members),
                           coordinate_runs=runs, intervening_nonmember_loci=len(span)-len(members),
                           st_exact_membership_fraction=float(exact),
                           st_all_members_together_fraction=float(np.mean([
                               len(set(labels[members])) == 1 for labels in draw_labels])) if len(members) > 1 else None,
                           st_all_internal_pairs_pass_fraction=float(np.mean(np.all(np.stack([
                               np.isfinite(sampled[:, i, j]) & (sampled[:, i, j] >= threshold-1e-12)
                               for i, j in subpairs]), axis=0))) if subpairs else None,
                           members=";".join(loci[i]["group"] for i in members))
                for key in ("ari", "r2", "st_ari_median", "st_r2_median",
                            "binary_n", "binary_fraction_of_joint", "both_variable_sts",
                            "within_st_r2", "within_st_permutation_p"):
                    row.update(stats((value(p, key) for p in internal), key))
                row.update(stats((co[i, j] for i, j in subpairs), "st_coclustering"))
                if len(members) > 1:
                    observed = [raw[i, j] for i, j in subpairs]
                    if not np.all(np.isfinite(observed)) or min(observed) < threshold-1e-10:
                        raise ValueError("Complete-linkage group violates association threshold")
                summaries.append(row)
                for i in members:
                    memberships.append(dict(base, cluster=cluster, group=loci[i]["group"],
                                            start=loci[i]["start"], end=loci[i]["end"],
                                            passes_criteria=loci[i]["passes_criteria"],
                                            cluster_loci=len(members), coordinate_runs=runs))
                if len(members) < 2:
                    continue
                for mode in ("all_families", "top_two"):
                    valid = np.all(matrix[:, members] > 0, axis=1)
                    if mode == "top_two":
                        valid &= np.all(matrix[:, members] <= 2, axis=1)
                    counts = Counter(tuple(r[members]) for r in matrix[valid])
                    info = dict(base, cluster=cluster, mode=mode, loci=len(members),
                                joint_genomes=int(valid.sum()), fraction_of_cohort=float(valid.mean()),
                                distinct_profiles=len(counts),
                                modal_profile_fraction=counts.most_common(1)[0][1]/valid.sum() if counts else None,
                                top_two_profiles_fraction=sum(c for _, c in counts.most_common(2))/valid.sum() if counts else None)
                    profile_summary.append(info)
                    for rank, (pattern, count) in enumerate(counts.most_common(), 1):
                        profiles.append(dict(base, cluster=cluster, mode=mode, profile_rank=rank,
                                             genomes=count, fraction_of_complete=count/valid.sum(),
                                             family_pattern=";".join(map(str, pattern))))
            # Report coordinate-adjacent cluster changes, even for noncontiguous
            # unconstrained groups; neither an unknown pair nor invariant locus
            # establishes a biological break.
            for i in range(n-1):
                j = i+1
                if raw_labels[i] == raw_labels[j]:
                    continue
                first, second = groups[raw_labels[i]-1], groups[raw_labels[j]-1]
                cross = [pairs[tuple(sorted((a, b)))] for a in first for b in second]
                near = pairs[(i, j)]
                row = dict(base, left_group=loci[i]["group"], right_group=loci[j]["group"],
                           left_cluster=int(raw_labels[i]), right_cluster=int(raw_labels[j]),
                           left_cds_end=int(loci[i]["end"]), right_cds_start=int(loci[j]["start"]),
                           left_midpoint=(int(loci[i]["start"])+int(loci[i]["end"]))/2,
                           right_midpoint=(int(loci[j]["start"])+int(loci[j]["end"]))/2,
                           intergenic_gap_bp=int(loci[j]["start"])-int(loci[i]["end"])-1,
                           adjacent_similarity=value(near, metric) if near[metric] else None,
                           boundary_evidence="undefined_pair_no_independence_claim" if not near[metric]
                           else "adjacent_pair_below_threshold" if float(near[metric]) < threshold
                           else "other_cross_pair_limits_merge",
                           st_split_fraction=float(1-co[i, j]),
                           st_adjacent_metric_defined_fraction=float(np.isfinite(sampled[:, i, j]).mean()))
                for key in ("ari", "r2", "binary_fraction_of_joint"):
                    row.update(stats((value(p, key) for p in cross), f"cross_{key}"))
                boundaries.append(row)
            # Compare every group pair, not only nearest neighbors.
            for a, b in combinations(range(len(groups)), 2):
                cross = [pairs[tuple(sorted((i, j)))] for i in groups[a] for j in groups[b]]
                row = dict(base, cluster1=f"{metric}_{algorithm}_{threshold:.1f}_{a+1:03}",
                           cluster2=f"{metric}_{algorithm}_{threshold:.1f}_{b+1:03}", pairs=len(cross))
                for key in ("ari", "r2", "st_ari_median", "st_r2_median"):
                    row.update(stats((value(p, key) for p in cross), key))
                cross_rows.append(row)
    for name, rows in (("memberships", memberships), ("clusters", summaries), ("boundaries", boundaries),
                       ("between_clusters", cross_rows), ("profiles", profiles),
                       ("profile_summary", profile_summary), ("coclustering", co_rows),
                       ("draw_summary", draw_rows)):
        if not rows:
            raise ValueError(f"No {name} rows")
        write_rows(directory / f"{name}.tsv", list(rows[0]), rows)
    inputs = [SOURCE / "loci.tsv", SOURCE / "families.tsv", SOURCE / "st_draws.tsv",
              REGIONAL / "all_pairs.tsv", REGIONAL / "verification.json"]
    provenance = dict(metric=metric, thresholds=CUTS, algorithms=ALGORITHMS, loci=n,
                      draws=len(draws), missing_pair_policy="unresolved; prohibits supported merge",
                      inputs={str(p.relative_to(REGIONAL)): sha256(p) for p in inputs},
                      script_sha256=sha256(Path(__file__)),
                      helper_sha256=sha256(Path(__file__).with_name("regional_linkage.py")))
    (directory / "provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    (directory / "complete.tsv").write_text("status\ncomplete\n")
    print(f"{metric}: {n} loci; {len(summaries)} raw groups across eight configurations; 100 ST draws")


def collect():
    if (OUT / "complete.tsv").exists():
        raise FileExistsError("Subcluster collection exists")
    all_summaries = []
    for metric in ("ari", "r2"):
        directory = OUT / metric
        if not (directory / "complete.tsv").exists():
            raise ValueError(f"Incomplete metric: {metric}")
        provenance = json.loads((directory / "provenance.json").read_text())
        if provenance["script_sha256"] != sha256(Path(__file__)):
            raise ValueError("Subcluster implementation changed")
        if provenance["helper_sha256"] != sha256(Path(__file__).with_name("regional_linkage.py")):
            raise ValueError("Regional metric implementation changed")
        for relative, expected in provenance["inputs"].items():
            if sha256(REGIONAL / relative) != expected:
                raise ValueError(f"Changed input: {relative}")
        memberships = read_table(directory / "memberships.tsv")
        clusters = read_table(directory / "clusters.tsv")
        for algorithm in ALGORITHMS:
            for cut in CUTS:
                rows = [r for r in memberships if r["algorithm"] == algorithm and float(r["threshold"]) == cut]
                if len(rows) != 106 or len({r["group"] for r in rows}) != 106:
                    raise ValueError("Partition does not cover every locus exactly once")
                sub = [r for r in clusters if r["algorithm"] == algorithm and float(r["threshold"]) == cut]
                all_summaries.append(dict(metric=metric, algorithm=algorithm, threshold=cut,
                                          clusters=len(sub), multi_locus_clusters=sum(int(r["loci"]) > 1 for r in sub),
                                          singleton_loci=sum(int(r["loci"]) == 1 for r in sub),
                                          noncontiguous_clusters=sum(int(r["coordinate_runs"]) > 1 for r in sub)))
    write_rows(OUT / "partition_summary.tsv", list(all_summaries[0]), all_summaries)
    focal = []
    for metric in ("ari", "r2"):
        for row in read_table(OUT / metric / "clusters.tsv"):
            for name in ("clust_2771", "clust_203", "clust_4462", "clust_13198"):
                if name in row["members"].split(";"):
                    focal.append(dict(focal_group=name, **row))
    write_rows(OUT / "focal_clusters.tsv", list(focal[0]), focal)
    (OUT / "complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(all_summaries, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--metric", choices=("ari", "r2"))
    mode.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    if args.collect:
        collect()
    else:
        analyze(args.metric)
