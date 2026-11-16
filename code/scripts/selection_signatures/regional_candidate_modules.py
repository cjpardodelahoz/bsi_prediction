#!/usr/bin/env python3
"""Discover candidate-only modules, then probe intervening regional loci."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from family_screen import write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256
from regional_linkage import OUT as SOURCE, partition_metrics
from regional_subclusters import CUTS, labels_for, stats, value

OUT = SOURCE / "candidate_modules_1pct"
REGIONS = ("1900_2100kb", "2400_2500kb")


def module_partition(similarity, threshold, method):
    """Average/complete agglomeration; unknown pairs block supported merges."""
    n = len(similarity)
    if similarity.shape != (n, n) or not np.allclose(similarity, similarity.T, equal_nan=True):
        raise ValueError("Invalid similarity matrix")
    if method not in ("average", "complete"):
        raise ValueError("Invalid linkage method")
    score = np.where(np.isfinite(similarity), similarity, -np.inf).copy()
    np.fill_diagonal(score, -np.inf)
    groups = {i: [i] for i in range(n)}
    for _ in range(n-1):
        a, b = np.unravel_index(np.argmax(score), score.shape)
        if score[a, b] < threshold-1e-12:
            break
        a, b = sorted((int(a), int(b)))
        na, nb = len(groups[a]), len(groups[b])
        if method == "average":
            merged = (na*score[a, :] + nb*score[b, :])/(na+nb)
        else:
            merged = np.minimum(score[a, :], score[b, :])
        groups[a] = sorted(groups[a] + groups.pop(b))
        score[a, :] = merged
        score[:, a] = merged
        score[b, :] = score[:, b] = -np.inf
        score[a, a] = -np.inf
    return sorted(groups.values(), key=min)


def load(region):
    directory = SOURCE / region
    loci = read_table(directory / "loci.tsv")
    families = read_table(directory / "families.tsv")
    index = {r["group"]: i for i, r in enumerate(loci)}
    matrix = np.array([[int(r[g["group"]]) if r[g["group"]] else 0 for g in loci]
                       for r in families])
    pairs = {tuple(sorted((index[r["group1"]], index[r["group2"]]))): r
             for r in read_table(SOURCE / "all_pairs.tsv") if r["region"] == region}
    if len(pairs) != len(loci)*(len(loci)-1)//2:
        raise ValueError("Incomplete regional pairs")
    accession_index = {r["accession"]: i for i, r in enumerate(families)}
    draws = {}
    for r in read_table(directory / "st_draws.tsv"):
        draws.setdefault(int(r["draw"]), []).append(accession_index[r["accession"]])
    if len(draws) != 100:
        raise ValueError("Expected 100 ST draws")
    return loci, matrix, pairs, np.array([draws[d] for d in sorted(draws)])


def analyze(region, metric):
    loci, matrix, pairs, draws = load(region)
    directory = OUT / region / metric
    directory.mkdir(parents=True, exist_ok=False)
    candidate_indices = [i for i, r in enumerate(loci) if r["passes_criteria"] == "1"]
    n = len(candidate_indices)
    raw = np.eye(n)
    sampled = np.tile(np.eye(n), (len(draws), 1, 1))
    for a, b in combinations(range(n), 2):
        i, j = candidate_indices[a], candidate_indices[b]
        raw[a, b] = raw[b, a] = value(pairs[(i, j)], metric)
        metrics = partition_metrics(matrix[draws, i], matrix[draws, j])[metric]
        sampled[:, a, b] = sampled[:, b, a] = metrics
        finite = metrics[np.isfinite(metrics)]
        expected = value(pairs[(i, j)], f"st_{metric}_median")
        if len(finite):
            if not np.isclose(np.median(finite), expected):
                raise ValueError("ST metric mismatch")
        elif not np.isnan(expected):
            raise ValueError("ST undefined metric mismatch")
    memberships, modules, probe_rows, probe_pairs, core_rows, co_rows = [], [], [], [], [], []
    for method in ("average", "complete"):
        for cut in CUTS:
            groups = module_partition(raw, cut, method)
            sampled_groups = [module_partition(s, cut, method) for s in sampled]
            draw_labels = np.array([labels_for(g, n) for g in sampled_groups])
            co = np.mean(draw_labels[:, :, None] == draw_labels[:, None, :], axis=0)
            for a, b in combinations(range(n), 2):
                co_rows.append(dict(region=region, metric=metric, method=method, threshold=cut,
                                    group1=loci[candidate_indices[a]]["group"],
                                    group2=loci[candidate_indices[b]]["group"],
                                    st_coclustering_fraction=float(co[a, b]),
                                    st_metric_defined_fraction=float(np.isfinite(sampled[:, a, b]).mean())))
            for number, group in enumerate(groups, 1):
                members = [candidate_indices[a] for a in group]
                module = f"{region}_{metric}_{method}_{cut:.1f}_{number:03}"
                base = dict(region=region, metric=metric, method=method, threshold=cut, module=module)
                for i in members:
                    memberships.append(dict(base, group=loci[i]["group"], start=loci[i]["start"],
                                            end=loci[i]["end"], module_loci=len(members)))
                if len(members) < 2:
                    continue
                internal = [pairs[(i, j)] for i, j in combinations(members, 2)]
                nonmembers = [i for i in range(min(members), max(members)+1) if i not in members]
                background = [i for i in nonmembers if loci[i]["passes_criteria"] != "1"]
                row = dict(base, loci=len(members), start=min(int(loci[i]["start"]) for i in members),
                           end=max(int(loci[i]["end"]) for i in members),
                           members=";".join(loci[i]["group"] for i in members),
                           intervening_background_loci=len(background),
                           intervening_other_candidates=len(nonmembers)-len(background),
                           st_exact_membership_fraction=float(np.mean([any(g == group for g in gs) for gs in sampled_groups])),
                           st_all_members_together_fraction=float(np.mean([len(set(labels[group])) == 1 for labels in draw_labels])))
                for key in ("ari", "r2", "st_ari_median", "st_r2_median",
                            "binary_n", "binary_fraction_of_joint", "both_variable_sts", "within_st_r2"):
                    row.update(stats((value(p, key) for p in internal), key))
                row.update(stats((co[a, b] for a, b in combinations(group, 2)), "st_coclustering"))
                for i in nonmembers:
                    role = "background" if i in background else "other_candidate"
                    probe = dict(base, probe=loci[i]["group"], role=role, start=loci[i]["start"],
                                 end=loci[i]["end"], reference_product=loci[i]["reference_product"],
                                 module_members=len(members))
                    hits = [pairs[tuple(sorted((i, j)))] for j in members]
                    for key in ("ari", "r2", "st_ari_median", "st_r2_median", "binary_n",
                                "binary_fraction_of_joint", "st_binary_n_median", "both_variable_sts"):
                        probe.update(stats((value(h, key) for h in hits), key))
                    for key in ("ari", "r2"):
                        defined = [value(h, key) for h in hits if h[key] != ""]
                        probe[f"{key}_fraction_members_ge_cut"] = sum(x >= cut for x in defined)/len(defined) if defined else None
                    probe_rows.append(probe)
                    for j, hit in zip(members, hits):
                        probe_pairs.append(dict(base, probe=loci[i]["group"], role=role,
                                                member=loci[j]["group"],
                                                **{k: hit[k] for k in ("joint_callable", "ari", "r2", "binary_n",
                                                   "binary_fraction_of_joint", "st_ari_median", "st_r2_median",
                                                   "st_ari_valid_draws", "st_r2_valid_draws",
                                                   "both_variable_sts", "within_st_r2")}))
                # Full family counts distinguish genuinely invariant probes
                # from undefined binary comparisons after excluding families.
                for i in background:
                    probe = next(p for p in reversed(probe_rows) if p["module"] == module and p["probe"] == loci[i]["group"])
                    calls = matrix[:, i]
                    probe["callable"] = int((calls > 0).sum())
                    probe["families"] = len(set(calls[calls > 0]))
                # Other-candidate rows receive the same fields for a fixed schema.
                for p in probe_rows:
                    if p["module"] == module and p["role"] == "other_candidate":
                        i = next(i for i in nonmembers if loci[i]["group"] == p["probe"])
                        calls = matrix[:, i]
                        p.update(callable=int((calls > 0).sum()), families=len(set(calls[calls > 0])))
                modules.append(row)
                if method == "average":
                    cores = module_partition(raw[np.ix_(group, group)], cut, "complete")
                    for c, core in enumerate(cores, 1):
                        core_rows.append(dict(base, core=c, loci=len(core),
                                              members=";".join(loci[members[a]]["group"] for a in core)))
    for name, rows in (("memberships", memberships), ("modules", modules), ("probes", probe_rows),
                       ("probe_pairs", probe_pairs), ("cores", core_rows), ("coclustering", co_rows)):
        if not rows:
            raise ValueError(f"No {name} rows")
        write_rows(directory / f"{name}.tsv", list(rows[0]), rows)
    paths = [SOURCE / region / f for f in ("loci.tsv", "families.tsv", "st_draws.tsv")]
    paths += [SOURCE / "all_pairs.tsv", SOURCE / "verification.json"]
    provenance = dict(region=region, metric=metric, candidates=n, thresholds=CUTS,
                      methods=("average", "complete"), draws=100,
                      script_sha256=sha256(Path(__file__)),
                      input_sha256={str(p.relative_to(SOURCE)): sha256(p) for p in paths},
                      helper_sha256={f: sha256(Path(__file__).with_name(f))
                                     for f in ("regional_linkage.py", "regional_subclusters.py")})
    (directory / "provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    (directory / "complete.tsv").write_text("status\ncomplete\n")
    print(f"{region} {metric}: {n} candidates; {len(modules)} multi-locus modules; {len(probe_rows)} probe summaries")


def collect():
    if (OUT / "complete.tsv").exists():
        raise FileExistsError("Candidate module collection already exists")
    summary, focal = [], []
    for region in REGIONS:
        for metric in ("ari", "r2"):
            directory = OUT / region / metric
            if not (directory / "complete.tsv").exists():
                raise ValueError("Incomplete module task")
            provenance = json.loads((directory / "provenance.json").read_text())
            if provenance["script_sha256"] != sha256(Path(__file__)):
                raise ValueError("Module script changed")
            for path, digest in provenance["input_sha256"].items():
                if sha256(SOURCE / path) != digest:
                    raise ValueError(f"Changed input: {path}")
            for path, digest in provenance["helper_sha256"].items():
                if sha256(Path(__file__).with_name(path)) != digest:
                    raise ValueError("Changed helper")
            memberships = read_table(directory / "memberships.tsv")
            modules = read_table(directory / "modules.tsv")
            for method in ("average", "complete"):
                for cut in CUTS:
                    rows = [r for r in memberships if r["method"] == method and float(r["threshold"]) == cut]
                    if len(rows) != provenance["candidates"] or len({r["group"] for r in rows}) != len(rows):
                        raise ValueError("Membership coverage mismatch")
                    multiple = [r for r in modules if r["method"] == method and float(r["threshold"]) == cut]
                    summary.append(dict(region=region, metric=metric, method=method, threshold=cut,
                                        candidates=len(rows), multi_locus_modules=len(multiple),
                                        singleton_candidates=sum(int(r["module_loci"]) == 1 for r in rows)))
            for row in modules:
                for group in ("clust_2771", "clust_203", "clust_4462", "clust_1357"):
                    if group in row["members"].split(";"):
                        focal.append(dict(focal_group=group, **row))
    write_rows(OUT / "summary.tsv", list(summary[0]), summary)
    write_rows(OUT / "focal_modules.tsv", list(focal[0]), focal)
    (OUT / "complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--region", choices=REGIONS)
    parser.add_argument("--metric", choices=("ari", "r2"))
    parser.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    if args.collect:
        collect()
    elif args.region and args.metric:
        analyze(args.region, args.metric)
    else:
        parser.error("Provide --collect or both --region and --metric")
