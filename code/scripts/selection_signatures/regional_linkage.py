#!/usr/bin/env python3
"""Co-segregation of existing 1% protein families in two reference regions."""

import argparse
import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from family_screen import ROOT, known_st, write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256
from reference_candidates_report import adjust_bh

OUT = ROOT / "regional_linkage_1pct"
REGIONS = {1: ("1900_2100kb", 1900000, 2100000),
           2: ("2400_2500kb", 2400000, 2500000)}
DRAWS = 100
PERMUTATIONS = 999
SEED = 20261112


def partition_metrics(x, y):
    """Vectorized ARI and binary r2; zero means uncalled, never a family."""
    x, y = np.atleast_2d(x), np.atleast_2d(y)
    if x.shape != y.shape or np.any(x < 0) or np.any(y < 0):
        raise ValueError("Invalid partition shapes or negative family IDs")
    valid = (x > 0) & (y > 0)
    n = valid.sum(axis=1)
    kx, ky = int(x.max()) + 1, int(y.max()) + 1
    offsets = np.arange(len(x))[:, None] * kx * ky
    codes = np.broadcast_to(offsets, x.shape) + x * ky + y
    table = np.bincount(codes[valid], minlength=len(x)*kx*ky).reshape(len(x), kx, ky)
    choose = lambda a: a * (a - 1) / 2
    rows, cols = table.sum(axis=2), table.sum(axis=1)
    sa, sb, index = choose(rows).sum(axis=1), choose(cols).sum(axis=1), choose(table).sum(axis=(1, 2))
    expected = np.divide(sa*sb, choose(n), out=np.zeros(len(x)), where=n >= 2)
    maximum = (sa+sb)/2
    informative = ((rows > 0).sum(axis=1) > 1) & ((cols > 0).sum(axis=1) > 1)
    ari = np.divide(index-expected, maximum-expected, out=np.full(len(x), np.nan),
                    where=informative & (maximum > expected))
    binary = valid & (x <= 2) & (y <= 2)
    cells = np.stack([((x == a) & (y == b) & binary).sum(axis=1)
                      for a, b in ((1, 1), (1, 2), (2, 1), (2, 2))], axis=1)
    a, b, c, d = cells.T.astype(float)
    denominator = (a+b)*(c+d)*(a+c)*(b+d)
    r2 = np.divide((a*d-b*c)**2, denominator, out=np.full(len(x), np.nan),
                   where=denominator > 0)
    return dict(n=n, ari=ari, binary_n=cells.sum(axis=1), r2=r2, cells=cells)


def finite_summary(values, prefix):
    values = np.asarray(values)
    valid = values[np.isfinite(values)]
    return {f"{prefix}_valid_draws": len(valid),
            **{f"{prefix}_{name}": float(np.quantile(valid, q)) if len(valid) else None
               for name, q in (("low", .025), ("median", .5), ("high", .975))}}


def within_st(x, y, sts, rng, permutations=PERMUTATIONS):
    """Conditional binary association, using only STs variable at both loci."""
    details = []
    for st in sorted({s for s in sts if known_st(s)}):
        mask = (sts == st) & (x >= 1) & (x <= 2) & (y >= 1) & (y <= 2)
        cells = [int(((x == a) & (y == b) & mask).sum())
                 for a, b in ((1, 1), (1, 2), (2, 1), (2, 2))]
        n = sum(cells)
        if not n:
            continue
        a, b, c, d = cells
        both_variable = 0 < a+b < n and 0 < a+c < n
        details.append(dict(st=st, binary_n=n, n11=a, n12=b, n21=c, n22=d,
                            both_variable=int(both_variable)))
    informative = [r for r in details if r["both_variable"]]
    summary = dict(known_st_binary_n=sum(r["binary_n"] for r in details),
                   joint_binary_sts=len(details), both_variable_sts=len(informative),
                   both_variable_st_genomes=sum(r["binary_n"] for r in informative),
                   within_st_phi=None, within_st_r2=None, within_st_permutation_p=None)
    if not informative:
        return summary, details
    n = np.array([r["binary_n"] for r in informative])
    a = np.array([r["n11"] for r in informative])
    nx = np.array([r["n11"]+r["n12"] for r in informative])
    ny = np.array([r["n11"]+r["n21"] for r in informative])
    expected = nx*ny/n
    covariance = float((a-expected).sum())
    denominator = float(np.sqrt((nx*(n-nx)/n).sum() * (ny*(n-ny)/n).sum()))
    phi = covariance/denominator
    # Hypergeometric draws exactly reproduce permutations of binary labels
    # within each ST, conditioning on both observed margins.
    null = rng.hypergeometric(nx, n-nx, ny, size=(permutations, len(n))).sum(axis=1)
    null_centered = null - expected.sum()
    p = (1 + np.count_nonzero(np.abs(null_centered) >= abs(covariance)-1e-12))/(permutations+1)
    summary.update(within_st_phi=phi, within_st_r2=phi**2, within_st_permutation_p=float(p))
    return summary, details


def load_inputs(number):
    name, low, high = REGIONS[number]
    mapping_path = ROOT / "reference_candidates/locus_reference_mapping.tsv"
    metric_path = ROOT / "report/locus_metrics.tsv"
    groups = sorted(
        [r for r in read_table(mapping_path)
         if r["mapping_status"] == "reciprocal_best" and r["replicon"] == "CP014449.1"
         and r["clusterable"] == "1" and low < (int(r["start"])+int(r["end"]))/2 <= high],
        key=lambda r: (int(r["start"]), r["group"]))
    if not groups:
        raise ValueError("No loci in requested region")
    cohort_path = ROOT.parent / "pgap2_default/cohort.tsv"
    cohort = sorted(read_table(cohort_path), key=lambda r: r["accession"])
    accessions = [r["accession"] for r in cohort]
    if len(set(accessions)) != len(accessions):
        raise ValueError("Duplicate cohort accessions")
    genome_index = {a: i for i, a in enumerate(accessions)}
    sts = np.array([r["st"].strip() for r in cohort])
    metrics = {r["group"]: r for r in read_table(metric_path)}
    tasks = {r["group"]: r["task"] for r in read_table(ROOT / "loci.tsv")}
    matrix = np.zeros((len(cohort), len(groups)), dtype=np.int16)
    checksums = {}
    for column, group in enumerate(groups):
        path = ROOT / "tasks" / tasks[group["group"]] / group["group"] / "assignments.tsv"
        checksums[str(path.relative_to(ROOT))] = sha256(path)
        calls = [r for r in read_table(path) if r["method"] == "complete" and float(r["threshold"]) == .01]
        if len(calls) != int(metrics[group["group"]]["callable"]):
            raise ValueError(f"Callable/assignment mismatch: {group['group']}")
        seen = set()
        for call in calls:
            if call["accession"] in seen or call["accession"] not in genome_index:
                raise ValueError("Duplicate or unknown accession")
            seen.add(call["accession"])
            index = genome_index[call["accession"]]
            if call["st"].strip() != sts[index] or int(call["family"]) < 1:
                raise ValueError("ST mismatch or invalid family")
            matrix[index, column] = int(call["family"])
    provenance = dict(region=name, low=low, high=high, threshold=.01, method="complete",
                      draws=DRAWS, permutations=PERMUTATIONS, seed=SEED,
                      source_sha256={str(mapping_path.relative_to(ROOT)): sha256(mapping_path),
                                     str(metric_path.relative_to(ROOT)): sha256(metric_path),
                                     "../pgap2_default/cohort.tsv": sha256(cohort_path), **checksums},
                      script_sha256=sha256(Path(__file__)))
    return name, groups, cohort, sts, matrix, provenance


def region(number):
    name, groups, cohort, sts, matrix, provenance = load_inputs(number)
    output = OUT / name
    output.mkdir(parents=True, exist_ok=False)
    fields = ("group", "passes_criteria", "rank", "start", "end", "reference_locus",
              "reference_product")
    write_rows(output / "loci.tsv", fields, [{k: g[k] for k in fields} for g in groups])
    write_rows(output / "families.tsv", ["accession", "st"]+[g["group"] for g in groups],
               [dict(accession=g["accession"], st=g["st"],
                     **{locus["group"]: int(matrix[i, j]) if matrix[i, j] else ""
                        for j, locus in enumerate(groups)}) for i, g in enumerate(cohort)])
    by_st = [np.flatnonzero(sts == st) for st in sorted(set(sts)) if known_st(st)]
    rng = np.random.default_rng(SEED)
    draws = np.array([[rng.choice(indices) for indices in by_st] for _ in range(DRAWS)])
    write_rows(output / "st_draws.tsv", ["draw", "st", "accession"],
               [dict(draw=d+1, st=sts[index], accession=cohort[index]["accession"])
                for d, indices in enumerate(draws) for index in indices])
    sampled = matrix[draws]
    pairs, contingencies, st_details = [], [], []
    for i, j in combinations(range(len(groups)), 2):
        g1, g2 = groups[i], groups[j]
        base = dict(region=name, group1=g1["group"], group2=g2["group"],
                    candidate1=int(g1["passes_criteria"]), candidate2=int(g2["passes_criteria"]),
                    midpoint_distance_bp=((int(g2["start"])+int(g2["end"]))
                                          -(int(g1["start"])+int(g1["end"])))/2)
        full = partition_metrics(matrix[:, i], matrix[:, j])
        balanced = partition_metrics(sampled[:, :, i], sampled[:, :, j])
        seed = int(hashlib.sha256(f"{SEED}:{g1['group']}:{g2['group']}".encode()).hexdigest()[:16], 16)
        conditional, details = within_st(matrix[:, i], matrix[:, j], sts, np.random.default_rng(seed))
        pair = dict(base, joint_callable=int(full["n"][0]), joint_callable_fraction=float(full["n"][0]/len(cohort)),
                    ari=float(full["ari"][0]) if np.isfinite(full["ari"][0]) else None,
                    binary_n=int(full["binary_n"][0]), binary_fraction_of_joint=float(full["binary_n"][0]/full["n"][0]),
                    binary_fraction_of_cohort=float(full["binary_n"][0]/len(cohort)),
                    r2=float(full["r2"][0]) if np.isfinite(full["r2"][0]) else None,
                    **{label: int(value) for label, value in zip(("n11", "n12", "n21", "n22"), full["cells"][0])},
                    **conditional)
        for key in ("n", "binary_n", "ari", "r2"):
            pair.update(finite_summary(balanced[key], f"st_{key}"))
        pairs.append(pair)
        st_details.extend(dict(base, **r) for r in details)
        valid = (matrix[:, i] > 0) & (matrix[:, j] > 0)
        combinations_count = {}
        for a, b in zip(matrix[valid, i], matrix[valid, j]):
            key = (int(a), int(b))
            combinations_count[key] = combinations_count.get(key, 0) + 1
        contingencies.extend(dict(base, family1=a, family2=b, genomes=count,
                                  fraction_of_joint=count/int(full["n"][0]))
                             for (a, b), count in sorted(combinations_count.items()))
    write_rows(output / "pairs.tsv", list(pairs[0]), pairs)
    write_rows(output / "family_combinations.tsv", list(contingencies[0]), contingencies)
    if not st_details:
        raise ValueError("No known-ST binary comparisons")
    write_rows(output / "within_st_tables.tsv", list(st_details[0]), st_details)
    provenance.update(genomes=len(cohort), known_sts=len(by_st), loci=len(groups),
                      candidates=sum(int(g["passes_criteria"]) for g in groups), pairs=len(pairs))
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    (output / "complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps({k: provenance[k] for k in ("region", "genomes", "known_sts", "loci", "candidates", "pairs")}))


def collect():
    if (OUT / "complete.tsv").exists():
        raise FileExistsError("Regional collection already complete")
    pairs, provenance = [], []
    for name, _, _ in REGIONS.values():
        directory = OUT / name
        if not (directory / "complete.tsv").exists():
            raise ValueError(f"Incomplete region: {name}")
        info = json.loads((directory / "provenance.json").read_text())
        if info["script_sha256"] != sha256(Path(__file__)):
            raise ValueError("Regional script changed")
        for relative, expected in info["source_sha256"].items():
            if sha256(ROOT / relative) != expected:
                raise ValueError(f"Regional input changed: {relative}")
        rows = read_table(directory / "pairs.tsv")
        if len(rows) != info["loci"]*(info["loci"]-1)//2:
            raise ValueError("Missing or duplicated regional pairs")
        pairs.extend(rows)
        provenance.append(info)
    informative = [r for r in pairs if r["within_st_permutation_p"] != ""]
    for row in pairs:
        row["within_st_permutation_q_all_regional_pairs"] = ""
        row["within_st_permutation_q_candidate_pairs"] = ""
    for row, q in zip(informative, adjust_bh([float(r["within_st_permutation_p"]) for r in informative])):
        row["within_st_permutation_q_all_regional_pairs"] = q
    candidates = [r for r in pairs if r["candidate1"] == r["candidate2"] == "1"]
    informative_candidates = [r for r in candidates if r["within_st_permutation_p"] != ""]
    for row, q in zip(informative_candidates, adjust_bh([float(r["within_st_permutation_p"])
                                                       for r in informative_candidates])):
        row["within_st_permutation_q_candidate_pairs"] = q
    write_rows(OUT / "all_pairs.tsv", list(pairs[0]), pairs)
    write_rows(OUT / "candidate_pairs.tsv", list(pairs[0]), candidates)
    pbp = [r for r in pairs if "clust_2771" in (r["group1"], r["group2"])]
    write_rows(OUT / "pbp1b_pairs.tsv", list(pairs[0]), pbp)
    summaries = []
    for info in provenance:
        regional = [r for r in pairs if r["region"] == info["region"]]
        selected = [r for r in regional if r["candidate1"] == r["candidate2"] == "1"]
        row = dict(region=info["region"], loci=info["loci"], candidates=info["candidates"],
                   pairs=len(regional), candidate_pairs=len(selected))
        for label, subset in (("all", regional), ("candidate", selected)):
            row.update({f"{label}_{key}": sum(predicate(r) for r in subset)
                        for key, predicate in {
                            "ari_ge_08": lambda r: r["ari"] != "" and float(r["ari"]) >= .8,
                            "r2_ge_08": lambda r: r["r2"] != "" and float(r["r2"]) >= .8,
                            "st_r2_median_ge_08": lambda r: r["st_r2_median"] != "" and float(r["st_r2_median"]) >= .8,
                            "both_variable_sts": lambda r: int(r["both_variable_sts"]) > 0,
                            "within_st_q_below_005": lambda r: r["within_st_permutation_q_all_regional_pairs"] != ""
                            and float(r["within_st_permutation_q_all_regional_pairs"]) < .05,
                        }.items()})
        summaries.append(row)
    write_rows(OUT / "summary.tsv", list(summaries[0]), summaries)
    (OUT / "complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(summaries, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--region", type=int, choices=REGIONS)
    mode.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    if args.collect:
        collect()
    else:
        region(args.region)
