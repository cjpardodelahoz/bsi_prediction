#!/usr/bin/env python3
"""Independently verify regional tables and write interpretable combination summaries."""

import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from family_screen import ROOT, adjusted_rand, known_st, write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256
from regional_linkage import OUT, REGIONS


def independent_metrics(rows, first, second):
    joint = [r for r in rows if r[first] and r[second]]
    x, y = [int(r[first]) for r in joint], [int(r[second]) for r in joint]
    ari = adjusted_rand(x, y) if len(set(x)) > 1 and len(set(y)) > 1 else None
    counts = Counter((r[first], r[second]) for r in joint if r[first] in ("1", "2") and r[second] in ("1", "2"))
    a, b, c, d = [counts.get(key, 0) for key in (("1", "1"), ("1", "2"), ("2", "1"), ("2", "2"))]
    denominator = (a+b)*(c+d)*(a+c)*(b+d)
    r2 = (a*d-b*c)**2/denominator if denominator else None
    return len(joint), ari, (a, b, c, d), r2


def equal(actual, expected):
    if expected is None:
        if actual != "":
            raise ValueError(f"Expected undefined metric, got {actual}")
    elif actual == "" or not math.isclose(float(actual), expected, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError(f"Independent metric mismatch: {actual} vs {expected}")


def main():
    if not (OUT / "complete.tsv").exists():
        raise ValueError("Regional collection incomplete")
    if (OUT / "verification.json").exists():
        raise FileExistsError("Verification already exists")
    all_pairs = read_table(OUT / "all_pairs.tsv")
    details, region_summary, haplotypes, support = [], [], [], []
    checked = balanced_checked = 0
    draws_by_region = []
    for name, _, _ in REGIONS.values():
        directory = OUT / name
        families = read_table(directory / "families.tsv")
        genomes = {r["accession"]: r for r in families}
        loci = read_table(directory / "loci.tsv")
        candidates = [r["group"] for r in loci if r["passes_criteria"] == "1"]
        rows = [r for r in all_pairs if r["region"] == name]
        if len({(r["group1"], r["group2"]) for r in rows}) != len(rows):
            raise ValueError("Duplicated regional pairs")
        draws = read_table(directory / "st_draws.tsv")
        draws_by_region.append(draws)
        by_draw = {}
        for r in draws:
            if not known_st(r["st"]) or genomes[r["accession"]]["st"] != r["st"]:
                raise ValueError("Invalid ST draw member")
            by_draw.setdefault(r["draw"], []).append(genomes[r["accession"]])
        for draw in by_draw.values():
            if len({r["st"] for r in draw}) != len(draw):
                raise ValueError("ST repeated within draw")
        for row in rows:
            first, second = row["group1"], row["group2"]
            n, ari, cells, r2 = independent_metrics(families, first, second)
            equal(row["joint_callable"], n)
            equal(row["ari"], ari)
            equal(row["r2"], r2)
            for key, value in zip(("n11", "n12", "n21", "n22"), cells):
                equal(row[key], value)
            checked += 1
            binary = [r for r in families if r[first] in ("1", "2") and r[second] in ("1", "2")]
            orientation = "same" if cells[0]+cells[3] >= cells[1]+cells[2] else "opposite"
            minority = min(cells[0]+cells[3], cells[1]+cells[2])
            by_st = {}
            for r in binary:
                if known_st(r["st"]):
                    by_st.setdefault(r["st"], []).append(r)
            four_sts = sum(len({(r[first], r[second]) for r in members}) == 4 for members in by_st.values())
            three_plus = sum(len({(r[first], r[second]) for r in members}) >= 3 for members in by_st.values())
            details.append(dict(region=name, group1=first, group2=second,
                                binary_n=sum(cells), largest_coupling_orientation=orientation,
                                alternative_combination_genomes=minority,
                                alternative_combination_fraction=minority/sum(cells) if sum(cells) else None,
                                known_sts_with_four_combinations=four_sts,
                                known_sts_with_three_or_more_combinations=three_plus))
            verify_balanced = (first == "clust_2771" or second == "clust_2771") and (
                first in ("clust_203", "clust_4462") or second in ("clust_203", "clust_4462"))
            verify_balanced |= first == "clust_1357" and second == "clust_6580"
            if verify_balanced:
                metrics = [independent_metrics(draw, first, second) for draw in by_draw.values()]
                for key, index in (("ari", 1), ("r2", 3)):
                    values = [r[index] for r in metrics if r[index] is not None]
                    equal(row[f"st_{key}_valid_draws"], len(values))
                    for label, q in (("low", .025), ("median", .5), ("high", .975)):
                        equal(row[f"st_{key}_{label}"], float(np.quantile(values, q)) if values else None)
                balanced_checked += len(metrics)
        selected = [r for r in rows if r["candidate1"] == r["candidate2"] == "1"]
        summary = dict(region=name, candidates=len(candidates), regional_loci=len(loci),
                       candidate_pairs=len(selected))
        for key in ("ari", "r2", "st_ari_median", "st_r2_median", "within_st_r2"):
            values = [float(r[key]) for r in selected if r[key] != ""]
            summary[f"{key}_defined_pairs"] = len(values)
            summary[f"{key}_median"] = float(np.median(values)) if values else None
        region_summary.append(summary)
        # Descriptive high-association support, not a block-calling algorithm.
        for group in candidates:
            subset = [r for r in selected if group in (r["group1"], r["group2"])]
            support.append(dict(region=name, group=group, candidate_partners=len(subset),
                                raw_r2_ge_08=sum(r["r2"] != "" and float(r["r2"]) >= .8 for r in subset),
                                st_median_r2_ge_08=sum(r["st_r2_median"] != "" and float(r["st_r2_median"]) >= .8 for r in subset)))
        # Profile complete cases for every candidate, without a linkage-based subset.
        complete = [r for r in families if all(r[g] in ("1", "2") for g in candidates)]
        counts = Counter(tuple(r[g] for g in candidates) for r in complete)
        for index, (pattern, count) in enumerate(counts.most_common(), 1):
            haplotypes.append(dict(region=name, profile=index, loci=len(candidates),
                                   joint_top_two_genomes=len(complete), genomes=count,
                                   fraction_of_complete=count/len(complete),
                                   group_order=";".join(candidates), family_pattern=";".join(pattern)))
    if draws_by_region[0] != draws_by_region[1]:
        raise ValueError("ST draws differ between regions")
    write_rows(OUT / "combination_support.tsv", list(details[0]), details)
    write_rows(OUT / "regional_metric_summary.tsv", list(region_summary[0]), region_summary)
    write_rows(OUT / "candidate_partner_support.tsv", list(support[0]), support)
    if haplotypes:
        write_rows(OUT / "candidate_top_two_profiles.tsv", list(haplotypes[0]), haplotypes)
    (OUT / "verification.json").write_text(json.dumps(dict(
        independently_verified_pairs=checked, independently_verified_balanced_draw_pairs=balanced_checked,
        identical_st_draws_across_regions=True,
        pairs_sha256=sha256(OUT / "all_pairs.tsv"), script_sha256=sha256(Path(__file__)),
        summary=region_summary), indent=2)+"\n")
    print(f"Independently verified {checked} pairs and {balanced_checked} ST-draw comparisons")


if __name__ == "__main__":
    main()
