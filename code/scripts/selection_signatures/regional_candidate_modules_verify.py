#!/usr/bin/env python3
"""Verify candidate membership and probe statistics; summarize regional evidence."""

import json
import math
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np

from family_screen import write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256
from regional_candidate_modules import OUT, REGIONS, SOURCE
from regional_subclusters import stats, value


def check_stat(row, key, values):
    a = np.array([float(v) for v in values if v != ""])
    for label, fn in (("min", np.min), ("median", np.median), ("max", np.max)):
        observed = row[f"{key}_{label}"]
        if len(a):
            if observed == "" or not math.isclose(float(observed), float(fn(a)), abs_tol=1e-10):
                raise ValueError(f"{key} {label} mismatch")
        elif observed != "":
            raise ValueError("Undefined statistic was filled")
    if int(row[f"{key}_defined"]) != len(a):
        raise ValueError("Defined count mismatch")


def main():
    if not (OUT / "complete.tsv").exists() or (OUT / "verification.json").exists():
        raise ValueError("Require completed, not previously verified module outputs")
    all_pairs = read_table(SOURCE / "all_pairs.tsv")
    summary, profile_rows, profile_summaries, core_probe_rows, information = [], [], [], [], []
    checked_modules = checked_probes = checked_pairs = 0
    for region in REGIONS:
        loci = read_table(SOURCE / region / "loci.tsv")
        index = {r["group"]: i for i, r in enumerate(loci)}
        candidates = {r["group"] for r in loci if r["passes_criteria"] == "1"}
        pairs = {frozenset((r["group1"], r["group2"])): r for r in all_pairs if r["region"] == region}
        families = read_table(SOURCE / region / "families.tsv")
        for metric in ("ari", "r2"):
            directory = OUT / region / metric
            modules = read_table(directory / "modules.tsv")
            probes = read_table(directory / "probes.tsv")
            long_pairs = read_table(directory / "probe_pairs.tsv")
            lookup = {r["module"]: r for r in modules}
            probe_lookup = {(r["module"], r["probe"]): r for r in probes}
            memberships = read_table(directory / "memberships.tsv")
            cores = read_table(directory / "cores.tsv")
            for row in modules:
                members = row["members"].split(";")
                if not set(members) <= candidates:
                    raise ValueError("Noncandidate entered module discovery")
                if set(members) != {r["group"] for r in memberships if r["module"] == row["module"]}:
                    raise ValueError("Membership tables disagree")
                internal = [pairs[frozenset((a, b))] for a, b in combinations(members, 2)]
                for key in ("ari", "r2", "st_ari_median", "st_r2_median", "binary_n",
                            "binary_fraction_of_joint", "both_variable_sts", "within_st_r2"):
                    check_stat(row, key, [p[key] for p in internal])
                score = np.array([float(p[metric]) for p in internal])
                if not np.all(np.isfinite(score)):
                    raise ValueError("Undefined internal module pair")
                cohesion = score.mean() if row["method"] == "average" else score.min()
                if cohesion < float(row["threshold"])-1e-10:
                    raise ValueError("Module violates linkage cohesion")
                low, high = min(index[g] for g in members), max(index[g] for g in members)
                expected_probes = {loci[i]["group"] for i in range(low, high+1)} - set(members)
                observed = {p["probe"] for p in probes if p["module"] == row["module"]}
                if observed != expected_probes:
                    raise ValueError("Intervening probe coverage mismatch")
                checked_modules += 1
                base = {k: row[k] for k in ("region", "metric", "method", "threshold", "module", "loci", "start", "end", "members")}
                for mode in ("all_families", "top_two"):
                    complete = [r for r in families if all(r[g] != "" and
                                (mode == "all_families" or r[g] in ("1", "2")) for g in members)]
                    patterns = Counter(";".join(r[g] for g in members) for r in complete)
                    profile_summaries.append(dict(base, mode=mode, joint_genomes=len(complete),
                                                 fraction_of_cohort=len(complete)/len(families),
                                                 distinct_profiles=len(patterns),
                                                 top_two_profiles_fraction=sum(c for _, c in patterns.most_common(2))/len(complete) if complete else None))
                    profile_rows.extend(dict(base, mode=mode, rank=i, genomes=n, family_pattern=p)
                                        for i, (p, n) in enumerate(patterns.most_common(), 1))
                background = [p for p in probes if p["module"] == row["module"] and p["role"] == "background"]
                result = dict(base, background_loci=len(background))
                for score in ("ari", "r2", "st_ari_median", "st_r2_median"):
                    informative = [p for p in background if int(p[f"{score}_defined"]) > 0]
                    result[f"background_{score}_informative"] = len(informative)
                    result[f"background_{score}_median_ge_cut"] = sum(float(p[f"{score}_median"]) >= float(row["threshold"]) for p in informative)
                    result[f"background_{score}_all_members_ge_cut"] = sum(
                        int(p[f"{score}_defined"]) == len(members) and float(p[f"{score}_min"]) >= float(row["threshold"])
                        for p in informative)
                common = []
                for p in background:
                    counts = Counter(r[p["probe"]] for r in families if r[p["probe"]] != "")
                    if counts.get("2", 0) >= 10 and counts.get("2", 0)/sum(counts.values()) >= .05:
                        common.append(p)
                result["background_common_second_family"] = len(common)
                result["common_background_r2_defined"] = sum(int(p["r2_defined"]) > 0 for p in common)
                result["common_background_r2_median_ge_cut"] = sum(
                    p["r2_median"] != "" and float(p["r2_median"]) >= float(row["threshold"]) for p in common)
                summary.append(result)
                for core in (r for r in cores if r["module"] == row["module"]):
                    core_members = core["members"].split(";")
                    if not set(core_members) <= set(members):
                        raise ValueError("Core outside module")
                    internal_core = [pairs[frozenset((a, b))] for a, b in combinations(core_members, 2)]
                    if any(p[metric] == "" or float(p[metric]) < float(row["threshold"])-1e-10 for p in internal_core):
                        raise ValueError("Core violates complete-linkage threshold")
                    for probe in (p for p in probes if p["module"] == row["module"]):
                        hits = [pairs[frozenset((probe["probe"], g))] for g in core_members]
                        core_row = dict(base, core=core["core"], core_loci=len(core_members),
                                        core_members=core["members"], probe=probe["probe"], role=probe["role"])
                        for key in ("ari", "r2", "st_ari_median", "st_r2_median",
                                    "binary_n", "binary_fraction_of_joint"):
                            core_row.update(stats((value(h, key) for h in hits), key))
                        core_probe_rows.append(core_row)
            for row in probes:
                members = lookup[row["module"]]["members"].split(";")
                role = "other_candidate" if row["probe"] in candidates else "background"
                if row["role"] != role:
                    raise ValueError("Wrong probe role")
                hits = [pairs[frozenset((row["probe"], g))] for g in members]
                for key in ("ari", "r2", "st_ari_median", "st_r2_median", "binary_n",
                            "binary_fraction_of_joint", "st_binary_n_median", "both_variable_sts"):
                    check_stat(row, key, [h[key] for h in hits])
                counts = Counter(r[row["probe"]] for r in families if r[row["probe"]] != "")
                comparable = []
                for hit in hits:
                    a, b, c, d = (int(hit[k]) for k in ("n11", "n12", "n21", "n22"))
                    margins = (a+b, c+d) if hit["group1"] == row["probe"] else (a+c, b+d)
                    other = (a+c, b+d) if hit["group1"] == row["probe"] else (a+b, c+d)
                    total = a+b+c+d
                    if total and min(margins) >= 10 and min(other) >= 10 and min(margins)/total >= .05 and min(other)/total >= .05:
                        comparable.append(hit)
                info = dict(region=region, metric=metric, module=row["module"], probe=row["probe"], role=row["role"],
                            callable=sum(counts.values()), families=len(counts),
                            family2_genomes=counts.get("2", 0), family2_frequency=counts.get("2", 0)/sum(counts.values()),
                            nonmodal_frequency=1-max(counts.values())/sum(counts.values()),
                            common_binary_margin_pairs=len(comparable), module_members=len(members))
                info.update(stats((value(h, "r2") for h in comparable), "common_margin_r2"))
                information.append(info)
                checked_probes += 1
            for row in long_pairs:
                expected = pairs[frozenset((row["probe"], row["member"]))]
                if (row["module"], row["probe"]) not in probe_lookup:
                    raise ValueError("Unknown probe pair")
                for key in ("ari", "r2", "binary_n", "st_ari_median", "st_r2_median"):
                    if row[key] != expected[key]:
                        raise ValueError("Probe pair differs from verified regional data")
                checked_pairs += 1
    write_rows(OUT / "background_summary.tsv", list(summary[0]), summary)
    write_rows(OUT / "profile_summary.tsv", list(profile_summaries[0]), profile_summaries)
    write_rows(OUT / "profiles.tsv", list(profile_rows[0]), profile_rows)
    write_rows(OUT / "core_probe_summary.tsv", list(core_probe_rows[0]), core_probe_rows)
    write_rows(OUT / "probe_information.tsv", list(information[0]), information)
    result = dict(verified_modules=checked_modules, verified_probes=checked_probes,
                  verified_probe_member_pairs=checked_pairs, script_sha256=sha256(Path(__file__)))
    (OUT / "verification.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
