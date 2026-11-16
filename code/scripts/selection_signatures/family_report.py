#!/usr/bin/env python3
"""Verify completed family-screen tasks and collate auditable summaries."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from pgap2_grid import read_table
from prepare_selection_cohort import sha256

PROJECT = Path("/data1/xavierj/carlos/bsi_prediction")
ROOT = PROJECT / "analyses/selection_signatures/family_discovery"
AUDIT = PROJECT / "analyses/selection_signatures/family_discovery_audit"
SCRIPTS = PROJECT / "code/scripts/selection_signatures"


def write_rows(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    if not (ROOT / "prepared.tsv").is_file():
        raise ValueError("Inputs not prepared")
    provenance = json.loads((ROOT / "provenance.json").read_text())
    if sha256(ROOT / "loci.tsv") != provenance["loci_sha256"]:
        raise ValueError("Locus list changed")
    loci = read_table(ROOT / "loci.tsv")
    tasks = defaultdict(list)
    for row in loci:
        tasks[int(row["task"])].append(row)
    output = ROOT / "report"
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite {output}")
    metrics, all_families, stability, exact = [], [], [], []
    pbp_cross = Counter()
    pbp_hits = {r["accession"]: r["classification"] for r in read_table(
        PROJECT / "analyses/selection_signatures/pgap2_default/pbp1b_check/best_hits.tsv")}
    for task, expected in sorted(tasks.items()):
        directory = ROOT / "tasks" / str(task)
        if not (directory / "complete.tsv").is_file():
            raise ValueError(f"Task {task} is incomplete")
        task_prov = json.loads((directory / "provenance.json").read_text())
        if (task_prov["groups"] != [r["group"] for r in expected]
                or task_prov["loci_sha256"] != provenance["loci_sha256"]
                or task_prov["script_sha256"] != sha256(SCRIPTS / "family_screen.py")):
            raise ValueError(f"Task {task} provenance mismatch")
        for expected_row in expected:
            group = expected_row["group"]
            locus = directory / group
            if not (locus / "complete.tsv").is_file():
                raise ValueError(f"Locus {group} incomplete")
            metric = json.loads((locus / "metrics.json").read_text())
            if (metric["group"] != group or metric["original_callable"] != int(expected_row["callable"])
                    or metric["original_unique_proteins"] != int(expected_row["unique_proteins"])):
                raise ValueError(f"Locus audit counts disagree: {group}")
            locus_stability = read_table(locus / "stability.tsv")
            assignments = read_table(locus / "assignments.tsv")
            if metric["clustering_status"] == "ok":
                if len(locus_stability) != 12 or len(assignments) != 12 * metric["callable"]:
                    raise ValueError(f"Incomplete cluster assignments: {group}")
                combo = Counter((r["method"], r["threshold"]) for r in assignments)
                if len(combo) != 12 or any(count != metric["callable"] for count in combo.values()):
                    raise ValueError(f"Unequal assignment counts: {group}")
            elif assignments or locus_stability:
                raise ValueError(f"Unclusterable locus has assignments: {group}")
            if group == "clust_2771":
                for row in assignments:
                    pbp_cross[(row["method"], row["threshold"], row["family"],
                               pbp_hits[row["accession"]])] += 1
            metrics.append(metric)
            stability.extend(locus_stability)
            all_families.extend(read_table(locus / "families.tsv"))
            exact.extend(read_table(locus / "exact_variants.tsv"))
    if len(metrics) != provenance["loci"]:
        raise ValueError("Incomplete locus collection")
    # Compare each locus with others of similar aligned length and fourfold-site
    # diversity; this is descriptive, not a population-genetic null model.
    for metric in metrics:
        peers = []
        if (metric["mean_pairwise_aa"] is not None and metric["pi4"] is not None
                and metric["pi4"] > 0 and metric["pi4_sites"] >= 20):
            for other in metrics:
                if (other["group"] != metric["group"] and other["mean_pairwise_aa"] is not None
                        and other["pi4"] is not None and other["pi4_sites"] >= 20
                        and 0.5 * metric["alignment_length"] <= other["alignment_length"] <= 2 * metric["alignment_length"]
                        and 0.5 * metric["pi4"] <= other["pi4"] <= 2 * metric["pi4"]):
                    peers.append(other["mean_pairwise_aa"])
        metric["matched_background_loci"] = len(peers)
        metric["matched_aa_percentile"] = (
            sum(value <= metric["mean_pairwise_aa"] for value in peers) / len(peers)
            if len(peers) >= 20 else None
        )
    output.mkdir()
    write_rows(output / "locus_metrics.tsv", list(metrics[0]), metrics)
    stability_fields = list(stability[0]) if stability else []
    if not stability_fields:
        raise ValueError("No loci were clusterable")
    write_rows(output / "stability.tsv", stability_fields, stability)
    write_rows(output / "families.tsv", list(all_families[0]), all_families)
    write_rows(output / "exact_variants.tsv", list(exact[0]), exact)
    write_rows(output / "pbp1b_class_cross.tsv",
               ("method", "threshold", "family", "sequence_class", "genomes"),
               [dict(method=k[0], threshold=k[1], family=k[2], sequence_class=k[3], genomes=v)
                for k, v in sorted(pbp_cross.items())])
    by_group = defaultdict(list)
    for row in stability:
        if row["method"] == "complete":
            by_group[row["group"]].append(row)
    ranking = []
    for metric in metrics:
        rows = sorted(by_group[metric["group"]], key=lambda r: float(r["threshold"]))
        run = longest = 0
        previous_candidate = False
        for row in rows:
            candidate = 2 <= int(row["major_families"]) <= 4
            connected = candidate and previous_candidate and row["adjacent_ari"] and float(row["adjacent_ari"]) >= .95
            run = run + 1 if connected else 1 if candidate else 0
            longest = max(longest, run)
            previous_candidate = candidate
        selected = next((r for r in rows if float(r["threshold"]) == .01), None)
        ranking.append(dict(group=metric["group"], clustering_status=metric["clustering_status"],
                            callable=metric["callable"], overlap_excluded=metric["overlap_excluded"],
                            stable_2_to_4_thresholds=longest,
                            major_families_at_1pct=selected["major_families"] if selected else "",
                            f2_at_1pct=selected["f2"] if selected else "",
                            linkage_ari_at_1pct=selected["linkage_ari"] if selected else "",
                            st_balanced_f2_at_1pct=selected["st_balanced_f2_median"] if selected else "",
                            major_within_mean_at_1pct=selected["major_within_mean"] if selected else "",
                            major_between_mean_at_1pct=selected["major_between_mean"] if selected else "",
                            mean_pairwise_aa=metric["mean_pairwise_aa"], nt_pi=metric["nt_pi"],
                            pi4=metric["pi4"], pi4_sites=metric["pi4_sites"],
                            matched_background_loci=metric["matched_background_loci"],
                            matched_aa_percentile=metric["matched_aa_percentile"]))
    ranking.sort(key=lambda r: (-r["stable_2_to_4_thresholds"],
                                -float(r["f2_at_1pct"] or 0), r["group"]))
    write_rows(output / "candidate_ranking.tsv", list(ranking[0]), ranking)
    summary = dict(loci=len(metrics), clustering_status=dict(Counter(r["clustering_status"] for r in metrics)),
                   stable_2_or_more=sum(r["stable_2_to_4_thresholds"] >= 2 for r in ranking),
                   pbp1b=next(r for r in ranking if r["group"] == "clust_2771"),
                   loci_sha256=provenance["loci_sha256"],
                   screen_sha256=sha256(SCRIPTS / "family_screen.py"))
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
