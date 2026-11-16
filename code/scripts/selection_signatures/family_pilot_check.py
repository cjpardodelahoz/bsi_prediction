#!/usr/bin/env python3
"""Verify pilot outputs and record, without tuning to, the Pbp1B control."""

import json
from collections import Counter
from pathlib import Path

from pgap2_grid import read_table
from prepare_selection_cohort import sha256

PROJECT = Path("/data1/xavierj/carlos/bsi_prediction")
ROOT = PROJECT / "analyses/selection_signatures/family_discovery"
SCRIPT = PROJECT / "code/scripts/selection_signatures/family_screen.py"


def main():
    provenance = json.loads((ROOT / "provenance.json").read_text())
    loci = read_table(ROOT / "loci.tsv")
    for task in (1, 20):
        path = ROOT / "tasks" / str(task)
        if not (path / "complete.tsv").is_file():
            raise ValueError(f"Pilot task {task} is incomplete")
        info = json.loads((path / "provenance.json").read_text())
        expected = [r["group"] for r in loci if int(r["task"]) == task]
        if (info["groups"] != expected or info["loci_sha256"] != provenance["loci_sha256"]
                or info["script_sha256"] != sha256(SCRIPT)):
            raise ValueError(f"Pilot provenance mismatch for task {task}")
        for group in expected:
            if not (path / group / "complete.tsv").is_file():
                raise ValueError(f"Pilot locus {group} incomplete")
    pbp = ROOT / "tasks/20/clust_2771"
    metric = json.loads((pbp / "metrics.json").read_text())
    if metric["original_callable"] != 637 or metric["original_unique_proteins"] != 64:
        raise ValueError("Pbp1B calls do not match locus audit")
    hits = {r["accession"]: r["classification"] for r in read_table(
        PROJECT / "analyses/selection_signatures/pgap2_default/pbp1b_check/best_hits.tsv")}
    assignments = read_table(pbp / "assignments.tsv")
    counts = Counter((r["threshold"], r["family"], hits[r["accession"]])
                     for r in assignments if r["method"] == "complete")
    report = {
        "status": "verified",
        "pilot_tasks": [1, 20],
        "cds_status": provenance["cds_status"],
        "pbp1b_metrics": metric,
        "pbp1b_class_counts": [
            dict(threshold=k[0], family=k[1], sequence_class=k[2], genomes=v)
            for k, v in sorted(counts.items())
        ],
    }
    (ROOT / "pilot_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
