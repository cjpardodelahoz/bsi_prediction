#!/usr/bin/env python3
"""Verify and collect high-accuracy alignment sensitivity results."""

import json

from family_screen import ROOT, write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256


def main():
    root = ROOT / "accurate"
    ranking_hash = sha256(ROOT / "report/candidate_ranking.tsv")
    results, comparisons = [], []
    for task in range(1, 12):
        folder = root / str(task)
        if not (folder / "complete.tsv").is_file():
            raise ValueError(f"Accurate alignment task {task} incomplete")
        result = json.loads((folder / "result.json").read_text())
        if result["task"] != task:
            raise ValueError(f"Accurate task identity mismatch: {task}")
        if result["status"] != "no_candidate":
            if result["ranking_sha256"] != ranking_hash:
                raise ValueError(f"Ranking changed for accurate task {task}")
            comparisons.extend(read_table(folder / "comparisons.tsv"))
            results.append(result)
    if not results or results[0]["group"] != "clust_2771":
        raise ValueError("Pbp1B control missing")
    write_rows(root / "results.tsv", list(results[0]), results)
    write_rows(root / "comparisons.tsv",
               ("group", "method", "threshold", "shared_genomes", "adjusted_rand"), comparisons)
    (root / "complete.tsv").write_text("status\ncomplete\n")
    print(f"Verified {len(results)} high-accuracy alignment comparisons")


if __name__ == "__main__":
    main()
