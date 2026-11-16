#!/usr/bin/env python3
"""Audit unresolved discovery loci without choosing arbitrarily between identical copies."""

import json
import subprocess
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from Bio import SeqIO

from family_screen import write_rows
from paired_isolate_proteins import AA, OUT, SAMPLES, alignment_metrics, hits
from pgap2_grid import read_table
from prepare_selection_cohort import sha256


def main():
    proteins = {r.id: str(r.seq) for r in SeqIO.parse(OUT / "proteins.faa", "fasta")}
    scores = defaultdict(dict)
    for h in hits(OUT / "isolate_hits.tsv"):
        q, t = h["query"], h["target"]
        if q.split("|")[0] != t.split("|")[0]:
            scores[(q, t.split("|")[0])][t] = max(scores[(q, t.split("|")[0])].get(t, 0), float(h["score"]))
    best = {}
    for key, values in scores.items():
        top = max(values.values())
        best[key] = sorted(p for p, score in values.items() if score == top)
    directory = OUT / "unresolved_candidate_alignments"
    directory.mkdir(exist_ok=True)
    output = []
    for candidate in read_table(OUT / "all_discovery_candidates.tsv"):
        if candidate["accepted_quartets"] != "0":
            continue
        anchor = candidate["cp18"]
        if not anchor or ";" in anchor:
            raise ValueError("Expected one mapped CP18 anchor for unresolved candidate")
        copies = [[anchor]] + [best.get((anchor, s), []) for s in SAMPLES[1:]]
        row = dict(group=candidate["group"], rank=candidate["rank"], anchor=anchor,
                   status="unresolved", cp18=anchor,
                   **{s: ";".join(p) for s, p in zip(SAMPLES[1:], copies[1:])},
                   patient1044_identical=int(proteins[candidate["cp4.2"]] == proteins[candidate["cp10.2"]]),
                   shared_phenotype_substitutions="", shared_phenotype_gap_columns="",
                   exact_phenotype_alleles="", cp18_cp30_differences="", cp4_cp10_differences="")
        if not all(copies):
            row["status"] = "missing_full_coverage_hit"
            output.append(row)
            continue
        if any(len({proteins[p] for p in group}) != 1 for group in copies):
            row["status"] = "different_sequences_tied"
            output.append(row)
            continue
        members = [group[0] for group in copies]
        reciprocal = True
        for a, b in combinations(members, 2):
            for q, t in ((a, b), (b, a)):
                alternatives = best.get((q, t.split("|")[0]), [])
                if not alternatives or {proteins[p] for p in alternatives} != {proteins[t]}:
                    reciprocal = False
        if not reciprocal:
            row["status"] = "not_sequence_reciprocal"
            output.append(row)
            continue
        row["status"] = "identical_copy_sequence_sensitivity"
        fasta, msa = directory / f"{candidate['group']}.faa", directory / f"{candidate['group']}.afa"
        with fasta.open("w") as handle:
            for sample, p in zip(SAMPLES, members):
                handle.write(f">{sample}\n{proteins[p]}\n")
        with msa.open("w") as handle, (directory / f"{candidate['group']}.log").open("w") as log:
            subprocess.run(["mafft", "--auto", "--thread", "1", str(fasta)], stdout=handle, stderr=log, check=True)
        aligned = {r.id: str(r.seq) for r in SeqIO.parse(msa, "fasta")}
        if any(aligned[s].replace("-", "") != proteins[p] for s, p in zip(SAMPLES, members)):
            raise ValueError("Supplemental alignment changed proteins")
        metrics, shared, gaps = alignment_metrics([aligned[s] for s in SAMPLES])
        # Check the diagnostic pattern directly, separately from its producer.
        columns = list(zip(*(aligned[s] for s in SAMPLES)))
        expected = sum(set(c) <= AA and c[0] == c[2] and c[1] == c[3] and c[0] != c[1] for c in columns)
        if expected != len(shared):
            raise ValueError("Supplemental shared-site mismatch")
        row.update(shared_phenotype_substitutions=len(shared), shared_phenotype_gap_columns=len(gaps),
                   exact_phenotype_alleles=metrics["exact_phenotype_alleles"],
                   cp18_cp30_differences=metrics["cp18__cp30_differences"],
                   cp4_cp10_differences=metrics["cp4.2__cp10.2_differences"])
        output.append(row)
    write_rows(OUT / "unresolved_candidate_review.tsv", list(output[0]), output)
    (OUT / "unresolved_candidate_review.json").write_text(json.dumps({
        "reviewed": len(output),
        "identical_copy_sequence_comparisons": sum(r["status"] == "identical_copy_sequence_sensitivity" for r in output),
        "script_sha256": sha256(Path(__file__)),
    }, indent=2)+"\n")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
