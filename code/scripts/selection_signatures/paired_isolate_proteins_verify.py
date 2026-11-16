#!/usr/bin/env python3
"""Independently verify alignment summaries and export phenotype-prioritization views."""

import json
from itertools import combinations
from pathlib import Path

from Bio import SeqIO

from family_screen import write_rows
from paired_isolate_proteins import AA, OUT, ROOT, SAMPLES
from pgap2_grid import read_table
from prepare_selection_cohort import sha256


def main():
    if not (OUT / "complete.tsv").exists():
        raise ValueError("Isolate analysis incomplete")
    summary = json.loads((OUT / "summary.json").read_text())
    for path, digest in summary["inputs"].items():
        if sha256(ROOT / path) != digest:
            raise ValueError(f"Changed input {path}")
    proteins = {r.id: str(r.seq) for r in SeqIO.parse(OUT / "proteins.faa", "fasta")}
    metadata = {r["protein"]: r for r in read_table(OUT / "proteins.tsv")}
    rows = read_table(OUT / "all_quartets.tsv")
    seen = set()
    site_rows = read_table(OUT / "shared_sites.tsv")
    expected_sites = set()
    for row in rows:
        members = [row[f"{s}_protein"] for s in SAMPLES]
        if seen.intersection(members):
            raise ValueError("Reused ortholog")
        seen.update(members)
        msa = OUT / "alignments" / (metadata[row["anchor"]]["locus_tag"]+".afa")
        aligned = {r.id: str(r.seq) for r in SeqIO.parse(msa, "fasta")}
        sequences = [aligned[p] for p in members]
        if len(set(map(len, sequences))) != 1:
            raise ValueError("Unequal alignment lengths")
        for p in members:
            if aligned[p].replace("-", "") != proteins[p]:
                raise ValueError("Protein/alignment mismatch")
        columns = list(zip(*sequences))
        shared = [i for i, c in enumerate(columns) if set(c) <= AA and c[0] == c[2]
                  and c[1] == c[3] and c[0] != c[1]]
        gaps = [i for i, c in enumerate(columns) if set(c) <= AA | {"-"} and "-" in c
                and c[0] == c[2] and c[1] == c[3] and c[0] != c[1]]
        if len(shared) != int(row["shared_phenotype_substitutions"]) or len(gaps) != int(row["shared_phenotype_gap_columns"]):
            raise ValueError("Shared-column counts disagree")
        for kind, indices in (("substitution", shared), ("gap_column", gaps)):
            for i in indices:
                position = sum(c != "-" for c in sequences[0][:i+1]) if sequences[0][i] != "-" else ""
                expected_sites.add((row["anchor"], kind, str(i+1), str(position), columns[i][0], columns[i][1]))
        for i, j in combinations(range(4), 2):
            pairs = [(c[i], c[j]) for c in columns if c[i] in AA and c[j] in AA]
            key = f"{SAMPLES[i]}__{SAMPLES[j]}"
            if len(pairs) != int(row[key+"_comparable"]) or sum(a != b for a, b in pairs) != int(row[key+"_differences"]):
                raise ValueError("Pairwise distances disagree")
        original = [proteins[p] for p in members]
        exact = original[0] == original[2] and original[1] == original[3] and original[0] != original[1]
        both_differ = original[0] != original[1] and original[2] != original[3]
        if int(row["exact_phenotype_alleles"]) != int(exact) or int(row["both_patient_pairs_differ"]) != int(both_differ):
            raise ValueError("Whole-protein pattern mismatch")
        row["ambiguous_residues"] = sum(sum(a not in AA for a in seq) for seq in original)
        row["all_four_comparable_fraction_of_alignment"] = int(row["all_four_comparable"])/len(columns)
        within = [row["cp18__cp4.2_distance"], row["cp30__cp10.2_distance"]]
        between = [row[k+"_distance"] for k in ("cp18__cp30", "cp18__cp10.2", "cp30__cp4.2", "cp4.2__cp10.2")]
        row["phenotype_distance_separation"] = (
            min(map(float, between))-max(map(float, within)) if all(x != "" for x in within+between) else "")
        common_columns = [c for c in columns if set(c) <= AA]
        common_distances = {(i, j): sum(c[i] != c[j] for c in common_columns)/len(common_columns)
                            for i, j in combinations(range(4), 2)} if common_columns else {}
        row["common_site_phenotype_distance_separation"] = (
            min(common_distances[p] for p in ((0, 1), (0, 3), (1, 2), (2, 3))) -
            max(common_distances[p] for p in ((0, 2), (1, 3))) if common_columns else "")
        families = [row[f"{s}_exact_public_family"] for s in SAMPLES]
        row["exact_public_family_phenotype_pattern"] = (
            int(families[0] == families[2] and families[1] == families[3] and families[0] != families[1])
            if all(families) else "")
        row["shared_substitution_fraction"] = len(shared)/int(row["all_four_comparable"]) if int(row["all_four_comparable"]) else ""
    observed_sites = {(r["anchor"], r["kind"], r["alignment_column"], r["cp18_residue"], r["fast_state"], r["slow_state"])
                      for r in site_rows}
    if observed_sites != expected_sites or len(observed_sites) != len(site_rows):
        raise ValueError("Site table mismatch or duplicates")
    unassigned = {r["protein"] for r in read_table(OUT / "unassigned_proteins.tsv")}
    if seen & unassigned or seen | unassigned != set(proteins):
        raise ValueError("Incomplete proteome accounting")
    candidates = read_table(OUT / "all_discovery_candidates.tsv")
    if len(candidates) != 223 or len({r["group"] for r in candidates}) != 223:
        raise ValueError("Incomplete discovery-candidate accounting")
    selected = [r for r in rows if int(r["shared_phenotype_substitutions"]) or int(r["shared_phenotype_gap_columns"])]
    write_rows(OUT / "prioritization.tsv", list(rows[0]), selected)
    write_rows(OUT / "prioritization_discovery.tsv", list(rows[0]), [r for r in selected if r["discovery_candidate"] == "1"])
    shortlist = []
    for r in selected:
        shortlist.append({key: r[key] for key in (
            "anchor", "gene", "product", "public_group", "discovery_candidate", "discovery_rank",
            "shared_phenotype_substitutions", "shared_phenotype_gap_columns",
            "all_four_comparable", "shared_substitution_fraction", "exact_phenotype_alleles",
            "common_site_phenotype_distance_separation", "exact_public_family_phenotype_pattern",
            "cp18__cp30_differences", "cp4.2__cp10.2_differences",
            "cp18__cp4.2_differences", "cp30__cp10.2_differences")})
    write_rows(OUT / "shortlist.tsv", list(shortlist[0]), shortlist)
    result = dict(verified_quartets=len(rows), verified_shared_sites=len(site_rows),
                  accounted_proteins=len(proteins), discovery_candidates=223,
                  script_sha256=sha256(Path(__file__)))
    (OUT / "verification.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
