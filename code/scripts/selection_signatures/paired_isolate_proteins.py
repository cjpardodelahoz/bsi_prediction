#!/usr/bin/env python3
"""Screen four cultured-isolate proteomes for replicated phenotype-pattern changes."""

import argparse
import hashlib
import json
import subprocess
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from Bio import SeqIO

from family_screen import ROOT, write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256

PROJECT = ROOT.parents[2]
OUT = ROOT / "paired_isolates"
SAMPLES = ("cp18", "cp30", "cp4.2", "cp10.2")
AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
HIT_FIELDS = ("query", "target", "identity", "length", "qlen", "tlen",
              "qstart", "qend", "tstart", "tend", "score", "evalue")


def source(sample):
    directory = "prokka_isolates" if sample in ("cp18", "cp30") else "prokka_isolates_1044"
    return PROJECT / "analyses/enterococcus_diversity_III" / directory / sample / f"{sample}.gbk"


def prepare():
    OUT.mkdir(exist_ok=False)
    rows = []
    with (OUT / "proteins.faa").open("w") as handle:
        for sample in SAMPLES:
            for record in SeqIO.parse(source(sample), "genbank"):
                for feature in record.features:
                    if feature.type != "CDS" or "translation" not in feature.qualifiers:
                        continue
                    q = feature.qualifiers
                    tag = q["locus_tag"][0]
                    sequence = q["translation"][0].replace(" ", "").removesuffix("*")
                    identifier = f"{sample}|{tag}"
                    if not sequence or any(r["protein"] == identifier for r in rows):
                        raise ValueError(f"Empty or duplicate protein: {identifier}")
                    handle.write(f">{identifier}\n{sequence}\n")
                    rows.append(dict(protein=identifier, sample=sample, patient="1179" if sample in SAMPLES[:2] else "1044",
                                     phenotype="fast" if sample in ("cp18", "cp4.2") else "slow",
                                     locus_tag=tag, contig=record.id, start=int(feature.location.start)+1,
                                     end=int(feature.location.end), strand=feature.location.strand,
                                     gene=q.get("gene", [""])[0], product=q.get("product", [""])[0],
                                     length=len(sequence), protein_sha256=hashlib.sha256(sequence.encode()).hexdigest()))
    write_rows(OUT / "proteins.tsv", list(rows[0]), rows)
    (OUT / "input_provenance.json").write_text(json.dumps({
        "samples": SAMPLES, "sources": {str(source(s)): sha256(source(s)) for s in SAMPLES},
        "public_proteins_sha256": sha256(ROOT / "reference_candidates/all_loci.faa"),
        "script_sha256": sha256(Path(__file__)),
    }, indent=2)+"\n")


def hits(path):
    with path.open() as handle:
        for line in handle:
            row = dict(zip(HIT_FIELDS, line.rstrip().split("\t")))
            if len(row) != len(HIT_FIELDS):
                raise ValueError(f"Malformed hit in {path}")
            if (float(row["identity"]) >= 80 and float(row["evalue"]) <= 1e-10
                    and (int(row["qend"])-int(row["qstart"])+1)/int(row["qlen"]) >= .8
                    and (int(row["tend"])-int(row["tstart"])+1)/int(row["tlen"]) >= .8):
                yield row


def unique_best(scores):
    if not scores:
        return None
    best = max(scores.values())
    winners = [key for key, value in scores.items() if value == best]
    return winners[0] if len(winners) == 1 else None


def alignment_metrics(aligned):
    """Order: fast1179, slow1179, fast1044, slow1044."""
    if len(aligned) != 4 or len({len(s) for s in aligned}) != 1:
        raise ValueError("Expected four equally aligned proteins")
    shared, gap_shared, variable, comparable = [], [], 0, 0
    coordinates = [0]*4
    for column, residues in enumerate(zip(*aligned), 1):
        for i, residue in enumerate(residues):
            coordinates[i] += residue != "-"
        if all(r in AA for r in residues):
            comparable += 1
            variable += len(set(residues)) > 1
            if residues[0] == residues[2] and residues[1] == residues[3] and residues[0] != residues[1]:
                shared.append((column, coordinates[0], residues[0], residues[1]))
        elif all(r in AA or r == "-" for r in residues):
            if residues[0] == residues[2] and residues[1] == residues[3] and residues[0] != residues[1]:
                gap_shared.append((column, coordinates[0] if residues[0] != "-" else "", residues[0], residues[1]))
    result = dict(alignment_length=len(aligned[0]), all_four_comparable=comparable,
                  variable_comparable_columns=variable, shared_phenotype_substitutions=len(shared),
                  shared_phenotype_gap_columns=len(gap_shared))
    for i, j in combinations(range(4), 2):
        a = [(x, y) for x, y in zip(aligned[i], aligned[j]) if x in AA and y in AA]
        mismatch = sum(x != y for x, y in a)
        name = f"{SAMPLES[i]}__{SAMPLES[j]}"
        result[f"{name}_comparable"] = len(a)
        result[f"{name}_differences"] = mismatch
        result[f"{name}_distance"] = mismatch/len(a) if a else None
    ungapped = [s.replace("-", "") for s in aligned]
    result["exact_phenotype_alleles"] = int(ungapped[0] == ungapped[2] and ungapped[1] == ungapped[3]
                                            and ungapped[0] != ungapped[1])
    result["both_patient_pairs_differ"] = int(ungapped[0] != ungapped[1] and ungapped[2] != ungapped[3])
    return result, shared, gap_shared


def analyze():
    provenance = json.loads((OUT / "input_provenance.json").read_text())
    for path, digest in provenance["sources"].items():
        if sha256(Path(path)) != digest:
            raise ValueError(f"Changed input {path}")
    proteins = {r.id: str(r.seq) for r in SeqIO.parse(OUT / "proteins.faa", "fasta")}
    metadata = {r["protein"]: r for r in read_table(OUT / "proteins.tsv")}
    scores = defaultdict(dict)
    for h in hits(OUT / "isolate_hits.tsv"):
        q, t = h["query"], h["target"]
        if q.split("|")[0] != t.split("|")[0]:
            key = (q, t.split("|")[0])
            scores[key][t] = max(scores[key].get(t, 0), float(h["score"]))
    best = {key: unique_best(value) for key, value in scores.items()}
    # Aggregate public alleles at the orthogroup level, as in reference mapping.
    by_protein, by_group = defaultdict(dict), defaultdict(dict)
    for h in hits(OUT / "public_hits.tsv"):
        group, protein, score = h["query"].split("|")[0], h["target"], float(h["score"])
        by_protein[protein][group] = max(by_protein[protein].get(group, 0), score)
        key = (group, protein.split("|")[0])
        by_group[key][protein] = max(by_group[key].get(protein, 0), score)
    mapped = {}
    mapping_rows = []
    for protein in proteins:
        group = unique_best(by_protein[protein])
        status = "no_eligible_hit"
        if by_protein[protein]:
            status = "ambiguous_best_group" if group is None else "nonreciprocal"
        if group and unique_best(by_group[(group, protein.split("|")[0])]) == protein:
            mapped[protein] = group
            status = "reciprocal_best"
        mapping_rows.append(dict(protein=protein, public_group=mapped.get(protein, ""), mapping_status=status))
    write_rows(OUT / "public_mapping.tsv", list(mapping_rows[0]), mapping_rows)
    ranking = {r["group"]: r for r in read_table(ROOT / "discrete_ranking_1pct/ranking_st.tsv")}
    reference = {r["group"]: r for r in read_table(ROOT / "reference_candidates/locus_reference_mapping.tsv")}
    review = {r["group"]: r for r in read_table(ROOT / "reference_candidates/top_loci_functional_review.tsv")}
    task = {r["group"]: r["task"] for r in read_table(ROOT / "loci.tsv")}
    family_cache = {}
    rows, sites, audit, used = [], [], [], set()
    align_dir = OUT / "alignments"
    align_dir.mkdir(exist_ok=True)
    for anchor in (p for p in proteins if p.startswith("cp18|")):
        members = [anchor] + [best.get((anchor, sample)) for sample in SAMPLES[1:]]
        status = "accepted"
        if not all(members):
            status = "missing_or_tied_best_hit"
        elif any(best.get((a, b.split("|")[0])) != b or best.get((b, a.split("|")[0])) != a
                 for a, b in combinations(members, 2)):
            status = "not_all_pairs_reciprocal"
        audit.append(dict(anchor=anchor, status=status, **dict(zip(SAMPLES, [p or "" for p in members]))))
        if status != "accepted":
            continue
        if used.intersection(members):
            raise ValueError("Protein reused in ortholog quartet")
        used.update(members)
        tag = metadata[anchor]["locus_tag"]
        fasta, msa = align_dir / f"{tag}.faa", align_dir / f"{tag}.afa"
        with fasta.open("w") as handle:
            for p in members:
                handle.write(f">{p}\n{proteins[p]}\n")
        with msa.open("w") as output, (align_dir / f"{tag}.log").open("w") as log:
            subprocess.run(["mafft", "--auto", "--thread", "1", str(fasta)], stdout=output, stderr=log, check=True)
        aligned = {r.id: str(r.seq) for r in SeqIO.parse(msa, "fasta")}
        if set(aligned) != set(members) or any(aligned[p].replace("-", "") != proteins[p] for p in members):
            raise ValueError("Alignment changed proteins")
        metrics, shared, gaps = alignment_metrics([aligned[p] for p in members])
        assignments = [mapped.get(p, "") for p in members]
        group = assignments[0] if assignments[0] and len(set(assignments)) == 1 else ""
        row = dict(anchor=anchor, gene=metadata[anchor]["gene"], product=metadata[anchor]["product"],
                   public_group=group, mapping_consistent_all_four=int(bool(group)),
                   discovery_candidate=int(group in ranking), discovery_rank=ranking.get(group, {}).get("rank", ""),
                   preliminary_gene_label=review.get(group, {}).get("preliminary_gene_label", ""),
                   reference_start=reference.get(group, {}).get("start", ""),
                   reference_product=reference.get(group, {}).get("reference_product", ""), **metrics)
        if group and group not in family_cache:
            family_cache[group] = {r["protein_sha256"]: r["family"] for r in
                                   read_table(ROOT / "tasks" / task[group] / group / "assignments.tsv")
                                   if r["method"] == "complete" and float(r["threshold"]) == .01}
        for sample, p, mapped_group in zip(SAMPLES, members, assignments):
            row[f"{sample}_protein"] = p
            row[f"{sample}_length"] = len(proteins[p])
            row[f"{sample}_public_group"] = mapped_group
            row[f"{sample}_exact_public_family"] = family_cache.get(group, {}).get(metadata[p]["protein_sha256"], "")
        rows.append(row)
        for kind, entries in (("substitution", shared), ("gap_column", gaps)):
            sites.extend(dict(anchor=anchor, public_group=group, kind=kind, alignment_column=c,
                              cp18_residue=pos, fast_state=f, slow_state=s) for c, pos, f, s in entries)
    rows.sort(key=lambda r: (-r["shared_phenotype_substitutions"], -r["shared_phenotype_gap_columns"], r["anchor"]))
    fields = list(rows[0])
    write_rows(OUT / "all_quartets.tsv", fields, rows)
    for name, subset in (
            ("shared_pattern", [r for r in rows if r["shared_phenotype_substitutions"] or r["shared_phenotype_gap_columns"]]),
            ("discovery_overlap", [r for r in rows if r["discovery_candidate"]]),
            ("shared_pattern_discovery", [r for r in rows if r["discovery_candidate"] and
                                         (r["shared_phenotype_substitutions"] or r["shared_phenotype_gap_columns"])])):
        write_rows(OUT / f"{name}.tsv", fields, subset)
    write_rows(OUT / "orthology_audit.tsv", list(audit[0]), audit)
    write_rows(OUT / "shared_sites.tsv",
               ["anchor", "public_group", "kind", "alignment_column", "cp18_residue", "fast_state", "slow_state"], sites)
    write_rows(OUT / "unassigned_proteins.tsv", list(next(iter(metadata.values()))),
               [r for p, r in metadata.items() if p not in used])
    candidate_audit = []
    for group, rank in ranking.items():
        calls = {s: [p for p, g in mapped.items() if g == group and p.startswith(s+"|")] for s in SAMPLES}
        matched = [r for r in rows if r["public_group"] == group]
        candidate_audit.append(dict(group=group, rank=rank["rank"], accepted_quartets=len(matched),
                                    **{s: ";".join(calls[s]) for s in SAMPLES}))
    write_rows(OUT / "all_discovery_candidates.tsv", list(candidate_audit[0]), candidate_audit)
    summary = dict(proteins={s: sum(p.startswith(s+"|") for p in proteins) for s in SAMPLES},
                   accepted_quartets=len(rows), both_pairs_differ=sum(r["both_patient_pairs_differ"] for r in rows),
                   exact_phenotype_alleles=sum(r["exact_phenotype_alleles"] for r in rows),
                   shared_substitution_loci=sum(r["shared_phenotype_substitutions"] > 0 for r in rows),
                   shared_gap_only_loci=sum(r["shared_phenotype_gap_columns"] > 0 and not r["shared_phenotype_substitutions"] for r in rows),
                   discovery_quartets=sum(r["discovery_candidate"] for r in rows),
                   discovery_shared_substitution_loci=sum(r["discovery_candidate"] and r["shared_phenotype_substitutions"] > 0 for r in rows),
                   script_sha256=sha256(Path(__file__)),
                   inputs={str(p.relative_to(ROOT)): sha256(p) for p in
                           [OUT / "proteins.faa", OUT / "isolate_hits.tsv", OUT / "public_hits.tsv",
                            ROOT / "discrete_ranking_1pct/ranking_st.tsv"]})
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    (OUT / "complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "analyze"))
    args = parser.parse_args()
    prepare() if args.stage == "prepare" else analyze()
