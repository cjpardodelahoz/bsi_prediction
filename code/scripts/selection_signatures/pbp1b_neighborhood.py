#!/usr/bin/env python3
"""Compare strand-oriented canonical CDS neighborhoods of Pbp1B candidates."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from pgap2_grid import gene_groups, read_table
from prepare_selection_cohort import sha256

RUN_ID = "moderate_orth0.95_hconf1.00"


def oriented_neighbors(genes, center, radius=5):
    gene = genes[center]
    direction = 1 if gene["strand"] == "+" else -1
    result = []
    for offset in range(-radius, radius + 1):
        index = center + offset * direction
        if 0 <= index < len(genes):
            neighbor = genes[index]
            result.append((offset, neighbor, "+" if neighbor["strand"] == gene["strand"] else "-"))
        else:
            result.append((offset, None, ""))
    return result


def write_rows(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def compare_flanks(project):
    from Bio import Align, SeqIO
    from Bio.Align import substitution_matrices

    root = project / "analyses/selection_signatures/pgap2_default"
    output = project / "analyses/selection_signatures/pbp1b_neighborhood"
    frequencies = read_table(output / "slot_frequencies.tsv")
    groups = {row["group"] for row in frequencies
              if row["classification"] in ("fast_type", "slow_type")
              and abs(int(row["offset"])) <= 3 and float(row["fraction"]) >= 0.1
              and row["group"] not in ("UNASSIGNED", "CONTIG_EDGE")}
    targets = defaultdict(dict)
    for row in read_table(output / "neighbors.tsv"):
        if row["group"] in groups and row["gene_id"]:
            targets[row["accession"]][row["gene_id"]] = row["group"]
    sequences = {group: Counter() for group in groups}
    for row in read_table(root / "cohort.tsv"):
        accession = row["accession"]
        if sha256(Path(row["faa_path"])) != row["faa_sha256"]:
            raise ValueError(f"Canonical protein file changed: {accession}")
        for record in SeqIO.parse(row["faa_path"], "fasta"):
            gene_id = re.search(r"(?:;| )ID=([^; ]+)", record.description)[1]
            if gene_id in targets[accession]:
                sequences[targets[accession][gene_id]][str(record.seq).removesuffix("*")] += 1
    representatives = []
    with (output / "flank_representatives.faa").open("w") as handle:
        for group in sorted(groups):
            if not sequences[group]:
                raise ValueError(f"No flank proteins recovered: {group}")
            sequence, count = sequences[group].most_common(1)[0]
            representatives.append((group, sequence))
            handle.write(f">{group} modal_sequence_count={count}\n{sequence}\n")
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    comparisons = []
    for i, (left_group, left) in enumerate(representatives):
        for right_group, right in representatives[i:]:
            alignment = aligner.align(left, right)[0]
            aligned, identical = 0, 0
            for (a0, a1), (b0, b1) in zip(*alignment.aligned):
                for a, b in zip(range(a0, a1), range(b0, b1)):
                    aligned += 1
                    identical += left[a] == right[b]
            comparisons.append(dict(
                left_group=left_group, right_group=right_group,
                left_length=len(left), right_length=len(right), aligned_residues=aligned,
                identity=identical / aligned if aligned else 0,
                left_coverage=aligned / len(left), right_coverage=aligned / len(right),
            ))
    write_rows(output / "flank_protein_comparisons.tsv", comparisons)
    print(f"Compared modal observed proteins for {len(groups)} dominant flank groups")


def run(project):
    root = project / "analyses/selection_signatures/pgap2_default"
    grid = project / "analyses/selection_signatures/pgap2_grid"
    selected = grid / "runs" / RUN_ID
    output = project / "analyses/selection_signatures/pbp1b_neighborhood"
    if output.exists():
        raise FileExistsError(f"Neighborhood output already exists: {output}")
    if not (selected / "complete.tsv").is_file():
        raise ValueError(f"Selected PGAP2 run is not complete: {RUN_ID}")
    provenance = json.loads((grid / "provenance.json").read_text())
    validated = json.loads((selected / "output_validation.json").read_text())
    cohort_hash = sha256(root / "cohort.tsv")
    hits_hash = sha256(root / "pbp1b_check/best_hits.tsv")
    if (cohort_hash != provenance["cohort_sha256"]
            or cohort_hash != validated["cohort_sha256"]
            or hits_hash != provenance["pbp1b_hits_sha256"]
            or sha256(grid / "configurations.tsv") != provenance["configurations_sha256"]):
        raise ValueError("Selected run or frozen inputs do not match the grid provenance")
    config = [row for row in read_table(grid / "configurations.tsv") if row["run_id"] == RUN_ID]
    if (len(config) != 1 or config[0]["sensitivity"] != "moderate"
            or float(config[0]["orth_id"]) != 0.95 or float(config[0]["hconf_thre"]) != 1.0):
        raise ValueError("Selected run configuration does not match the provisional criteria")
    membership_path = selected / "result/pgap2.partition.gene_content.csv"
    membership = gene_groups(selected / "result")
    best_rows = read_table(root / "pbp1b_check/best_hits.tsv")
    best = {row["accession"]: row for row in best_rows}
    if len(best) != len(best_rows):
        raise ValueError("More than one best Pbp1B hit per genome")
    best_groups = {membership[(row["accession"], row["gene_id"])] for row in best_rows}
    if len(best_groups) != 1:
        raise ValueError("Best Pbp1B hits are not consolidated in the selected run")
    center_group = next(iter(best_groups))
    centers = defaultdict(list)
    for row in read_table(root / "pbp1b_check/all_hmm_hits.tsv"):
        if membership.get((row["accession"], row["gene_id"])) == center_group:
            centers[row["accession"]].append(row)
    center_keys = [(row["accession"], row["gene_id"]) for rows in centers.values() for row in rows]
    group_keys = {key for key, group in membership.items() if group == center_group}
    if len(center_keys) != len(set(center_keys)) or set(center_keys) != group_keys:
        raise ValueError("Pbp1B group membership does not match the HMM candidate set")
    output.mkdir()
    neighborhoods, signatures, slot_counts = [], [], Counter()
    for row in read_table(root / "cohort.tsv"):
        accession = row["accession"]
        gff = Path(row["gff_path"])
        if sha256(gff) != row["gff_sha256"]:
            raise ValueError(f"GFF changed after freeze: {accession}")
        contigs = defaultdict(list)
        with gff.open() as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 9 or fields[2] != "CDS":
                    continue
                attributes = dict(value.split("=", 1) for value in fields[8].split(";")
                                  if "=" in value)
                contigs[fields[0]].append(dict(gene_id=attributes["ID"],
                                              start=int(fields[3]), end=int(fields[4]),
                                              strand=fields[6], contig=fields[0]))
        positions = {}
        for genes in contigs.values():
            genes.sort(key=lambda gene: (gene["start"], gene["end"], gene["gene_id"]))
            for index, gene in enumerate(genes):
                if gene["gene_id"] in positions:
                    raise ValueError(f"Duplicate gene ID: {accession}")
                positions[gene["gene_id"]] = (genes, index)
        for center in centers[accession]:
            genes, index = positions[center["gene_id"]]
            is_best = center["gene_id"] == best[accession]["gene_id"]
            label = best[accession]["classification"] if is_best else "extra_copy"
            pattern, groups = [], {}
            for offset, neighbor, relative_strand in oriented_neighbors(genes, index):
                if neighbor is None:
                    group, gene_id, contig, start, end = "CONTIG_EDGE", "", "", "", ""
                else:
                    group = membership.get((accession, neighbor["gene_id"]), "UNASSIGNED")
                    gene_id, contig = neighbor["gene_id"], neighbor["contig"]
                    start, end = neighbor["start"], neighbor["end"]
                display = "Pbp1B" if offset == 0 else group
                token = f"{display}:{relative_strand}"
                groups[offset] = token
                pattern.append(token)
                neighborhoods.append(dict(
                    accession=accession, pbp1b_gene_id=center["gene_id"],
                    best_hit=int(is_best), classification=label, offset=offset,
                    gene_id=gene_id, group=group, relative_strand=relative_strand,
                    contig=contig, start=start, end=end,
                ))
                if is_best and offset != 0:
                    slot_counts[(label, offset, group, relative_strand)] += 1
            signatures.append(dict(
                accession=accession, gene_id=center["gene_id"], best_hit=int(is_best),
                classification=label, center_group=center_group,
                pattern="|".join(pattern),
                immediate_pair=f"{groups[-1]}|{groups[1]}",
                full_window=int(all("CONTIG_EDGE" not in token for token in pattern)),
                immediate_available=int(all("CONTIG_EDGE" not in groups[o]
                                            and "UNASSIGNED" not in groups[o] for o in (-1, 1))),
            ))
    write_rows(output / "neighbors.tsv", neighborhoods)
    write_rows(output / "signatures.tsv", signatures)
    best_signatures = [row for row in signatures if row["best_hit"]]
    if len(best_signatures) != len(best):
        raise ValueError("Neighborhood coverage differs from cohort")
    slot_rows = []
    class_sizes = Counter(row["classification"] for row in best_signatures)
    for (label, offset, group, strand), count in sorted(slot_counts.items()):
        slot_rows.append(dict(classification=label, offset=offset, group=group,
                              relative_strand=strand, genomes=count,
                              fraction=count / class_sizes[label]))
    write_rows(output / "slot_frequencies.tsv", slot_rows)
    patterns = Counter(row["pattern"] for row in best_signatures)
    pattern_rows = []
    for index, (pattern, count) in enumerate(patterns.most_common(), 1):
        for label in sorted(class_sizes):
            n = sum(row["pattern"] == pattern and row["classification"] == label
                    for row in best_signatures)
            pattern_rows.append(dict(pattern_id=f"pattern_{index}", pattern=pattern,
                                     total_genomes=count, classification=label, genomes=n))
    write_rows(output / "pattern_counts.tsv", pattern_rows)
    pair_counts = Counter(row["immediate_pair"] for row in best_signatures
                          if row["immediate_available"])
    main_pair, pair_count = pair_counts.most_common(1)[0]
    by_class = []
    for label, total in sorted(class_sizes.items()):
        rows = [row for row in best_signatures if row["classification"] == label]
        available = sum(row["immediate_available"] for row in rows)
        matches = sum(row["immediate_available"] and row["immediate_pair"] == main_pair
                      for row in rows)
        by_class.append(dict(classification=label, genomes=total,
                             immediate_available=available, main_pair_matches=matches,
                             main_pair_fraction_of_all=matches / total))
    summary = dict(
        best_hit_genomes=len(best_signatures), total_loci=len(signatures),
        extra_copies=len(signatures) - len(best_signatures),
        full_windows=sum(row["full_window"] for row in best_signatures),
        unique_11_gene_patterns=len(patterns), most_common_pattern_genomes=patterns.most_common(1)[0][1],
        modal_immediate_pair=main_pair, modal_immediate_pair_genomes=pair_count,
        immediate_available=sum(row["immediate_available"] for row in best_signatures),
        by_class=by_class, cohort_sha256=cohort_hash,
        best_hits_sha256=hits_hash, membership_sha256=sha256(membership_path),
        pgap2_run_id=RUN_ID, pbp1b_group=center_group,
        method="five canonical CDSs per side; oriented to Pbp1B; selected run group + relative strand; no circular wrap",
    )
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--compare-flanks", action="store_true")
    args = parser.parse_args()
    if args.compare_flanks:
        compare_flanks(args.project)
    else:
        run(args.project)
