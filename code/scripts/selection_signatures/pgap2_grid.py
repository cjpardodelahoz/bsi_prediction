#!/usr/bin/env python3
"""Freeze the primary PGAP2 grid and summarize each validated partition."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from prepare_selection_cohort import sha256


def read_table(path, delimiter="\t"):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def gene_groups(result):
    with (result / "pgap2.partition.gene_content.csv").open() as handle:
        reader = csv.reader(handle)
        header = next(reader)
        membership = {}
        for row in reader:
            for accession, cell in zip(header[1:], row[1:]):
                for gene in cell.split(";") if cell else []:
                    key = (accession, gene)
                    if key in membership:
                        raise ValueError(f"Duplicate gene assignment: {key}")
                    membership[key] = row[0]
    return membership


def pairs(count):
    return count * (count - 1) // 2


def partition_agreement(reference, observed):
    if reference.keys() != observed.keys():
        raise ValueError("Partitions must cover the same genes")
    overlap = Counter((group, observed[gene]) for gene, group in reference.items())
    shared = sum(pairs(count) for count in overlap.values())
    reference_pairs = sum(pairs(count) for count in Counter(reference.values()).values())
    observed_pairs = sum(pairs(count) for count in Counter(observed.values()).values())
    return {
        "baseline_pairs_retained": shared / reference_pairs if reference_pairs else 1.0,
        "run_pairs_in_baseline": shared / observed_pairs if observed_pairs else 1.0,
    }


def prepare(project):
    base = project / "analyses/selection_signatures/pgap2_default"
    root = project / "analyses/selection_signatures/pgap2_grid"
    if root.exists():
        raise FileExistsError(f"Grid already exists: {root}")
    if not (base / "complete.tsv").is_file():
        raise ValueError("Validated baseline must be complete")
    root.mkdir()
    configurations = []
    for task, (sensitivity, identity, confidence) in enumerate(
        product(("strict", "moderate", "soft"), ("0.98", "0.95", "0.90"),
                ("1.00", "0.99", "0.95")), 1
    ):
        run_id = f"{sensitivity}_orth{identity}_hconf{confidence}"
        run = root / "runs" / run_id
        run.mkdir(parents=True)
        for filename in ("cohort.tsv", "excluded_genes.tsv", "input_audit.tsv",
                         "translation_changes.tsv", "input", "environment"):
            (run / filename).symlink_to(base / filename)
        configurations.append(dict(task=task, run_id=run_id, sensitivity=sensitivity,
                                   orth_id=identity, hconf_thre=confidence,
                                   reused_baseline=int(task == 1)))
        if task == 1:
            (run / "result").symlink_to(base / "result")
    with (root / "configurations.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(configurations[0]),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(configurations)
    provenance = {
        "cohort_sha256": sha256(base / "cohort.tsv"),
        "pbp1b_hits_sha256": sha256(base / "pbp1b_check/best_hits.tsv"),
        "pgap2_version": (base / "environment/pgap2_version.txt").read_text().strip(),
        "configurations_sha256": sha256(root / "configurations.tsv"),
    }
    (root / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"Prepared {len(configurations)} configurations; task 1 reuses the baseline")


def summarize(project, task):
    base = project / "analyses/selection_signatures/pgap2_default"
    root = project / "analyses/selection_signatures/pgap2_grid"
    config = read_table(root / "configurations.tsv")[task - 1]
    if int(config["task"]) != task:
        raise ValueError("Configuration task mismatch")
    provenance = json.loads((root / "provenance.json").read_text())
    if (sha256(root / "configurations.tsv") != provenance["configurations_sha256"]
            or sha256(base / "cohort.tsv") != provenance["cohort_sha256"]
            or sha256(base / "pbp1b_check/best_hits.tsv") != provenance["pbp1b_hits_sha256"]):
        raise ValueError("Frozen grid inputs changed")
    run = root / "runs" / config["run_id"]
    validated = json.loads((run / "output_validation.json").read_text())
    if validated["cohort_sha256"] != provenance["cohort_sha256"]:
        raise ValueError("Run used a different cohort")
    membership = gene_groups(run / "result")
    baseline = gene_groups(base / "result")
    metrics = dict(config)
    metrics.update(partition_agreement(baseline, membership))
    copies = Counter((group, accession) for (accession, _), group in membership.items())
    sizes = Counter(membership.values())
    presence = Counter()
    duplicated_groups = set()
    extra_copies = 0
    for (group, _), count in copies.items():
        presence[group] += 1
        if count > 1:
            duplicated_groups.add(group)
            extra_copies += count - 1
    genomes = validated["genomes"]
    metrics.update(genomes=genomes, genes=len(membership), groups=len(sizes),
                   duplicated_groups=len(duplicated_groups), extra_gene_copies=extra_copies)
    for label, threshold in (("100", 1.0), ("99", 0.99), ("95", 0.95)):
        core = {group for group, count in presence.items() if count / genomes >= threshold}
        metrics[f"core_{label}"] = len(core)
        metrics[f"single_copy_core_{label}"] = len(core - duplicated_groups)
    best = read_table(base / "pbp1b_check/best_hits.tsv")
    all_hits = read_table(base / "pbp1b_check/all_hmm_hits.tsv")
    pbp_keys = {(row["accession"], row["gene_id"]) for row in all_hits
                if row["group"] in ("clust_585", "clust_586", "clust_587")}
    pbp_groups = {membership[key] for key in pbp_keys}
    metrics["pbp1b_groups_all_copies"] = len(pbp_groups)
    metrics["pbp1b_noncontrol_members"] = sum(sizes[group] for group in pbp_groups) - len(pbp_keys)
    full = [row for row in best if float(row["reference_coverage"]) >= 0.9
            and float(row["identity"]) >= 0.9 and float(row["score_margin"]) >= 100]
    full_groups = Counter(membership[(row["accession"], row["gene_id"])] for row in full)
    metrics["pbp1b_high_confidence_genomes"] = len(full)
    metrics["pbp1b_groups_high_confidence"] = len(full_groups)
    metrics["pbp1b_largest_group_fraction"] = max(full_groups.values()) / len(full)
    cross = Counter()
    controls = []
    for row in best:
        group = membership[(row["accession"], row["gene_id"])]
        cross[(group, row["classification"])] += 1
        controls.append(dict(accession=row["accession"], gene_id=row["gene_id"],
                             group=group, classification=row["classification"],
                             length=row["length"], reference_coverage=row["reference_coverage"]))
    # These are baseline related-PBP groups, not independently established truth labels.
    related_labels = defaultdict(set)
    for key, group in baseline.items():
        if group in ("clust_297", "clust_14839"):
            related_labels[membership[key]].add(group)
    related = set(related_labels)
    metrics["pbp1b_groups_overlapping_related_pbp_controls"] = len(pbp_groups & related)
    metrics["related_pbp_controls_crossmerged"] = int(
        any(len(labels) > 1 for labels in related_labels.values()))
    with (run / "pbp1b_membership.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(controls[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(controls)
    metrics["pbp1b_class_cross"] = [
        dict(group=group, classification=label, genomes=count)
        for (group, label), count in sorted(cross.items())
    ]
    (run / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps({key: value for key, value in metrics.items()
                      if key != "pbp1b_class_cross"}, indent=2))


def collect(project):
    root = project / "analyses/selection_signatures/pgap2_grid"
    records, cross = [], []
    for config in read_table(root / "configurations.tsv"):
        run = root / "runs" / config["run_id"]
        if not (run / "complete.tsv").is_file():
            raise ValueError(f"Configuration not complete: {config['run_id']}")
        record = json.loads((run / "metrics.json").read_text())
        for row in record.pop("pbp1b_class_cross"):
            cross.append(dict(run_id=config["run_id"], **row))
        records.append(record)
    report = root / "report"
    report.mkdir(exist_ok=True)
    for name, rows in (("metrics.tsv", records), ("pbp1b_cross.tsv", cross)):
        with (report / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    print(f"Collected {len(records)} validated configurations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--task", type=int, choices=range(1, 28))
    args = parser.parse_args()
    if sum((args.prepare, args.collect, args.task is not None)) != 1:
        parser.error("Choose exactly one of --prepare, --collect, --task")
    if args.prepare:
        prepare(args.project)
    elif args.collect:
        collect(args.project)
    else:
        summarize(args.project, args.task)
