#!/usr/bin/env python3
"""Validate batched CheckM2 results and add provenance-preserving manifest columns."""

import argparse
import csv
import math
import os
from pathlib import Path
import tempfile


REPORT_FIELDS = {
    "Completeness": "checkm2_completeness",
    "Contamination": "checkm2_contamination",
    "Completeness_Model_Used": "checkm2_completeness_model",
    "Translation_Table_Used": "checkm2_translation_table",
    "Coding_Density": "checkm2_coding_density",
    "Contig_N50": "checkm2_contig_n50",
    "Average_Gene_Length": "checkm2_average_gene_length",
    "Genome_Size": "checkm2_genome_size",
    "GC_Content": "checkm2_gc_content",
    "Total_Coding_Sequences": "checkm2_total_coding_sequences",
    "Total_Contigs": "checkm2_total_contigs",
    "Max_Contig_Length": "checkm2_max_contig_length",
    "Additional_Notes": "checkm2_additional_notes",
}
NUMERIC_FIELDS = set(REPORT_FIELDS) - {
    "Completeness_Model_Used", "Additional_Notes"
}
QC_FIELDS = [
    "assembly_fasta_path", *REPORT_FIELDS.values(), "checkm2_version", "checkm2_database",
    "checkm2_array_job", "checkm2_completed_utc", "checkm2_status",
    "checkm2_qc_status", "checkm2_qc_reason",
]


def read_table(path: Path, delimiter: str = "\t") -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write_table(path: Path, fields: list[str], rows: list[dict[str, str]],
                delimiter: str = "\t") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", newline="", dir=path.parent,
                                     delete=False) as handle:
        temporary = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter)
            writer.writeheader()
            writer.writerows(rows)
        except BaseException:
            temporary.unlink()
            raise
    os.replace(temporary, path)


def qc_status(completeness: float, contamination: float) -> tuple[str, str]:
    reasons = []
    if completeness < 90:
        reasons.append("completeness_lt_90")
    if contamination > 10:
        reasons.append("contamination_gt_10")
    return ("fail", ";".join(reasons)) if reasons else ("pass", "thresholds_met")


def collect_reports(root: Path, accessions: list[str]) -> dict[str, dict[str, str]]:
    results = {}
    for task, start in enumerate(range(0, len(accessions), 200), 1):
        batch = root / "batches" / str(task)
        provenance = read_table(batch / "complete.tsv")
        if len(provenance) != 1 or provenance[0]["task"] != str(task):
            raise ValueError(f"Invalid completion record: {batch}")
        source = provenance[0]
        rows = read_table(batch / "output" / "quality_report.tsv")
        names = [row["Name"] for row in rows]
        if len(names) != len(set(names)) or set(names) != set(accessions[start:start + 200]):
            raise ValueError(f"Missing, duplicate, or unexpected genomes: {batch}")
        for row in rows:
            missing = set(REPORT_FIELDS) - row.keys()
            if missing:
                raise ValueError(f"Missing report fields: {missing}")
            numbers = {field: float(row[field]) for field in NUMERIC_FIELDS}
            if not all(math.isfinite(value) for value in numbers.values()):
                raise ValueError(f"Nonfinite QC metric: {row['Name']}")
            if not 0 <= numbers["Completeness"] <= 100 or numbers["Contamination"] < 0:
                raise ValueError(f"Invalid quality percentages: {row['Name']}")
            if numbers["Genome_Size"] <= 0 or numbers["Total_Contigs"] < 1:
                raise ValueError(f"Invalid assembly statistics: {row['Name']}")
            if not 0 <= numbers["GC_Content"] <= 1 or not 0 <= numbers["Coding_Density"] <= 1:
                raise ValueError(f"Invalid fractions: {row['Name']}")
            status, reason = qc_status(numbers["Completeness"], numbers["Contamination"])
            results[row["Name"]] = {
                **{target: row[field] for field, target in REPORT_FIELDS.items()},
                "checkm2_version": source["version"],
                "checkm2_database": source["database"],
                "checkm2_array_job": source["array_job"],
                "checkm2_completed_utc": source["completed_utc"],
                "checkm2_status": "complete",
                "checkm2_qc_status": status,
                "checkm2_qc_reason": reason,
            }
    if len({row["checkm2_version"] for row in results.values()}) != 1:
        raise ValueError("Mixed CheckM2 versions")
    if len({row["checkm2_database"] for row in results.values()}) != 1:
        raise ValueError("Mixed CheckM2 databases")
    return results


def merge(project: Path, initialize: bool = False) -> None:
    root = project / "analyses/efaecium_public/checkm2"
    manifest_path = project / "document/tables/efaecium_public_genome_manifest.csv"
    manifest = read_table(manifest_path, ",")
    if not manifest or len({row["accession"] for row in manifest}) != len(manifest):
        raise ValueError("Empty manifest or duplicate accessions")
    with (root / "genome_list.tsv").open() as handle:
        inputs = list(csv.reader(handle, delimiter="\t"))
    if any(len(row) != 2 or not Path(row[1]).is_absolute() for row in inputs):
        raise ValueError("Expected accession and absolute assembly FASTA path per input row")
    accessions = [row[0] for row in inputs]
    if not accessions or len(set(accessions)) != len(accessions):
        raise ValueError("Empty input list or duplicate accessions")
    if set(accessions) - {row["accession"] for row in manifest}:
        raise ValueError("Input accession missing from manifest")
    if initialize and (root / "qc_metrics.tsv").exists():
        raise ValueError("Refusing to overwrite an existing QC table during initialization")
    results = {} if initialize else collect_reports(root, accessions)
    available = set(accessions)
    assembly_paths = dict(inputs)
    metrics = []
    for row in manifest:
        acc = row["accession"]
        qc = dict.fromkeys(QC_FIELDS, "NA")
        qc.update({
            "assembly_fasta_path": assembly_paths.get(acc, "NA"),
            "checkm2_status": "pending" if acc in available else "assembly_unavailable",
            "checkm2_qc_status": "unknown",
            "checkm2_qc_reason": "not_yet_assessed" if acc in available else "assembly_unavailable",
        })
        qc.update(results.get(acc, {}))
        metrics.append({"accession": acc, **qc})
        row.update(qc)
    write_table(root / "qc_metrics.tsv", ["accession", *QC_FIELDS], metrics)
    write_table(manifest_path, list(manifest[0]), manifest, ",")
    print(f"Updated {len(manifest)} manifest rows; {len(results)} assessed; "
          f"{len(manifest) - len(available)} assemblies unavailable")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--initialize", action="store_true",
                        help="Add explicit pending/unavailable fields before jobs run")
    parser.add_argument("--validate-pilot", action="store_true",
                        help="Validate task 1 without modifying metadata")
    args = parser.parse_args()
    if args.initialize and args.validate_pilot:
        parser.error("--initialize and --validate-pilot are mutually exclusive")
    if args.validate_pilot:
        root = args.project / "analyses/efaecium_public/checkm2"
        with (root / "genome_list.tsv").open() as handle:
            pilot = [row[0] for row in csv.reader(handle, delimiter="\t")][:200]
        if not pilot:
            raise ValueError("Empty pilot input")
        results = collect_reports(root, pilot)
        print(f"Pilot validated: {len(results)} genomes")
    else:
        merge(args.project, args.initialize)
