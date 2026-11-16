#!/usr/bin/env python3
"""Flag putative intermediate and mosaic proteins in two-family loci."""

import csv
import json
from collections import Counter

from Bio import SeqIO

from family_screen import ROOT, write_rows
from pgap2_grid import read_table


def informative_columns(alignment, counts, family_of, families):
    columns = []
    length = len(next(iter(alignment.values())))
    for pos in range(length):
        consensuses = []
        for family in families:
            frequencies = Counter()
            total = 0
            for digest, count in counts.items():
                if family_of[digest] == family:
                    total += count
                    residue = alignment[digest][pos]
                    if residue != "-":
                        frequencies[residue] += count
            if not frequencies:
                consensuses.append(None)
                continue
            residue, n = frequencies.most_common(1)[0]
            consensuses.append(residue if n >= .9 * total else None)
        if all(consensuses) and consensuses[0] != consensuses[1]:
            columns.append((pos, consensuses[0], consensuses[1]))
    return columns


def window_calls(sequence, columns, width=100):
    windows = {}
    for position, left, right in columns:
        window = position // width
        windows.setdefault(window, [0, 0, 0])
        windows[window][0] += sequence[position] == left
        windows[window][1] += sequence[position] == right
        windows[window][2] += sequence[position] != "-"
    result = []
    for window, (left, right, total) in sorted(windows.items()):
        if total >= 3 and max(left, right) / total >= .8:
            result.append((window, 1 if left > right else 2, total))
    return result


def main():
    report = ROOT / "report"
    if not (report / "complete.tsv").is_file():
        raise ValueError("Screen report is incomplete")
    outputs = [report / "intermediate_mosaic_variants.tsv",
               report / "intermediate_mosaic_loci.tsv",
               report / "intermediate_mosaic_complete.tsv"]
    if any(path.exists() for path in outputs):
        raise FileExistsError("Intermediate/mosaic report already exists or is incomplete")
    stability = {(r["group"], r["method"], r["threshold"]): r
                 for r in read_table(report / "stability.tsv")}
    variants, summaries = [], []
    for locus in read_table(ROOT / "loci.tsv"):
        group = locus["group"]
        choices = ("0.01", "0.02", "0.005", "0.0025", "0.001", "0.05")
        selected = next(((threshold, stability[(group, "complete", threshold)])
                         for threshold in choices
                         if (group, "complete", threshold) in stability
                         and int(stability[(group, "complete", threshold)]["major_families"]) == 2),
                        None)
        if selected is None:
            continue
        threshold, row = selected
        directory = ROOT / "tasks" / locus["task"] / group
        exact = read_table(directory / "exact_variants.tsv")
        counts = {r["protein_sha256"]: int(r["genomes"]) for r in exact}
        aligned = {r.id: str(r.seq) for r in SeqIO.parse(directory / "aligned.faa", "fasta")
                   if r.id in counts}
        family_of, major = {}, set()
        for assignment in read_table(directory / "assignments.tsv"):
            if assignment["method"] != "complete" or assignment["threshold"] != threshold:
                continue
            digest = assignment["protein_sha256"]
            family = int(assignment["family"])
            if digest in family_of and family_of[digest] != family:
                raise ValueError(f"Inconsistent exact-protein family: {group}")
            family_of[digest] = family
            if assignment["major"] == "1":
                major.add(family)
        if set(family_of) != set(counts) or set(aligned) != set(counts) or major != {1, 2}:
            raise ValueError(f"Incorrect two-family inputs: {group}")
        with (directory / "distances.tsv").open(newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            digests = next(reader)[1:]
            distances = {}
            for values in reader:
                distances[values[0]] = dict(zip(digests, values[1:]))
        columns = informative_columns(aligned, counts, family_of, (1, 2))
        between = float(row["major_between_mean"])
        flagged = intermediate_count = 0
        for digest, n in counts.items():
            closest = []
            for family in (1, 2):
                values = [float(distances[digest][other]) for other in counts
                          if family_of[other] == family and distances[digest][other] != ""]
                if not values:
                    raise ValueError(f"Missing distances to major family: {group} {digest}")
                closest.append(min(values))
            d1, d2 = closest
            intermediate = (between > 0 and 0 < d1 < between and 0 < d2 < between
                            and abs(d1-d2) <= .25*between)
            windows = window_calls(aligned[digest], columns)
            mosaic = len({family for _, family, _ in windows}) == 2
            flagged += n if mosaic else 0
            intermediate_count += n if intermediate else 0
            variants.append(dict(group=group, threshold=threshold, protein_sha256=digest, genomes=n,
                                 family=family_of[digest], distance_to_family1=d1,
                                 distance_to_family2=d2, major_between_mean=between,
                                 putative_intermediate=int(intermediate),
                                 diagnostic_columns=len(columns), supported_windows=len(windows),
                                 putative_mosaic=int(mosaic), window_calls=json.dumps(windows)))
        summaries.append(dict(group=group, threshold=threshold, callable=sum(counts.values()),
                              diagnostic_columns=len(columns),
                              genomes_putative_intermediate=intermediate_count,
                              genomes_putative_mosaic=flagged))
    if not summaries:
        raise ValueError("No loci with two major families at 1%")
    write_rows(outputs[0], list(variants[0]), variants)
    write_rows(outputs[1], list(summaries[0]), summaries)
    outputs[2].write_text("status\ncomplete\n")
    print(f"Evaluated {len(summaries)} two-family loci and {len(variants)} exact proteins")


if __name__ == "__main__":
    main()
