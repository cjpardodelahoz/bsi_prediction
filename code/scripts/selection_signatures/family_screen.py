#!/usr/bin/env python3
"""Align proteins, measure diversity, and screen distance-based allelic families."""

import argparse
import csv
import hashlib
import json
import math
import sqlite3
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio import SeqIO
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from pgap2_grid import read_table
from prepare_selection_cohort import sha256

ROOT = Path("/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery")
THRESHOLDS = (0.001, 0.0025, 0.005, 0.01, 0.02, 0.05)
METHODS = ("complete", "average")
FOURFOLD = frozenset(("GC", "CC", "GG", "GT", "AC", "CG", "CT", "TC"))
UNKNOWN_ST = frozenset(("", "NA", "N/A", "NONE", "UNKNOWN", "-", "NAN"))


def write_rows(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def counts_pi(matrix, minimum_calls):
    """Mean pairwise difference at sites covered in at least minimum_calls genomes."""
    valid = np.isin(matrix, np.frombuffer(b"ACGT", dtype=np.uint8))
    n = valid.sum(axis=0)
    passing = n >= max(2, minimum_calls)
    if not passing.any():
        return None, 0
    counts = np.stack([(matrix == x).sum(axis=0) for x in b"ACGT"])
    numerator = n * (n - 1) - (counts * (counts - 1)).sum(axis=0)
    pi = numerator[passing] / (n[passing] * (n[passing] - 1))
    return float(np.mean(pi)), int(passing.sum())


def nt_diversity(aligned, calls, protein_sequences):
    """Backtranslate validated complete CDSs and calculate pi and fourfold-site pi."""
    arrays = []
    proteins = 0
    for call in calls:
        if call["cds_status"] != "valid":
            continue
        protein = protein_sequences[call["digest"]]
        cds = call["cds"]
        if len(cds) != 3 * (len(protein) + 1):
            raise ValueError(f"Validated CDS has wrong length: {call['accession']} {call['gene']}")
        aligned_protein = aligned[call["digest"]]
        codons = [cds[i:i+3] for i in range(0, len(cds)-3, 3)]
        pos = 0
        parts = []
        for aa in aligned_protein:
            if aa == "-":
                parts.append("---")
            else:
                if aa != protein[pos]:
                    raise ValueError("Alignment and CDS protein disagree")
                parts.append(codons[pos])
                pos += 1
        if pos != len(protein):
            raise ValueError("Backtranslation did not consume full protein")
        arrays.append(np.frombuffer("".join(parts).encode("ascii"), dtype=np.uint8))
        proteins += 1
    if len(arrays) < 2:
        return dict(cds_valid=proteins, nt_pi=None, nt_sites=0, pi4=None, pi4_sites=0)
    matrix = np.stack(arrays)
    minimum = math.ceil(0.8 * len(calls))
    nt_pi, nt_sites = counts_pi(matrix, minimum)
    # A site is fourfold only if every observed unambiguous codon has the same
    # fourfold-degenerate first two bases. Mixed codon families are not pooled.
    prefix1, prefix2, third = matrix[:, 0::3], matrix[:, 1::3], matrix[:, 2::3]
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    valid = np.isin(prefix1, bases) & np.isin(prefix2, bases) & np.isin(third, bases)
    admissible = np.zeros_like(valid)
    prefixes = np.zeros(prefix1.shape[1], dtype=np.int16)
    for prefix in FOURFOLD:
        hit = (prefix1 == ord(prefix[0])) & (prefix2 == ord(prefix[1])) & valid
        admissible |= hit
        prefixes += hit.any(axis=0)
    include = ((prefixes == 1) & (admissible.sum(axis=0) == valid.sum(axis=0))
               & (admissible.sum(axis=0) >= max(2, minimum)))
    masked_third = np.where(admissible[:, include], third[:, include], ord("-")).astype(np.uint8)
    pi4, pi4_sites = counts_pi(masked_third, minimum)
    return dict(cds_valid=proteins, nt_pi=nt_pi, nt_sites=nt_sites, pi4=pi4, pi4_sites=pi4_sites)


def protein_distances(sequences):
    matrix = np.stack([np.frombuffer(s.encode("ascii"), dtype=np.uint8) for s in sequences])
    residues = matrix != ord("-")
    lengths = residues.sum(axis=1)
    if np.any(lengths == 0):
        raise ValueError("Empty aligned protein")
    n = len(sequences)
    distances = np.zeros((n, n))
    overlaps = np.ones((n, n))
    coverages = []
    for i in range(n):
        both = residues[i+1:] & residues[i]
        comparable = both.sum(axis=1)
        coverage = np.minimum(comparable / lengths[i], comparable / lengths[i+1:])
        overlaps[i, i+1:] = coverage
        coverages.extend(coverage.tolist())
        mismatches = ((matrix[i+1:] != matrix[i]) & both).sum(axis=1)
        distances[i, i+1:] = np.divide(
            mismatches, comparable, out=np.full_like(comparable, np.nan, dtype=float),
            where=comparable > 0)
    distances += distances.T
    overlaps = np.minimum(overlaps, overlaps.T)
    return distances, overlaps, min(coverages) if coverages else 1.0


def adjusted_rand(a, b):
    if len(a) != len(b):
        raise ValueError("ARI partitions have different sizes")
    choose = lambda n: n * (n - 1) / 2
    n = len(a)
    if n < 2:
        return 1.0
    tab = Counter(zip(a, b))
    ca, cb = Counter(a), Counter(b)
    index = sum(choose(v) for v in tab.values())
    sa, sb, total = sum(choose(v) for v in ca.values()), sum(choose(v) for v in cb.values()), choose(n)
    expected = sa * sb / total
    maximum = (sa + sb) / 2
    return (index - expected) / (maximum - expected) if maximum != expected else 1.0


def known_st(st):
    return st.strip().upper() not in UNKNOWN_ST


def classify(distances, digests, calls, group):
    idx = {digest: i for i, digest in enumerate(digests)}
    sequence_counts = Counter(c["digest"] for c in calls)
    assignment_rows, family_rows, stability_rows = [], [], []
    all_genome_labels = {}
    n = len(calls)
    st_indices = defaultdict(list)
    for i, call in enumerate(calls):
        if known_st(call["st"]):
            st_indices[call["st"].strip()].append(i)
    seed = int(hashlib.sha256(group.encode()).hexdigest()[:16], 16)
    rng = np.random.default_rng(seed)
    # The same ST-balanced draws are reused across thresholds and linkage methods.
    draws = [[int(rng.choice(indices)) for indices in st_indices.values()] for _ in range(100)]
    for method in METHODS:
        tree = linkage(squareform(distances, checks=True), method=method) if len(digests) > 1 else None
        previous = None
        for threshold in THRESHOLDS:
            raw = fcluster(tree, threshold, criterion="distance") if tree is not None else np.ones(1, dtype=int)
            weighted = Counter(int(raw[idx[c["digest"]]]) for c in calls)
            # IDs are local to each method/threshold and ordered by genome frequency.
            ranking = sorted(weighted, key=lambda x: (-weighted[x], min(digests[i] for i in range(len(digests)) if raw[i] == x)))
            labels = {old: i + 1 for i, old in enumerate(ranking)}
            genome_labels = [labels[int(raw[idx[c["digest"]]])] for c in calls]
            all_genome_labels[(method, threshold)] = genome_labels
            counts = Counter(genome_labels)
            min_major = max(10, math.ceil(0.05 * n))
            major = {k for k, v in counts.items() if v >= min_major}
            within_sum = between_sum = within_pairs = between_pairs = 0.0
            for i, di in enumerate(digests):
                li = labels[int(raw[i])]
                if li not in major:
                    continue
                sequence_count = sequence_counts[di]
                within_pairs += sequence_count * (sequence_count - 1) / 2
                for j in range(i + 1, len(digests)):
                    lj = labels[int(raw[j])]
                    if lj not in major:
                        continue
                    pairs = sequence_count * sequence_counts[digests[j]]
                    if li == lj:
                        within_sum += distances[i, j] * pairs
                        within_pairs += pairs
                    else:
                        between_sum += distances[i, j] * pairs
                        between_pairs += pairs
            f2_draws = []
            for draw in draws:
                balanced_counts = sorted(Counter(genome_labels[i] for i in draw).values(), reverse=True)
                if len(draw) >= 2:
                    f2_draws.append((balanced_counts[1] if len(balanced_counts) > 1 else 0) / len(draw))
            major_count = len(major)
            stability_rows.append(dict(group=group, method=method, threshold=threshold,
                                       callable=n, families=len(counts), major_families=major_count,
                                       f1=counts[1]/n, f2=counts.get(2, 0)/n,
                                       major_fraction=sum(counts[k] for k in major)/n,
                                       major_within_mean=within_sum/within_pairs if within_pairs else "",
                                       major_between_mean=between_sum/between_pairs if between_pairs else "",
                                       adjacent_ari=adjusted_rand(previous, genome_labels) if previous is not None else "",
                                       known_st_genomes=sum(len(x) for x in st_indices.values()),
                                       st_count=len(st_indices),
                                       st_balanced_f2_median=float(np.median(f2_draws)) if f2_draws else "",
                                       st_balanced_f2_low=float(np.quantile(f2_draws, .025)) if f2_draws else "",
                                       st_balanced_f2_high=float(np.quantile(f2_draws, .975)) if f2_draws else ""))
            previous = genome_labels
            for call, label in zip(calls, genome_labels):
                assignment_rows.append(dict(group=group, method=method, threshold=threshold,
                                            accession=call["accession"], st=call["st"], family=label,
                                            major=int(label in major), protein_sha256=call["digest"]))
            for label in sorted(counts):
                members = [i for i, x in enumerate(genome_labels) if x == label]
                member_st = Counter(calls[i]["st"].strip() for i in members if known_st(calls[i]["st"]))
                family_rows.append(dict(group=group, method=method, threshold=threshold, family=label,
                                        genomes=counts[label], fraction=counts[label]/n,
                                        major=int(label in major), known_st_genomes=sum(member_st.values()),
                                        distinct_sts=len(member_st), st_counts=json.dumps(member_st, sort_keys=True)))
    for row in stability_rows:
        threshold = row["threshold"]
        row["linkage_ari"] = adjusted_rand(all_genome_labels[("complete", threshold)],
                                           all_genome_labels[("average", threshold)])
    return assignment_rows, family_rows, stability_rows


def analyze(group, db, output):
    protein_rows = db.execute("SELECT digest,sequence FROM proteins WHERE grp=? ORDER BY digest", (group,)).fetchall()
    proteins = dict(protein_rows)
    digests = list(proteins)
    calls = [dict(row) for row in db.execute(
        "SELECT accession,gene,st,digest,cds,cds_status FROM calls WHERE grp=? ORDER BY accession", (group,))]
    if not digests or not calls or set(c["digest"] for c in calls) != set(digests):
        raise ValueError(f"Invalid proteins/calls for {group}")
    output.mkdir()
    fasta = output / "unique.faa"
    with fasta.open("w") as handle:
        for digest in digests:
            handle.write(f">{digest}\n{proteins[digest]}\n")
    alignment = output / "aligned.faa"
    if len(digests) == 1:
        alignment.write_text(fasta.read_text())
    else:
        with alignment.open("w") as handle, (output / "mafft.log").open("w") as log:
            subprocess.run(["mafft", "--auto", "--thread", "1", str(fasta)],
                           stdout=handle, stderr=log, check=True)
    records = list(SeqIO.parse(alignment, "fasta"))
    aligned = {record.id: str(record.seq).upper() for record in records}
    if len(records) != len(digests) or set(aligned) != set(digests):
        raise ValueError(f"MAFFT changed identifiers: {group}")
    if any(aligned[d].replace("-", "") != proteins[d] for d in digests):
        raise ValueError(f"MAFFT changed sequence: {group}")
    if len({len(s) for s in aligned.values()}) != 1:
        raise ValueError(f"MAFFT produced unequal alignment lengths: {group}")
    all_digests = digests
    all_calls = calls
    all_distances, overlaps, _ = protein_distances([aligned[d] for d in all_digests])
    all_counts = Counter(c["digest"] for c in all_calls)
    anchor = min(all_digests, key=lambda digest: (-all_counts[digest], digest))
    anchor_index = all_digests.index(anchor)
    retained_indices = [i for i in range(len(all_digests)) if overlaps[anchor_index, i] >= .8]
    digests = [all_digests[i] for i in retained_indices]
    retained = set(digests)
    calls = [call for call in all_calls if call["digest"] in retained]
    distances = all_distances[np.ix_(retained_indices, retained_indices)]
    retained_overlaps = overlaps[np.ix_(retained_indices, retained_indices)]
    minimum_overlap = float(retained_overlaps.min())
    counts = Counter(c["digest"] for c in calls)
    total_pairs = len(calls) * (len(calls)-1) / 2
    weighted_sum = sum(distances[i, j] * counts[digests[i]] * counts[digests[j]]
                       for i in range(len(digests)) for j in range(i+1, len(digests)))
    variable = sum(len({aligned[d][i] for d in digests if aligned[d][i] != "-"}) > 1
                   for i in range(len(aligned[digests[0]])))
    gap_patterns = Counter("".join("-" if x == "-" else "X" for x in aligned[c["digest"]]) for c in calls)
    status = ("insufficient_coverage_calls" if len(calls) < math.ceil(.95 * 638)
              else "insufficient_pairwise_overlap" if minimum_overlap < .8 else "ok")
    result = dict(group=group, callable=len(calls), original_callable=len(all_calls),
                  overlap_excluded=len(all_calls)-len(calls), unique_proteins=len(digests),
                  original_unique_proteins=len(all_digests), anchor_sha256=anchor,
                  singleton_proteins=sum(v == 1 for v in counts.values()),
                  singleton_genome_fraction=sum(v for v in counts.values() if v == 1)/len(calls),
                  modal_protein_fraction=max(counts.values())/len(calls),
                  alignment_length=len(aligned[digests[0]]), variable_aa_sites=variable,
                  minimum_pairwise_overlap=minimum_overlap,
                  mean_pairwise_aa=(weighted_sum/total_pairs if total_pairs else 0)
                  if minimum_overlap >= .8 else None,
                  gap_patterns=len(gap_patterns), modal_gap_fraction=max(gap_patterns.values())/len(calls),
                  clustering_status=status)
    result.update(nt_diversity(aligned, calls, proteins))
    with (output / "distances.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["protein_sha256", *all_digests])
        for digest, row in zip(all_digests, all_distances):
            writer.writerow([digest, *("" if np.isnan(value) else value for value in row)])
    with (output / "overlap.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["protein_sha256", *all_digests])
        for digest, row in zip(all_digests, overlaps):
            writer.writerow([digest, *row])
    write_rows(output / "gap_patterns.tsv", ("pattern_sha256", "genomes", "fraction", "pattern"),
               [dict(pattern_sha256=hashlib.sha256(pattern.encode()).hexdigest(), genomes=count,
                     fraction=count/len(calls), pattern=pattern)
                for pattern, count in sorted(gap_patterns.items(), key=lambda item: (-item[1], item[0]))])
    assignments, families, stability = ([], [], [])
    if status == "ok":
        assignments, families, stability = classify(distances, digests, calls, group)
    write_rows(output / "assignments.tsv",
               ("group", "method", "threshold", "accession", "st", "family", "major", "protein_sha256"),
               assignments)
    write_rows(output / "families.tsv",
               ("group", "method", "threshold", "family", "genomes", "fraction", "major",
                "known_st_genomes", "distinct_sts", "st_counts"), families)
    write_rows(output / "stability.tsv",
               ("group", "method", "threshold", "callable", "families", "major_families", "f1", "f2",
                "major_fraction", "major_within_mean", "major_between_mean", "adjacent_ari", "known_st_genomes", "st_count",
                "st_balanced_f2_median", "st_balanced_f2_low", "st_balanced_f2_high", "linkage_ari"),
               stability)
    write_rows(output / "exact_variants.tsv",
               ("group", "protein_sha256", "genomes", "fraction", "length"),
               [dict(group=group, protein_sha256=d, genomes=counts[d], fraction=counts[d]/len(calls),
                     length=len(proteins[d])) for d in digests])
    write_rows(output / "overlap_exclusions.tsv", ("accession", "gene", "protein_sha256", "anchor_overlap"),
               [dict(accession=c["accession"], gene=c["gene"], protein_sha256=c["digest"],
                          anchor_overlap=overlaps[anchor_index, all_digests.index(c["digest"])])
                     for c in all_calls if c["digest"] not in retained])
    (output / "metrics.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    (output / "complete.tsv").write_text("status\ncomplete\n")
    print(f"{group}: {len(calls)} calls, {len(digests)} proteins, overlap {minimum_overlap:.3f}", flush=True)


def main(task):
    if not (ROOT / "prepared.tsv").is_file():
        raise ValueError("Inputs not prepared")
    provenance = json.loads((ROOT / "provenance.json").read_text())
    if sha256(ROOT / "loci.tsv") != provenance["loci_sha256"]:
        raise ValueError("Locus list changed")
    loci = [row["group"] for row in read_table(ROOT / "loci.tsv") if int(row["task"]) == task]
    if not loci:
        raise ValueError(f"No loci for task {task}")
    out = ROOT / "tasks" / str(task)
    if out.exists():
        raise FileExistsError(f"Refusing to overwrite {out}")
    out.mkdir(parents=True)
    db = sqlite3.connect(f"file:{ROOT / 'inputs.sqlite'}?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    for group in loci:
        analyze(group, db, out / group)
    db.close()
    (out / "provenance.json").write_text(json.dumps({
        "task": task, "groups": loci, "loci_sha256": provenance["loci_sha256"],
        "script_sha256": sha256(Path(__file__)), "thresholds": THRESHOLDS,
        "methods": METHODS, "mafft_version": subprocess.run(["mafft", "--version"],
             capture_output=True, text=True, check=True).stderr.strip(),
    }, indent=2) + "\n")
    (out / "complete.tsv").write_text("status\ncomplete\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task", type=int, required=True)
    main(parser.parse_args().task)
