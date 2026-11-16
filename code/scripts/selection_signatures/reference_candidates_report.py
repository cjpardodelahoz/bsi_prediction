#!/usr/bin/env python3
"""Map discovery groups to reference CDSs and summarize genomic distribution."""

import json
from collections import Counter, defaultdict
from pathlib import Path

from scipy.stats import hypergeom

from family_screen import ROOT, write_rows
from pgap2_grid import read_table
from prepare_selection_cohort import sha256

OUT = ROOT / "reference_candidates"
HIT_FIELDS = ("query", "target", "identity", "aligned", "qlen", "slen", "qstart",
              "qend", "sstart", "send", "bitscore", "evalue")


def best_mappings(scores):
    """Require a unique best target and reciprocal unique best group."""
    by_group, by_target = defaultdict(list), defaultdict(list)
    for (group, target), hit in scores.items():
        by_group[group].append((target, hit["bitscore"]))
        by_target[target].append((group, hit["bitscore"]))
    result = {}
    for group, hits in by_group.items():
        ordered = sorted(hits, key=lambda x: (-x[1], x[0]))
        target, score = ordered[0]
        group_tie = sum(value == score for _, value in hits) > 1
        target_hits = by_target[target]
        best_score = max(value for _, value in target_hits)
        winners = [name for name, value in target_hits if value == best_score]
        status = ("ambiguous_target_tie" if group_tie else
                  "nonreciprocal_or_merged" if winners != [group] else "reciprocal_best")
        result[group] = dict(target=target, mapping_status=status,
                             second_target_bitscore=ordered[1][1] if len(ordered) > 1 else None)
    return result


def adjust_bh(pvalues):
    n = len(pvalues)
    result = [0.0] * n
    smallest = 1.0
    for index in sorted(range(n), key=lambda i: pvalues[i], reverse=True):
        rank = sum(value <= pvalues[index] for value in pvalues)
        smallest = min(smallest, pvalues[index] * n / rank)
        result[index] = smallest
    return result


def main():
    if not (OUT / "mapping_complete.tsv").is_file():
        raise ValueError("Reference mapping job incomplete")
    if (OUT / "report_complete.tsv").exists():
        raise FileExistsError("Reference report already exists")
    preparation = json.loads((OUT / "preparation.json").read_text())
    ranking_path = ROOT / "discrete_ranking_1pct/ranking_st.tsv"
    if sha256(ranking_path) != preparation["ranking_sha256"]:
        raise ValueError("Discovery ranking changed")
    loci = read_table(ROOT / "loci.tsv")
    eligible = {r["group"] for r in read_table(ROOT / "report/locus_metrics.tsv")
                if r["clustering_status"] == "ok"}
    ranked = {r["group"]: r for r in read_table(ranking_path)}
    reference = {r["target"]: r for r in read_table(OUT / "reference_cds.tsv")}
    scores = {}
    with (OUT / "reference_hits.tsv").open() as handle:
        for line in handle:
            values = line.rstrip("\n").split("\t")
            if len(values) != len(HIT_FIELDS):
                raise ValueError("Malformed DIAMOND result")
            row = dict(zip(HIT_FIELDS, values))
            group = row["query"].split("|")[0]
            row["bitscore"] = float(row["bitscore"])
            row["identity"] = float(row["identity"])
            row["query_coverage"] = (int(row["qend"]) - int(row["qstart"]) + 1) / int(row["qlen"])
            row["target_coverage"] = (int(row["send"]) - int(row["sstart"]) + 1) / int(row["slen"])
            if row["target"] not in reference:
                raise ValueError("Unknown reference hit target")
            if row["identity"] < 80 or min(row["query_coverage"], row["target_coverage"]) < .8:
                continue
            key = (group, row["target"])
            if key not in scores or row["bitscore"] > scores[key]["bitscore"]:
                scores[key] = row
    mappings = best_mappings(scores)
    rows = []
    for locus in loci:
        group = locus["group"]
        row = dict(group=group, clusterable=int(group in eligible), passes_criteria=int(group in ranked),
                   rank=ranked[group]["rank"] if group in ranked else "",
                   mapping_status="no_qualifying_hit", reference_locus="", reference_gene="",
                   reference_product="", reference_protein="", replicon="", replicon_type="",
                   start="", end="", strand="", identity="", query_coverage="", target_coverage="",
                   bitscore="", second_target_bitscore="", query_protein_sha256="")
        if group in mappings:
            mapping = mappings[group]
            hit = scores[(group, mapping["target"])]
            ref = reference[mapping["target"]]
            row.update(mapping_status=mapping["mapping_status"], reference_locus=mapping["target"],
                       reference_gene=ref["gene"], reference_product=ref["product"],
                       reference_protein=ref["protein_id"], replicon=ref["replicon"],
                       replicon_type=ref["replicon_type"], start=ref["start"], end=ref["end"],
                       strand=ref["strand"], identity=hit["identity"], query_coverage=hit["query_coverage"],
                       target_coverage=hit["target_coverage"], bitscore=hit["bitscore"],
                       second_target_bitscore=mapping["second_target_bitscore"],
                       query_protein_sha256=hit["query"].split("|")[1])
        rows.append(row)
    write_rows(OUT / "locus_reference_mapping.tsv", list(rows[0]), rows)
    accepted = [r for r in rows if r["mapping_status"] == "reciprocal_best"]
    chrom = [r for r in accepted if r["replicon"] == "CP014449.1" and r["clusterable"]]
    if len({r["reference_locus"] for r in chrom}) != len(chrom):
        raise ValueError("Reference chromosome targets reused")
    chromosome_length = int(next(r["replicon_length"] for r in reference.values()
                                 if r["replicon"] == "CP014449.1"))
    total, selected = len(chrom), sum(r["passes_criteria"] for r in chrom)
    if not total or not selected:
        raise ValueError("No mapped discovery background or candidates")
    bins = []
    for start in range(1, chromosome_length+1, 100000):
        end = min(start + 99999, chromosome_length)
        members = [r for r in chrom if start - 1 < (int(r["start"])+int(r["end"]))/2 <= end]
        n = len(members)
        k = sum(r["passes_criteria"] for r in members)
        expected = n * selected / total
        bins.append(dict(start=start, end=end, eligible_mapped=n, selected=k,
                         expected_selected=expected, fraction=k/n if n else None,
                         fold_enrichment=k/expected if expected else None,
                         p_overrepresentation=float(hypergeom.sf(k-1, total, selected, n)) if n else 1))
    if sum(r["eligible_mapped"] for r in bins) != total or sum(r["selected"] for r in bins) != selected:
        raise ValueError("Chromosome bins do not cover all mapped loci exactly once")
    for row, q in zip(bins, adjust_bh([r["p_overrepresentation"] for r in bins])):
        row["q_bh"] = q
    write_rows(OUT / "chromosome_bins_100kb.tsv", list(bins[0]), bins)
    summary = dict(reference="GCA_001594345.1 / ATCC 700221", chromosome="CP014449.1",
                   chromosome_length=chromosome_length, groups=len(rows),
                   mapping_status=dict(Counter(r["mapping_status"] for r in rows)),
                   selected_groups=len(ranked),
                   selected_mapping_status=dict(Counter(r["mapping_status"] for r in rows if r["passes_criteria"])),
                   mapped_clusterable_chromosome=total, mapped_selected_chromosome=selected,
                   selected_accepted_plasmid=sum(r["passes_criteria"] and r["replicon_type"] == "plasmid" for r in accepted),
                   bins_q_below_005=sum(r["q_bh"] < .05 for r in bins),
                   pbp1b=next(r for r in rows if r["group"] == "clust_2771"),
                   script_sha256=sha256(Path(__file__)))
    (OUT / "mapping_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (OUT / "report_complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
