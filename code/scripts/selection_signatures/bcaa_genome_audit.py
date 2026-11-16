#!/usr/bin/env python3
"""Audit BCAA-related annotations, targeted homology, and existing linkage."""

import argparse
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen


PROJECT = Path(__file__).resolve().parents[3]
ROOT = PROJECT / "analyses/selection_signatures/family_discovery"
OUT = ROOT / "bcaa_genome_audit"
SAMPLES = ("cp18", "cp30", "cp4.2", "cp10.2")
BLAST_FIELDS = (
    "query", "target", "identity", "alignment_length", "query_length",
    "target_length", "query_start", "query_end", "target_start", "target_end",
    "evalue", "bitscore",
)
BS_GENES = (
    "ilvA", "ilvB", "ilvH", "ilvC", "ilvD", "ilvE",
    "leuA", "leuB", "leuC", "leuD", "bcaP", "braB", "brnQ",
)
EC_GENES = (
    "ilvA", "ilvB", "ilvN", "ilvC", "ilvD", "ilvE",
    "leuA", "leuB", "leuC", "leuD", "livJ", "livK", "livH",
    "livM", "livG", "livF", "avtA", "tdcB",
)


def read_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path, rows):
    if not rows:
        raise ValueError(f"No records to write: {path}")
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def references():
    OUT.mkdir(exist_ok=True)
    rows = []
    sources = []
    for organism, genes in ((224308, BS_GENES), (83333, EC_GENES)):
        query = (
            f"(organism_id:{organism}) AND (reviewed:true) AND ("
            + " OR ".join(f"gene_exact:{gene}" for gene in genes) + ")"
        )
        url = "https://rest.uniprot.org/uniprotkb/search?" + urlencode({
            "query": query, "format": "tsv", "size": 500,
            "fields": "accession,id,gene_names,protein_name,length,sequence,organism_name",
        })
        with urlopen(url, timeout=90) as response:
            raw = response.read()
        (OUT / f"references_{organism}.tsv").write_bytes(raw)
        sources.append(dict(url=url, sha256=hashlib.sha256(raw).hexdigest()))
        entries = list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))
        represented = set()
        for entry in entries:
            matches = [g for g in genes if g in entry["Gene Names"].split()]
            if not matches:
                raise ValueError(f"Unmatched reference: {entry}")
            gene = matches[0]
            represented.update(matches)
            sequence = entry["Sequence"]
            if len(sequence) != int(entry["Length"]):
                raise ValueError(f"Reference length mismatch: {entry['Entry']}")
            rows.append(dict(
                query=f"{organism}__{gene}__{entry['Entry']}",
                accession=entry["Entry"], gene=gene,
                category="transport" if gene in ("bcaP", "braB", "brnQ") or gene.startswith("liv") else "biosynthesis",
                organism=entry["Organism"], product=entry["Protein names"],
                length=len(sequence), sequence=sequence,
                sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
            ))
        if represented != set(genes):
            raise ValueError(f"Missing curated references: {set(genes) - represented}")
    write_rows(OUT / "references.tsv", rows)
    with (OUT / "references.faa").open("w") as handle:
        for row in rows:
            handle.write(f">{row['query']}\n{row['sequence']}\n")
    (OUT / "reference_provenance.json").write_text(json.dumps(sources, indent=2) + "\n")
    print(f"Downloaded {len(rows)} reviewed public references.")


def parse_hits(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, fieldnames=BLAST_FIELDS, delimiter="\t"))
    for row in rows:
        for key in ("identity", "evalue", "bitscore"):
            row[key] = float(row[key])
        for key in set(BLAST_FIELDS) - {"query", "target", "identity", "evalue", "bitscore"}:
            row[key] = int(row[key])
        row["query_coverage"] = (
            abs(row["query_end"] - row["query_start"]) + 1
        ) / row["query_length"]
        row["supported_full_length_homology"] = (
            row["evalue"] <= 1e-10
            and row["identity"] >= 25
            and row["query_coverage"] >= .7
        )
    return rows


def linkage():
    matches = [
        row for row in read_rows(ROOT / "regional_linkage_1pct/pbp1b_pairs.tsv")
        if row["group1"] == "clust_203" and row["group2"] == "clust_2771"
    ]
    if len(matches) != 1:
        raise ValueError("Expected one oriented BCAA/Pbp1B pair.")
    row = matches[0]
    a, b, c, d = (int(row[k]) for k in ("n11", "n12", "n21", "n22"))
    calls = read_rows(ROOT / "regional_linkage_1pct/1900_2100kb/families.tsv")
    partitions = [
        (int(r["clust_203"] or 0), int(r["clust_2771"] or 0))
        for r in calls
    ]
    joint = [(x, y) for x, y in partitions if x > 0 and y > 0]
    cells = Counter((x, y) for x, y in joint if x <= 2 and y <= 2)
    if [cells[k] for k in ((1, 1), (1, 2), (2, 1), (2, 2))] != [a, b, c, d]:
        raise ValueError("Raw family calls disagree with saved binary contingency.")
    if len(joint) != int(row["joint_callable"]) or sum(cells.values()) != int(row["binary_n"]):
        raise ValueError("Raw family calls disagree with saved sample counts.")
    def choose2(n):
        return n * (n - 1) / 2
    cross = Counter(joint)
    sx = sum(choose2(n) for n in Counter(x for x, y in joint).values())
    sy = sum(choose2(n) for n in Counter(y for x, y in joint).values())
    expected = sx * sy / choose2(len(joint))
    ari = (sum(choose2(n) for n in cross.values()) - expected) / ((sx + sy) / 2 - expected)
    if not math.isclose(ari, float(row["ari"]), abs_tol=1e-12):
        raise ValueError("Raw family calls disagree with saved all-family ARI.")
    by_st = defaultdict(Counter)
    for call, (x, y) in zip(calls, partitions):
        if x in (1, 2) and y in (1, 2) and call["st"].strip().upper() not in (
            "", "NA", "N/A", "NONE", "UNKNOWN", "-", "NAN"
        ):
            by_st[call["st"]][x, y] += 1
    covariance = variance_x = variance_y = 0
    informative_sts = informative_genomes = 0
    for table in by_st.values():
        n = sum(table.values())
        nx = table[1, 1] + table[1, 2]
        ny = table[1, 1] + table[2, 1]
        if not (0 < nx < n and 0 < ny < n):
            continue
        informative_sts += 1
        informative_genomes += n
        covariance += table[1, 1] - nx * ny / n
        variance_x += nx * (n - nx) / n
        variance_y += ny * (n - ny) / n
    within_st_r2 = covariance**2 / (variance_x * variance_y)
    if not math.isclose(within_st_r2, float(row["within_st_r2"]), abs_tol=1e-12):
        raise ValueError("Raw family calls disagree with saved within-ST r2.")
    if (informative_sts, informative_genomes) != (
        int(row["both_variable_sts"]), int(row["both_variable_st_genomes"])
    ):
        raise ValueError("Within-ST denominator mismatch.")
    denominator = (a+b)*(c+d)*(a+c)*(b+d)
    phi = (a*d-b*c) / math.sqrt(denominator)
    if not math.isclose(phi**2, float(row["r2"]), abs_tol=1e-12):
        raise ValueError("BCAA/Pbp1B r2 does not match contingency.")
    write_rows(OUT / "bcaa_pbp1b_linkage.tsv", [dict(
        row, verified_phi=phi,
        fraction_same_numeric_family=(a+d)/(a+b+c+d),
        pbp1_family1_given_bcaa1=a/(a+b),
        pbp1_family2_given_bcaa2=d/(c+d),
    )])
    (OUT / "linkage_verification.json").write_text(json.dumps({
        "cohort": len(calls), "joint_all_family": len(joint),
        "joint_top_two": sum(cells.values()), "binary_r2": phi**2,
        "all_family_ari": ari, "within_st_r2": within_st_r2,
        "informative_sts": informative_sts, "informative_st_genomes": informative_genomes,
    }, indent=2) + "\n")


def report():
    references_by_id = {r["query"]: r for r in read_rows(OUT / "references.tsv")}
    proteins = read_rows(ROOT / "paired_isolates/proteins.tsv")
    by_id = {r["protein"]: r for r in proteins}
    annotations = [
        r for r in proteins
        if re.search(
            r"branched.chain|acetolactate|acetohydroxy|dihydroxy.acid|"
            r"isopropylmalate|threonine dehydrat|amino.acid.*(?:transport|permease|binding)|"
            r"(?:transport|permease).*amino.acid|oligopeptide|dipeptide.*transport",
            r["product"], re.I,
        ) or re.fullmatch(r"(?:ilv[A-Z]|leu[A-D]|bcaP|brnQ\d*|liv[A-Z])", r["gene"])
    ]
    write_rows(OUT / "annotation_inventory.tsv", annotations)
    protein_hits = parse_hits(OUT / "blastp.tsv")
    for row in protein_hits:
        protein = by_id[row["target"]]
        row.update(sample=protein["sample"], gene=protein["gene"], product=protein["product"])
    write_rows(OUT / "protein_hits_annotated.tsv", protein_hits)
    best = []
    all_genome_hits = []
    for sample in SAMPLES:
        genome_hits = parse_hits(OUT / f"{sample}_tblastn.tsv")
        for hit in genome_hits:
            hit["sample"] = sample
        all_genome_hits.extend(genome_hits)
        for query, ref in references_by_id.items():
            ph = sorted(
                [r for r in protein_hits if r["query"] == query and r["sample"] == sample],
                key=lambda r: r["bitscore"], reverse=True,
            )
            nh = sorted(
                [r for r in genome_hits if r["query"] == query],
                key=lambda r: r["bitscore"], reverse=True,
            )
            row = dict(sample=sample, query=query, reference_gene=ref["gene"], category=ref["category"])
            for label, hits in (("protein", ph), ("genome", nh)):
                # Prefer a qualifying full-length hit over a stronger short fragment.
                supported = [h for h in hits if h["supported_full_length_homology"]]
                chosen = (supported or hits)
                hit = chosen[0] if chosen else None
                row.update({
                    f"{label}_{key}": hit[key] if hit else ""
                    for key in ("target", "identity", "query_coverage", "evalue", "bitscore",
                                "supported_full_length_homology")
                })
                if label == "protein":
                    row.update(protein_gene=hit["gene"] if hit else "",
                               protein_product=hit["product"] if hit else "")
            best.append(row)
    write_rows(OUT / "genome_hits.tsv", all_genome_hits)
    write_rows(OUT / "reference_presence.tsv", best)
    transport = [
        r for r in protein_hits
        if references_by_id[r["query"]]["category"] == "transport"
        and r["supported_full_length_homology"]
    ]
    write_rows(OUT / "transporter_homologs.tsv", transport)
    quartets = read_rows(ROOT / "paired_isolates/all_quartets.tsv")
    relevant = {r["protein"] for r in annotations} | {r["target"] for r in transport}
    selected_quartets = [
        r for r in quartets
        if any(r[f"{sample}_protein"] in relevant for sample in SAMPLES)
    ]
    write_rows(OUT / "relevant_isolate_quartets.tsv", selected_quartets)
    focal = [
        r for r in selected_quartets
        if r["gene"] in ("brnQ", "brnQ2", "azlC", "azlD", "azlC2", "azlD2", "ilvE", "alsS", "alsD")
        or r["public_group"] in ("clust_5773", "clust_1446", "clust_4087")
    ]
    fields = (
        "gene", "product", "public_group", "discovery_candidate",
        "shared_phenotype_substitutions", "exact_phenotype_alleles",
        "cp18__cp30_differences", "cp4.2__cp10.2_differences",
        "cp18__cp4.2_differences", "cp30__cp10.2_differences",
    ) + tuple(f"{sample}_{field}" for sample in SAMPLES for field in ("protein", "length"))
    write_rows(OUT / "focal_loci.tsv", [{k: r[k] for k in fields} for r in focal])
    linkage()
    inputs = [
        ROOT / "paired_isolates/proteins.tsv", ROOT / "paired_isolates/proteins.faa",
        OUT / "references.faa", ROOT / "regional_linkage_1pct/pbp1b_pairs.tsv",
        OUT / "references.tsv", OUT / "blastp.tsv", OUT / "genome_checksums.txt",
        OUT / "blast_version.txt", Path(__file__),
        ROOT / "paired_isolates/all_quartets.tsv",
        ROOT / "regional_linkage_1pct/1900_2100kb/families.tsv",
    ] + [OUT / f"{sample}_tblastn.tsv" for sample in SAMPLES]
    (OUT / "report_provenance.json").write_text(json.dumps({
        "input_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        "homology_criterion": "E<=1e-10, identity>=25%, single-HSP reference coordinate coverage>=70%; not a substrate-specific functional assignment.",
        "absence_caveat": "No qualifying hit is not definitive absence: divergent genes, split hits, alternative pathways, and assembly defects remain possible. Raw hits retained at E<=1e-5.",
        "samples": SAMPLES,
    }, indent=2) + "\n")
    print(f"Audited {len(proteins)} proteins, {len(best)} reference/sample combinations.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("references", "report"))
    args = parser.parse_args()
    {"references": references, "report": report}[args.command]()
