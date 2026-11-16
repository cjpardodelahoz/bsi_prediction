#!/usr/bin/env python3
"""Map observed BrnQ-like protein differences to public sequence features."""

import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "analyses/selection_signatures/family_discovery"
OUT = BASE / "brnq_comparison/variant_map"
URLS = {
    "candidate_uniprot": "https://rest.uniprot.org/uniprotkb/Q3XYT8.json",
    "brnq1_uniprot": "https://rest.uniprot.org/uniprotkb/A0A0H2XHJ7.json",
    "pfam": "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF05525/protein/uniprot/Q3XYT8/",
}


def fasta(path):
    records = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f"Duplicate FASTA identifier: {name}")
            records[name] = ""
        elif line:
            if name is None:
                raise ValueError("Sequence before first FASTA header.")
            records[name] += line
    return records


def write_rows(path, rows):
    if not rows:
        raise ValueError(f"Empty report: {path}")
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def variant_rows(first, second, helices):
    if len(first) != len(second):
        raise ValueError("Direct coordinates require equal-length, gap-free forms.")
    if set(first + second) - set("ACDEFGHIKLMNPQRSTVWY"):
        raise ValueError("Unexpected amino acid or gap in protein forms.")
    return [
        dict(
            position=i, family1_aa=a, family2_aa=b,
            substitution=f"{a}{i}{b}",
            predicted_tm=";".join(
                f"TM{n}" for n, (start, end) in enumerate(helices, 1)
                if start <= i <= end
            ) or "outside_predicted_TM",
        )
        for i, (a, b) in enumerate(zip(first, second), 1) if a != b
    ]


def main():
    OUT.mkdir(exist_ok=True)
    entries = {}
    hashes = {}
    for name, url in URLS.items():
        with urlopen(url, timeout=90) as response:
            raw = response.read()
        (OUT / f"{name}.json").write_bytes(raw)
        entries[name] = json.loads(raw)
        hashes[url] = hashlib.sha256(raw).hexdigest()
    source = BASE / "brnq_comparison/proteins.faa"
    sequences = fasta(source)
    first, second = (sequences[f"clust_203__family{i}"] for i in (1, 2))
    if entries["candidate_uniprot"]["sequence"]["value"] != first:
        raise ValueError("Public annotation sequence does not exactly match family 1.")
    with (BASE / "paired_isolates/all_quartets.tsv").open() as handle:
        quartets = [
            r for r in csv.DictReader(handle, delimiter="\t")
            if r["public_group"] == "clust_203"
        ]
    if len(quartets) != 1:
        raise ValueError("Expected one candidate ortholog quartet.")
    quartet = quartets[0]
    isolates = fasta(BASE / "paired_isolates/proteins.faa")
    for sample, expected in (("cp18", first), ("cp30", second),
                             ("cp4.2", first), ("cp10.2", second)):
        if isolates[quartet[f"{sample}_protein"]] != expected:
            raise ValueError(f"{sample} differs from its proposed public form.")
    features = entries["candidate_uniprot"].get("features", [])
    helices = [
        (f["location"]["start"]["value"], f["location"]["end"]["value"])
        for f in features if f["type"] == "Transmembrane"
    ]
    if len(helices) != 12:
        raise ValueError(f"Expected 12 annotated TM helices, found {len(helices)}.")
    for start, end in helices:
        if not 1 <= start <= end <= len(first):
            raise ValueError("Invalid transmembrane interval.")
    domains = []
    for protein in entries["pfam"]["proteins"]:
        if protein["accession"].upper() != "Q3XYT8":
            raise ValueError("Unexpected Pfam target.")
        for location in protein["entry_protein_locations"]:
            for fragment in location["fragments"]:
                domains.append(dict(
                    accession="PF05525", name="Branch_AA_trans",
                    start=fragment["start"], end=fragment["end"],
                    annotation_type="Pfam family match, not a catalytic subdomain",
                ))
    write_rows(OUT / "domains.tsv", domains)
    write_rows(OUT / "transmembrane.tsv", [
        dict(helix=f"TM{i}", start=start, end=end,
             evidence="UniProt RuleBase ECO:0000256; predicted, not experimental")
        for i, (start, end) in enumerate(helices, 1)
    ])
    sites = {
        name: [f for f in entries[name].get("features", [])
               if f["type"] in ("Active site", "Binding site", "Site")]
        for name in ("candidate_uniprot", "brnq1_uniprot")
    }
    (OUT / "functional_site_annotations.json").write_text(json.dumps(sites, indent=2) + "\n")
    pdb = BASE / "brnq_comparison/structures/candidate_family1.pdb"
    residues = []
    for line in pdb.read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[21] == "A":
            residues.append(dict(position=int(line[22:26]), plddt=float(line[60:66])))
    if [r["position"] for r in residues] != list(range(1, len(first) + 1)):
        raise ValueError("AlphaFold residue numbering does not match protein coordinates.")
    write_rows(OUT / "confidence.tsv", residues)
    variants = variant_rows(first, second, helices)
    if len(variants) != 16 or int(quartet["shared_phenotype_substitutions"]) != 16:
        raise ValueError("Variant count does not match cultured-isolate comparison.")
    for row in variants:
        row["family1_plddt"] = residues[row["position"] - 1]["plddt"]
    write_rows(OUT / "variants.tsv", variants)
    (OUT / "summary.json").write_text(json.dumps({
        "length": len(first), "variants": len(variants),
        "variants_in_predicted_tm": sum(r["predicted_tm"] != "outside_predicted_TM" for r in variants),
        "tm_helices": len(helices),
        "residue_numbering": "1-based, full-length family-1/CP18 sequence; both forms 459 aa, no gaps",
        "family1_isolates": ["cp18", "cp4.2"],
        "family2_isolates": ["cp30", "cp10.2"],
        "active_or_binding_sites_annotated": {k: len(v) for k, v in sites.items()},
        "annotation_urls_sha256": hashes,
        "sequence_source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "pdb_sha256": hashlib.sha256(pdb.read_bytes()).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }, indent=2) + "\n")
    print((OUT / "summary.json").read_text())


if __name__ == "__main__":
    main()
