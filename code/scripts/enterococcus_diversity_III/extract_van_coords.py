#!/usr/bin/env python3
"""Extract van operon gene coordinates from Prokka GFF for gggenes visualization."""

import sys
import os

PROJ = "/data1/xavierj/carlos/bsi_prediction"
PROKKA = f"{PROJ}/analyses/enterococcus_diversity_III/prokka_isolates"

# Representative isolates: cp18 (ST18), cp30 (ST736)
ISOLATES = {
    "cp18": ("cp18", "gnl|Prokka|EFMCP18_3"),
    "cp30": ("cp30", "gnl|Prokka|EFMCP30_4"),
}

# Van gene product pattern → canonical name
VAN_GENES = {
    "response regulator": "vanR",
    "sensory-kinase": "vanS",
    "sensor kinase": "vanS",
    "histidine kinase": "vanS",
    "adaptive-response sensory-kinase": "vanS",
    "d-lactate dehydrogenase": "vanH",
    "d-alanine--d-alanine ligase": "vanA",
    "d-alanyl-d-alanine dipeptidase": "vanX",
    "d-alanyl-d-alanine carboxypeptidase": "vanY",
    "teicoplanin resistance": "vanZ",
}

IS_KEYWORDS = ["transposase", "resolvase", "insertion sequence", "IS1", "ISL3", "IS6",
               "tnp", "integrase"]

print("isolate\tcontig\tstart\tend\tstrand\tgene_label\tgene_type")

for label, (isolate_dir, contig_id) in ISOLATES.items():
    gff_path = f"{PROKKA}/{isolate_dir}/{isolate_dir}.gff"
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqname = parts[0]
            feature = parts[2]
            if seqname != contig_id or feature != "CDS":
                continue
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k] = v
            product = attrs.get("product", "").lower()
            gene = attrs.get("gene", "").lower()

            # Identify van genes
            van_name = None
            for pattern, name in VAN_GENES.items():
                if pattern in product:
                    van_name = name
                    break

            # Identify IS elements
            is_element = any(kw in product or kw in gene for kw in IS_KEYWORDS)

            if van_name:
                print(f"{label}\t{contig_id}\t{start}\t{end}\t{strand}\t{van_name}\tvan_gene")
            elif is_element:
                # Only keep IS elements near the van operon (cp18: 27000-35000, cp30: 13500-27500)
                van_region = (27000, 35000) if label == "cp18" else (13500, 27500)
                if van_region[0] <= start <= van_region[1]:
                    is_label = attrs.get("gene", attrs.get("product", "IS"))
                    print(f"{label}\t{contig_id}\t{start}\t{end}\t{strand}\t{is_label}\tIS_element")
