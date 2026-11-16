#!/usr/bin/env python3
"""Join local eggNOG results and reciprocal reference mappings without name guessing."""

import csv
import json

from family_screen import ROOT, write_rows
from pgap2_grid import read_table

OUT = ROOT / "reference_candidates"


def read_annotations(path):
    with path.open() as handle:
        lines = [line.lstrip("#") for line in handle
                 if line.startswith("#query\t") or (line.strip() and not line.startswith("#"))]
    if not lines or not lines[0].startswith("query\t"):
        raise ValueError("Missing eggNOG annotation header")
    rows = list(csv.DictReader(lines, delimiter="\t"))
    if len({r["query"] for r in rows}) != len(rows):
        raise ValueError("Duplicate eggNOG annotation query")
    return {r["query"]: r for r in rows}


def main():
    if not (OUT / "report_complete.tsv").exists() or not (OUT / "eggnog/complete.tsv").exists():
        raise ValueError("Mapping or eggNOG job incomplete")
    if (OUT / "annotations_complete.tsv").exists():
        raise FileExistsError("Annotation report already exists")
    annotations = read_annotations(OUT / "eggnog/top_families.emapper.annotations")
    representatives = read_table(OUT / "representatives.tsv")
    if set(annotations) - {r["query"] for r in representatives}:
        raise ValueError("Unknown annotation query")
    mappings = {r["group"]: r for r in read_table(OUT / "locus_reference_mapping.tsv")}
    fields = ("seed_ortholog", "evalue", "score", "max_annot_lvl", "COG_category", "Description",
              "Preferred_name", "EC", "KEGG_ko", "KEGG_Pathway", "PFAMs")
    detailed = []
    for representative in representatives:
        annotation = annotations.get(representative["query"], {})
        detailed.append(dict(representative, annotation_status="annotated" if annotation else "no_annotation",
                             **{f"eggnog_{field}": annotation.get(field, "") for field in fields}))
    write_rows(OUT / "top_families_annotations.tsv", list(detailed[0]), detailed)
    summary = []
    for group in dict.fromkeys(r["group"] for r in representatives):
        rows = [r for r in detailed if r["group"] == group]
        if sorted(r["family"] for r in rows) != ["1", "2"]:
            raise ValueError(f"Expected two family representatives for {group}")
        mapped = mappings[group]
        reciprocal = mapped["mapping_status"] == "reciprocal_best"
        def values(field):
            return sorted({r[f"eggnog_{field}"] for r in rows
                           if r[f"eggnog_{field}"] not in ("", "-")})
        names = values("Preferred_name")
        descriptions = values("Description")
        summary.append(dict(
            rank=rows[0]["rank"], group=group, mapping_status=mapped["mapping_status"],
            reference_locus=mapped["reference_locus"] if reciprocal else "",
            replicon=mapped["replicon"] if reciprocal else "",
            start=mapped["start"] if reciprocal else "", end=mapped["end"] if reciprocal else "",
            reference_gene=mapped["reference_gene"] if reciprocal else "",
            reference_product=mapped["reference_product"] if reciprocal else "",
            eggnog_preferred_names="; ".join(names), eggnog_descriptions=" | ".join(descriptions),
            eggnog_EC="; ".join(values("EC")), eggnog_KEGG_ko="; ".join(values("KEGG_ko")),
            eggnog_PFAMs=" | ".join(values("PFAMs")),
            annotated_representatives=sum(r["annotation_status"] == "annotated" for r in rows),
            family_name_discordance=int(len(names) > 1),
            family_description_discordance=int(len(descriptions) > 1)))
    write_rows(OUT / "top_loci_annotations.tsv", list(summary[0]), summary)
    (OUT / "annotations_complete.tsv").write_text("status\ncomplete\n")
    print(json.dumps(dict(loci=len(summary), representatives=len(detailed), annotated=len(annotations),
                          name_discordant_groups=sum(r["family_name_discordance"] for r in summary)), indent=2))


if __name__ == "__main__":
    main()
