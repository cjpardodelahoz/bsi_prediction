#!/usr/bin/env python3
import csv, collections

combined = "analyses/enterococcus_diversity_III/cell_wall_survey/combined_cell_wall_universe.tsv"
layer2 = "analyses/enterococcus_diversity_III/cell_wall_survey/all_cell_wall_cds.tsv"

LABELS = ["1044E_novelST","1044N_ST789","1179C_ST18","1179C_ST736","1179I_ST736",
          "cp18","cp19","cp20","cp21","cp23","cp30","cp31","cp32","cp33"]

layer2_genes = set()
with open(layer2) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        layer2_genes.add(row["canonical"].lower().strip())

pg_rows = []
with open(combined) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["source"] != "eggnog":
            continue
        if "M" not in row["cog"] and "ko00550" not in row["kegg_pathway"]:
            continue
        pg_rows.append(row)

by_name = collections.defaultdict(lambda: {"labels": set(), "desc": "", "cog": "", "kegg": ""})
for r in pg_rows:
    p = r["preferred_name"]
    by_name[p]["labels"].add(r["label"])
    by_name[p]["desc"] = r["description"][:65]
    by_name[p]["cog"] = r["cog"]

print("=== Novel DIFFERENTIAL COG-M or PG-KEGG genes (not in keyword sweep) ===")
print(f"{'Gene':<12} {'n':>3} {'COG':>5}  {'Description':<55}  ST pattern (1044:x/2  1179:x/3  cp:x/9)")
print("-"*130)
for pname, d in sorted(by_name.items(), key=lambda x: len(x[1]["labels"])):
    ls = d["labels"]
    plow = pname.lower().strip()
    if not plow or plow == "-" or plow in layer2_genes:
        continue
    if len(ls) == 14:
        continue
    p1044 = sum(1 for l in ls if "1044" in l)
    p1179 = sum(1 for l in ls if "1179" in l)
    pcp   = sum(1 for l in ls if l.startswith("cp"))
    pattern = f"1044:{p1044}/2  1179:{p1179}/3  cp:{pcp}/9"
    print(f"{pname:<12} {len(ls):>3} {d['cog']:>5}  {d['desc']:<55}  {pattern}")

print()
print("=== Present in ALL 14 but NOT in keyword sweep (COG-M/ko00550) ===")
print(f"{'Gene':<20}  {'COG':>5}  Description")
print("-"*100)
for pname, d in sorted(by_name.items()):
    plow = pname.lower().strip()
    if not plow or plow == "-" or plow in layer2_genes:
        continue
    if len(d["labels"]) < 14:
        continue
    print(f"{pname:<20}  {d['cog']:>5}  {d['desc']}")
