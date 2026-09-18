#!/usr/bin/env python3
import csv

path = "/data1/xavierj/carlos/bsi_prediction/analyses/picrust_custom_traits/custom_trait_table.tsv"
check_accessions = {
    "GCF_005080825.1", "GCF_024029855.1", "GCA_024349705.1",
    "GCF_018221465.1", "GCA_013791955.1", "GCF_001499735.1", "GCF_004366075.1",
}

with open(path) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    n_rows = 0
    n_zero_rows = 0
    row_sums = []
    for row in reader:
        n_rows += 1
        genome = row[0]
        total = sum(int(x) for x in row[1:])
        row_sums.append(total)
        if total == 0:
            n_zero_rows += 1
        if genome in check_accessions:
            print(f"{genome} -> row sum: {total}")

print()
print(f"Total genomes: {n_rows}")
print(f"All-zero rows: {n_zero_rows}")
print(f"Grand total counts across table: {sum(row_sums)}")
print(f"Max single-genome row sum: {max(row_sums)}")
