import csv, re
from collections import Counter

seen = set()
code_epithet = Counter()
gtdb_suffix_genus = Counter()

with open('../bacteroides_metabiosis_paper/data/figure6/cgc_data.csv') as f:
    for row in csv.DictReader(f):
        m = row['Mag']
        if m in seen:
            continue
        seen.add(m)
        sp = row['Species'].strip()
        if sp and re.match(r'.+\s+sp\d+', sp):
            code_epithet[sp] += 1
        elif sp and '_' in sp.split()[0]:
            gtdb_suffix_genus[sp] += 1

print(f"MAGs with accession-style epithet (sp+digits): {sum(code_epithet.values())} ({len(code_epithet)} unique)")
print("Top examples:")
for s, c in code_epithet.most_common(10):
    print(f"  {c:4d}  {s}")

print()
print(f"GTDB-suffixed genus + real species name: {sum(gtdb_suffix_genus.values())} ({len(gtdb_suffix_genus)} unique)")
print("Top examples:")
for s, c in gtdb_suffix_genus.most_common(10):
    print(f"  {c:4d}  {s}")
