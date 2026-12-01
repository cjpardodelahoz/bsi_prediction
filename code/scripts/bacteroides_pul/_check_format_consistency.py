import openpyxl, re, csv
from collections import Counter

wb = openpyxl.load_workbook('document/manuscript/ncbi/mimag_biosample_metadata.xlsx')
ws = wb.active
header = [c.value for c in ws[12]]
org_col = header.index('*organism') + 1
orgs = Counter(ws.cell(r, org_col).value for r in range(13, ws.max_row + 1))

# Find genus-level names WITHOUT sp. (single word, capitalized)
no_sp = [(c, n) for n, c in orgs.items()
         if n and len(n.split()) == 1 and n[0].isupper()]
print("Genus-level names WITHOUT 'sp.' suffix:")
for c, n in sorted(no_sp, reverse=True):
    print(f"  {c:5d}  {n}")
if not no_sp:
    print("  (none)")

# Find family/order names WITHOUT bacterium (ending in -aceae, -ales, etc.)
no_bact = [(c, n) for n, c in orgs.items()
           if n and not n.endswith('bacterium') and len(n.split()) >= 2
           and re.search(r'(aceae|ales|ia|eae)$', n.split()[0])]
print("\nFamily/order names WITHOUT 'bacterium' suffix:")
for c, n in sorted(no_bact, reverse=True):
    print(f"  {c:5d}  {n}")
if not no_bact:
    print("  (none)")

# Check lookup table for bare genus names
print("\nLookup table entries: bare genus names (no sp./species epithet):")
with open('document/manuscript/ncbi/gtdb_to_ncbi_organism_map.csv') as f:
    for row in csv.DictReader(f):
        name = row['ncbi_name']
        if len(name.split()) == 1 and name[0].isupper():
            print(f"  {row['gtdb_name']!r}  ->  {name!r}  ({row['strategy']})")
