import openpyxl, csv
from collections import Counter

wb = openpyxl.load_workbook('document/manuscript/ncbi/mimag_biosample_metadata.xlsx')
ws = wb.active
header = [c.value for c in ws[12]]
org_col = header.index('*organism') + 1

orgs = Counter(ws.cell(r, org_col).value for r in range(13, ws.max_row + 1))
print("Top 15 organism names in final xlsx:")
for o, c in orgs.most_common(15):
    print(f"  {c:5d}  {o}")

rows = list(csv.DictReader(open('document/manuscript/ncbi/gtdb_to_ncbi_organism_map.csv')))
ncbi_map = {r['gtdb_name']: r['ncbi_name'] for r in rows}

print("\nKey GTDB->NCBI name checks:")
checks = ['Clostridium_AQ innocuum', 'Ruminococcus_B gnavus',
          'Enterococcus_B faecium', 'Blautia_A caecimuris',
          'Clostridium_AQ sp.', 'Blautia_A sp.']
for t in checks:
    print(f"  {t}  ->  {ncbi_map.get(t, '(not in map)')}")

print("\nFamily+ level organisms (bacterium suffix):")
for o, c in orgs.most_common():
    if o and o.endswith(" bacterium"):
        print(f"  {c:5d}  {o}")
