import openpyxl, re
from collections import Counter

wb = openpyxl.load_workbook('document/manuscript/ncbi/mimag_biosample_metadata.xlsx')
ws = wb.active
header = [c.value for c in ws[12]]
org_col = header.index('*organism') + 1
orgs = Counter(ws.cell(r, org_col).value for r in range(13, ws.max_row + 1))

def classify(name):
    parts = name.split()
    if len(parts) == 1:
        return "bare-word"       # bare genus or rank — problematic
    if parts[-1] == 'bacterium':
        return "family_level"    # Family bacterium
    if parts[-1] == 'sp.':
        return "genus_sp"        # Genus sp.
    return "species"             # Genus species

cats = Counter(classify(n) for n in orgs)
print("Name format categories (unique names):")
for k, v in cats.most_common():
    print("  {:6d} unique names  {}".format(v, k))

sp_mags  = sum(c for n, c in orgs.items() if classify(n) == 'species')
g_mags   = sum(c for n, c in orgs.items() if classify(n) == 'genus_sp')
f_mags   = sum(c for n, c in orgs.items() if classify(n) == 'family_level')
b_mags   = sum(c for n, c in orgs.items() if classify(n) == 'bare-word')

print("\nMAG counts by format:")
print("  species level (Genus species)  : {}".format(sp_mags))
print("  genus level   (Genus sp.)      : {}".format(g_mags))
print("  family+       (Family bacterium): {}".format(f_mags))
print("  bare word (PROBLEM)            : {}".format(b_mags))
if b_mags > 0:
    bare = [n for n in orgs if classify(n) == 'bare-word']
    print("  Bare-word names:", bare[:20])
