"""Audit organism names in the final xlsx for problematic GTDB artefacts."""
import openpyxl, re
from collections import Counter

wb = openpyxl.load_workbook('document/manuscript/ncbi/mimag_biosample_metadata.xlsx')
ws = wb.active
header = [c.value for c in ws[12]]
org_col = header.index('*organism') + 1

orgs = Counter(ws.cell(r, org_col).value for r in range(13, ws.max_row + 1))
all_names = list(orgs.keys())

# ── 1. GTDB suffix remaining on the species epithet (e.g. salivarius_E) ──────
gtdb_epithet = []
for name in all_names:
    parts = name.split()
    if len(parts) >= 2:
        # Last word has _[A-Z]+  (GTDB epithet suffix)
        if re.search(r'_[A-Z]+$', parts[-1]):
            gtdb_epithet.append((orgs[name], name))

print("=== 1. GTDB suffix on species EPITHET (e.g. salivarius_E) ===")
for c, n in sorted(gtdb_epithet, reverse=True):
    print(f"  {c:5d}  {n}")
if not gtdb_epithet:
    print("  (none)")

# ── 2. GTDB suffix remaining on genus in species name ─────────────────────────
gtdb_genus_in_sp = []
for name in all_names:
    parts = name.split()
    if len(parts) >= 2 and re.search(r'_[A-Z]+$', parts[0]):
        gtdb_genus_in_sp.append((orgs[name], name))

print("\n=== 2. GTDB suffix remaining on GENUS in species name ===")
for c, n in sorted(gtdb_genus_in_sp, reverse=True):
    print(f"  {c:5d}  {n}")
if not gtdb_genus_in_sp:
    print("  (none)")

# ── 3. Alphanumeric genus codes not caught by placeholder list ─────────────────
# Patterns: genus starts with 2-3 uppercase + digits, or contains dash+digits
alphanum_genus = []
for name in all_names:
    parts = name.split()
    g = parts[0]
    # Skip known-good patterns
    if g.startswith('[') or g[0].islower():
        continue
    # Flag: genus contains digits, or is all-caps with digits
    if re.search(r'\d', g) and not g.startswith('sp'):
        alphanum_genus.append((orgs[name], name))

print("\n=== 3. Alphanumeric genus codes (should be family-level) ===")
for c, n in sorted(alphanum_genus, reverse=True):
    print(f"  {c:5d}  {n}")
if not alphanum_genus:
    print("  (none)")

# ── 4. Names with brackets ─────────────────────────────────────────────────────
bracket_names = []
for name in all_names:
    if '[' in name or ']' in name:
        bracket_names.append((orgs[name], name))

print("\n=== 4. Names with brackets ===")
for c, n in sorted(bracket_names, reverse=True):
    print(f"  {c:5d}  {n}")
if not bracket_names:
    print("  (none)")

# ── 5. Names ending in 'bacterium' but genus still looks real ─────────────────
# These are intentional when family is placeholder; but flag all for review
bact_epithet = []
for name in all_names:
    parts = name.split()
    if len(parts) >= 2 and parts[-1] == 'bacterium':
        bact_epithet.append((orgs[name], name))

print("\n=== 5. Names ending in 'bacterium' (all current family+ fallbacks) ===")
for c, n in sorted(bact_epithet, reverse=True):
    print(f"  {c:5d}  {n}")
if not bact_epithet:
    print("  (none)")

# ── 6. Any remaining underscore anywhere in the name ─────────────────────────
underscore = []
for name in all_names:
    if '_' in name:
        underscore.append((orgs[name], name))

print("\n=== 6. Any underscore remaining in organism name ===")
for c, n in sorted(underscore, reverse=True):
    print(f"  {c:5d}  {n}")
if not underscore:
    print("  (none)")

# ── Summary ───────────────────────────────────────────────────────────────────
total_mags = ws.max_row - 12
print(f"\nTotal MAGs audited: {total_mags}")
print(f"Unique organism names: {len(all_names)}")
flagged = set(n for _,n in gtdb_epithet + gtdb_genus_in_sp + alphanum_genus + underscore)
print(f"MAGs with potentially problematic names: {sum(orgs[n] for n in flagged)}")
