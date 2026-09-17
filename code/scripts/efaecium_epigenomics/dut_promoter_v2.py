#!/usr/bin/env python3
"""
Promoter context analysis anchored to the confirmed methylation site positions
(not to GFF-derived ATG, which has coordinate discrepancy with combined reference).
"""
import pysam, re

PROJECT_ROOT = "/data1/xavierj/carlos/bsi_prediction"
FASTA  = f"{PROJECT_ROOT}/analyses/efaecium_epigenomics/phase1/refs/patient1179_combined.fasta"
CONTIG = "s1.ctg000002c"

SITE1_0 = 861039   # + strand methylated A in GACGGTTGGTA
SITE2_0 = 861106   # - strand methylated A (ref T on + strand) in TACCTGATGTC

ref = pysam.FastaFile(FASTA)

# ── 1. Confirm actual reference bases ────────────────────────────────────────
print("=== Reference bases at confirmed methylation site positions ===")
for pos, label in [(SITE1_0, "SITE1 (FWD A+a)"), (SITE2_0, "SITE2 (REV T-a)")]:
    base = ref.fetch(CONTIG, pos, pos+1)
    print(f"  {label}  0-based {pos}  ref base = {base!r}")

# ── 2. Sequence context: 200bp upstream of SITE1 → SITE2 and beyond ──────────
WIN_START = SITE1_0 - 150
WIN_END   = SITE2_0 + 150
window    = ref.fetch(CONTIG, WIN_START, WIN_END)

print()
print(f"=== Sequence from {WIN_START} to {WIN_END} (abs 0-based) ===")
print(f"    SITE1 at abs {SITE1_0} (window index {SITE1_0-WIN_START})")
print(f"    SITE2 at abs {SITE2_0} (window index {SITE2_0-WIN_START})")
print()

for i in range(0, len(window), 10):
    chunk = window[i:i+10]
    abs_start = WIN_START + i
    # Mark sites
    marks = []
    for j in range(len(chunk)):
        ap = abs_start + j
        if ap == SITE1_0:
            marks.append("^S1")
        elif ap == SITE2_0:
            marks.append("^S2")
    print(f"  {abs_start}  {chunk}  {'  '.join(marks)}")

# ── 3. Motif search in window ────────────────────────────────────────────────
print()
print("=== Motif search in window ===")
for m in re.finditer(r'GAC.{5}GTA', window, re.IGNORECASE):
    a = WIN_START + m.start() + 1   # methylated A (pos 1 of motif)
    print(f"  FWD GACNNNNNGTA at window offset {m.start()}  abs start {WIN_START+m.start()}  seq={m.group()}  methyl_A_abs={a}")
for m in re.finditer(r'TAC.{5}GTC', window, re.IGNORECASE):
    t = WIN_START + m.start() + 9   # T on + strand corresponding to minus-strand A
    print(f"  REV TACNNNNNGTC at window offset {m.start()}  abs start {WIN_START+m.start()}  seq={m.group()}  minus_A_refT_abs={t}")

# ── 4. Find ATG codons downstream of both sites ───────────────────────────────
print()
print("=== ATG codons from SITE1 to SITE1+300 (potential ORF starts) ===")
downstream = ref.fetch(CONTIG, SITE1_0, SITE1_0 + 300)
for m in re.finditer(r'ATG', downstream):
    abs_pos = SITE1_0 + m.start()
    print(f"  ATG at abs {abs_pos}  ({m.start():+d} rel SITE1)")

# ── 5. Promoter element scan: 150bp upstream to 50bp downstream of SITE2 ─────
print()
print("=== Sigma factor / promoter element scan (SITE1-150 to SITE2+50) ===")
scan_seq = ref.fetch(CONTIG, SITE1_0 - 150, SITE2_0 + 50)
SCAN_START = SITE1_0 - 150

for pat, desc in [
    (r'TATAAT', 'sigma-A -10 TATAAT'),
    (r'TA.AAT', 'sigma-A -10 variant'),
    (r'TATAA.', 'sigma-A -10 variant'),
    (r'TTGACA', 'sigma-A -35 TTGACA'),
    (r'TTGA.A', 'sigma-A -35 variant'),
    (r'TT.ACA', 'sigma-A -35 variant'),
    (r'TATAATG', 'TATAATG (-10+TSS fusion)'),
    (r'AGGAG',   'Shine-Dalgarno AGGAG'),
    (r'GGAGG',   'Shine-Dalgarno GGAGG'),
    (r'GAGG',    'Partial SD GAGG'),
]:
    for m in re.finditer(pat, scan_seq, re.IGNORECASE):
        abs_pos  = SCAN_START + m.start()
        rel_s1   = abs_pos - SITE1_0
        rel_s2   = abs_pos - SITE2_0
        print(f"  abs {abs_pos}  ({rel_s1:+4d} rel S1, {rel_s2:+4d} rel S2)  "
              f"{m.group():10s}  [{desc}]")

ref.close()
