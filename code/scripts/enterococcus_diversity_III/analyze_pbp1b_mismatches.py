#!/usr/bin/env python3
"""
analyze_pbp1b_mismatches.py
Detailed mismatch analysis for pbp1B (= pbpF in E. faecalis literature).

Performs pairwise global alignments between within-patient ST pairs,
identifies mismatch positions, tests overlap between patients, and
annotates positions relative to class A PBP active-site motifs.

Output:
  analyses/enterococcus_diversity_III/class_a_pbp/pbp1b_mismatch_detail.tsv
  analyses/enterococcus_diversity_III/class_a_pbp/pbp1b_alignment.txt  (pretty-printed)
"""

from Bio import SeqIO
from Bio import Align
import re, sys

FAA   = "analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa"
OUTD  = "analyses/enterococcus_diversity_III/class_a_pbp"

# -----------------------------------------------------------------------
# Load sequences — one per ST
# -----------------------------------------------------------------------
seqs = {}
for rec in SeqIO.parse(FAA, "fasta"):
    label = rec.id.split("__")[0]   # e.g. "1179C_ST18"
    seqs[label] = rec

key_labels = {
    "1179C_ST18":  "ST18    (patient 1179)",
    "1179C_ST736": "ST736   (patient 1179)",
    "1044E_novelST": "NovelST (patient 1044)",
    "1044N_ST789":  "ST789   (patient 1044)",
}

print("Sequences loaded:")
for k, v in key_labels.items():
    seq = str(seqs[k].seq)
    print(f"  {v}: {len(seq)} AA")

# -----------------------------------------------------------------------
# Class A PBP active-site motif finder
# Transpeptidase module (C-terminal half):
#   Motif 1: S-x-x-K  (catalytic Ser)
#   Motif 2: S-[DN]-N  (second conserved)
#   Motif 3: K-[TS]-G  (third conserved)
# Transglycosylase module (N-terminal half):
#   Key residue: conserved Glu in GlycoTrans domain (~Glu[53] in many PBPs)
# -----------------------------------------------------------------------
def find_pbp_motifs(seq):
    """Return dict: motif_name -> list of (position_1based, matched_substring)."""
    motifs = {}
    # SXXK — active-site serine of transpeptidase
    for m in re.finditer(r'S.{2}K', seq):
        motifs.setdefault("SXXK", []).append((m.start()+1, m.group()))
    # SDN / SXN
    for m in re.finditer(r'S[DN]N', seq):
        motifs.setdefault("SXN", []).append((m.start()+1, m.group()))
    # KTG / KSG
    for m in re.finditer(r'K[TS]G', seq):
        motifs.setdefault("KTG", []).append((m.start()+1, m.group()))
    return motifs

# Use ST18 sequence (781 AA) as reference for motif annotation
ref_seq = str(seqs["1179C_ST18"].seq)
motifs  = find_pbp_motifs(ref_seq)
print("\nConserved PBP motifs in ST18 pbp1B (reference):")
for name, hits in motifs.items():
    for pos, seq_m in hits:
        print(f"  {name}  pos {pos:4d}  {seq_m}")

# For class A PBPs the last SXXK hit is typically the transpeptidase active site
# (the N-terminal ones are in the transglycosylase or unrelated)
tp_active_site_pos  = motifs["SXXK"][-1][0]  # transpeptidase Ser (last SXXK)
sxn_positions       = {p for p, _ in motifs.get("SXN", [])}
ktg_positions       = {p for p, _ in motifs.get("KTG", [])}
sxxk_positions      = {p for p, _ in motifs.get("SXXK", [])}

print(f"\nTranspeptidase active-site Ser (last SXXK): position {tp_active_site_pos}")

# -----------------------------------------------------------------------
# Pairwise global alignment function
# -----------------------------------------------------------------------
aligner = Align.PairwiseAligner()
aligner.mode            = "global"
aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
aligner.open_gap_score  = -10
aligner.extend_gap_score = -0.5

def aligned_strings(aln, qseq, sseq):
    """Extract aligned sequences as strings from a PairwiseAlignment object using path."""
    path   = aln.path
    t_aln, q_aln = [], []
    for k in range(len(path) - 1):
        ti0, qi0 = path[k]
        ti1, qi1 = path[k + 1]
        dt, dq   = ti1 - ti0, qi1 - qi0
        if dt > 0 and dq > 0:
            t_aln.extend(list(qseq[ti0:ti1]))
            q_aln.extend(list(sseq[qi0:qi1]))
        elif dt > 0:
            t_aln.extend(list(qseq[ti0:ti1]))
            q_aln.extend(['-'] * dt)
        elif dq > 0:
            t_aln.extend(['-'] * dq)
            q_aln.extend(list(sseq[qi0:qi1]))
    return "".join(t_aln), "".join(q_aln)

PAIRS = [
    ("1179C_ST18",   "1179C_ST736",  "Patient 1179: ST18 vs ST736"),
    ("1044E_novelST","1044N_ST789",  "Patient 1044: NovelST vs ST789"),
]

all_mismatch_records = []
alignments_text = []

for qid, sid, label in PAIRS:
    qseq = str(seqs[qid].seq)
    sseq = str(seqs[sid].seq)
    aln  = aligner.align(qseq, sseq)[0]

    # Extract aligned sequences as strings
    qa, sa = aligned_strings(aln, qseq, sseq)
    assert len(qa) == len(sa)

    # Map alignment position → reference position
    mismatches = []  # (ref_pos_1based, ref_aa, alt_aa, aln_col)
    ref_pos = 0
    for col, (ra, sa_aa) in enumerate(zip(qa, sa)):
        if ra != '-':
            ref_pos += 1
        if ra == '-' or sa_aa == '-':
            continue
        if ra != sa_aa:
            mismatches.append((ref_pos, ra, sa_aa, col+1))

    # Annotate each mismatch
    print(f"\n{'='*60}")
    print(f"{label}  ({len(mismatches)} mismatches in {min(len(qseq),len(sseq))} AA)")
    print(f"{'='*60}")
    print(f"{'Pos':>5}  {'Ref(ST18/Novel)':>15}  {'Alt(ST736/ST789)':>16}  {'Motif':>10}")
    print("-"*60)

    rows = []
    for pos, ra, sa_aa, col in mismatches:
        motif_annotation = ""
        # Check if within 2 AA of any conserved motif site
        for mpos, mseq_m in motifs.get("SXXK", []):
            if abs(pos - mpos) <= 3:
                motif_annotation = f"SXXK({mpos})"
        for mpos, mseq_m in motifs.get("SXN", []):
            if abs(pos - mpos) <= 2:
                motif_annotation = f"SXN({mpos})"
        for mpos, mseq_m in motifs.get("KTG", []):
            if abs(pos - mpos) <= 2:
                motif_annotation = f"KTG({mpos})"
        print(f"{pos:>5}  {ra:>15}  {sa_aa:>16}  {motif_annotation or '—':>10}")
        rows.append({
            "pair":     label,
            "position": pos,
            "ref_aa":   ra,
            "alt_aa":   sa_aa,
            "motif":    motif_annotation or "—",
        })
        all_mismatch_records.append((pos, label, ra, sa_aa, motif_annotation or "—"))

    # Pretty-printed alignment (mismatch positions only — 40 AA context)
    # Full alignment banner
    def fmt_aln(qa, sa, label_q, label_s, chunk=80):
        lines = [f"\n--- {label_q} vs {label_s} ---"]
        for start in range(0, len(qa), chunk):
            q_chunk = qa[start:start+chunk]
            s_chunk = sa[start:start+chunk]
            consensus = "".join("|" if q == s and q != "-" else " " for q, s in zip(q_chunk, s_chunk))
            lines.append(f"  {start+1:<6} {q_chunk}")
            lines.append(f"  {'':6} {consensus}")
            lines.append(f"  {start+1:<6} {s_chunk}")
            lines.append("")
        return "\n".join(lines)

    alignments_text.append(fmt_aln(qa, sa, qid, sid))

# -----------------------------------------------------------------------
# Find shared mismatch positions between the two patient pairs
# -----------------------------------------------------------------------
pair1_pos = {r[0] for r in all_mismatch_records if "1179" in r[1]}
pair2_pos = {r[0] for r in all_mismatch_records if "1044" in r[1]}
shared     = pair1_pos & pair2_pos
unique_1179 = pair1_pos - pair2_pos
unique_1044 = pair2_pos - pair1_pos

print(f"\n{'='*60}")
print("POSITION OVERLAP SUMMARY")
print(f"{'='*60}")
print(f"Patient 1179 (ST18 vs ST736): {len(pair1_pos)} mismatch positions")
print(f"Patient 1044 (Novel vs ST789): {len(pair2_pos)} mismatch positions")
print(f"Shared between both patients: {sorted(shared)}")
print(f"Unique to patient 1179: {sorted(unique_1179)}")
print(f"Unique to patient 1044: {sorted(unique_1044)}")

# For shared positions, show the AA in all 4 STs
if shared:
    print(f"\nAmino acids at shared mismatch positions across all 4 STs:")
    print(f"{'Pos':>5}  {'ST18':>6}  {'ST736':>6}  {'Novel':>6}  {'ST789':>6}  {'Motif':>10}")
    print("-"*55)
    for pos in sorted(shared):
        st18  = str(seqs["1179C_ST18"].seq)[pos-1]  if pos <= len(seqs["1179C_ST18"].seq) else "-"
        st736 = str(seqs["1179C_ST736"].seq)[pos-1] if pos <= len(seqs["1179C_ST736"].seq) else "-"
        novel = str(seqs["1044E_novelST"].seq)[pos-1] if pos <= len(seqs["1044E_novelST"].seq) else "-"
        st789 = str(seqs["1044N_ST789"].seq)[pos-1] if pos <= len(seqs["1044N_ST789"].seq) else "-"
        # motif annotation for this pos
        mo = "—"
        for mpos, _ in motifs.get("SXXK", []):
            if abs(pos - mpos) <= 3: mo = f"SXXK({mpos})"
        for mpos, _ in motifs.get("SXN", []):
            if abs(pos - mpos) <= 2: mo = f"SXN({mpos})"
        for mpos, _ in motifs.get("KTG", []):
            if abs(pos - mpos) <= 2: mo = f"KTG({mpos})"
        print(f"{pos:>5}  {st18:>6}  {st736:>6}  {novel:>6}  {st789:>6}  {mo:>10}")

# -----------------------------------------------------------------------
# Save outputs
# -----------------------------------------------------------------------
import os
os.makedirs(OUTD, exist_ok=True)

# TSV
tsv_path = f"{OUTD}/pbp1b_mismatch_detail.tsv"
with open(tsv_path, "w") as fh:
    fh.write("pair\tposition\tref_aa\talt_aa\tmotif_annotation\n")
    for r in all_mismatch_records:
        fh.write(f"{r[1]}\t{r[0]}\t{r[2]}\t{r[3]}\t{r[4]}\n")

# Alignment text
aln_path = f"{OUTD}/pbp1b_alignment.txt"
with open(aln_path, "w") as fh:
    fh.write(f"pbp1B (= pbpF in E. faecalis literature) — within-patient pairwise alignment\n")
    fh.write(f"ST18/NovelST = 781 AA;  ST736 = 873 AA (92 AA N-terminal extension)\n")
    fh.write("\n".join(alignments_text))

print(f"\n[DONE] Outputs written:")
print(f"  {tsv_path}")
print(f"  {aln_path}")
