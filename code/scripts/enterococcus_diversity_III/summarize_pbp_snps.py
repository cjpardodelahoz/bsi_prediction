#!/usr/bin/env python3
"""
summarize_pbp_snps.py
Phase IV Prong 4c/4d — Parse BLASTp all-vs-all results and produce SNP summary tables.

For each gene with any pairwise identity < 100%:
  - Reports exact mismatches from BLAST alignment
  - Flags within-patient comparisons (patient 1044: novelST vs ST789; patient 1179: ST18 vs ST736)
  - Produces per-gene summary + combined cross-gene table

Input:  analyses/enterococcus_diversity_III/class_a_pbp/blastp/*_all_vs_all.tsv
        analyses/enterococcus_diversity_III/class_a_pbp/genes_extracted.tsv
Output: analyses/enterococcus_diversity_III/class_a_pbp/pairwise_identity.tsv
        analyses/enterococcus_diversity_III/class_a_pbp/snp_summary.tsv
        analyses/enterococcus_diversity_III/class_a_pbp/within_patient_summary.tsv
"""

from pathlib import Path
import csv, collections

PROJDIR = Path(__file__).resolve().parents[3]
BLASTP_DIR = PROJDIR / "analyses/enterococcus_diversity_III/class_a_pbp/blastp"
OUTDIR     = PROJDIR / "analyses/enterococcus_diversity_III/class_a_pbp"

# Within-patient pairs of interest
# Format: (label_A, label_B, patient, comparison_label)
WITHIN_PATIENT = [
    ("1044E_novelST", "1044N_ST789",  "1044", "novelST_vs_ST789"),
    ("1179C_ST18",    "1179C_ST736",  "1179", "ST18_vs_ST736"),
    ("1179I_ST736",   "1179C_ST18",   "1179", "ST18_vs_ST736_I"),
]

# Load genome metadata from extracted genes
genome_meta = {}  # label -> {ST, patient, source}
extracted_tsv = OUTDIR / "genes_extracted.tsv"
if extracted_tsv.exists():
    with open(extracted_tsv) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            label = row["genome"]
            if label not in genome_meta:
                genome_meta[label] = {
                    "ST": row["ST"],
                    "patient": row["patient"],
                    "source": row["source"],
                }

def label_from_seqid(seqid):
    """Extract genome label from BLAST seq ID: label__locus_tag__contig_type[__copyN]"""
    return seqid.split("__")[0]

# -----------------------------------------------------------------------
# Parse all BLAST results
# -----------------------------------------------------------------------
pairwise_rows = []   # all pairs for pairwise_identity.tsv
snp_rows = []        # pairs with mismatches for snp_summary.tsv

for tsv in sorted(BLASTP_DIR.glob("*_all_vs_all.tsv")):
    gene = tsv.stem.replace("_all_vs_all", "")

    with open(tsv) as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if len(row) < 14:
                continue
            qseqid, sseqid, pident, length, mismatch, gapopen, \
                qstart, qend, sstart, send, evalue, bitscore, qlen, slen = row[:14]

            q_label = label_from_seqid(qseqid)
            s_label = label_from_seqid(sseqid)

            # Skip self-hits
            if qseqid == sseqid:
                continue

            pident_f  = float(pident)
            mismatch_i = int(mismatch)
            qlen_i    = int(qlen)
            slen_i    = int(slen)

            # Determine if within-patient pair
            within_pair = ""
            for lA, lB, pat, comp in WITHIN_PATIENT:
                if (q_label == lA and s_label == lB) or (q_label == lB and s_label == lA):
                    within_pair = comp
                    break

            q_meta = genome_meta.get(q_label, {})
            s_meta = genome_meta.get(s_label, {})

            pairwise_rows.append({
                "gene":          gene,
                "query":         q_label,
                "subject":       s_label,
                "query_ST":      q_meta.get("ST", "?"),
                "subject_ST":    s_meta.get("ST", "?"),
                "query_patient": q_meta.get("patient", "?"),
                "within_patient_pair": within_pair,
                "pident":        pident_f,
                "mismatch":      mismatch_i,
                "gapopen":       int(gapopen),
                "align_len":     int(length),
                "qlen":          qlen_i,
                "slen":          slen_i,
                "evalue":        evalue,
            })

            if mismatch_i > 0 or float(gapopen) > 0:
                snp_rows.append({
                    "gene":          gene,
                    "query":         q_label,
                    "subject":       s_label,
                    "query_ST":      q_meta.get("ST", "?"),
                    "subject_ST":    s_meta.get("ST", "?"),
                    "within_patient_pair": within_pair,
                    "pident":        pident_f,
                    "mismatch":      mismatch_i,
                    "gapopen":       int(gapopen),
                    "aa_changes":    mismatch_i + int(gapopen),
                    "qlen":          qlen_i,
                    "note":          "BLAST does not report exact positions; see alignment for details",
                })

# -----------------------------------------------------------------------
# Write pairwise identity table
# -----------------------------------------------------------------------
pairwise_path = OUTDIR / "pairwise_identity.tsv"
if pairwise_rows:
    with open(pairwise_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(pairwise_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(pairwise_rows)
    print(f"[OK] pairwise_identity.tsv: {len(pairwise_rows)} pairs")
else:
    print("[WARN] No BLAST results found — did blastp_pbp_comparison.sh complete?")

# -----------------------------------------------------------------------
# Write SNP summary (only pairs with differences)
# -----------------------------------------------------------------------
snp_path = OUTDIR / "snp_summary.tsv"
if snp_rows:
    with open(snp_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(snp_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(snp_rows)
    print(f"[OK] snp_summary.tsv: {len(snp_rows)} pairs with AA differences")
else:
    print("[OK] snp_summary.tsv: no AA differences found (all genes identical across all genomes)")
    Path(snp_path).write_text("gene\tquery\tsubject\tnote\nNo AA differences found in any comparison\n")

# -----------------------------------------------------------------------
# Within-patient summary table
# -----------------------------------------------------------------------
wp_rows = [r for r in pairwise_rows if r["within_patient_pair"]]
wp_path = OUTDIR / "within_patient_summary.tsv"

# For each within-patient pair × gene: get best pident (highest identity)
wp_best = {}
for r in wp_rows:
    key = (r["within_patient_pair"], r["gene"])
    if key not in wp_best or r["pident"] > wp_best[key]["pident"]:
        wp_best[key] = r

if wp_best:
    with open(wp_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(pairwise_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(sorted(wp_best.values(), key=lambda x: (x["within_patient_pair"], x["gene"])))
    print(f"[OK] within_patient_summary.tsv: {len(wp_best)} gene×pair combinations")

    # Print a quick summary to stdout
    print("\n=== Within-patient comparison summary ===")
    print(f"{'Pair':<30} {'Gene':<12} {'%ID':>6} {'Mismatches':>10}")
    print("-" * 65)
    for (pair, gene), r in sorted(wp_best.items()):
        flag = " *** DIFFER" if r["mismatch"] > 0 else ""
        print(f"{pair:<30} {gene:<12} {r['pident']:>6.2f} {r['mismatch']:>10}{flag}")

print("\n[DONE] summarize_pbp_snps.py complete")
