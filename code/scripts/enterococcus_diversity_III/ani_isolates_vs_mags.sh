#!/bin/bash
#
# ani_isolates_vs_mags.sh
# Compare each Plasmidsaurus isolate assembly to the patient 1179 MAG
# chromosomes (ST18 = EFM005_1, ST736 = EFM006_1) using minimap2 asm5,
# consistent with the inter-strain SNP catalog pipeline (build_snp_catalog.sh).
#
# For each isolate, two alignments are performed:
#   isolate  →  ST18  (1179C hifiasm_meta s0_ctg000001c)
#   isolate  →  ST736 (1179C hifiasm_meta s1_ctg000002c)
#
# ANI is computed from the PAF output:
#   pct_identity = sum(matching_bases) / sum(alignment_block_len) × 100
#   query_cov    = sum(aligned_query_bases) / query_length × 100
# Only primary alignments (mapq > 0) are used.
#
# Input:
#   analyses/enterococcus_diversity_III/isolate_genomes/cp{18..33}.fasta
#   analyses/enterococcus_diversity_III/prokka/1179C__hifiasm_meta__s0_ctg000001c/
#     1179C__hifiasm_meta__s0_ctg000001c.fna  (ST18 reference)
#   analyses/enterococcus_diversity_III/prokka/1179C__hifiasm_meta__s1_ctg000002c/
#     1179C__hifiasm_meta__s1_ctg000002c.fna  (ST736 reference)
#
# Output:
#   analyses/enterococcus_diversity_III/isolate_genomes/isolate_ani.tsv
#   Columns: isolate | ref_st | ref_label | pct_identity | query_cov | n_primary_alns
#
# Run after mlst_isolates.sh (but can run in parallel — no hard dependency):
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/ani_isolates_vs_mags.sh

#SBATCH --job-name=ani_isolates
#SBATCH --array=1-12
#SBATCH --output=log/enterococcus_diversity_III/ani_isolates_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/ani_isolates_%A_%a.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes"
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka"
OUT_TSV="${ISOLATE_DIR}/isolate_ani.tsv"

# Reference chromosomes (Prokka FNA files = sanitized headers, same as used
# in build_snp_catalog.sh)
REF_ST18="${PROKKA}/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna"
REF_ST736="${PROKKA}/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna"

# Manifest: 12 valid cp labels (cp22/27/28/29 absent)
LABELS=( cp18 cp19 cp20 cp21 cp23 cp24 cp25 cp26 cp30 cp31 cp32 cp33 )

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"
QUERY="${ISOLATE_DIR}/${LABEL}.fasta"

[[ -s "${QUERY}" ]] || { echo "[ERROR] Query not found: ${QUERY}" >&2; exit 1; }
[[ -s "${REF_ST18}"  ]] || { echo "[ERROR] ST18 reference not found: ${REF_ST18}" >&2; exit 1; }
[[ -s "${REF_ST736}" ]] || { echo "[ERROR] ST736 reference not found: ${REF_ST736}" >&2; exit 1; }

echo "[$(date)] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}"

TMPDIR_LOCAL=$(mktemp -d)
trap "rm -rf ${TMPDIR_LOCAL}" EXIT

# ── Extract chromosome (largest contig) ──────────────────────────────────────
# Plasmidsaurus assemblies contain chromosome + plasmid contigs. To compute a
# clean chromosome-vs-chromosome ANI, extract only the largest contig before
# aligning. Uses the length= field in the Plasmidsaurus FASTA headers to avoid
# reading the full sequence, then fetches just that contig with samtools faidx.
CHROM_QUERY="${TMPDIR_LOCAL}/${LABEL}_chrom.fasta"

python3 - <<PYEOF
from pathlib import Path

query = "${QUERY}"
out   = "${CHROM_QUERY}"

best_header = None
best_len    = -1
best_seq    = []
current_seq = []
current_hdr = None

with open(query) as fh:
    for line in fh:
        line = line.rstrip()
        if line.startswith('>'):
            if current_hdr is not None and len(current_seq) > 0:
                seq_len = sum(len(s) for s in current_seq)
                if seq_len > best_len:
                    best_len    = seq_len
                    best_header = current_hdr
                    best_seq    = list(current_seq)
            current_hdr = line
            current_seq = []
        else:
            current_seq.append(line)
    # final record
    if current_hdr is not None and current_seq:
        seq_len = sum(len(s) for s in current_seq)
        if seq_len > best_len:
            best_header = current_hdr
            best_seq    = current_seq

with open(out, 'w') as fh:
    fh.write(best_header + '\n')
    for s in best_seq:
        fh.write(s + '\n')

print(f"[INFO] Chromosome extracted: {best_len:,} bp")
PYEOF

echo "[$(date)] Chromosome extracted to ${CHROM_QUERY}"

# ── Helper: compute ANI from minimap2 PAF ────────────────────────────────────
compute_ani() {
    local label=$1
    local ref_st=$2
    local ref_label=$3
    local paf_file=$4

    python3 - <<PYEOF
import sys

label      = "${label}"
ref_st     = "${ref_st}"
ref_label  = "${ref_label}"
paf_file   = "${paf_file}"

total_matches = 0
total_block   = 0
total_qbases  = 0
query_len     = 0
n_alns        = 0

with open(paf_file) as fh:
    for line in fh:
        f = line.rstrip().split('\t')
        if len(f) < 12:
            continue
        mapq = int(f[11])
        if mapq == 0:
            continue  # skip multi-mapping / poorly placed alignments
        q_len     = int(f[1])
        q_start   = int(f[2])
        q_end     = int(f[3])
        n_matches = int(f[9])
        block_len = int(f[10])
        total_matches += n_matches
        total_block   += block_len
        total_qbases  += (q_end - q_start)
        query_len      = q_len   # single-contig query: all PAF lines have same q_len
        n_alns += 1

pct_id  = round(100 * total_matches / total_block, 4)  if total_block > 0 else 0.0
q_cov   = round(100 * total_qbases  / query_len,  2)   if query_len   > 0 else 0.0

print(f"{label}\t{ref_st}\t{ref_label}\t{pct_id}\t{q_cov}\t{n_alns}")
PYEOF
}


for REF_INFO in "ST18:${REF_ST18}:1179C_ST18_EFM005" "ST736:${REF_ST736}:1179C_ST736_EFM006"; do
    REF_ST="${REF_INFO%%:*}"
    REF_REST="${REF_INFO#*:}"
    REF_PATH="${REF_REST%%:*}"
    REF_LABEL="${REF_REST##*:}"

    PAF="${TMPDIR_LOCAL}/${LABEL}_vs_${REF_ST}.paf"

    echo "[$(date)] Aligning ${LABEL} -> ${REF_ST} (${REF_PATH##*/})"
    minimap2 -x asm5 -c --paf-no-hit \
        -t "${SLURM_CPUS_PER_TASK}" \
        "${REF_PATH}" "${CHROM_QUERY}" \
        > "${PAF}" 2>/dev/null

    N_LINES=$(wc -l < "${PAF}")
    echo "[$(date)]   PAF lines: ${N_LINES}"

    ROW=$(compute_ani "${LABEL}" "${REF_ST}" "${REF_LABEL}" "${PAF}")
    echo "[$(date)]   ${ROW}"

    # Append to shared TSV (file-locked to avoid race conditions in array)
    {
        flock -x 200
        if [[ ! -f "${OUT_TSV}" ]]; then
            printf 'isolate\tref_st\tref_label\tpct_identity\tquery_cov\tn_primary_alns\n' > "${OUT_TSV}"
        fi
        printf '%s\n' "${ROW}" >> "${OUT_TSV}"
    } 200>"${OUT_TSV}.lock"
done

echo "[$(date)] ${LABEL} complete."
