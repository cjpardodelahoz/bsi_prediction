#!/bin/bash
#SBATCH --job-name=pbp1b_mag_prodigal_hmm
#SBATCH --output=logs/pbp1b_mag_prodigal_hmm_%j.out
#SBATCH --error=logs/pbp1b_mag_prodigal_hmm_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00

# Phase II of efaecium_molecular_resistance.qmd — pbp1B lineage-allele survey
# across representative E. faecium MAGs, using Prodigal ORF-calling + HMM
# identification instead of tblastn (see build_pbp1b_hmm.sh for rationale:
# a profile HMM trained on both fast-type and slow-type/insertion-carrying
# reference sequences tolerates the known ~92-residue insertion natively,
# whereas tblastn's default gap costs tend to split such an insertion across
# two separate HSPs, only one of which the old "best-hit-by-bitscore" logic
# would retain).
#
# Only runs on the ~260 representative MAGs (one best-quality MAG per
# PatientID x ST) selected locally by select_representative_mags.R, to avoid
# redundant Prodigal/HMM work across near-duplicate MAGs of the same strain.
#
# Steps:
#   1. Prodigal (-p single) on each representative MAG's contigs -> per-MAG
#      predicted-protein FASTA.
#   2. Concatenate all predicted proteins into one FASTA with headers
#      "{MAG_NAME}::{prodigal_id}" (same combined-search convention used by
#      tblastn_pbp1b_mags.sh).
#   3. hmmer_detect.sh (custom tool) searches the combined ORF FASTA once
#      against the pbp1b.hmm profile built by build_pbp1b_hmm.sh.
#   4. extract_best_hmm_hit.py (custom tool) picks the best (lowest e-value)
#      ORF per MAG and extracts its FULL Prodigal-called sequence (not just
#      the HMM's aligned envelope) into the final pbp1B.faa.
#
# Prerequisites (rsync'd to HPC before submitting):
#   analyses/efaecium_molecular_resistance/mag_survey/representative_mags.csv
#   analyses/efaecium_molecular_resistance/hmm/pbp1b.hmm (from build_pbp1b_hmm.sh)
#
# Submit:
#   rsync -avz analyses/efaecium_molecular_resistance/mag_survey/representative_mags.csv \
#       pardodc@islogin01.mskcc.org:/data1/xavierj/carlos/bsi_prediction/analyses/efaecium_molecular_resistance/mag_survey/
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_molecular_resistance/prodigal_representative_mags.sh software/custom

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh

PROJECT=/data1/xavierj/carlos/bsi_prediction
OUT=${PROJECT}/analyses/efaecium_molecular_resistance/mag_survey
PRODIGAL_DIR=${OUT}/prodigal
HMM=${PROJECT}/analyses/efaecium_molecular_resistance/hmm/pbp1b.hmm
TABLE=${OUT}/representative_mags.csv
mkdir -p "${PROJECT}/logs" "${OUT}" "${PRODIGAL_DIR}"

if [[ ! -s "${TABLE}" ]]; then
    echo "[ERROR] ${TABLE} not found on HPC — rsync it before submitting." >&2
    exit 1
fi
if [[ ! -s "${HMM}" ]]; then
    echo "[ERROR] ${HMM} not found — run build_pbp1b_hmm.sh first." >&2
    exit 1
fi

# ── Step 1: Prodigal on each representative MAG ───────────────────────────────
# (reusing the prodigal binary bundled with the existing prokka env -- no
# separate prodigal env needed)
conda activate prokka
: > "${OUT}/prodigal_failed.txt"
tail -n +2 "${TABLE}" | while IFS=, read -r Name source PatientID SampleID ST Completeness Contamination Contig_N50 Total_Contigs Max_Contig_Length fasta_path; do
    fasta="${PROJECT}/${fasta_path}"
    if [[ ! -s "${fasta}" ]]; then
        echo "${Name}: missing fasta ${fasta}" >> "${OUT}/prodigal_failed.txt"
        continue
    fi
    prodigal -i "${fasta}" -a "${PRODIGAL_DIR}/${Name}.faa" -p single -q \
        > "${PRODIGAL_DIR}/${Name}.prodigal.log" 2>&1 \
        || echo "${Name}: prodigal failed (see ${PRODIGAL_DIR}/${Name}.prodigal.log)" >> "${OUT}/prodigal_failed.txt"
done
echo "[$(date)] Prodigal done. Failures logged to ${OUT}/prodigal_failed.txt"
wc -l "${OUT}/prodigal_failed.txt" || true

# ── Step 2: concatenate with "{MAG_NAME}::{prodigal_id}" headers ─────────────
ALL_ORFS="${OUT}/all_mag_orfs.faa"
: > "${ALL_ORFS}"
for f in "${PRODIGAL_DIR}"/*.faa; do
    [[ -s "$f" ]] || continue
    name=$(basename "$f" .faa)
    awk -v name="$name" '/^>/{sub(/^>/,""); print ">" name "::" $0; next} {print}' "$f" >> "${ALL_ORFS}"
done
echo "[$(date)] Combined ORF FASTA: ${ALL_ORFS} ($(grep -c '^>' "${ALL_ORFS}") sequences)"

# ── Step 3: hmmer_detect.sh — search combined ORFs against pbp1b.hmm ─────────
conda activate hmmerseqkit
bash "${PROJECT}/software/custom/hmmer_detect.sh" \
    -m "${HMM}" \
    -i "${ALL_ORFS}" \
    -o "${OUT}/mag_orf_evalues.tsv" \
    -d aa \
    -c "${SLURM_CPUS_PER_TASK}"

# ── Step 4: extract_best_hmm_hit.py — best ORF per MAG, full sequence ────────
conda activate biopython
python3 "${PROJECT}/software/custom/extract_best_hmm_hit.py" \
    --evalues "${OUT}/mag_orf_evalues.tsv" \
    --candidates "${ALL_ORFS}" \
    --hmm-column pbp1b \
    --out "${OUT}/pbp1B.faa" \
    --max-evalue 1e-10

echo "[$(date)] Done. Output: ${OUT}/pbp1B.faa"
