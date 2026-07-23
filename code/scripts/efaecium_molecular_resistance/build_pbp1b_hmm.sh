#!/bin/bash
#SBATCH --job-name=build_pbp1b_hmm
#SBATCH --output=logs/build_pbp1b_hmm_%j.out
#SBATCH --error=logs/build_pbp1b_hmm_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00

# Builds a profile HMM for pbp1B from the 14 reference protein sequences
# already extracted in enterococcus_diversity_III.qmd Phase I
# (analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa): both fast-type
# (ST18-like) and slow-type (ST736-like, including the true 92-residue
# insertion carried by 1179C_ST736/1179I_ST736/cp30-33) sequences are present,
# so the resulting profile's insert states are trained directly on the known
# indel rather than needing to tolerate it via a uniform gap penalty (as a
# BLAST-based search would).
#
# This profile is reused by both:
#   - Phase II of efaecium_molecular_resistance.qmd (MAG survey)
#   - Phase III of efaecium_molecular_resistance.qmd (public genome survey),
#     via the Prodigal ORF-calling step documented in efaecium_public_genomes.qmd
#
# Output: analyses/efaecium_molecular_resistance/hmm/pbp1b.hmm
#
# Submit after syncing code/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_molecular_resistance/build_pbp1b_hmm.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh

PROJECT=/data1/xavierj/carlos/bsi_prediction
OUT=${PROJECT}/analyses/efaecium_molecular_resistance/hmm
mkdir -p "${PROJECT}/logs" "${OUT}"

REF_FAA="${PROJECT}/analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa"
if [[ ! -s "${REF_FAA}" ]]; then
    echo "[ERROR] ${REF_FAA} not found." >&2
    exit 1
fi

echo "[$(date)] Aligning ${REF_FAA} with MAFFT..."
conda activate mafft
mafft --auto --amino "${REF_FAA}" > "${OUT}/pbp1b_aligned.afa"

echo "[$(date)] Building profile HMM with hmmbuild..."
conda activate hmmerseqkit
hmmbuild --amino "${OUT}/pbp1b.hmm" "${OUT}/pbp1b_aligned.afa"

echo "[$(date)] Done. Profile: ${OUT}/pbp1b.hmm"
