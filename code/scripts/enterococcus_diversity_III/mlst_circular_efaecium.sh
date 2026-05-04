#!/bin/bash
#
# mlst_circular_efaecium.sh
# MLST classification of GTDB-confirmed E. faecium circular contigs.
#
# Runs on contigs written by sort_efaecium_contigs.sh (Step A):
#   efaecium/{sample}/{assembler}_circular_{contig_id}.fasta
#
# Uses the efaecium PubMLST scheme (7 loci: adk, atpA, ddl, gdh, gyd, pstS, purK).
#
# Input:  analyses/enterococcus_diversity_III/efaecium/{sample}/*_circular_*.fasta
# Output: analyses/enterococcus_diversity_III/mlst/
#           circular_efaecium_mlst.tsv
#           circular_efaecium_mlst.json
#
# Run after sort_efaecium_contigs.sh completes:
#   sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
#     /data1/xavierj/carlos/bsi_prediction/code/scripts/enterococcus_diversity_III/mlst_circular_efaecium.sh

#SBATCH --job-name=mlst_efaecium
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=02:00:00
#SBATCH --error=log/enterococcus_diversity_III/mlst_efaecium_%j.err
#SBATCH --output=log/enterococcus_diversity_III/mlst_efaecium_%j.out
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh

activate_env() {
    local env_name="$1"
    local env_path="$HOME/$1"
    if conda activate "${env_name}" 2>/dev/null; then return 0; fi
    if [[ -d "${env_path}" ]]; then
        echo "[WARN] Falling back to path: ${env_path}" >&2
        conda activate "${env_path}"; return 0
    fi
    echo "[ERROR] Cannot activate env '${env_name}'" >&2; exit 1
}

activate_env mlst

PROJDIR=/data1/xavierj/carlos/bsi_prediction
EFAECIUM_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/efaecium"
OUTDIR="${PROJDIR}/analyses/enterococcus_diversity_III/mlst"

mkdir -p "${OUTDIR}"

mapfile -t FASTAS < <(find "${EFAECIUM_DIR}" -type f -name '*_circular_*.fasta' | sort)
echo "[INFO] Found ${#FASTAS[@]} E. faecium circular FASTA files:"
for f in "${FASTAS[@]}"; do echo "  $f"; done

[[ ${#FASTAS[@]} -gt 0 ]] || { echo "[ERROR] No FASTAs found." >&2; exit 1; }

mlst \
    --scheme efaecium \
    --threads 4 \
    --nopath \
    --json "${OUTDIR}/circular_efaecium_mlst.json" \
    "${FASTAS[@]}" \
    > "${OUTDIR}/circular_efaecium_mlst.tsv"

echo "[INFO] MLST complete."
echo "[INFO] Results:"
cat "${OUTDIR}/circular_efaecium_mlst.tsv"
