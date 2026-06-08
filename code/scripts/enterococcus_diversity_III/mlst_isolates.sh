#!/bin/bash
#
# mlst_isolates.sh
# Run MLST typing on all 12 staged Plasmidsaurus isolate assemblies using
# the E. faecium PubMLST scheme (7 loci: adk, atpA, ddl, gdh, gyd, pstS, purK).
#
# Input:
#   analyses/enterococcus_diversity_III/isolate_genomes/cp{18..33}.fasta
#   (cp22/27/28/29 absent — failed assemblies)
#
# Output:
#   analyses/enterococcus_diversity_III/isolate_genomes/isolate_mlst.tsv
#   Columns: FILE | SCHEME | ST | adk | atpA | ddl | gdh | gyd | pstS | purK
#
# Run after stage_isolate_assemblies.sh:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/mlst_isolates.sh

#SBATCH --job-name=mlst_isolates
#SBATCH --output=log/enterococcus_diversity_III/mlst_isolates_%j.out
#SBATCH --error=log/enterococcus_diversity_III/mlst_isolates_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mlst

PROJ=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes"
OUT="${ISOLATE_DIR}/isolate_mlst.tsv"

echo "[$(date)] Running MLST on Plasmidsaurus isolate assemblies (efaecium scheme)"

# Collect all staged fasta files (cp18-cp33, skipping absent failed ones)
FASTAS=( "${ISOLATE_DIR}"/cp*.fasta )

if [[ ${#FASTAS[@]} -eq 0 ]]; then
    echo "[ERROR] No cp*.fasta files found in ${ISOLATE_DIR}" >&2
    exit 1
fi

echo "[$(date)] Found ${#FASTAS[@]} assemblies:"
printf '  %s\n' "${FASTAS[@]##*/}"

mlst \
    --scheme efaecium \
    --threads 4 \
    "${FASTAS[@]}" \
    > "${OUT}"

echo ""
echo "[$(date)] MLST complete. Results:"
cat "${OUT}"

echo ""
echo "[$(date)] ST summary:"
awk -F'\t' 'NR>0 {print $3}' "${OUT}" | sort | uniq -c | sort -rn
