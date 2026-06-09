#!/bin/bash
#SBATCH --job-name=panaroo_ST736
#SBATCH --output=log/enterococcus_diversity_III/panaroo_ST736_%j.out
#SBATCH --error=log/enterococcus_diversity_III/panaroo_ST736_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate panaroo

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates"
ANA="${PROJ}/analyses/enterococcus_diversity_III"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

echo "[INFO] Running Panaroo on ST736 isolates (cp30 cp31 cp32 cp33)..."
mkdir -p "${ANA}/panaroo_ST736"

ST736_GFFS=(
    "${PROKKA}/cp30/cp30.gff"
    "${PROKKA}/cp31/cp31.gff"
    "${PROKKA}/cp32/cp32.gff"
    "${PROKKA}/cp33/cp33.gff"
)

for GFF in "${ST736_GFFS[@]}"; do
    [[ -s "${GFF}" ]] || { echo "[ERROR] Missing GFF: ${GFF}" >&2; exit 1; }
done

panaroo \
    -i "${ST736_GFFS[@]}" \
    -o "${ANA}/panaroo_ST736" \
    --clean-mode moderate \
    -t "${THREADS}" \
    --remove-invalid-genes

echo "[OK] ST736 Panaroo done"
cat "${ANA}/panaroo_ST736/summary_statistics.txt"
