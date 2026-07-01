#!/bin/bash
#SBATCH --job-name=mlst_1044
#SBATCH --output=log/enterococcus_diversity_III/mlst_1044_%j.out
#SBATCH --error=log/enterococcus_diversity_III/mlst_1044_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mlst

PROJ=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
OUT_TSV="${ISOLATE_DIR}/isolate_mlst.tsv"

LABELS=( cp4.2 cp8.2 cp10.2 cp12.2 cp14.2s cp16.2s cp14.2b cp16.2b )

echo "[$(date)] Running mlst on patient 1044 isolates..."
> "${OUT_TSV}"
for LABEL in "${LABELS[@]}"; do
    FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
    if [[ ! -s "${FASTA}" ]]; then
        echo "[ERROR] Not found: ${FASTA}" >&2; exit 1
    fi
    mlst --scheme efaecium "${FASTA}" >> "${OUT_TSV}"
    echo "[OK] ${LABEL}: $(tail -1 ${OUT_TSV} | cut -f3)"
done
echo "[$(date)] Done. Results: ${OUT_TSV}"
cat "${OUT_TSV}"
