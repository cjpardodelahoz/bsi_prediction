#!/bin/bash
#SBATCH --job-name=checkm2_public_merge
#SBATCH --output=logs/checkm2_public_merge_%j.out
#SBATCH --error=logs/checkm2_public_merge_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00

# Submit with --dependency=afterok:CHECKM2_ARRAY_JOB_ID.
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate python3
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
ARGS=()
if [[ "${CHECKM2_VALIDATE_PILOT:-0}" == 1 ]]; then
    ARGS+=(--validate-pilot)
fi
python3 "${PROJECT}/code/scripts/efaecium_public/merge_checkm2_public.py" \
    --project "${PROJECT}" "${ARGS[@]}"
