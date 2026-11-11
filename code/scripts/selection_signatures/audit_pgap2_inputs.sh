#!/bin/bash
#SBATCH --job-name=pgap2_input_audit
#SBATCH --output=analyses/selection_signatures/logs/pgap2_input_audit_%A_%a.out
#SBATCH --error=analyses/selection_signatures/logs/pgap2_input_audit_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
[[ "${SLURM_ARRAY_TASK_ID:-}" =~ ^[1-9][0-9]*$ ]] || {
    echo "[ERROR] Submit as a SLURM array, 25 genomes per task" >&2; exit 1;
}
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
if [[ "${SLURM_ARRAY_TASK_ID}" == 1 ]]; then
    python -m unittest discover -s "${PROJECT}/code/scripts/selection_signatures" \
        -p 'test_prepare_selection_cohort.py' -v
    python -m unittest discover -s "${PROJECT}/code/scripts/selection_signatures" \
        -p 'test_*pgap2*.py' -v
fi
python "${PROJECT}/code/scripts/selection_signatures/audit_pgap2_inputs.py" \
    --root "${PROJECT}/analyses/selection_signatures/pgap2_default" \
    --task "${SLURM_ARRAY_TASK_ID}"
