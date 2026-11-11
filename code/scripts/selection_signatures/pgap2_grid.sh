#!/bin/bash
#SBATCH --job-name=pgap2_grid
#SBATCH --output=analyses/selection_signatures/logs/pgap2_grid_%A_%a.out
#SBATCH --error=analyses/selection_signatures/logs/pgap2_grid_%A_%a.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=24:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
BASE=${PROJECT}/analyses/selection_signatures/pgap2_default
GRID=${PROJECT}/analyses/selection_signatures/pgap2_grid
[[ "${SLURM_ARRAY_TASK_ID:-}" =~ ^([1-9]|1[0-9]|2[0-7])$ ]] || {
    echo "[ERROR] Submit tasks 1-27, with concurrency capped at 4" >&2; exit 1;
}
IFS=$'\t' read -r TASK RUN_ID SENSITIVITY ORTH_ID HCONF REUSE < <(
    sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${GRID}/configurations.tsv")
REUSE=${REUSE%$'\r'}
[[ "${TASK}" == "${SLURM_ARRAY_TASK_ID}" && "${REUSE}" =~ ^[01]$ ]] || {
    echo "[ERROR] Configuration task mismatch" >&2; exit 1;
}
ROOT=${GRID}/runs/${RUN_ID}
[[ ! -e "${ROOT}/complete.tsv" ]] || {
    echo "[ERROR] Run already complete: ${RUN_ID}" >&2; exit 1;
}
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export PYTHONDONTWRITEBYTECODE=1
cp "${GRID}/configurations.tsv" "${ROOT}/submitted_configurations.tsv"
printf 'array_job\ttask\tstarted_utc\n%s\t%s\t%s\n' \
    "${SLURM_ARRAY_JOB_ID}" "${TASK}" "$(date -u +%FT%TZ)" > "${ROOT}/run_started.tsv"
if [[ "${REUSE}" == 0 ]]; then
    [[ ! -e "${ROOT}/result" ]] || {
        echo "[ERROR] Partial result exists; inspect before retrying ${RUN_ID}" >&2; exit 1;
    }
    pgap2 main --indir "${BASE}/input" --outdir "${ROOT}/result" \
        --threads "${SLURM_CPUS_PER_TASK}" --sensitivity "${SENSITIVITY}" \
        --orth_id "${ORTH_ID}" --hconf_thre "${HCONF}"
fi
python "${PROJECT}/code/scripts/selection_signatures/validate_pgap2_outputs.py" --root "${ROOT}"
python "${PROJECT}/code/scripts/selection_signatures/pgap2_grid.py" \
    --project "${PROJECT}" --task "${TASK}"
printf 'array_job\ttask\tcompleted_utc\n%s\t%s\t%s\n' \
    "${SLURM_ARRAY_JOB_ID}" "${TASK}" "$(date -u +%FT%TZ)" > "${ROOT}/complete.tsv"
