#!/bin/bash
#SBATCH --job-name=pgap2_selection
#SBATCH --output=analyses/selection_signatures/logs/pgap2_selection_%j.out
#SBATCH --error=analyses/selection_signatures/logs/pgap2_selection_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=24:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
ROOT=${PROJECT}/analyses/selection_signatures/pgap2_default
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export PYTHONDONTWRITEBYTECODE=1
python "${PROJECT}/code/scripts/selection_signatures/audit_pgap2_inputs.py" \
    --root "${ROOT}" --finalize
[[ ! -e "${ROOT}/result" ]] || {
    echo "[ERROR] Result directory already exists; inspect before restarting" >&2; exit 1;
}
printf 'job_id\tstarted_utc\n%s\t%s\n' "${SLURM_JOB_ID}" "$(date -u +%FT%TZ)" \
    > "${ROOT}/run_started.tsv"
pgap2 main --indir "${ROOT}/input" --outdir "${ROOT}/result" \
    --threads "${SLURM_CPUS_PER_TASK}"
for FILE in total.involved_annot.tsv total.involved_prot.fa \
    pgap2.partition.gene_content.csv pgap2.partition.gene_content.pav \
    pgap2.partition.gene_content.detail.tsv pgap2.partition.summary_statistics.txt; do
    [[ -s "${ROOT}/result/${FILE}" ]] || {
        echo "[ERROR] Missing PGAP2 output: ${FILE}" >&2; exit 1;
    }
done
python "${PROJECT}/code/scripts/selection_signatures/validate_pgap2_outputs.py" --root "${ROOT}"
printf 'job_id\tcompleted_utc\n%s\t%s\n' "${SLURM_JOB_ID}" "$(date -u +%FT%TZ)" \
    > "${ROOT}/complete.tsv"
