#!/bin/bash
#SBATCH --job-name=selection_ref_report
#SBATCH --output=analyses/selection_signatures/logs/selection_ref_report_%j.out
#SBATCH --error=analyses/selection_signatures/logs/selection_ref_report_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
SCRIPTS=/data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
conda activate /data1/xavierj/carlos/conda_envs/pgap2
python "${SCRIPTS}/test_reference_candidates.py"
case "${1:-report}" in
    report) python "${SCRIPTS}/reference_candidates_report.py" ;;
    plot-only) test -s analyses/selection_signatures/family_discovery/reference_candidates/report_complete.tsv ;;
    *) echo "[ERROR] Expected report or plot-only" >&2; exit 1 ;;
esac
conda activate /data1/xavierj/carlos/conda_envs/r-4.4.2
Rscript "${SCRIPTS}/plot_reference_candidates.R"
