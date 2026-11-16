#!/bin/bash
#SBATCH --job-name=selection_mod_report
#SBATCH --output=analyses/selection_signatures/logs/selection_mod_report_%j.out
#SBATCH --error=analyses/selection_signatures/logs/selection_mod_report_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:40:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
SCRIPTS=/data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
conda activate /data1/xavierj/carlos/conda_envs/pgap2
python "${SCRIPTS}/test_regional_candidate_modules.py"
case "${1:-report}" in
    report)
        python "${SCRIPTS}/regional_candidate_modules.py" --collect
        python "${SCRIPTS}/regional_candidate_modules_verify.py"
        ;;
    plot-only) test -s analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/verification.json ;;
    verify-only) python "${SCRIPTS}/regional_candidate_modules_verify.py" ;;
    *) echo "[ERROR] Expected report, plot-only, or verify-only" >&2; exit 1 ;;
esac
conda activate /data1/xavierj/carlos/conda_envs/r-4.4.2
Rscript "${SCRIPTS}/plot_regional_candidate_modules.R"
