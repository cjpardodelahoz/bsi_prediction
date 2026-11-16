#!/bin/bash
#SBATCH --job-name=family_locus_audit
#SBATCH --output=analyses/selection_signatures/logs/family_locus_audit_%j.out
#SBATCH --error=analyses/selection_signatures/logs/family_locus_audit_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python "${PROJECT}/code/scripts/selection_signatures/test_audit_family_loci.py"
python "${PROJECT}/code/scripts/selection_signatures/audit_family_loci.py" --project "${PROJECT}"
