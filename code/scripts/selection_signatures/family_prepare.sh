#!/bin/bash
#SBATCH --job-name=family_prepare
#SBATCH --output=analyses/selection_signatures/logs/family_prepare_%j.out
#SBATCH --error=analyses/selection_signatures/logs/family_prepare_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=03:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
df -h "${TMPDIR:-/tmp}"
mafft --version
python -c 'import numpy, scipy; print("numpy", numpy.__version__, "scipy", scipy.__version__)'
python /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/family_prepare.py
