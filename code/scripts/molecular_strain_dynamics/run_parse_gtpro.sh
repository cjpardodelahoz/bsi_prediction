#!/bin/bash
#SBATCH --job-name=parse_gtpro
#SBATCH --output=analyses/molecular_strain_dynamics/logs/parse_gtpro_%j.out
#SBATCH --error=analyses/molecular_strain_dynamics/logs/parse_gtpro_%j.err
#SBATCH --time=06:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --partition=cpu

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
PYTHON_ENV=/data1/xavierj/carlos/conda_envs/python3

source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate "${PYTHON_ENV}"

cd "${PROJ}"
python code/scripts/molecular_strain_dynamics/parse_gtpro.py
