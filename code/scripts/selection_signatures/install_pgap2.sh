#!/bin/bash
#SBATCH --job-name=install_pgap2
#SBATCH --output=analyses/selection_signatures/logs/install_pgap2_%j.out
#SBATCH --error=analyses/selection_signatures/logs/install_pgap2_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
set -euo pipefail
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
ROOT=${PROJECT}/analyses/selection_signatures/pgap2_default
ENV=/data1/xavierj/carlos/conda_envs/pgap2
mkdir -p "${ROOT}/environment"
[[ ! -e "${ENV}" ]] || { echo "[ERROR] Environment already exists: ${ENV}" >&2; exit 1; }
/admin/software/miniforge3/bin/mamba create -y -p "${ENV}" \
    --override-channels -c conda-forge -c bioconda pgap2
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate "${ENV}"
pgap2 --help > "${ROOT}/environment/pgap2_help.txt"
pgap2 main --help > "${ROOT}/environment/pgap2_main_help.txt"
conda list --explicit > "${ROOT}/environment/explicit.txt"
conda env export > "${ROOT}/environment/environment.yml"
python -c 'from importlib.metadata import version; print(version("pgap2"))' \
    > "${ROOT}/environment/pgap2_version.txt"
date -u +%FT%TZ > "${ROOT}/environment/installed_utc.txt"
