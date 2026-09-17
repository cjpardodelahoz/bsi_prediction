#!/bin/bash
#SBATCH --job-name=setup_epi_envs
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=02:00:00
#SBATCH --error=log/efaecium_epigenomics/setup_envs_%j.err
#SBATCH --output=log/efaecium_epigenomics/setup_envs_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh

PREFIX_ROOT=/data1/xavierj/carlos/envs
mkdir -p ${PREFIX_ROOT}

# --- pbmm2 environment ---
if [[ ! -d ${PREFIX_ROOT}/pbmm2 ]]; then
    echo "[$(date)] Creating pbmm2 env at ${PREFIX_ROOT}/pbmm2"
    conda env create \
        --file software/conda/pbmm2.yml \
        --prefix ${PREFIX_ROOT}/pbmm2
    echo "[$(date)] pbmm2 env done"
else
    echo "[$(date)] ${PREFIX_ROOT}/pbmm2 already exists; skipping"
fi

# modkit is installed as a standalone binary, not via conda.
# Binary location: /data1/xavierj/carlos/modkit/modkit (v0.6.4)
# See software/conda/modkit.yml for installation instructions.

echo "[$(date)] pbmm2 env ready. modkit uses standalone binary at /data1/xavierj/carlos/modkit/modkit"
