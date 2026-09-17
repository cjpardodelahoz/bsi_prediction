#!/bin/bash
#SBATCH --job-name=setup_phase3_envs
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=02:00:00
#SBATCH --error=log/efaecium_epigenomics/setup_phase3_envs_%j.err
#SBATCH --output=log/efaecium_epigenomics/setup_phase3_envs_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh

PREFIX_ROOT=/data1/xavierj/carlos/envs

# --- defensefinder ---
if [[ ! -d ${PREFIX_ROOT}/defensefinder ]]; then
    echo "[$(date)] Creating defensefinder env"
    conda env create \
        --file software/conda/defensefinder.yml \
        --prefix ${PREFIX_ROOT}/defensefinder
    conda activate ${PREFIX_ROOT}/defensefinder
    echo "[$(date)] Downloading DefenseFinder database"
    defense-finder update
    echo "[$(date)] defensefinder env done"
else
    echo "[$(date)] defensefinder env already exists"
fi

# --- padloc ---
if [[ ! -d ${PREFIX_ROOT}/padloc ]]; then
    echo "[$(date)] Creating padloc env"
    conda env create \
        --file software/conda/padloc.yml \
        --prefix ${PREFIX_ROOT}/padloc
    conda activate ${PREFIX_ROOT}/padloc
    echo "[$(date)] Downloading PADLOC database"
    padloc --db-update
    echo "[$(date)] padloc env done"
else
    echo "[$(date)] padloc env already exists"
fi

echo "[$(date)] Phase III envs ready."
