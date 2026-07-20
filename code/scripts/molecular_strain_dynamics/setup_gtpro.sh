#!/bin/bash
#SBATCH --job-name=setup_gtpro
#SBATCH --output=analyses/molecular_strain_dynamics/logs/setup_gtpro_%j.out
#SBATCH --error=analyses/molecular_strain_dynamics/logs/setup_gtpro_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --partition=cpu

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
SOFTWARE=/data1/xavierj/carlos/software
DBS=/data1/xavierj/carlos/dbs/gtpro

mkdir -p "${SOFTWARE}" "${DBS}"
mkdir -p "${PROJ}/analyses/molecular_strain_dynamics/logs"
mkdir -p "${PROJ}/analyses/molecular_strain_dynamics/gtpro/raw"

# ── 1. Compile GT-Pro ─────────────────────────────────────────────────────────
echo "[$(date)] Compiling GT-Pro..."
cd "${SOFTWARE}"
if [[ ! -f "${SOFTWARE}/gt-pro/GT_Pro" ]]; then
    git clone https://github.com/zjshi/gt-pro.git
    cd gt-pro
    make -j4
    chmod 755 GT_Pro
    echo "[$(date)] GT-Pro compiled: $(${SOFTWARE}/gt-pro/GT_Pro 2>&1 | head -2)"
else
    echo "[$(date)] GT-Pro binary already exists, skipping compile"
fi

# ── 2. Download GT-Pro database ───────────────────────────────────────────────
echo "[$(date)] Downloading GT-Pro database to ${DBS}..."
cd "${DBS}"

if [[ ! -f "20190723_881species_optimized_db_kmer_index.bin" ]]; then
    echo "  Downloading kmer_index.bin..."
    wget -q --content-disposition https://fileshare.czbiohub.org/s/daK4Wj3N7EwSSrd/download
fi

if [[ ! -f "20190723_881species_optimized_db_snps.bin" ]]; then
    echo "  Downloading snps.bin..."
    wget -q --content-disposition https://fileshare.czbiohub.org/s/XNCzWziB4JydWFH/download
fi

if [[ ! -f "variants_main.covered.hq.snp_dict.tsv" ]]; then
    echo "  Downloading snp_dict.tsv..."
    wget -q --content-disposition https://fileshare.czbiohub.org/s/cYDwCAB539kE5yt/download
fi

if [[ ! -f "species_taxonomy_ext.tsv" ]]; then
    echo "  Downloading species_taxonomy_ext.tsv..."
    wget -q --content-disposition https://fileshare.czbiohub.org/s/XBzwFpfJpmJpBSQ/download
fi

echo "[$(date)] GT-Pro DB files:"
ls -lh "${DBS}/"

# ── 3. Optimize GT-Pro with test file ────────────────────────────────────────
echo "[$(date)] Optimizing GT-Pro database..."
GTPRO="${SOFTWARE}/gt-pro/GT_Pro"
DB_PREFIX="${DBS}/20190723_881species"

# Use a real FASTQ from the metagenome catalog as test input
TEST_FASTQ=$(awk 'NR==2 {print $3}' "${PROJ}/misc_files/enterococcus_diversity/all_target_samples_paths.txt")
echo "  Using test file: ${TEST_FASTQ}"

"${GTPRO}" optimize -d "${DB_PREFIX}" -i "${TEST_FASTQ}"
echo "[$(date)] GT-Pro optimized. DB files:"
ls -lh "${DBS}/"

# ── 4. Install StrainFacts ────────────────────────────────────────────────────
echo "[$(date)] Installing StrainFacts..."
SFACTS_ENV=/data1/xavierj/carlos/conda_envs/strainfacts
if [[ ! -d "${SFACTS_ENV}" ]]; then
    source /admin/software/miniforge3/etc/profile.d/conda.sh
    mamba create -y -n strainfacts -c defaults python=3.9 pip numpy scipy \
        -p "${SFACTS_ENV}"
    conda activate "${SFACTS_ENV}"
    pip install StrainFacts==0.6.0 jax jaxlib
    echo "[$(date)] StrainFacts installed: $(sfacts --version 2>&1 | head -1)"
else
    echo "[$(date)] StrainFacts env already exists, checking..."
    source /admin/software/miniforge3/etc/profile.d/conda.sh
    conda activate "${SFACTS_ENV}"
    python -c "import strainfacts; print('StrainFacts version:', strainfacts.__version__)" || \
        pip install StrainFacts==0.6.0 jax jaxlib
fi

echo "[$(date)] Setup complete."
