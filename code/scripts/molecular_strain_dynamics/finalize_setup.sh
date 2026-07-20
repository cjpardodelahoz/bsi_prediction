#!/bin/bash
#SBATCH --job-name=finalize_setup
#SBATCH --output=analyses/molecular_strain_dynamics/logs/finalize_setup_%j.out
#SBATCH --error=analyses/molecular_strain_dynamics/logs/finalize_setup_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --partition=cpu

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
GTPRO=/data1/xavierj/carlos/software/gt-pro/GT_Pro
DB_PREFIX=/data1/xavierj/carlos/dbs/gtpro/20190723_881species
DBS=/data1/xavierj/carlos/dbs/gtpro
SFACTS_ENV=/data1/xavierj/carlos/conda_envs/strainfacts

source /admin/software/miniforge3/etc/profile.d/conda.sh

echo "[$(date)] DB files:"
ls -lh "${DBS}/"

# ── Sanity check kmer_index.bin size (must be > 1GB) ─────────────────────────
KMER="${DBS}/20190723_881species_optimized_db_kmer_index.bin"
if [[ ! -f "${KMER}" ]]; then
    echo "ERROR: kmer_index.bin not found!"
    exit 1
fi
KMER_SIZE=$(stat -c%s "${KMER}")
if [[ "${KMER_SIZE}" -lt 1000000000 ]]; then
    echo "ERROR: kmer_index.bin too small (${KMER_SIZE} bytes), expected ~14GB"
    exit 1
fi
echo "kmer_index.bin size OK: $(numfmt --to=iec ${KMER_SIZE})"

# ── Optimize GT-Pro ───────────────────────────────────────────────────────────
# Activate python env with numpy for the optimize script
conda activate /data1/xavierj/carlos/conda_envs/python3

# Install biopython — required by optimize.py → extract_kmers.py
pip install biopython --quiet

# Check if already optimized (lmer_index files exist)
if ls "${DBS}"/*lmer_index*.bin >/dev/null 2>&1; then
    echo "[$(date)] GT-Pro already optimized, skipping"
else
    echo "[$(date)] Running GT_Pro optimize..."
    # Get a test FASTQ from the metagenome catalog
    TEST_FASTQ=$(awk 'NR==2 {print $3}' "${PROJ}/misc_files/enterococcus_diversity/all_target_samples_paths.txt")
    echo "  Using test file: ${TEST_FASTQ}"
    # Prepend python3 env bin so GT_Pro's optimize.py uses the right Python/numpy
    export PATH="/data1/xavierj/carlos/conda_envs/python3/bin:${PATH}"
    # cd to DBS dir so optimized files land next to the DB files
    cd "${DBS}"
    "${GTPRO}" optimize -d "${DB_PREFIX}" -i "${TEST_FASTQ}"
    cd "${PROJ}"
    echo "[$(date)] GT-Pro optimized"
fi

echo "[$(date)] DB files after optimize:"
ls -lh "${DBS}/"

# ── Install StrainFacts ───────────────────────────────────────────────────────
if [[ ! -d "${SFACTS_ENV}" ]]; then
    echo "[$(date)] Creating StrainFacts conda env..."
    mamba create -y -p "${SFACTS_ENV}" python=3.10 pip numpy scipy
    conda activate "${SFACTS_ENV}"
    pip install "jax[cpu]" pyro-ppl StrainFacts
    echo "[$(date)] StrainFacts installed: $(sfacts --version 2>&1 | head -1)"
else
    echo "[$(date)] StrainFacts env exists, validating..."
    conda activate "${SFACTS_ENV}"
    python -c "import strainfacts; print('StrainFacts OK:', strainfacts.__version__)" || {
        echo "Reinstalling StrainFacts..."
        pip install "jax[cpu]" pyro-ppl StrainFacts
    }
fi

sfacts --help | head -5
echo "[$(date)] Finalize setup complete."
