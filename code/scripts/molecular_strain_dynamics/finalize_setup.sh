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
# Use conservative -l 28 -m 30 to avoid OOM (lmer=1GB, mmer=128MB).
# The Python optimize.py selects l/m automatically based on RAM and requires
# biopython, but gt_pro binary itself accepts -l/-m directly.
GTPRO_BIN="/data1/xavierj/carlos/software/gt-pro/bin/gt_pro"
export PATH="/data1/xavierj/carlos/conda_envs/python3/bin:/data1/xavierj/carlos/software/gt-pro/bin:${PATH}"

# Check if already optimized (lmer_index files exist)
if ls "${DBS}"/*lmer_index*.bin >/dev/null 2>&1; then
    echo "[$(date)] GT-Pro already optimized, skipping"
else
    echo "[$(date)] Running GT-Pro index init (l=28, m=30)..."
    # Initialize index with conservative parameters (1GB + 128MB vs >16GB at l=32, m=36)
    # Feeds empty stdin to trigger init mode without genotyping
    cd "${DBS}"
    "${GTPRO_BIN}" -d "${DB_PREFIX}" -l 28 -m 30 -t 8 < /dev/null || true
    cd "${PROJ}"

    # Verify lmer/mmer files were created
    if ls "${DBS}"/*lmer_index*.bin >/dev/null 2>&1; then
        echo "[$(date)] GT-Pro index files created:"
        ls -lh "${DBS}"/*lmer_index*.bin "${DBS}"/*mmer_bloom*.bin 2>/dev/null
    else
        echo "ERROR: lmer_index files not created"
        exit 1
    fi
fi

echo "[$(date)] DB files after optimize:"
ls -lh "${DBS}/"

# ── Install StrainFacts ───────────────────────────────────────────────────────
# We need CPU-only torch for HPC (no GPU). Strategy:
# 1. Install jax[cpu] + pyro-ppl + StrainFacts (pip pulls GPU torch from PyPI)
# 2. Force-reinstall torch from the CPU wheel index to replace GPU torch
# This ensures pyro-ppl's dependencies are resolved against the latest torch,
# then we swap in the CPU variant before any import happens.
if [[ ! -f "${SFACTS_ENV}/bin/sfacts" ]]; then
    echo "[$(date)] Installing StrainFacts into ${SFACTS_ENV}..."
    if [[ ! -d "${SFACTS_ENV}" ]]; then
        echo "Creating StrainFacts conda env (Python 3.10)..."
        mamba create -y -p "${SFACTS_ENV}" python=3.10 pip numpy scipy -c conda-forge
    fi
    # Use full binary path — bypasses PATH contamination from earlier conda activations
    "${SFACTS_ENV}/bin/pip" install "jax[cpu]" pyro-ppl StrainFacts
    # Force CPU torch (the above may pull GPU torch from PyPI; replace it)
    "${SFACTS_ENV}/bin/pip" install --force-reinstall torch \
        --index-url https://download.pytorch.org/whl/cpu
else
    echo "[$(date)] StrainFacts already installed, validating..."
    "${SFACTS_ENV}/bin/python" -c "import strainfacts; print('StrainFacts OK:', strainfacts.__version__)" || {
        echo "Reinstalling StrainFacts..."
        "${SFACTS_ENV}/bin/pip" install "jax[cpu]" pyro-ppl StrainFacts
        "${SFACTS_ENV}/bin/pip" install --force-reinstall torch \
            --index-url https://download.pytorch.org/whl/cpu
    }
fi

# Set LD_LIBRARY_PATH so sfacts uses the conda env's libstdc++ (system libstdc++ is too old)
export LD_LIBRARY_PATH="${SFACTS_ENV}/lib:${LD_LIBRARY_PATH:-}"
"${SFACTS_ENV}/bin/sfacts" --help | head -5
echo "[$(date)] Finalize setup complete."
