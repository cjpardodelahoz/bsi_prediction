#!/bin/bash
#SBATCH --job-name=strainfacts
#SBATCH --output=analyses/molecular_strain_dynamics/logs/sfacts_%A_%a.out
#SBATCH --error=analyses/molecular_strain_dynamics/logs/sfacts_%A_%a.err
#SBATCH --array=1-200%20
#SBATCH --time=12:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --partition=cpu

# NOTE: Array size is set conservatively to 200 — actual size is determined
# at submission time based on patients_for_sfacts.tsv

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
SFACTS_ENV=/data1/xavierj/carlos/conda_envs/strainfacts
SFACTS_DIR="${PROJ}/analyses/molecular_strain_dynamics/strainfacts"
MGEN_DIR="${PROJ}/analyses/molecular_strain_dynamics/gtpro/mgen"
ST_INVENTORY="${PROJ}/analyses/molecular_strain_dynamics/patient_st_inventory.csv"
PATIENTS_TSV="${SFACTS_DIR}/patients_for_sfacts.tsv"

source /admin/software/miniforge3/etc/profile.d/conda.sh
# Set LD_LIBRARY_PATH before conda activate so conda env's libstdc++ is preferred
# (system libstdc++ lacks GLIBCXX_3.4.29 required by scipy/torch)
export LD_LIBRARY_PATH="${SFACTS_ENV}/lib:${LD_LIBRARY_PATH:-}"
conda activate "${SFACTS_ENV}"
export PATH="${SFACTS_ENV}/bin:${PATH}"

mkdir -p "${SFACTS_DIR}/fits" "${SFACTS_DIR}/results"

# Get patient for this array task (skip header)
LINE=$(( SLURM_ARRAY_TASK_ID + 1 ))
ROW=$(sed -n "${LINE}p" "${PATIENTS_TSV}")
PATIENT=$(echo "${ROW}" | cut -f1)
N_SAMPLES=$(echo "${ROW}" | cut -f2)
# Column 4 = merged_file (merged GT-Pro format for sfacts load --gtpro-metagenotype)
MGEN_FILE=$(echo "${ROW}" | cut -f4)

if [[ -z "${PATIENT}" ]]; then
    echo "No patient at line ${LINE}, exiting"
    exit 0
fi

echo "[$(date)] Patient: ${PATIENT}, samples: ${N_SAMPLES}"
echo "  MGEN: ${MGEN_FILE}"

# Determine N_strains from MAG MLST inventory (use max(resolved STs, 2))
# Default to 2 if patient not in ST inventory
N_STS=$(awk -F',' -v pat="${PATIENT}" 'NR>1 && $1==pat {print $5}' "${ST_INVENTORY}")
if [[ -z "${N_STS}" ]] || [[ "${N_STS}" -lt 2 ]]; then
    N_STRAINS=2
else
    N_STRAINS="${N_STS}"
fi
echo "  N_strains: ${N_STRAINS}"

WORLD_NC="${SFACTS_DIR}/fits/${PATIENT}.world.nc"
MGEN_NC="${SFACTS_DIR}/fits/${PATIENT}.mgen.nc"

# Convert merged GT-Pro metagenotype to StrainFacts NetCDF
if [[ ! -f "${MGEN_NC}" ]]; then
    sfacts load --gtpro-metagenotype "${MGEN_FILE}" "${MGEN_NC}"
    echo "  Converted metagenotype to NetCDF"
fi

# Run StrainFacts (manuscript hyperparameters from StrainFacts paper)
sfacts fit \
    -m ssdd3_with_error \
    --verbose \
    --device cpu \
    --precision 32 \
    --random-seed 42 \
    --num-strains "${N_STRAINS}" \
    --hyperparameters gamma_hyper=1e-10 \
    --hyperparameters pi_hyper=0.3 \
    --hyperparameters rho_hyper=0.5 \
    --hyperparameters alpha_hyper_mean=10.0 \
    --hyperparameters alpha_hyper_scale=1e-06 \
    --anneal-hyperparameters gamma_hyper=1.0 \
    --anneal-hyperparameters rho_hyper=5.0 \
    --anneal-hyperparameters pi_hyper=1.0 \
    --anneal-steps 10000 --anneal-wait 2000 \
    --optimizer-learning-rate 0.05 \
    --min-optimizer-learning-rate 1e-06 \
    --max-iter 1000000 --lag1 50 --lag2 100 \
    "${MGEN_NC}" "${WORLD_NC}"

# Export community (strain proportions per sample) and genotypes
sfacts dump "${WORLD_NC}" \
    --community "${SFACTS_DIR}/results/${PATIENT}.comm.tsv" \
    --genotype  "${SFACTS_DIR}/results/${PATIENT}.geno.tsv"

echo "[$(date)] Done: ${PATIENT}"
