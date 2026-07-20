#!/bin/bash
# submit_pipeline.sh
# Run this AFTER finalize_setup completes to submit the full pipeline chain.
# Usage: bash submit_pipeline.sh <finalize_job_id>
#
# Jobs submitted:
#   1. gtpro_array    -- GT-Pro genotyping (1266 samples)
#   2. parse_gtpro    -- Build per-patient metagenotype matrices (after gtpro_array)
#   3. sfacts_array   -- StrainFacts per patient (after parse_gtpro)

set -euo pipefail

SETUP_JOB=${1:-""}  # optional: wait for this job before GT-Pro
PROJ=/data1/xavierj/carlos/bsi_prediction
SCRIPTS="${PROJ}/code/scripts/molecular_strain_dynamics"
N_SAMPLES=1266  # rows in metagenome_samples_gtpro.tsv (excluding header)

# ── 1. GT-Pro genotyping array ────────────────────────────────────────────────
if [[ -n "${SETUP_JOB}" ]]; then
    GTPRO_JOB=$(sbatch \
        --dependency=afterok:${SETUP_JOB} \
        --array=1-${N_SAMPLES}%80 \
        --chdir="${PROJ}" \
        "${SCRIPTS}/run_gtpro_array.sh" | awk '{print $NF}')
else
    GTPRO_JOB=$(sbatch \
        --array=1-${N_SAMPLES}%80 \
        --chdir="${PROJ}" \
        "${SCRIPTS}/run_gtpro_array.sh" | awk '{print $NF}')
fi
echo "GT-Pro array job: ${GTPRO_JOB}"

# ── 2. Parse GT-Pro output ────────────────────────────────────────────────────
PARSE_JOB=$(sbatch \
    --dependency=afterany:${GTPRO_JOB} \
    --chdir="${PROJ}" \
    "${SCRIPTS}/run_parse_gtpro.sh" | awk '{print $NF}')
echo "Parse GT-Pro job: ${PARSE_JOB}"

# ── 3. StrainFacts array ──────────────────────────────────────────────────────
# Array size will be determined at runtime by patients_for_sfacts.tsv
# Use a placeholder; actual array jobs will be submitted by a wrapper
SFACTS_JOB=$(sbatch \
    --dependency=afterok:${PARSE_JOB} \
    --chdir="${PROJ}" \
    "${SCRIPTS}/run_strainfacts_array.sh" | awk '{print $NF}')
echo "StrainFacts array job: ${SFACTS_JOB}"

echo ""
echo "Pipeline submitted:"
echo "  GT-Pro:     ${GTPRO_JOB}"
echo "  Parse:      ${PARSE_JOB}"
echo "  StrainFacts: ${SFACTS_JOB}"
squeue -u pardodc
