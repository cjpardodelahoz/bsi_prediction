#!/bin/bash
#
# run_eggnog.sh
# Phase IV Prong 4d Layer 3a — eggNOG-mapper functional annotation of all 14 proteomes
#
# Runs eggnog-mapper (DIAMOND mode) on all FAA files from:
#   - 5 hifiasm chromosomes (hifiasm_meta only)
#   - 9 Plasmidsaurus isolates (full assembly FAA)
#
# Outputs COG categories, GO terms, KEGG KOs/pathways for all proteins.
# Results are filtered downstream (merge_cell_wall_hits.py) for COG-M/T and cell wall GO terms.
#
# Depends on: download_eggnog_db.sh having completed
#
# Usage:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/run_eggnog.sh

#SBATCH --job-name=eggnog_run
#SBATCH --array=1-14
#SBATCH --mem=32G
#SBATCH -c 16
#SBATCH --time=02:00:00
#SBATCH --error=log/enterococcus_diversity_III/eggnog_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/eggnog_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
source activate /data1/xavierj/carlos/conda_envs/eggnog

PROJDIR=/data1/xavierj/carlos/bsi_prediction
DB_DIR=/data1/xavierj/carlos/dbs/eggnog_db
HIFI_PROKKA="${PROJDIR}/analyses/enterococcus_diversity_III/prokka"
ISO_PROKKA="${PROJDIR}/analyses/enterococcus_diversity_III/prokka_isolates"
OUTDIR="${PROJDIR}/analyses/enterococcus_diversity_III/eggnog"
mkdir -p "${OUTDIR}"

# -----------------------------------------------------------------------
# 14-genome manifest: 5 hifiasm_meta + 9 isolates
# -----------------------------------------------------------------------
TAGS=(
    "1044E__hifiasm_meta__s10_ctg000011c"
    "1044N__hifiasm_meta__s3_ctg000004c"
    "1179C__hifiasm_meta__s0_ctg000001c"
    "1179C__hifiasm_meta__s1_ctg000002c"
    "1179I__hifiasm_meta__s1_ctg000002c"
    "cp18" "cp19" "cp20" "cp21" "cp23"
    "cp30" "cp31" "cp32" "cp33"
)
LABELS=(
    "1044E_novelST" "1044N_ST789"
    "1179C_ST18" "1179C_ST736" "1179I_ST736"
    "cp18" "cp19" "cp20" "cp21" "cp23"
    "cp30" "cp31" "cp32" "cp33"
)

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
TAG="${TAGS[$IDX]}"
LABEL="${LABELS[$IDX]}"

# Resolve FAA path
if [[ $IDX -lt 5 ]]; then
    FAA="${HIFI_PROKKA}/${TAG}/${TAG}.faa"
else
    FAA="${ISO_PROKKA}/${TAG}/${TAG}.faa"
fi

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL} → ${FAA}"
[[ -s "${FAA}" ]] || { echo "[ERROR] FAA not found: ${FAA}" >&2; exit 1; }

OUTPREFIX="${OUTDIR}/${LABEL}"
mkdir -p "${OUTPREFIX}"

# -----------------------------------------------------------------------
# Run eggNOG-mapper (DIAMOND mode, sensitive)
# -----------------------------------------------------------------------
emapper.py \
    --data_dir "${DB_DIR}" \
    -i "${FAA}" \
    --itype proteins \
    -m diamond \
    --sensmode sensitive \
    --cpu 16 \
    --output "${LABEL}" \
    --output_dir "${OUTPREFIX}" \
    --temp_dir "${OUTPREFIX}/tmp" \
    --override \
    --no_annot false \
    2>&1 | tail -20

echo "[INFO] Verifying output..."
ls -lh "${OUTPREFIX}/"

N_ANNOT=$(grep -c '^[^#]' "${OUTPREFIX}/${LABEL}.emapper.annotations" 2>/dev/null || echo 0)
echo "[INFO] Annotated proteins: ${N_ANNOT}"

echo "[DONE] ${LABEL}"
