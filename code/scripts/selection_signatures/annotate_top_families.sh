#!/bin/bash
#SBATCH --job-name=selection_eggnog
#SBATCH --output=analyses/selection_signatures/logs/selection_eggnog_%j.out
#SBATCH --error=analyses/selection_signatures/logs/selection_eggnog_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/eggnog
ROOT=/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/reference_candidates
[[ -s "${ROOT}/prepared.tsv" ]] || { echo "[ERROR] Inputs not prepared" >&2; exit 1; }
[[ ! -e "${ROOT}/eggnog" ]] || { echo "[ERROR] eggNOG output exists" >&2; exit 1; }
mkdir "${ROOT}/eggnog"
emapper.py --data_dir /data1/xavierj/carlos/dbs/eggnog_db --version > "${ROOT}/eggnog/version.txt"
emapper.py -i "${ROOT}/top_families.faa" --itype proteins \
    --data_dir /data1/xavierj/carlos/dbs/eggnog_db \
    --output top_families --output_dir "${ROOT}/eggnog" \
    --cpu "${SLURM_CPUS_PER_TASK}" -m diamond --sensmode sensitive \
    --tax_scope auto --target_orthologs one2one
printf 'status\ncomplete\n' > "${ROOT}/eggnog/complete.tsv"
