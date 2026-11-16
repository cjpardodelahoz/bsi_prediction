#!/bin/bash
#SBATCH --job-name=selection_annot_report
#SBATCH --output=analyses/selection_signatures/logs/selection_annot_report_%j.out
#SBATCH --error=analyses/selection_signatures/logs/selection_annot_report_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/eggnog
ROOT=/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/reference_candidates
emapper.py --data_dir /data1/xavierj/carlos/dbs/eggnog_db --version > "${ROOT}/eggnog/version.txt"
stat --printf='%n\t%s\t%y\n' /data1/xavierj/carlos/dbs/eggnog_db/eggnog.db \
    /data1/xavierj/carlos/dbs/eggnog_db/eggnog.taxa.db \
    /data1/xavierj/carlos/dbs/eggnog_db/eggnog_proteins.dmnd > "${ROOT}/eggnog/database_files.tsv"
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/top_family_annotations.py
