#!/bin/bash
#
# download_eggnog_db.sh
# One-time job: download eggNOG-mapper v5.0.2 database files (~12 GB total)
#
# Uses eggnog5.embl.de (direct wget) because eggnogdb.embl.de is unreachable from HPC.
# Downloads: eggnog.db, eggnog_proteins.dmnd, eggnog.taxa, pfam profiles.
#
# Run ONCE before run_eggnog.sh.
#
# Usage:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/download_eggnog_db.sh

#SBATCH --job-name=eggnog_db_dl
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=06:00:00
#SBATCH --error=log/enterococcus_diversity_III/eggnog_db_dl_%j.err
#SBATCH --output=log/enterococcus_diversity_III/eggnog_db_dl_%j.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
source activate /data1/xavierj/carlos/conda_envs/eggnog

BASE_URL="http://eggnog5.embl.de/download/emapperdb-5.0.2"
DB_DIR=/data1/xavierj/carlos/dbs/eggnog_db
mkdir -p "${DB_DIR}"

echo "[INFO] Downloading eggNOG v5.0.2 DB files to ${DB_DIR}"
echo "[INFO] Using mirror: ${BASE_URL}"
cd "${DB_DIR}"

# Helper: download + verify if not already present
download_if_missing() {
    local FILE="$1"
    if [[ -f "${FILE}" && $(wc -c < "${FILE}") -gt 1000000 ]]; then
        echo "[SKIP] ${FILE} already present"
        return 0
    fi
    echo "[DL] ${FILE} ..."
    wget -q --show-progress -c "${BASE_URL}/${FILE}" -O "${FILE}"
    local ACTUAL=$(wc -c < "${FILE}")
    if [[ ${ACTUAL} -lt 1000000 ]]; then
        echo "[ERROR] ${FILE} looks too small (${ACTUAL} bytes)" >&2
        exit 1
    fi
    echo "[OK] ${FILE} ($(du -sh "${FILE}" | cut -f1))"
}

# eggnog annotation DB (~6.3 GB compressed → ~16 GB uncompressed)
download_if_missing "eggnog.db.gz"
echo "[INFO] Decompressing eggnog.db.gz ..."
gunzip -kf eggnog.db.gz
echo "[OK] eggnog.db: $(du -sh eggnog.db | cut -f1)"

# Diamond protein DB (~4.9 GB compressed)
download_if_missing "eggnog_proteins.dmnd.gz"
echo "[INFO] Decompressing eggnog_proteins.dmnd.gz ..."
gunzip -kf eggnog_proteins.dmnd.gz
echo "[OK] eggnog_proteins.dmnd: $(du -sh eggnog_proteins.dmnd | cut -f1)"

# Taxa DB (~0.1 GB)
download_if_missing "eggnog.taxa.tar.gz"
echo "[INFO] Extracting eggnog.taxa.tar.gz ..."
tar -xzf eggnog.taxa.tar.gz
echo "[OK] taxa files extracted"

# Pfam profiles (~0.9 GB) — also needed by hmmer_cell_wall_unannotated.sh
download_if_missing "pfam.tar.gz"
echo "[INFO] Extracting pfam.tar.gz ..."
tar -xzf pfam.tar.gz
echo "[OK] pfam profiles extracted"

echo ""
echo "[INFO] Final DB_DIR contents:"
ls -lh "${DB_DIR}/"
echo "[DONE] eggNOG database ready at ${DB_DIR}"
