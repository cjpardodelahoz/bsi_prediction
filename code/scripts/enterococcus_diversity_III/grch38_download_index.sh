#!/bin/bash
#
# grch38_download_index.sh
# Downloads the GRCh38 full analysis set (primary + alt + hs38d1 decoys) from
# NCBI and builds a minimap2 map-hifi index for host depletion.
#
# This is a one-time setup job. If the index already exists it is not rebuilt.
#
# Output:
#   /data1/xavierj/carlos/dbs/grch38/GRCh38_full_plus_hs38d1.fna.gz
#   /data1/xavierj/carlos/dbs/grch38/grch38_hifi.mmi

#SBATCH --job-name=grch38_index
#SBATCH --output=log/enterococcus_diversity_III/grch38_index_%j.out
#SBATCH --error=log/enterococcus_diversity_III/grch38_index_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

DB_DIR="/data1/xavierj/carlos/dbs/grch38"
mkdir -p "${DB_DIR}"

FASTA_GZ="${DB_DIR}/GRCh38_full_plus_hs38d1.fna.gz"
MMI="${DB_DIR}/grch38_hifi.mmi"

NCBI_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_full_plus_hs38d1_analysis_set.fna.gz"

# ── Download ──────────────────────────────────────────────────────────────────
if [[ -f "${FASTA_GZ}" ]]; then
    echo "[$(date)] FASTA already present: ${FASTA_GZ} ($(du -sh ${FASTA_GZ} | cut -f1))"
else
    echo "[$(date)] Downloading GRCh38 full analysis set..."
    wget -q --show-progress -O "${FASTA_GZ}" "${NCBI_URL}"
    echo "[$(date)] Download complete: $(du -sh ${FASTA_GZ} | cut -f1)"
fi

# ── Index ─────────────────────────────────────────────────────────────────────
if [[ -f "${MMI}" ]]; then
    echo "[$(date)] minimap2 index already exists: ${MMI} ($(du -sh ${MMI} | cut -f1))"
else
    echo "[$(date)] Building minimap2 map-hifi index (8 threads, ~2 h)..."
    minimap2 -x map-hifi -t 8 -d "${MMI}" "${FASTA_GZ}"
    echo "[$(date)] Index built: $(du -sh ${MMI} | cut -f1)"
fi

echo "[$(date)] Done. GRCh38 index ready at: ${MMI}"
