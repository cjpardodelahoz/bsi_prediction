#!/bin/bash
#SBATCH --job-name=download_mills
#SBATCH --output=logs/download_mills_%j.out
#SBATCH --error=logs/download_mills_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --partition=cpu

# Download the VREfm genome assemblies listed in Mills et al. (Nat Microbiol)
# Supplementary Dataset 7 that are not yet present in our existing RefSeq
# E. faecium collection (analyses/efaecium_public/ncbi/assembly_metadata.csv).
#
# Prerequisite (run locally first):
#   python3 code/scripts/efaecium_public/parse_mills_metadata.py
#   rsync -avz analyses/efaecium_public/mills/missing_mills_accessions.txt \
#       pardodc@islogin01.mskcc.org:/data1/xavierj/carlos/bsi_prediction/analyses/efaecium_public/mills/
#
# Submit:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_public/download_mills_missing.sh
#
# Output root: analyses/efaecium_public/mills/ncbi/
#   ncbi_dataset/data/*/GCA*.fna     (genomic FASTAs)
#   ncbi_dataset/data/assembly_data_report.jsonl
#   assembly_metadata.csv            (parsed by ncbi_jsonl_to_csv.py)

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate ncbi

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public/mills
OUT=${ANA}/ncbi
ACCS_FILE=${ANA}/missing_mills_accessions.txt

mkdir -p "${PROJECT}/logs" "${OUT}"

if [[ ! -f "${ACCS_FILE}" ]]; then
    echo "[ERROR] ${ACCS_FILE} not found — run parse_mills_metadata.py and rsync it first" >&2
    exit 1
fi

N_ACC=$(wc -l < "${ACCS_FILE}")
echo "[$(date)] Downloading ${N_ACC} missing Mills et al. genome assemblies (dehydrated)..."

datasets download genome accession \
    --inputfile "${ACCS_FILE}" \
    --dehydrated \
    --filename "${OUT}/mills_genomes.zip"

echo "[$(date)] Unzipping..."
unzip -o "${OUT}/mills_genomes.zip" -d "${OUT}"

echo "[$(date)] Rehydrating FASTAs..."
datasets rehydrate --directory "${OUT}"

N_FASTAS=$(find "${OUT}/ncbi_dataset/data" -name "*.fna" | wc -l)
echo "[$(date)] Rehydrated ${N_FASTAS} FASTA files"

# ── Parse metadata JSON → CSV ─────────────────────────────────────────────────
conda activate python3

echo "[$(date)] Parsing assembly metadata..."
python3 "${PROJECT}/software/custom/ncbi_jsonl_to_csv.py" \
    "${OUT}/ncbi_dataset/data/assembly_data_report.jsonl" \
    "${OUT}/assembly_metadata.csv"

N_META=$(tail -n +2 "${OUT}/assembly_metadata.csv" | wc -l)
echo "[$(date)] Metadata rows: ${N_META}"
echo "[$(date)] Download complete."
