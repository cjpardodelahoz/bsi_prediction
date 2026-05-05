#!/bin/bash
#SBATCH --job-name=download_efaecium
#SBATCH --output=logs/download_efaecium_%j.out
#SBATCH --error=logs/download_efaecium_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=8:00:00

# Download all scaffold/chromosome/complete-level RefSeq assemblies for
# Enterococcus faecium using NCBI Datasets CLI (dehydrated + rehydrate).
# Parses assembly metadata to CSV using the custom ncbi_jsonl_to_csv.py.
#
# Submit:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_public/download_efaecium_public.sh
#
# Output root: analyses/efaecium_public/ncbi/
#   ncbi_dataset/data/*/GC*.fna     (genomic FASTAs)
#   ncbi_dataset/data/assembly_data_report.jsonl
#   assembly_metadata.csv           (parsed by ncbi_jsonl_to_csv.py)

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate ncbi

PROJECT=/data1/xavierj/carlos/bsi_prediction
OUT=${PROJECT}/analyses/efaecium_public/ncbi
mkdir -p "${PROJECT}/logs" "${OUT}"

# ── Download (dehydrated) ─────────────────────────────────────────────────────
echo "[$(date)] Downloading E. faecium RefSeq assemblies (dehydrated)..."
datasets download genome taxon "Enterococcus faecium" \
    --assembly-source RefSeq \
    --assembly-level scaffold,chromosome,complete \
    --dehydrated \
    --filename "${OUT}/efaecium_genomes.zip"

echo "[$(date)] Unzipping..."
unzip -o "${OUT}/efaecium_genomes.zip" -d "${OUT}"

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
