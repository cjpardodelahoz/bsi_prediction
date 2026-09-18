#!/bin/bash

#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=24:00:00
#SBATCH --error=log/picrust_custom_traits/download_gtdb_genomes_%j.err
#SBATCH --output=log/picrust_custom_traits/download_gtdb_genomes_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh

# Variables
GENOME_LIST="misc_files/picrust_custom_traits/bacteria_genomes.txt"
DOWNLOAD_DIR="analyses/picrust_custom_traits/gtdb_download"
TARBALL="${DOWNLOAD_DIR}/gtdb_genomes_reps_r214.tar.gz"
EXTRACT_DIR="${DOWNLOAD_DIR}/gtdb_genomes_reps_r214"
FLAT_DIR="${DOWNLOAD_DIR}/gtdb_genomes"
BAC_DIR="analyses/picrust_custom_traits/bacteria_genomes"

mkdir -p "${DOWNLOAD_DIR}" "${BAC_DIR}"

# --- Step 1: Download the GTDB r214.1 representative genomes (all domains, ~75G) ---
# PICRUSt2's bac_ref tips are a subset of these GTDB accessions (see
# https://github.com/picrust/picrust2/wiki/Creating-a-custom-trait-table)
wget -c -O "${TARBALL}" \
  https://data.gtdb.ecogenomic.org/releases/release214/214.1/genomic_files_reps/gtdb_genomes_reps_r214.tar.gz

# --- Step 2: Extract into a single flat directory of {accession}_genomic.fna.gz files ---
tar -xf "${TARBALL}" -C "${DOWNLOAD_DIR}"
mkdir -p "${FLAT_DIR}"
find "${EXTRACT_DIR}" -type f -name '*_genomic.fna.gz' -print0 | xargs -0 -I{} mv {} "${FLAT_DIR}/"

# --- Step 3: Keep only the ~26,868 bacterial genomes used by PICRUSt2's bac_ref ---
# (archaea are skipped: the Liao ASV re-run only uses hsp.py --reference bac)
parallel -j 4 -a "${GENOME_LIST}" "mv ${FLAT_DIR}/{}_genomic.fna.gz ${BAC_DIR}/ 2>/dev/null"

echo "Bacterial genomes kept: $(ls ${BAC_DIR} | wc -l) (expected $(wc -l < ${GENOME_LIST}))"

# --- Step 4: Reclaim space (drop the full GTDB download once filtering is done) ---
rm -rf "${TARBALL}" "${EXTRACT_DIR}" "${FLAT_DIR}"
