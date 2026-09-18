#!/bin/bash

#SBATCH --mem=4G
#SBATCH -c 1
#SBATCH --time=12:00:00
#SBATCH --error=log/picrust_custom_traits/compile_annotations_%j.err
#SBATCH --output=log/picrust_custom_traits/compile_annotations_%j.out
#SBATCH --partition=cpu

# Variables
GENOME_LIST="misc_files/picrust_custom_traits/bacteria_genomes.txt"
PUL_DIR="analyses/picrust_custom_traits/bacref_pul_prediction"
CGC_OUT="analyses/picrust_custom_traits/compiled_cgcs.tsv"
SIG_OUT="analyses/picrust_custom_traits/compiled_signalp.tsv"

# --- Step 1: Compile CGC predictions across all genomes (genome column added) ---
FIRST_GENOME=$(head -n 1 "${GENOME_LIST}")
FIRST_CGC_FILE="${PUL_DIR}/${FIRST_GENOME}/cgc_standard_out.tsv"
echo -e "genome\t$(head -n 1 "${FIRST_CGC_FILE}")" > "${CGC_OUT}"

while IFS= read -r GENOME; do
    TSV_FILE="${PUL_DIR}/${GENOME}/cgc_standard_out.tsv"
    if [ -s "${TSV_FILE}" ]; then
        tail -n +2 "${TSV_FILE}" | awk -v genome="${GENOME}" 'BEGIN{OFS="\t"} {print genome, $0}' >> "${CGC_OUT}"
    fi
done < "${GENOME_LIST}"

echo "Compiled CGC data: $(wc -l < ${CGC_OUT}) lines"

# --- Step 2: Compile SignalP predictions across all genomes that have them ---
FIRST_SIG_FILE=$(grep -l . /dev/null; find "${PUL_DIR}" -maxdepth 3 -name prediction_results.txt | head -n 1)
echo -e "genome\t$(sed -n '2p' "${FIRST_SIG_FILE}")" > "${SIG_OUT}"

while IFS= read -r GENOME; do
    TSV_FILE="${PUL_DIR}/${GENOME}/signalp/prediction_results.txt"
    if [ -s "${TSV_FILE}" ]; then
        tail -n +3 "${TSV_FILE}" | awk -v genome="${GENOME}" 'BEGIN{OFS="\t"} {print genome, $0}' >> "${SIG_OUT}"
    fi
done < "${GENOME_LIST}"

echo "Compiled SignalP data: $(wc -l < ${SIG_OUT}) lines"
