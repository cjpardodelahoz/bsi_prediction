#!/bin/bash

#SBATCH --mem=1G
#SBATCH -c 1
#SBATCH --time=00:10:00
#SBATCH --error=log/picrust_custom_traits/merge_metagenome_sample_features_%j.err
#SBATCH --output=log/picrust_custom_traits/merge_metagenome_sample_features_%j.out
#SBATCH --partition=cpu

# Variables
SAMPLE_LIST="misc_files/bacteroides_pul/isabl1_metagenomes_dbcan_successful.txt"
OUT_DIR="analyses/picrust_custom_traits/metagenome_validation"
PER_SAMPLE="${OUT_DIR}/per_sample"
MERGED="${OUT_DIR}/metagenome_sample_features.tsv"

# --- Step 1: Merge per-sample rows ---
printf 'SampleID\tmetagenome_digestive_tpm\tmetagenome_secreted_tpm\tmetagenome_host_glycan_tpm\tmetagenome_pectin_tpm\tn_digestive_genes\tn_secreted_genes\tn_host_glycan_genes\tn_pectin_genes\tn_depth_genes\tn_cgc_genes_missing_depth\tmetagenome_digestive_reads\tmetagenome_secreted_reads\tmetagenome_host_glycan_reads\tmetagenome_pectin_reads\ttotal_aligned_reads\n' > "${MERGED}"
cat "${PER_SAMPLE}"/*.tsv >> "${MERGED}"

# --- Step 2: Report completeness ---
echo "Expected samples: $(wc -l < "${SAMPLE_LIST}")"
echo "Merged rows: $(($(wc -l < "${MERGED}") - 1))"
echo "Samples without output:"
comm -23 <(sort "${SAMPLE_LIST}") <(cut -f1 "${MERGED}" | tail -n +2 | sort)
