#!/bin/bash
#SBATCH --mem=4G
#SBATCH -c 1
#SBATCH --time=04:00:00
#SBATCH --error=log/bacteroides_pul/compile_dbcansub_%j.err
#SBATCH --output=log/bacteroides_pul/compile_dbcansub_%j.out
#SBATCH --partition=cpu

# Compile the dbCAN-sub (subfamily) high-level substrate annotations across all
# quality-filtered isabl1 MAGs into a single table keyed on MAG + protein.

NC_MAGS="analyses/bacteroides_pul/isabl1_nc_mags.txt"
PRED_DIR="analyses/bacteroides_pul/mag_pul_prediction/isabl1"
OUT="analyses/bacteroides_pul/mag_pul_summary/compiled_dbcansub_substrates.tsv.gz"

# --- Step 1: header ---
{
  printf 'mag\tsubfam\tsubstrate\tprotein_id\n'

  # --- Step 2: append every MAG's dbCAN-sub hits ---
  while IFS= read -r MAG; do
    TSV="${PRED_DIR}/${MAG}/dbCANsub_hmm_results.tsv"
    [ -f "${TSV}" ] || continue
    awk -F'\t' -v mag="${MAG}" 'NR > 1 && NF >= 6 { print mag "\t" $1 "\t" $4 "\t" $6 }' "${TSV}"
  done < "${NC_MAGS}"
} | gzip -c > "${OUT}"

echo "Wrote ${OUT}"
