#!/bin/bash
# make_public_orf_faa_list.sh
#
# Builds the combined genome->ORF-FASTA list for the per-genome HMM search
# array job (hmm_search_public_genomes_array.sh): one row per genome across
# all three sources using only completed, uniform standalone Prodigal calls.
#
# Lightweight directory listing only -- run directly on the login node, no
# sbatch needed:
#   ssh pardodc@islogin01.mskcc.org \
#     "bash /data1/xavierj/carlos/bsi_prediction/code/scripts/efaecium_molecular_resistance/make_public_orf_faa_list.sh"
#
# Output: analyses/efaecium_molecular_resistance/public_survey/public_orf_faa_list.tsv
#   (accession<TAB>faa_path)

set -euo pipefail

PROJECT=/data1/xavierj/carlos/bsi_prediction
PUB=${PROJECT}/analyses/efaecium_public
OUT_DIR=${PROJECT}/analyses/efaecium_molecular_resistance/public_survey
OUT=${OUT_DIR}/public_orf_faa_list.tsv

mkdir -p "${OUT_DIR}"
LIST=${PUB}/prodigal_genome_list.tsv
[[ -s "${LIST}" ]] || { echo "[ERROR] Missing input list: ${LIST}" >&2; exit 1; }
TMP=$(mktemp "${OUT}.XXXXXX")
trap 'rm -f -- "${TMP}"' EXIT
while IFS=$'\t' read -r acc assembly; do
    for ext in faa fna gff complete.tsv; do
        [[ -s "${PUB}/prodigal/${acc}.${ext}" ]] || {
            echo "[ERROR] Incomplete Prodigal outputs for ${acc}; wait for the rerun" >&2
            exit 1
        }
    done
    printf '%s\t%s\n' "${acc}" "${PUB}/prodigal/${acc}.faa" >> "${TMP}"
done < "${LIST}"
mv "${TMP}" "${OUT}"

echo "Wrote $(wc -l < "${OUT}") genomes to ${OUT}"
