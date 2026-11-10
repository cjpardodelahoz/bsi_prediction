#!/bin/bash
# make_prodigal_genome_list.sh
#
# Builds the Prodigal input list for all available assemblies in the manifest.
# Missing assemblies are reported separately, never silently dropped.
#
# Lightweight directory listing only -- run directly on the login node, no
# sbatch needed:
#   ssh pardodc@islogin01.mskcc.org \
#     "bash /data1/xavierj/carlos/bsi_prediction/code/scripts/efaecium_public/make_prodigal_genome_list.sh"
#
# Output: analyses/efaecium_public/prodigal_genome_list.tsv (accession<TAB>fasta_path)

set -euo pipefail

PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
ANA=${PROJECT}/analyses/efaecium_public
OUT=${ANA}/prodigal_genome_list.tsv
MANIFEST=${PROJECT}/document/tables/efaecium_public_genome_manifest.csv
MISSING=${ANA}/prodigal_missing_assemblies.tsv

[[ -s "${MANIFEST}" ]] || { echo "[ERROR] Missing manifest: ${MANIFEST}" >&2; exit 1; }
mkdir -p "${ANA}"
TMP=$(mktemp "${OUT}.XXXXXX")
MISSING_TMP=$(mktemp "${MISSING}.XXXXXX")
trap 'rm -f -- "${TMP}" "${MISSING_TMP}"' EXIT
shopt -s nullglob

# Only the first two CSV columns are used; neither contains commas or quotes.
while IFS=, read -r acc collection remainder; do
    [[ "${acc}" == "accession" ]] && continue
    [[ "${acc}" =~ ^[A-Za-z0-9_.-]+$ ]] || {
        echo "[ERROR] Invalid accession: ${acc}" >&2; exit 1;
    }
    case "${collection}" in
        ncbi_refseq_efaecium)
            candidates=("${ANA}"/ncbi/ncbi_dataset/data/"${acc}"/*_genomic.fna) ;;
        mills_et_al_natmicro)
            candidates=("${ANA}"/mills/ncbi/ncbi_dataset/data/"${acc}"/*_genomic.fna) ;;
        grieshop_behr_et_al_nature)
            candidates=("${ANA}/grieshop_behr/fastas/${acc}.fna") ;;
        *)
            echo "[ERROR] Unknown collection for ${acc}: ${collection}" >&2; exit 1 ;;
    esac
    if [[ ${#candidates[@]} -eq 0 ]]; then
        printf '%s\t%s\n' "${acc}" "${collection}" >> "${MISSING_TMP}"
    elif [[ ${#candidates[@]} -ne 1 ]]; then
        echo "[ERROR] Multiple assemblies for ${acc}" >&2
        exit 1
    elif [[ ! -s "${candidates[0]}" ]]; then
        printf '%s\t%s\n' "${acc}" "${collection}" >> "${MISSING_TMP}"
    else
        printf '%s\t%s\n' "${acc}" "${candidates[0]}" >> "${TMP}"
    fi
done < "${MANIFEST}"

[[ -s "${TMP}" ]] || { echo "[ERROR] No available assemblies" >&2; exit 1; }
awk -F '\t' 'seen[$1]++ { print "[ERROR] Duplicate accession: " $1 > "/dev/stderr"; bad=1 }
    END { exit bad }' "${TMP}"
mv "${TMP}" "${OUT}"
mv "${MISSING_TMP}" "${MISSING}"

echo "Wrote $(wc -l < "${OUT}") genomes to ${OUT}"
if [[ -s "${MISSING}" ]]; then
    echo "[WARNING] $(wc -l < "${MISSING}") unavailable assemblies listed in ${MISSING}" >&2
fi
N=$(wc -l < "${OUT}")
echo "Submit with --array=1-$(( (N + 24) / 25 ))%100 (25 genomes per task)"
