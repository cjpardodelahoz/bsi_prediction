#!/bin/bash
# make_public_orf_faa_list.sh
#
# Builds the combined genome->ORF-FASTA list for the per-genome HMM search
# array job (hmm_search_public_genomes_array.sh): one row per genome across
# all three public genome sources, pointing at wherever its predicted-protein
# FASTA already lives (no need to concatenate genomes together).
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
: > "${OUT}"

# Core RefSeq QC-pass subset -- reused from prokka_efaecium_pub.sh
# (match only "{accession}/{accession}.faa" -- Prokka's output directories
# also contain "proteins.faa", the --proteins reference DB, not genome ORFs)
for f in "${PUB}"/prokka/*/; do
    acc=$(basename "${f%/}")
    faa="${f}${acc}.faa"
    [[ -s "${faa}" ]] || continue
    printf '%s\t%s\n' "$acc" "$faa" >> "${OUT}"
done

# Mills et al. + Grieshop/Behr et al. additions -- fresh Prodigal calls
for f in "${PUB}"/prodigal/*.faa; do
    [[ -s "$f" ]] || continue
    acc=$(basename "$f" .faa)
    printf '%s\t%s\n' "$acc" "$f" >> "${OUT}"
done

echo "Wrote $(wc -l < "${OUT}") genomes to ${OUT}"
