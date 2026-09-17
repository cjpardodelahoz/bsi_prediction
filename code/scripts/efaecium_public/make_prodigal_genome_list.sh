#!/bin/bash
# make_prodigal_genome_list.sh
#
# Builds the combined genome list for the fresh Prodigal ORF-calling array job
# (prodigal_efaecium_public.sh): only genomes that do NOT already have Prokka
# output from the earlier core-RefSeq run (analyses/efaecium_public/prokka/),
# i.e. the Mills et al. and Grieshop/Behr et al. additions.
#
# Lightweight directory listing only -- run directly on the login node, no
# sbatch needed:
#   ssh pardodc@islogin01.mskcc.org \
#     "bash /data1/xavierj/carlos/bsi_prediction/code/scripts/efaecium_public/make_prodigal_genome_list.sh"
#
# Output: analyses/efaecium_public/prodigal_genome_list.tsv (accession<TAB>fasta_path)

set -euo pipefail

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public
OUT=${ANA}/prodigal_genome_list.tsv

: > "${OUT}"

# Mills et al. genomes downloaded fresh (missing from core RefSeq collection)
for dir in "${ANA}"/mills/ncbi/ncbi_dataset/data/GCA_*; do
    [[ -d "$dir" ]] || continue
    acc=$(basename "$dir")
    fasta=$(ls "$dir"/${acc}_*_genomic.fna 2>/dev/null | head -1)
    [[ -n "$fasta" ]] && printf '%s\t%s\n' "$acc" "$fasta" >> "${OUT}"
done

# Grieshop/Behr et al. local assemblies
for fasta in "${ANA}"/grieshop_behr/fastas/*.fna; do
    [[ -s "$fasta" ]] || continue
    acc=$(basename "$fasta" .fna)
    printf '%s\t%s\n' "$acc" "$fasta" >> "${OUT}"
done

echo "Wrote $(wc -l < "${OUT}") genomes to ${OUT}"
