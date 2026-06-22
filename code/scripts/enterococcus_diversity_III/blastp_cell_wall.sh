#!/bin/bash
# blastp_cell_wall.sh — BLASTp all-vs-all for cell wall survey per-gene FASTAs

#SBATCH --job-name=blastp_cw
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=2:00:00
#SBATCH --error=log/enterococcus_diversity_III/blastp_cw_%j.err
#SBATCH --output=log/enterococcus_diversity_III/blastp_cw_%j.out
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
source activate blast

INDIR=/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III/cell_wall_survey/per_gene_faa
OUTDIR=/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III/cell_wall_survey/blastp
mkdir -p "${OUTDIR}"

OUTFMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

for FASTA in "${INDIR}"/*.faa; do
    GENE=$(basename "${FASTA}" .faa)
    N=$(grep -c '^>' "${FASTA}" 2>/dev/null || echo 0)
    [[ "${N}" -lt 2 ]] && continue
    DB="${OUTDIR}/${GENE}_db"
    makeblastdb -in "${FASTA}" -dbtype prot -out "${DB}" -logfile /dev/null
    blastp -query "${FASTA}" -db "${DB}" \
        -out "${OUTDIR}/${GENE}_all_vs_all.tsv" \
        -outfmt "${OUTFMT}" \
        -num_threads 8 -max_hsps 1 -max_target_seqs 200 \
        -evalue 1e-5 -word_size 3 -comp_based_stats 0
    echo "[OK] ${GENE}: $(wc -l < ${OUTDIR}/${GENE}_all_vs_all.tsv) pairs"
done

echo "[DONE] Cell wall BLASTp complete"
ls "${OUTDIR}"/*_all_vs_all.tsv | wc -l | xargs -I{} echo "{} gene result files"
