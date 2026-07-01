#!/bin/bash
#SBATCH --job-name=abricate_1044
#SBATCH --output=log/enterococcus_diversity_III/abricate_1044_%j.out
#SBATCH --error=log/enterococcus_diversity_III/abricate_1044_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate abricate

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates_1044"
OUTDIR="${PROJ}/analyses/enterococcus_diversity_III/abricate_1044"
mkdir -p "${OUTDIR}"

LABELS=( cp4.2 cp8.2 cp10.2 cp12.2 cp14.2s cp16.2s cp14.2b cp16.2b )
DBS=( card vfdb plasmidfinder )

for LABEL in "${LABELS[@]}"; do
    FNA="${PROKKA}/${LABEL}/${LABEL}.fna"
    [[ -s "${FNA}" ]] || { echo "[ERROR] FNA not found: ${FNA}" >&2; exit 1; }
    echo "[INFO] Processing ${LABEL}..."
    for DB in "${DBS[@]}"; do
        OUT="${OUTDIR}/${LABEL}_${DB}.tsv"
        abricate --db "${DB}" --minid 80 --mincov 70 --quiet "${FNA}" > "${OUT}"
        HITS=$(grep -v '^#FILE' "${OUT}" | wc -l)
        echo "[INFO]   ${DB}: ${HITS} hits"
    done
done

FIRST_LABEL=cp4.2
CARD_MERGED="${OUTDIR}/all_card.tsv"
head -1 "${OUTDIR}/${FIRST_LABEL}_card.tsv" > "${CARD_MERGED}"
for LABEL in "${LABELS[@]}"; do
    tail -n +2 "${OUTDIR}/${LABEL}_card.tsv" >> "${CARD_MERGED}"
done

PF_MERGED="${OUTDIR}/all_plasmidfinder.tsv"
head -1 "${OUTDIR}/${FIRST_LABEL}_plasmidfinder.tsv" > "${PF_MERGED}"
for LABEL in "${LABELS[@]}"; do
    tail -n +2 "${OUTDIR}/${LABEL}_plasmidfinder.tsv" >> "${PF_MERGED}"
done

echo "[OK] Total CARD hits: $(tail -n +2 ${CARD_MERGED} | wc -l)"
echo "[DONE] Results in: ${OUTDIR}"
