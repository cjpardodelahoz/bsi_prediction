#!/bin/bash
#SBATCH --job-name=stage_1044
#SBATCH --output=log/enterococcus_diversity_III/stage_1044_%j.out
#SBATCH --error=log/enterococcus_diversity_III/stage_1044_%j.err
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --partition=cpu

set -euo pipefail
PROJ=/data1/xavierj/carlos/bsi_prediction
SRC="${PROJ}/data/reads/fefe_1044/4Z3CX6_results"
DEST="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
mkdir -p "${DEST}"

echo "[$(date)] Staging 4Z3CX6 patient 1044 assemblies -> ${DEST}"

# samples 1,3 excluded (not E. faecium); format: "sample_N:label"
PAIRS=( "2:cp4.2" "4:cp8.2" "5:cp10.2" "6:cp12.2" "7:cp14.2s" "8:cp16.2s" "9:cp14.2b" "10:cp16.2b" )

N_COPIED=0
for PAIR in "${PAIRS[@]}"; do
    N="${PAIR%%:*}"; LABEL="${PAIR##*:}"
    FASTA="${SRC}/4Z3CX6_${N}_sample_${N}/4Z3CX6_${N}_sample_${N}_1_reference.fasta"
    if [[ ! -s "${FASTA}" ]]; then
        echo "[ERROR] Not found: ${FASTA}" >&2; exit 1
    fi
    cp "${FASTA}" "${DEST}/${LABEL}.fasta"
    echo "[OK] sample_${N} -> ${LABEL}.fasta"
    N_COPIED=$(( N_COPIED + 1 ))
done

echo "[$(date)] Done. Copied: ${N_COPIED}"
ls -lh "${DEST}/"
