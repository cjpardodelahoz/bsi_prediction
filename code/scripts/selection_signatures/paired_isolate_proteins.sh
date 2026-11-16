#!/bin/bash
#SBATCH --job-name=paired_proteins
#SBATCH --output=analyses/selection_signatures/logs/paired_proteins_%j.out
#SBATCH --error=analyses/selection_signatures/logs/paired_proteins_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PROJECT=/data1/xavierj/carlos/bsi_prediction
SCRIPTS=${PROJECT}/code/scripts/selection_signatures
OUT=${PROJECT}/analyses/selection_signatures/family_discovery/paired_isolates
python "${SCRIPTS}/test_paired_isolate_proteins.py"
python "${SCRIPTS}/paired_isolate_proteins.py" prepare
diamond version > "${OUT}/diamond_version.txt"
mafft --version 2> "${OUT}/mafft_version.txt"
diamond makedb --in "${OUT}/proteins.faa" -d "${OUT}/proteins"
for query in isolates public; do
    if [[ "${query}" == isolates ]]; then
        FASTA="${OUT}/proteins.faa"
        HITS="${OUT}/isolate_hits.tsv"
    else
        FASTA="${PROJECT}/analyses/selection_signatures/family_discovery/reference_candidates/all_loci.faa"
        HITS="${OUT}/public_hits.tsv"
    fi
    diamond blastp --query "${FASTA}" --db "${OUT}/proteins" --out "${HITS}" \
        --threads "${SLURM_CPUS_PER_TASK}" --sensitive --evalue 1e-10 --max-target-seqs 0 \
        --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send bitscore evalue
done
python "${SCRIPTS}/paired_isolate_proteins.py" analyze
