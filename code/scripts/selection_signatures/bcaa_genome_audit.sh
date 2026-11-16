#!/bin/bash
#SBATCH --job-name=bcaa_audit
#SBATCH --output=analyses/selection_signatures/logs/bcaa_audit_%j.out
#SBATCH --error=analyses/selection_signatures/logs/bcaa_audit_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PROJECT=/data1/xavierj/carlos/bsi_prediction
ROOT=${PROJECT}/analyses/selection_signatures/family_discovery
OUT=${ROOT}/bcaa_genome_audit
FIELDS="6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
python "${PROJECT}/code/scripts/selection_signatures/test_bcaa_genome_audit.py"
blastp -version > "${OUT}/blast_version.txt"
blastp -query "${OUT}/references.faa" -subject "${ROOT}/paired_isolates/proteins.faa" \
    -evalue 1e-5 \
    -max_target_seqs 10000 -outfmt "${FIELDS}" -out "${OUT}/blastp.tsv"
: > "${OUT}/genome_checksums.txt"
for SAMPLE in cp18 cp30 cp4.2 cp10.2; do
    case "${SAMPLE}" in
        cp18|cp30) DIRECTORY=prokka_isolates ;;
        *) DIRECTORY=prokka_isolates_1044 ;;
    esac
    GENOME=${PROJECT}/analyses/enterococcus_diversity_III/${DIRECTORY}/${SAMPLE}/${SAMPLE}.fna
    sha256sum "${GENOME}" >> "${OUT}/genome_checksums.txt"
    tblastn -query "${OUT}/references.faa" -subject "${GENOME}" \
        -evalue 1e-5 \
        -max_target_seqs 10000 -outfmt "${FIELDS}" -out "${OUT}/${SAMPLE}_tblastn.tsv"
done
python "${PROJECT}/code/scripts/selection_signatures/bcaa_genome_audit.py" report
