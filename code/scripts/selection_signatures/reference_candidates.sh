#!/bin/bash
#SBATCH --job-name=selection_reference
#SBATCH --output=analyses/selection_signatures/logs/selection_reference_%j.out
#SBATCH --error=analyses/selection_signatures/logs/selection_reference_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
PROJECT=/data1/xavierj/carlos/bsi_prediction
OUT=${PROJECT}/analyses/selection_signatures/family_discovery/reference_candidates
[[ ! -e "${OUT}" ]] || { echo "[ERROR] Output exists: ${OUT}" >&2; exit 1; }
mkdir "${OUT}"
[[ -s "${PROJECT}/analyses/selection_signatures/reference_inputs/GCA_001594345.1_genomic.gbff.gz" ]] || {
    echo "[ERROR] Download and stage the public NCBI GenBank assembly first" >&2; exit 1;
}
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python "${PROJECT}/code/scripts/selection_signatures/reference_candidates_prepare.py"
diamond version > "${OUT}/diamond_version.txt"
diamond makedb --in "${OUT}/reference.faa" -d "${OUT}/reference"
diamond blastp --query "${OUT}/all_loci.faa" --db "${OUT}/reference" \
    --out "${OUT}/reference_hits.tsv" --threads "${SLURM_CPUS_PER_TASK}" \
    --sensitive --evalue 1e-10 --max-target-seqs 10 \
    --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send bitscore evalue
printf 'status\ncomplete\n' > "${OUT}/mapping_complete.tsv"
