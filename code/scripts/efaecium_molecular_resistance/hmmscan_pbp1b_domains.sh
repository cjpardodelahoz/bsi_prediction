#!/bin/bash
#SBATCH --job-name=hmmscan_pbp1b
#SBATCH --output=logs/hmmscan_pbp1b_%j.out
#SBATCH --error=logs/hmmscan_pbp1b_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00

# Single-protein hmmscan of the 1179C_ST18 pbp1B reference against the full
# Pfam-A database, to get exact domain start/end coordinates (transglycosylase
# PF00912, transpeptidase PF00905) for the lollipop-plot domain shading in
# efaecium_molecular_resistance.qmd.

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"

PROJECT=/data1/xavierj/carlos/bsi_prediction
OUT=${PROJECT}/analyses/enterococcus_diversity_III/class_a_pbp
PFAM_DB=/data1/xavierj/carlos/dbs/eggnog_db/pfam/Pfam-A.hmm

mkdir -p "${OUT}"

# Extract just the 1179C_ST18 reference sequence
conda activate biopython
python3 - <<'PYEOF'
from Bio import SeqIO
recs = list(SeqIO.parse("analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa", "fasta"))
for r in recs:
    if r.id.startswith("1179C_ST18"):
        r.id = "1179C_ST18"
        r.description = ""
        SeqIO.write([r], "analyses/enterococcus_diversity_III/class_a_pbp/pbp1b_ST18_ref.faa", "fasta")
        break
PYEOF
conda deactivate

source activate /data1/xavierj/carlos/conda_envs/eggnog

hmmscan --cpu ${SLURM_CPUS_PER_TASK} \
    --domtblout "${OUT}/pbp1b_ST18_pfam_domtblout.tsv" \
    -o "${OUT}/pbp1b_ST18_pfam.out" \
    "${PFAM_DB}" \
    "${OUT}/pbp1b_ST18_ref.faa"

echo "[DONE] hmmscan_pbp1b"
