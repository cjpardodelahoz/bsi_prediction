#!/bin/bash
#SBATCH --job-name=pbp1b_mag_survey
#SBATCH --output=logs/pbp1b_mag_survey_%j.out
#SBATCH --error=logs/pbp1b_mag_survey_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00

# Phase II of efaecium_molecular_resistance.qmd — pbp1B lineage-allele survey
# across all QC-passing E. faecium MAGs (analyses/molecular_strain_dynamics/mag_strain_table.csv).
#
# Most of these MAGs are unannotated draft bins, so instead of running Prokka
# genome-wide we reuse the tblastn strategy from enterococcus_diversity_III.qmd
# Phase IV / Prong 2 (pbp5 on non-circular contigs): tblastn the reference
# pbp1B protein (1179C_ST18) against a single combined database of all MAG
# contigs (headers prefixed "{MAG_NAME}::{contig_id}" for unambiguous
# grouping), keeping the translated aligned subject sequence (sseq) so
# amino-acid genotypes can be read off directly without a second alignment
# step.
#
# Submit after syncing code/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_molecular_resistance/tblastn_pbp1b_mags.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh

PROJECT=/data1/xavierj/carlos/bsi_prediction
OUT=${PROJECT}/analyses/efaecium_molecular_resistance/mag_survey
mkdir -p "${PROJECT}/logs" "${OUT}"

TABLE=${PROJECT}/analyses/molecular_strain_dynamics/mag_strain_table.csv
if [[ ! -s "${TABLE}" ]]; then
    echo "[ERROR] ${TABLE} not found on HPC — rsync it before submitting." >&2
    exit 1
fi

# ── Step 1: build combined nucleotide FASTA with MAG-prefixed contig headers ──
conda activate biopython
python3 - "${TABLE}" "${PROJECT}" "${OUT}/all_efaecium_mags.fna" <<'PYEOF'
import csv, sys
from pathlib import Path

table_path, project, out_fasta = sys.argv[1:4]
project = Path(project)

source_dirs = {
    "diversity1": project / "analyses/enterococcus_diversity/genomes/mags",
    "diversity2": project / "analyses/enterococcus_diversity_II/genomes/mags/isabl1",
}

n_written = 0
n_missing = 0
missing_log = []
with open(table_path) as fin, open(out_fasta, "w") as fout:
    reader = csv.DictReader(fin)
    for row in reader:
        if row["species"] != "efaecium":
            continue
        name = row["Name"]
        src = row["source"]
        fasta_path = source_dirs[src] / f"{name}.fna"
        if not fasta_path.exists():
            n_missing += 1
            missing_log.append(str(fasta_path))
            continue
        with open(fasta_path) as f:
            for line in f:
                if line.startswith(">"):
                    contig_id = line[1:].strip().split()[0]
                    fout.write(f">{name}::{contig_id}\n")
                else:
                    fout.write(line)
        n_written += 1

print(f"MAGs written: {n_written}; missing: {n_missing}")
if missing_log:
    miss_path = Path(out_fasta).parent / "missing_mag_fastas.txt"
    miss_path.write_text("\n".join(missing_log) + "\n")
    print(f"Missing MAG FASTA paths logged to {miss_path}")
PYEOF

# ── Step 2: build BLAST nucleotide database ───────────────────────────────────
conda activate blast
makeblastdb -in "${OUT}/all_efaecium_mags.fna" -dbtype nucl -out "${OUT}/all_efaecium_mags_db"

# ── Step 3: extract the 1179C_ST18 pbp1B reference query (position-numbering anchor) ──
QUERY="${OUT}/pbp1b_ST18_query.faa"
conda activate biopython
python3 - "${PROJECT}/analyses/enterococcus_diversity_III/class_a_pbp/pbp1b.faa" "${QUERY}" <<'PYEOF'
import sys
src, dst = sys.argv[1:3]
write = False
with open(src) as fin, open(dst, "w") as fout:
    for line in fin:
        if line.startswith(">"):
            write = line.startswith(">1179C_ST18")
        if write:
            fout.write(line)
PYEOF
if [[ ! -s "${QUERY}" ]]; then
    echo "[ERROR] Failed to extract 1179C_ST18 pbp1B reference query." >&2
    exit 1
fi

# ── Step 4: tblastn — keep translated aligned sseq/qseq for direct genotype calling ──
conda activate blast
tblastn -query "${QUERY}" \
    -db "${OUT}/all_efaecium_mags_db" \
    -out "${OUT}/pbp1b_mag_tblastn.tsv" \
    -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qcovhsp qlen slen sseq qseq" \
    -num_threads "${SLURM_CPUS_PER_TASK}" \
    -evalue 1e-10 \
    -max_target_seqs 50000

echo "[$(date)] Done. Output: ${OUT}/pbp1b_mag_tblastn.tsv"
wc -l "${OUT}/pbp1b_mag_tblastn.tsv"
