#!/bin/bash
#
# SUPERSEDED — 2025. This script ran MLST on circular contigs extracted
# from VAMB E. faecium bins. It was replaced by mlst_circular_efaecium.sh
# which reads from efaecium/{sample}/{assembler}_circular_{contig_id}.fasta
# (output of sort_efaecium_contigs.sh — bin-free assembly-level workflow).
# See: code/scripts/enterococcus_diversity_III/mlst_circular_efaecium.sh
#
# mlst_circular_contigs.sh
# MLST classification of E. faecium circular contigs (>= 2 Mb).
#
# Runs MLST on all 14 per-contig FASTAs extracted from high-quality E. faecium
# bins (hifiasm-meta and myloasm assemblies, samples 1044E, 1044N, 1179C, 1179I).
# Forces the 'efaecium' PubMLST scheme (7 loci: adk, atpA, ddl, gdh, gdp, gyd, pstS).
#
# Input:  analyses/enterococcus_diversity_III/efaecium/{sample}/circular_contigs/*.fasta
# Output: analyses/enterococcus_diversity_III/mlst/circular_contigs_mlst.tsv
#         analyses/enterococcus_diversity_III/mlst/circular_contigs_mlst.json
#
# Run: sbatch code/scripts/enterococcus_diversity_III/mlst_circular_contigs.sh

#SBATCH --job-name=mlst_efaecium_circular
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=02:00:00
#SBATCH --error=log/enterococcus_diversity_III/mlst_circular_%j.err
#SBATCH --output=log/enterococcus_diversity_III/mlst_circular_%j.out
#SBATCH --partition=cpu

# ---------------------------------------------------------------------------
# Conda activation
# ---------------------------------------------------------------------------
source $(conda info --base)/etc/profile.d/conda.sh

activate_env() {
    local env_name="$1"
    local env_path="$HOME/$1"
    if conda activate "${env_name}" 2>/dev/null; then
        return 0
    fi
    if [ -d "${env_path}" ]; then
        echo "[WARN] Conda env name '${env_name}' not registered. Falling back to path: ${env_path}" >&2
        conda activate "${env_path}"
        return 0
    fi
    echo "[ERROR] Could not activate conda env '${env_name}' by name or at '${env_path}'" >&2
    echo "[ERROR] Create it with: conda env create -f software/conda/${env_name}.yml" >&2
    exit 1
}

activate_env mlst

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJDIR=/data1/xavierj/carlos/bsi_prediction
EFAECIUM_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/efaecium"
OUTDIR="${PROJDIR}/analyses/enterococcus_diversity_III/mlst"
LOGDIR="${PROJDIR}/log/enterococcus_diversity_III"

mkdir -p "${OUTDIR}" "${LOGDIR}"

# ---------------------------------------------------------------------------
# Collect all circular contig FASTAs
# ---------------------------------------------------------------------------
mapfile -t FASTAS < <(find "${EFAECIUM_DIR}" -type f -name '*.fasta' -path '*/circular_contigs/*' | sort)

echo "[INFO] Found ${#FASTAS[@]} circular contig FASTA files"
for f in "${FASTAS[@]}"; do
    echo "  $f"
done

if [[ ${#FASTAS[@]} -eq 0 ]]; then
    echo "[ERROR] No FASTA files found in circular_contigs directories." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Run MLST (efaecium scheme)
# ---------------------------------------------------------------------------
echo "[INFO] Running MLST with scheme 'efaecium' on ${#FASTAS[@]} contigs..."

mlst \
    --scheme efaecium \
    --threads 4 \
    --nopath \
    --json "${OUTDIR}/circular_contigs_mlst.json" \
    "${FASTAS[@]}" \
    > "${OUTDIR}/circular_contigs_mlst.tsv"

STATUS=$?
if [[ ${STATUS} -ne 0 ]]; then
    echo "[ERROR] MLST exited with code ${STATUS}" >&2
    exit ${STATUS}
fi

echo "[INFO] MLST complete. Results written to:"
echo "  ${OUTDIR}/circular_contigs_mlst.tsv"
echo "  ${OUTDIR}/circular_contigs_mlst.json"
echo ""
echo "[INFO] TSV contents:"
cat "${OUTDIR}/circular_contigs_mlst.tsv"
