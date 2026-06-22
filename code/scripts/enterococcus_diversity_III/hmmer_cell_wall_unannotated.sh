#!/bin/bash
#
# hmmer_cell_wall_unannotated.sh
# Phase IV Prong 4d Layer 3b — HMMER Pfam scan of proteins lacking eggNOG COG assignment
#
# After run_eggnog.sh completes, this script:
#   1. Collects proteins with no COG annotation from each genome's eggNOG output
#   2. Runs hmmscan against a curated set of cell wall-relevant Pfam profiles
#   3. Outputs hits for downstream merging (merge_cell_wall_hits.py)
#
# Pfam profiles are downloaded once by this script if not present.
#
# Depends on: run_eggnog.sh completed for all 14 genomes
#
# Usage:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/hmmer_cell_wall_unannotated.sh

#SBATCH --job-name=hmmer_cw
#SBATCH --array=1-14
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/enterococcus_diversity_III/hmmer_cw_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/hmmer_cw_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
source activate /data1/xavierj/carlos/conda_envs/eggnog

PROJDIR=/data1/xavierj/carlos/bsi_prediction
EGGNOG_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/eggnog"
HIFI_PROKKA="${PROJDIR}/analyses/enterococcus_diversity_III/prokka"
ISO_PROKKA="${PROJDIR}/analyses/enterococcus_diversity_III/prokka_isolates"
HMM_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/cell_wall_survey/pfam_profiles"
OUTDIR="${PROJDIR}/analyses/enterococcus_diversity_III/cell_wall_survey/hmmer_results"
mkdir -p "${HMM_DIR}" "${OUTDIR}"

# -----------------------------------------------------------------------
# 14-genome manifest (same order as run_eggnog.sh)
# -----------------------------------------------------------------------
TAGS=(
    "1044E__hifiasm_meta__s10_ctg000011c"
    "1044N__hifiasm_meta__s3_ctg000004c"
    "1179C__hifiasm_meta__s0_ctg000001c"
    "1179C__hifiasm_meta__s1_ctg000002c"
    "1179I__hifiasm_meta__s1_ctg000002c"
    "cp18" "cp19" "cp20" "cp21" "cp23"
    "cp30" "cp31" "cp32" "cp33"
)
LABELS=(
    "1044E_novelST" "1044N_ST789"
    "1179C_ST18" "1179C_ST736" "1179I_ST736"
    "cp18" "cp19" "cp20" "cp21" "cp23"
    "cp30" "cp31" "cp32" "cp33"
)

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
TAG="${TAGS[$IDX]}"
LABEL="${LABELS[$IDX]}"

# Resolve FAA path
if [[ $IDX -lt 5 ]]; then
    FAA="${HIFI_PROKKA}/${TAG}/${TAG}.faa"
else
    FAA="${ISO_PROKKA}/${TAG}/${TAG}.faa"
fi

EGGNOG_ANNOT="${EGGNOG_DIR}/${LABEL}/${LABEL}.emapper.annotations"
echo "[INFO] Task ${IDX+1}: ${LABEL}"
[[ -s "${FAA}" ]] || { echo "[ERROR] FAA not found: ${FAA}" >&2; exit 1; }
[[ -s "${EGGNOG_ANNOT}" ]] || { echo "[ERROR] eggNOG annotations not found: ${EGGNOG_ANNOT}" >&2; exit 1; }

# -----------------------------------------------------------------------
# Step 1: Download curated Pfam HMM profiles (task 1 only, others wait/skip)
# -----------------------------------------------------------------------
# Cell wall-relevant Pfam accessions:
PFAM_ACCESSIONS=(
    PF00905   # Transpeptidase (PBP domain)
    PF00912   # Transglycosylase SLT domain
    PF01471   # Putative peptidoglycan binding domain
    PF04748   # MurJ (undecaprenyl-phosphate flippase)
    PF00091   # Tubulin/FtsZ, GTPase domain
    PF01336   # OB-fold nucleic acid binding domain / FtsA
    PF00072   # Response regulator receiver domain
    PF00512   # His kinase A (phosphoacceptor) domain
    PF02518   # Histidine kinase-like ATPase, C-terminal domain
    PF01108   # Tissue factor
    PF01180   # Dihydroorotase / Carbamoyl-phosphate synthetase
    PF08242   # Methyltransferase domain (some murein modifying)
    PF00399   # PIR protein repeat / cell wall attachment
    PF01312   # Alanine racemase, C-terminal domain
    PF00842   # Alanine racemase, N-terminal domain
    PF07478   # MurB, C-terminal domain
    PF02875   # Mur ligase, C-terminal domain
    PF01026   # UDPMurNAc-L-Ala-adding enzyme
    PF01916   # MurD-like peptide ligase, N-terminal domain
    PF02875   # Mur ligase, central domain
    PF04101   # Lipopolysaccharide biosynthesis / teichoic acid
    PF08448   # DltB-like domain (D-alanylation of teichoic acid)
    PF02808   # MprF (lysylphosphatidylglycerol synthase)
)

HMM_DB="${HMM_DIR}/cell_wall_profiles.hmm"

if [[ ! -s "${HMM_DB}" ]] || [[ ! -s "${HMM_DB}.h3i" ]]; then
    echo "[INFO] Downloading Pfam profiles..."
    TMP_HMM=$(mktemp -d)
    trap "rm -rf ${TMP_HMM}" EXIT

    for ACC in "${PFAM_ACCESSIONS[@]}"; do
        OUT_FILE="${TMP_HMM}/${ACC}.hmm"
        if [[ ! -s "${OUT_FILE}" ]]; then
            curl -s "https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/${ACC}?annotation=hmm" \
                -o "${OUT_FILE}" || echo "[WARN] Failed to download ${ACC}"
        fi
    done

    # Concatenate all downloaded HMMs
    cat "${TMP_HMM}"/*.hmm > "${HMM_DB}"
    hmmpress "${HMM_DB}"
    echo "[INFO] Pfam profiles downloaded and pressed: $(grep -c '^NAME' ${HMM_DB}) profiles"
else
    echo "[INFO] Pfam HMM database already exists: ${HMM_DB}"
fi

# -----------------------------------------------------------------------
# Step 2: Collect unannotated proteins (no COG assignment from eggNOG)
# -----------------------------------------------------------------------
UNANNOTATED_FAA="${OUTDIR}/${LABEL}_unannotated.faa"

python3 - << PYEOF
import sys
from Bio import SeqIO

# Parse eggNOG annotations to find proteins WITH COG assignment
annotated = set()
with open("${EGGNOG_ANNOT}") as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        parts = line.strip().split('\t')
        if len(parts) < 7:
            continue
        query_id = parts[0]
        cog_cat  = parts[6]  # COG_category column
        if cog_cat and cog_cat != '-':
            annotated.add(query_id)

# Write unannotated proteins to FAA
faa_in  = "${FAA}"
faa_out = "${UNANNOTATED_FAA}"
n_total = 0
n_unann = 0
with open(faa_out, 'w') as fo:
    for rec in SeqIO.parse(faa_in, 'fasta'):
        n_total += 1
        pid = rec.id.split()[0]
        if pid not in annotated:
            SeqIO.write(rec, fo, 'fasta')
            n_unann += 1

print(f"[INFO] {n_total} total proteins, {n_unann} unannotated → {faa_out}")
PYEOF

N_UNANN=$(grep -c '^>' "${UNANNOTATED_FAA}" 2>/dev/null || echo 0)
echo "[INFO] Unannotated proteins for HMMER: ${N_UNANN}"

if [[ "${N_UNANN}" -eq 0 ]]; then
    echo "[INFO] All proteins annotated by eggNOG — no HMMER scan needed"
    echo "0 hits" > "${OUTDIR}/${LABEL}_hmmer.tsv"
    exit 0
fi

# -----------------------------------------------------------------------
# Step 3: Run hmmscan against curated cell wall profiles
# -----------------------------------------------------------------------
HMMER_OUT="${OUTDIR}/${LABEL}_hmmer.tsv"

hmmscan \
    --cpu 8 \
    --domtblout "${HMMER_OUT}" \
    -E 1e-5 \
    --domE 1e-5 \
    "${HMM_DB}" \
    "${UNANNOTATED_FAA}" \
    > /dev/null

N_HITS=$(grep -v '^#' "${HMMER_OUT}" | wc -l)
echo "[INFO] HMMER hits: ${N_HITS}"

# Show any significant hits
if [[ "${N_HITS}" -gt 0 ]]; then
    echo "[INFO] Top hits:"
    grep -v '^#' "${HMMER_OUT}" | awk '{print $1, $4, $7}' | sort -k3g | head -20
fi

echo "[DONE] ${LABEL}"
