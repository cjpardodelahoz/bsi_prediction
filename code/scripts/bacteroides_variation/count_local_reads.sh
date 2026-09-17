#!/bin/bash
#SBATCH --job-name=count_local_reads
#SBATCH --array=1-1218
#SBATCH --mem=4G
#SBATCH -c 1
#SBATCH --time=4:00:00
#SBATCH --error=log/bacteroides_variation/count_local_reads_%A_%a.err
#SBATCH --output=log/bacteroides_variation/count_local_reads_%A_%a.out
#SBATCH --partition=cpu

# count_local_reads.sh
# SLURM array job: counts the number of read pairs in each local R1 FASTQ
# listed in misc_files/bacteroides_variation/paths_for_local_count.tsv.
#
# Input:  paths_for_local_count.tsv  (columns: SampleID<TAB>Path)
# Output: misc_files/bacteroides_variation/local_spot_counts.tsv
#         Written atomically per task to avoid race conditions.
#
# Before submission, update --array=1-N where N = wc -l paths_for_local_count.tsv
# (excluding header line), then submit:
#   sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
#     /data1/xavierj/carlos/bsi_prediction/code/scripts/bacteroides_variation/count_local_reads.sh

source $(conda info --base)/etc/profile.d/conda.sh
conda activate python3

# --- Variables ---
PATHS_FILE="misc_files/bacteroides_variation/paths_for_local_count.tsv"
OUTPUT_FILE="misc_files/bacteroides_variation/local_spot_counts.tsv"

# --- Step 1: Read sample info for this task ---
# Skip header line (line 1), then pick the task's line
LINE=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n+1 { print }' "$PATHS_FILE")
SAMPLE_ID=$(echo "$LINE" | cut -f1)
R1_PATH=$(echo "$LINE" | cut -f2)

if [[ -z "$SAMPLE_ID" || -z "$R1_PATH" ]]; then
    echo "ERROR: empty sample at task $SLURM_ARRAY_TASK_ID" >&2
    exit 1
fi

echo "Task $SLURM_ARRAY_TASK_ID: $SAMPLE_ID  $R1_PATH"

# --- Step 2: Count reads ---
if [[ ! -f "$R1_PATH" ]]; then
    echo "ERROR: file not found: $R1_PATH" >&2
    exit 1
fi

LINE_COUNT=$(zcat "$R1_PATH" | wc -l)
SPOTS=$(( LINE_COUNT / 4 ))
echo "  lines=$LINE_COUNT  spots=$SPOTS"

# --- Step 3: Append to output (flock prevents concurrent write collisions) ---
{
    flock 200
    # Write header only if file doesn't exist yet
    if [[ ! -f "$OUTPUT_FILE" ]]; then
        echo -e "SampleID\tlocal_spots" > "$OUTPUT_FILE"
    fi
    echo -e "${SAMPLE_ID}\t${SPOTS}" >> "$OUTPUT_FILE"
} 200>"${OUTPUT_FILE}.lock"
