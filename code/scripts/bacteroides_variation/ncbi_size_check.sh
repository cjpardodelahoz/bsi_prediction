#!/bin/bash
#SBATCH --job-name=ncbi_size_check
#SBATCH --array=1-44%20
#SBATCH --mem=4G
#SBATCH -c 4
#SBATCH --time=24:00:00
#SBATCH --error=log/bacteroides_variation/ncbi_size_check_%A_%a.err
#SBATCH --output=log/bacteroides_variation/ncbi_size_check_%A_%a.out
#SBATCH --partition=cpu

# --- Variable definitions ---
PATHS_FILE="misc_files/bacteroides_variation/sra_r1_paths.txt"
SIZES_FILE="misc_files/bacteroides_variation/ncbi_uploaded_sizes.txt"
BATCH_SIZE=20
NCPUS=4

mapfile -t R1_PATHS < "$PATHS_FILE"
TOTAL=${#R1_PATHS[@]}

i=$(( (SLURM_ARRAY_TASK_ID - 1) * BATCH_SIZE ))
BATCH_END=$(( i + BATCH_SIZE - 1 ))
[[ $BATCH_END -ge $TOTAL ]] && BATCH_END=$(( TOTAL - 1 ))

echo "Array task ${SLURM_ARRAY_TASK_ID}: samples $(( i + 1 ))–$(( BATCH_END + 1 )) of $TOTAL"

PASS=0
FAIL=0
PIDS=()

check_file() {
    local gz_path="$1"
    local expected_name="$2"

    # Get expected size from NCBI listing
    local expected_size
    expected_size=$(awk -v f="$expected_name" '$1==f {print $2}' "$SIZES_FILE")

    if [[ -z "$expected_size" ]]; then
        echo "MISSING_FROM_NCBI: $expected_name"
        return 2
    fi

    # Compute actual uncompressed size
    local actual_size
    actual_size=$(gunzip -c "$gz_path" | wc -c)

    if [[ "$actual_size" -eq "$expected_size" ]]; then
        echo "OK: $expected_name ($actual_size bytes)"
        return 0
    else
        echo "SIZE_MISMATCH: $expected_name — expected $expected_size, got $actual_size"
        return 1
    fi
}

# Run checks in parallel (up to NCPUS at a time), capturing results
RESULT_DIR=$(mktemp -d /tmp/size_check_XXXXXX)

for (( j=i; j<=BATCH_END; j++ )); do
    R1_GZ="${R1_PATHS[$j]}"
    R2_GZ="${R1_GZ/_R1.fastq.gz/_R2.fastq.gz}"
    R1_NAME="$(basename "${R1_GZ%.gz}")"
    R2_NAME="$(basename "${R2_GZ%.gz}")"

    (
        r1_result=$(check_file "$R1_GZ" "$R1_NAME" 2>&1)
        r1_exit=$?
        echo "$r1_result"
        echo "$r1_exit" > "${RESULT_DIR}/${j}_r1.exit"

        r2_result=$(check_file "$R2_GZ" "$R2_NAME" 2>&1)
        r2_exit=$?
        echo "$r2_result"
        echo "$r2_exit" > "${RESULT_DIR}/${j}_r2.exit"
    ) &
    PIDS+=($!)

    while (( ${#PIDS[@]} >= NCPUS )); do
        wait "${PIDS[0]}"
        PIDS=("${PIDS[@]:1}")
    done
done
for pid in "${PIDS[@]}"; do wait "$pid"; done

# Tally results
for f in "${RESULT_DIR}"/*.exit; do
    code=$(cat "$f")
    if [[ "$code" -eq 0 ]]; then
        PASS=$(( PASS + 1 ))
    else
        FAIL=$(( FAIL + 1 ))
    fi
done
rm -rf "$RESULT_DIR"

echo ""
echo "=== Task ${SLURM_ARRAY_TASK_ID} summary: $PASS PASS, $FAIL FAIL ==="
[[ $FAIL -gt 0 ]] && exit 1 || exit 0
