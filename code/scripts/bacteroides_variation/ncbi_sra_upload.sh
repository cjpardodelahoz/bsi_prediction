#!/bin/bash
#SBATCH --job-name=ncbi_sra_upload
#SBATCH --array=1-44%10
#SBATCH --mem=32G
#SBATCH -c 8
#SBATCH --time=168:00:00
#SBATCH --error=log/bacteroides_variation/ncbi_sra_upload_%A_%a.err
#SBATCH --output=log/bacteroides_variation/ncbi_sra_upload_%A_%a.out
#SBATCH --partition=cpu

# --- Variable definitions ---
CREDS="misc_files/bacteroides_variation/ncbi_ftp_creds.sh"
PATHS_FILE="misc_files/bacteroides_variation/sra_r1_paths.txt"
TMP_BASE="/data1/xavierj/carlos/bsi_prediction/tmp/sra_upload"
BATCH_SIZE=20
NCPUS=8

# --- Load credentials ---
if [[ ! -f "$CREDS" ]]; then
    echo "ERROR: credentials file not found: $CREDS"
    echo "Copy ncbi_ftp_creds.sh.template to $CREDS and fill in the values."
    exit 1
fi
source "$CREDS"

# --- Step 1: Determine this task's batch range (0-based indices into paths file) ---
mapfile -t R1_PATHS < "$PATHS_FILE"
TOTAL=${#R1_PATHS[@]}

i=$(( (SLURM_ARRAY_TASK_ID - 1) * BATCH_SIZE ))
BATCH_END=$(( i + BATCH_SIZE - 1 ))
[[ $BATCH_END -ge $TOTAL ]] && BATCH_END=$(( TOTAL - 1 ))

echo "Array task ${SLURM_ARRAY_TASK_ID}: samples $(( i + 1 ))–$(( BATCH_END + 1 )) of $TOTAL"

# --- Step 2: Task-isolated tmp directory ---
TMP_DIR="$TMP_BASE/${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMP_DIR"

# --- Step 3: Decompress R1 and R2 in parallel (up to NCPUS*2 simultaneous gunzip jobs) ---
PIDS=()
for (( j=i; j<=BATCH_END; j++ )); do
    R1_GZ="${R1_PATHS[$j]}"
    R2_GZ="${R1_GZ/_R1.fastq.gz/_R2.fastq.gz}"
    R1_OUT="$TMP_DIR/$(basename "${R1_GZ%.gz}")"
    R2_OUT="$TMP_DIR/$(basename "${R2_GZ%.gz}")"

    gunzip -c "$R1_GZ" > "$R1_OUT" &
    PIDS+=($!)
    gunzip -c "$R2_GZ" > "$R2_OUT" &
    PIDS+=($!)

    while (( ${#PIDS[@]} >= NCPUS * 2 )); do
        wait "${PIDS[0]}"
        PIDS=("${PIDS[@]:1}")
    done
done
for pid in "${PIDS[@]}"; do wait "$pid"; done
echo "Decompression done"

# --- Step 4: Upload via stdin-piped sftp (avoids -b batchfile TTY conflict in SLURM) ---
export SSHPASS="$FTP_PASS"
{
    echo "cd ${FTP_UPLOAD_DIR}/${FTP_SUBFOLDER}"
    for f in "$TMP_DIR"/*.fastq; do echo "put $f"; done
    echo "bye"
} | sshpass -e sftp \
    -o StrictHostKeyChecking=no \
    -o PubkeyAuthentication=no \
    -o ServerAliveInterval=60 \
    "${FTP_USER}@${FTP_HOST}"
SFTP_EXIT=$?
unset SSHPASS

echo "sftp exit: $SFTP_EXIT"
if [[ $SFTP_EXIT -ne 0 ]]; then
    echo "ERROR: sftp upload failed (exit $SFTP_EXIT) — decompressed files left in $TMP_DIR"
    exit $SFTP_EXIT
fi

# --- Step 5: Cleanup ---
rm -rf "$TMP_DIR"
echo "Done. Cleaned up $TMP_DIR"

echo ""
echo "=== All $TOTAL samples uploaded successfully ==="
