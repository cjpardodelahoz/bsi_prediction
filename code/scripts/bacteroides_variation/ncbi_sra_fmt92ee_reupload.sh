#!/bin/bash
#SBATCH --job-name=ncbi_sra_fmt92ee_reupload
#SBATCH --mem=32G
#SBATCH -c 4
#SBATCH --time=24:00:00
#SBATCH --error=log/bacteroides_variation/ncbi_sra_fmt92ee_reupload_%j.err
#SBATCH --output=log/bacteroides_variation/ncbi_sra_fmt92ee_reupload_%j.out
#SBATCH --partition=cpu

# Re-upload of FMT_92EE R1+R2 — previous upload was silently truncated.
# Source gz files pass gzip -t; issue was in sftp transfer.

# --- Variables ---
R1_GZ=/data1/collab004/isabl/data_lake/analyses/40/40/14040/hostdepleted/08166_FMT_92EE_HMYGCBBXX_R1.fastq.gz
R2_GZ=/data1/collab004/isabl/data_lake/analyses/40/40/14040/hostdepleted/08166_FMT_92EE_HMYGCBBXX_R2.fastq.gz
LABEL=08166_FMT_92EE_HMYGCBBXX
CREDS=misc_files/bacteroides_variation/ncbi_ftp_creds.sh
TMP_DIR=/data1/xavierj/carlos/bsi_prediction/tmp/sra_fmt92ee_reupload

# --- Load credentials ---
source "$CREDS"

mkdir -p "$TMP_DIR"
R1_OUT="$TMP_DIR/${LABEL}_R1.fastq"
R2_OUT="$TMP_DIR/${LABEL}_R2.fastq"

# --- Step 1: Decompress R1 and R2 in parallel ---
echo "[$(date)] Decompressing..."
gunzip -c "$R1_GZ" > "$R1_OUT" &
PID_R1=$!
gunzip -c "$R2_GZ" > "$R2_OUT" &
PID_R2=$!
wait $PID_R1 $PID_R2
echo "[$(date)] Decompression done"

# Sanity check: last line counts divisible by 4
N1=$(wc -l < "$R1_OUT")
N2=$(wc -l < "$R2_OUT")
echo "R1 lines: $N1  (mod4=$((N1 % 4)))"
echo "R2 lines: $N2  (mod4=$((N2 % 4)))"
if [[ $((N1 % 4)) -ne 0 || $((N2 % 4)) -ne 0 ]]; then
    echo "ERROR: decompressed file line count not divisible by 4" >&2
    exit 1
fi

# --- Step 2: Upload via sftp ---
echo "[$(date)] Uploading to NCBI FTP..."
export SSHPASS="$FTP_PASS"
{
    echo "cd ${FTP_UPLOAD_DIR}/second_sub"
    echo "put $R1_OUT"
    echo "put $R2_OUT"
    echo "bye"
} | sshpass -e sftp \
    -o StrictHostKeyChecking=no \
    -o PubkeyAuthentication=no \
    -o PreferredAuthentications=keyboard-interactive,password \
    -o UserKnownHostsFile=/dev/null \
    -o ServerAliveInterval=60 \
    "${FTP_USER}@${FTP_HOST}"
SFTP_EXIT=$?
unset SSHPASS

echo "[$(date)] sftp exit: $SFTP_EXIT"

# --- Step 3: Cleanup ---
rm -rf "$TMP_DIR"
echo "[$(date)] Done. Cleaned up $TMP_DIR"

[[ $SFTP_EXIT -ne 0 ]] && exit 1 || exit 0
