#!/bin/bash
#SBATCH --job-name=ncbi_sra_reupload_5
#SBATCH --array=1-5
#SBATCH --mem=32G
#SBATCH -c 8
#SBATCH --time=168:00:00
#SBATCH --error=log/bacteroides_variation/ncbi_sra_reupload_5_%A_%a.err
#SBATCH --output=log/bacteroides_variation/ncbi_sra_reupload_5_%A_%a.out
#SBATCH --partition=cpu

# Re-upload of the 5 samples that NCBI rejected with "ended early" errors.
# Original task -> sample mapping (from ncbi_sra_upload_2_13669135_*.out):
#   task 11 -> 1546E  (11862_1546E_H3JNCDSX2)
#   task 12 -> 195E   (09050_195E_HGN33DMXX)
#   task 13 -> 492E   (09050_492E_HGN33DMXX)
#   task 14 -> 668NN  (09102_668NN-2_HY2TCBBXX)
#   task 18 -> FMT_92EE (08166_FMT_92EE_HMYGCBBXX)

# --- Variable definitions ---
CREDS="misc_files/bacteroides_variation/ncbi_ftp_creds_2.sh"
TMP_BASE="/data1/xavierj/carlos/bsi_prediction/tmp/sra_reupload_5"
NCPUS=8

# Ordered list of R1 paths for the 5 samples (one per array task)
R1_PATHS=(
    /data1/collab004/isabl/data_lake/analyses/43/01/14301/hostdepleted/11862_1546E_H3JNCDSX2_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/82/13482/hostdepleted/09050_195E_HGN33DMXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/86/13486/hostdepleted/09050_492E_HGN33DMXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/36/69/13669/hostdepleted/09102_668NN-2_HY2TCBBXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/40/40/14040/hostdepleted/08166_FMT_92EE_HMYGCBBXX_R1.fastq.gz
)

# --- Load credentials ---
if [[ ! -f "$CREDS" ]]; then
    echo "ERROR: credentials file not found: $CREDS"
    exit 1
fi
source "$CREDS"

# --- Select this task's R1/R2 ---
R1_GZ="${R1_PATHS[$((SLURM_ARRAY_TASK_ID - 1))]}"
R2_GZ="${R1_GZ/_R1.fastq.gz/_R2.fastq.gz}"
LABEL=$(basename "$R1_GZ" _R1.fastq.gz)

echo "Array task ${SLURM_ARRAY_TASK_ID}: ${LABEL}"

if [[ ! -f "$R1_GZ" ]]; then echo "ERROR: R1 not found: $R1_GZ"; exit 1; fi
if [[ ! -f "$R2_GZ" ]]; then echo "ERROR: R2 not found: $R2_GZ"; exit 1; fi

# --- Decompress R1 and R2 in parallel ---
TMP_DIR="$TMP_BASE/${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMP_DIR"

R1_OUT="$TMP_DIR/${LABEL}_R1.fastq"
R2_OUT="$TMP_DIR/${LABEL}_R2.fastq"

gunzip -c "$R1_GZ" > "$R1_OUT" &
PID_R1=$!
gunzip -c "$R2_GZ" > "$R2_OUT" &
PID_R2=$!
wait $PID_R1 $PID_R2
echo "Decompression done"

# --- Upload via stdin-piped sftp ---
export SSHPASS="$FTP_PASS"
{
    echo "cd ${FTP_UPLOAD_DIR}/${FTP_SUBFOLDER}"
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

echo "sftp exit: $SFTP_EXIT"
if [[ $SFTP_EXIT -ne 0 ]]; then
    echo "ERROR: sftp upload failed (exit $SFTP_EXIT) -- decompressed files left in $TMP_DIR"
    exit $SFTP_EXIT
fi

# --- Cleanup ---
rm -rf "$TMP_DIR"
echo "Done. Cleaned up $TMP_DIR"
