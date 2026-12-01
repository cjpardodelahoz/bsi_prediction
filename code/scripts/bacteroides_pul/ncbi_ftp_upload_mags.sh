#!/bin/bash
#SBATCH --array=2-26
#SBATCH --mem=1G
#SBATCH -c 1
#SBATCH --time=04:00:00
#SBATCH --error=log/bacteroides_pul/ncbi_ftp_mags_%A_%a.err
#SBATCH --output=log/bacteroides_pul/ncbi_ftp_mags_%A_%a.out
#SBATCH --partition=cpu

# --- Variables ---
BATCH_NUM=$(printf "%02d" "${SLURM_ARRAY_TASK_ID}")
BATCH_DIR=/data1/xavierj/carlos/bsi_prediction/document/manuscript/ncbi/mags/batches/batch_${BATCH_NUM}
FASTA_DIR=${BATCH_DIR}/fasta

FTP_HOST="sftp-private.ncbi.nlm.nih.gov"
FTP_USER="subftp"
export SSHPASS="B1ckyadixdaycsuD"
UPLOAD_DIR="uploads/cjpardodelahoz_gmail.com_1jNUQYBV"
REMOTE_BATCH="${UPLOAD_DIR}/batch_${BATCH_NUM}"

echo "[$(date)] Uploading batch_${BATCH_NUM} ($(ls ${FASTA_DIR}/*.fna | wc -l) files) to ${REMOTE_BATCH}"

# --- Step 1: Create remote subdirectory and upload fasta files ---
sshpass -e sftp \
    -o PreferredAuthentications=keyboard-interactive,password \
    -o StrictHostKeyChecking=no \
    "${FTP_USER}@${FTP_HOST}" <<SFTP_EOF
-mkdir ${UPLOAD_DIR}
-mkdir ${REMOTE_BATCH}
cd ${REMOTE_BATCH}
mput ${FASTA_DIR}/*.fna
SFTP_EOF

STATUS=$?
if [[ $STATUS -eq 0 ]]; then
    echo "[$(date)] batch_${BATCH_NUM}: upload complete"
else
    echo "[$(date)] batch_${BATCH_NUM}: sftp exited with status ${STATUS}" >&2
    exit 1
fi
