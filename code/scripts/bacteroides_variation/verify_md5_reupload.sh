#!/bin/bash
#SBATCH --job-name=verify_md5_reupload
#SBATCH --array=1-5
#SBATCH --mem=4G
#SBATCH -c 2
#SBATCH --time=8:00:00
#SBATCH --error=log/bacteroides_variation/verify_md5_reupload_%A_%a.err
#SBATCH --output=log/bacteroides_variation/verify_md5_reupload_%A_%a.out
#SBATCH --partition=cpu

# Verify MD5 checksums of the decompressed source files for the 5 re-uploaded samples.
# The upload script decompresses .fastq.gz -> .fastq before sftp, so:
#   gunzip -c source_R1.fastq.gz | md5sum  ==  MD5 of what NCBI received
# No temp disk used — streamed directly to md5sum.

# R1 paths (same order as ncbi_sra_reupload_5.sh task IDs)
R1_PATHS=(
    /data1/collab004/isabl/data_lake/analyses/43/01/14301/hostdepleted/11862_1546E_H3JNCDSX2_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/82/13482/hostdepleted/09050_195E_HGN33DMXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/86/13486/hostdepleted/09050_492E_HGN33DMXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/36/69/13669/hostdepleted/09102_668NN-2_HY2TCBBXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/40/40/14040/hostdepleted/08166_FMT_92EE_HMYGCBBXX_R1.fastq.gz
)

R1_GZ="${R1_PATHS[$((SLURM_ARRAY_TASK_ID - 1))]}"
R2_GZ="${R1_GZ/_R1.fastq.gz/_R2.fastq.gz}"
LABEL=$(basename "$R1_GZ" _R1.fastq.gz)

echo "=== Task ${SLURM_ARRAY_TASK_ID}: ${LABEL} ==="

if [[ ! -f "$R1_GZ" ]]; then echo "ERROR: R1 not found: $R1_GZ"; exit 1; fi
if [[ ! -f "$R2_GZ" ]]; then echo "ERROR: R2 not found: $R2_GZ"; exit 1; fi

# Compute MD5 for R1 and R2 in parallel (streaming, no temp files)
MD5_R1_FILE=$(mktemp)
MD5_R2_FILE=$(mktemp)

gunzip -c "$R1_GZ" | md5sum > "$MD5_R1_FILE" &
PID_R1=$!
gunzip -c "$R2_GZ" | md5sum > "$MD5_R2_FILE" &
PID_R2=$!
wait $PID_R1 $PID_R2

MD5_R1=$(awk '{print $1}' "$MD5_R1_FILE")
MD5_R2=$(awk '{print $1}' "$MD5_R2_FILE")
rm -f "$MD5_R1_FILE" "$MD5_R2_FILE"

printf "%-50s  %s\n" "${LABEL}_R1.fastq" "$MD5_R1"
printf "%-50s  %s\n" "${LABEL}_R2.fastq" "$MD5_R2"
