#!/bin/bash
#SBATCH --job-name=check_ftp_sizes
#SBATCH --array=1-5
#SBATCH --mem=4G
#SBATCH -c 2
#SBATCH --time=4:00:00
#SBATCH --error=log/bacteroides_variation/check_ftp_sizes_%A_%a.err
#SBATCH --output=log/bacteroides_variation/check_ftp_sizes_%A_%a.out
#SBATCH --partition=cpu

# Compare uncompressed source byte counts against FTP file sizes from failed_reuploads/
# FTP sizes (from ls -la, Jun 9 2026):
#   11862_1546E_H3JNCDSX2_R1.fastq  9753055268
#   11862_1546E_H3JNCDSX2_R2.fastq  9752997836
#   09050_195E_HGN33DMXX_R1.fastq   12807174017
#   09050_195E_HGN33DMXX_R2.fastq   12806879507
#   09050_492E_HGN33DMXX_R1.fastq   11569336457
#   09050_492E_HGN33DMXX_R2.fastq   11569087641
#   09102_668NN-2_HY2TCBBXX_R1.fastq 8469417940
#   09102_668NN-2_HY2TCBBXX_R2.fastq 8454376234
#   08166_FMT_92EE_HMYGCBBXX_R1.fastq 2751925685
#   08166_FMT_92EE_HMYGCBBXX_R2.fastq 2751785755

R1_PATHS=(
    /data1/collab004/isabl/data_lake/analyses/43/01/14301/hostdepleted/11862_1546E_H3JNCDSX2_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/82/13482/hostdepleted/09050_195E_HGN33DMXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/86/13486/hostdepleted/09050_492E_HGN33DMXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/36/69/13669/hostdepleted/09102_668NN-2_HY2TCBBXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/40/40/14040/hostdepleted/08166_FMT_92EE_HMYGCBBXX_R1.fastq.gz
)

FTP_R1_SIZES=(9753055268 12807174017 11569336457 8469417940 2751925685)
FTP_R2_SIZES=(9752997836 12806879507 11569087641 8454376234 2751785755)

R1_GZ="${R1_PATHS[$((SLURM_ARRAY_TASK_ID - 1))]}"
R2_GZ="${R1_GZ/_R1.fastq.gz/_R2.fastq.gz}"
LABEL=$(basename "$R1_GZ" _R1.fastq.gz)
FTP_R1="${FTP_R1_SIZES[$((SLURM_ARRAY_TASK_ID - 1))]}"
FTP_R2="${FTP_R2_SIZES[$((SLURM_ARRAY_TASK_ID - 1))]}"

echo "=== Task ${SLURM_ARRAY_TASK_ID}: ${LABEL} ==="

# Compute byte counts in parallel (write to temp files; $() in background subshell
# does not propagate back to parent shell)
TMP_R1=$(mktemp)
TMP_R2=$(mktemp)
zcat "$R1_GZ" | wc -c > "$TMP_R1" &
PID_R1=$!
zcat "$R2_GZ" | wc -c > "$TMP_R2" &
PID_R2=$!
wait $PID_R1 $PID_R2
SRC_R1=$(cat "$TMP_R1"); rm -f "$TMP_R1"
SRC_R2=$(cat "$TMP_R2"); rm -f "$TMP_R2"

printf "%-10s  %-15s  %-15s  %s\n" "FILE" "SOURCE_BYTES" "FTP_BYTES" "MATCH"
printf "%-10s  %-15s  %-15s  %s\n" "R1" "$SRC_R1" "$FTP_R1" "$([[ $SRC_R1 -eq $FTP_R1 ]] && echo YES || echo NO)"
printf "%-10s  %-15s  %-15s  %s\n" "R2" "$SRC_R2" "$FTP_R2" "$([[ $SRC_R2 -eq $FTP_R2 ]] && echo YES || echo NO)"
