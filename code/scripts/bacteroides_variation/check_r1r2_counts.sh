#!/bin/bash
#SBATCH --mem=8G
#SBATCH -c 10
#SBATCH --time=01:00:00
#SBATCH --error=log/bacteroides_variation/check_r1r2_counts_%j.err
#SBATCH --output=log/bacteroides_variation/check_r1r2_counts_%j.out
#SBATCH --partition=cpu

OUT=analyses/bacteroides_variation/sra_reupload_read_counts.txt

# All 5 failing samples (429E was reported by NCBI; only 492E is in the paths file —
# likely a digit transposition. FMT.0092EE = FMT_92EE in the filename.)
R1_PATHS=(
    /data1/collab004/isabl/data_lake/analyses/43/01/14301/hostdepleted/11862_1546E_H3JNCDSX2_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/82/13482/hostdepleted/09050_195E_HGN33DMXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/36/69/13669/hostdepleted/09102_668NN-2_HY2TCBBXY_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/40/40/14040/hostdepleted/08166_FMT_92EE_HMYGCBBXX_R1.fastq.gz
    /data1/collab004/isabl/data_lake/analyses/34/86/13486/hostdepleted/09050_492E_HGN33DMXX_R1.fastq.gz
)

# Count lines in all files in parallel
TMPDIR=$(mktemp -d)
for R1 in "${R1_PATHS[@]}"; do
    R2="${R1/_R1./_R2.}"
    BASE=$(basename "$R1" _R1.fastq.gz)
    zcat "$R1" | wc -l > "$TMPDIR/${BASE}.r1" &
    zcat "$R2" | wc -l > "$TMPDIR/${BASE}.r2" &
done
wait   # wait for all background jobs

# Report
printf '%-45s  %12s  %12s  %s\n' SAMPLE R1_READS R2_READS STATUS > "$OUT"
for R1 in "${R1_PATHS[@]}"; do
    BASE=$(basename "$R1" _R1.fastq.gz)
    N1=$(cat "$TMPDIR/${BASE}.r1")
    N2=$(cat "$TMPDIR/${BASE}.r2")
    R1R=$((N1 / 4))
    R2R=$((N2 / 4))
    if   [[ $N1 -eq $N2 && $((N1 % 4)) -eq 0 ]]; then STATUS=OK
    elif [[ $N1 -ne $N2 ]];                           then STATUS=COUNT_MISMATCH
    else                                                    STATUS=TRUNCATED
    fi
    printf '%-45s  %12d  %12d  %s\n' "$BASE" "$R1R" "$R2R" "$STATUS" >> "$OUT"
done

rm -rf "$TMPDIR"
cat "$OUT"
