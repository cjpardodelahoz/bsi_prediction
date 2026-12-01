#!/bin/bash
# Check R1 vs R2 read counts for the 5 second-submission samples that NCBI rejected

printf '%-12s  %12s  %12s  %s\n' SAMPLE R1_READS R2_READS STATUS

while IFS=$'\t' read -r sample r1; do
    r2="${r1/_R1./_R2.}"

    if [[ ! -f "$r1" ]]; then echo "$sample: R1 NOT FOUND at $r1"; continue; fi
    if [[ ! -f "$r2" ]]; then echo "$sample: R2 NOT FOUND at $r2"; continue; fi

    n1=$(zcat "$r1" | wc -l)
    n2=$(zcat "$r2" | wc -l)
    r1_reads=$((n1 / 4))
    r2_reads=$((n2 / 4))

    if [[ $n1 -eq $n2 && $((n1 % 4)) -eq 0 ]]; then
        status=OK
    elif [[ $n1 -ne $n2 ]]; then
        status=COUNT_MISMATCH
    else
        status=TRUNCATED
    fi

    printf '%-12s  %12d  %12d  %s\n' "$sample" "$r1_reads" "$r2_reads" "$status"
done <<'SAMPLES'
1546E	/data1/collab004/isabl/data_lake/analyses/43/01/14301/hostdepleted/11862_1546E_H3JNCDSX2_R1.fastq.gz
195E	/data1/collab004/isabl/data_lake/analyses/34/82/13482/hostdepleted/09050_195E_HGN33DMXX_R1.fastq.gz
668NN	/data1/collab004/isabl/data_lake/analyses/36/69/13669/hostdepleted/09102_668NN-2_HY2TCBBXY_R1.fastq.gz
FMT_92EE	/data1/collab004/isabl/data_lake/analyses/40/40/14040/hostdepleted/08166_FMT_92EE_HMYGCBBXX_R1.fastq.gz
492E	/data1/collab004/isabl/data_lake/analyses/34/86/13486/hostdepleted/09050_492E_HGN33DMXX_R1.fastq.gz
SAMPLES
