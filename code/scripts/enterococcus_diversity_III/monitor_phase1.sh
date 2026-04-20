#!/usr/bin/env bash
# monitor_phase1.sh — Polls Phase I SLURM jobs every 60 seconds.
# Usage: bash code/scripts/enterococcus_diversity_III/monitor_phase1.sh

HPC="pardodc@islogin01.mskcc.org"
PROJ="/data1/xavierj/carlos/bsi_prediction"
PHASE1_IDS="19695988|19695989|19695990|19695991|19695992"
LOG="log/enterococcus_diversity_III/monitor_phase1.log"

mkdir -p log/enterococcus_diversity_III

while true; do
    TS=$(date '+%Y-%m-%d %H:%M:%S')
    echo "=== ${TS} ===" | tee -a "${LOG}"

    QUEUE=$(ssh -o ControlMaster=no -o ConnectTimeout=15 "${HPC}" \
        "squeue -u pardodc -h -o '%.9i %-18j %.2t %.8M' 2>/dev/null" 2>/dev/null)

    if [[ -z "${QUEUE}" ]]; then
        echo "  (queue empty or SSH timeout)" | tee -a "${LOG}"
    else
        echo "${QUEUE}" | tee -a "${LOG}"
    fi

    STILL_RUNNING=$(echo "${QUEUE}" | grep -cE "${PHASE1_IDS}" 2>/dev/null || echo "0")

    if [[ "${STILL_RUNNING}" -eq 0 ]]; then
        echo "" | tee -a "${LOG}"
        echo ">>> All Phase I jobs have left the queue." | tee -a "${LOG}"
        echo "" | tee -a "${LOG}"

        # Check error logs for failures
        echo "--- Error log scan ---" | tee -a "${LOG}"
        ERR=$(ssh -o ControlMaster=no "${HPC}" \
            "grep -rl 'ERROR\|FAILED\|Traceback\|command not found\|No such file' \
            ${PROJ}/log/enterococcus_diversity_III/*19695*.err 2>/dev/null | head" 2>/dev/null)
        if [[ -z "${ERR}" ]]; then
            echo "No obvious errors in .err logs." | tee -a "${LOG}"
        else
            echo "ERRORS found in:" | tee -a "${LOG}"
            echo "${ERR}" | tee -a "${LOG}"
        fi

        # Check key output files
        echo "" | tee -a "${LOG}"
        echo "--- Output check ---" | tee -a "${LOG}"
        ssh -o ControlMaster=no "${HPC}" "
            echo 'VAMB bins:'; find ${PROJ}/analyses/enterococcus_diversity_III/binning/vamb -name '*.fna' 2>/dev/null | wc -l | xargs echo '  .fna files:';
            echo 'CheckM2:';   ls ${PROJ}/analyses/enterococcus_diversity_III/binning/checkm2 2>/dev/null || echo '  (dir missing)';
            echo 'GTDB-Tk:';   ls ${PROJ}/analyses/enterococcus_diversity_III/binning/gtdb 2>/dev/null || echo '  (dir missing)';
            echo 'Storage:';   df -h /data1/xavierj | tail -1
        " 2>/dev/null | tee -a "${LOG}"
        break
    fi

    # Wait 60 s
    echo "  (next check in 60s)" | tee -a "${LOG}"
    sleep 60
done

echo "" | tee -a "${LOG}"
echo "Monitoring complete — see ${LOG}" | tee -a "${LOG}"
