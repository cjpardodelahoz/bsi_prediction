#!/usr/bin/env bash
LOGFILE="/tmp/assembly_monitor.log"
HPC="pardodc@islogin01.mskcc.org"
PROJ="/data1/xavierj/carlos/bsi_prediction"
CONV_JID=18822273
HFM_JID=18822274
MYL_JID=18822275
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOGFILE"; }
log "=== Monitor started. Jobs: conv=${CONV_JID} hfm=${HFM_JID} myl=${MYL_JID} ==="
while true; do
    log "--- Queue check ---"
    QUEUE=$(ssh "$HPC" "squeue -u pardodc" 2>&1)
    echo "$QUEUE" | tee -a "$LOGFILE"
    CONV_ACTIVE=$(echo "$QUEUE" | grep -c "${CONV_JID}" || true)
    HFM_ACTIVE=$(echo "$QUEUE" | grep -c "${HFM_JID}" || true)
    MYL_ACTIVE=$(echo "$QUEUE" | grep -c "${MYL_JID}" || true)
    ALL_GONE=$(( CONV_ACTIVE + HFM_ACTIVE + MYL_ACTIVE ))
    log "--- Conversion error logs ---"
    ssh "$HPC" "for f in ${PROJ}/log/enterococcus_diversity_III/bam_to_fastq_${CONV_JID}_*.err; do [ -s \"\$f\" ] && echo \"ERROR in \$f:\" && cat \"\$f\"; done" 2>&1 | tee -a "$LOGFILE"
    if [ "$CONV_ACTIVE" -eq 0 ]; then
        log "--- FASTQ integrity ---"
        ssh "$HPC" "for f in ${PROJ}/analyses/enterococcus_diversity_III/reads/*.fastq.gz; do [ -f \"\$f\" ] || continue; SIZE=\$(stat -c%s \"\$f\"); if [ \"\$SIZE\" -lt 1000000 ]; then echo \"WARNING: \$f (\$SIZE bytes)\"; else echo \"OK: \$f (\$SIZE bytes)\"; fi; done" 2>&1 | tee -a "$LOGFILE"
        log "--- hifiasm_meta error logs ---"
        ssh "$HPC" "for f in ${PROJ}/log/enterococcus_diversity_III/hifiasm_meta_assembly_${HFM_JID}_*.err; do [ -s \"\$f\" ] && echo \"ERROR in \$f:\" && tail -20 \"\$f\"; done" 2>&1 | tee -a "$LOGFILE"
        log "--- myloasm error logs ---"
        ssh "$HPC" "for f in ${PROJ}/log/enterococcus_diversity_III/myloasm_assembly_${MYL_JID}_*.err; do [ -s \"\$f\" ] && echo \"ERROR in \$f:\" && tail -20 \"\$f\"; done" 2>&1 | tee -a "$LOGFILE"
    fi
    if [ "$HFM_ACTIVE" -eq 0 ] && [ "$CONV_ACTIVE" -eq 0 ]; then
        log "--- hifiasm_meta assembly outputs ---"
        ssh "$HPC" "for d in ${PROJ}/analyses/enterococcus_diversity_III/assembly/hifiasm_meta/*/; do FASTA=\"\${d}asm.p_ctg.fasta\"; if [ -s \"\$FASTA\" ]; then N=\$(grep -c '^>' \"\$FASTA\"); echo \"OK: \$d => \$N contigs\"; elif [ -f \"\$FASTA\" ]; then echo \"WARNING: empty: \$FASTA\"; else echo \"MISSING: \$FASTA\"; fi; done" 2>&1 | tee -a "$LOGFILE"
    fi
    if [ "$MYL_ACTIVE" -eq 0 ] && [ "$CONV_ACTIVE" -eq 0 ]; then
        log "--- myloasm assembly outputs ---"
        ssh "$HPC" "for d in ${PROJ}/analyses/enterococcus_diversity_III/assembly/myloasm/*/; do echo \"Contents of \$d:\" && ls \"\$d\" 2>/dev/null | head -10; done" 2>&1 | tee -a "$LOGFILE"
    fi
    if [ "$ALL_GONE" -eq 0 ]; then
        log "=== All jobs done. Monitor exiting. ==="
        break
    fi
    log "--- Sleeping 60 min ---"
    sleep 3600
done
