#!/bin/bash
# Check first read header from one representative file per unique flowcell
# Outputs: flowcell_id TAB instrument_id TAB first_header

declare -A FC_TO_PATH
FC_TO_PATH["H2JT2BBXY"]="/data1/collab004/isabl/data_lake/analyses/34/31/13431/hostdepleted/09169_1107E_H2JT2BBXY_R1.fastq.gz"
FC_TO_PATH["H3JNCDSX2"]="/data1/xavierj/carlos/bsi_prediction/$(grep H3JNCDSX2 /data1/xavierj/carlos/bsi_prediction/misc_files/bacteroides_variation/reupload_candidates.tsv | head -1 | cut -f2)"
FC_TO_PATH["H7LVCBBXY"]="/data1/collab004/isabl/data_lake/analyses/40/94/14094/hostdepleted/08463_1203L_HTYJ2BBXX_R1.fastq.gz"

for FC in H2JT2BBXY H3JNCDSX2 H7LVCBBXY HCLN7BBXY HGN33DMXX HLJCJBBXX HLJKNBBXX HMYGCBBXX HMYHMBBXX HTM55BBXX HTYJ2BBXX HTYWHBBXX HV22HBBXX HVHY7BBXX HVKLWBBXX HVYFLDSXY HW72NBBXX HW7LYBBXX HY2TCBBXX; do
  # Find any file with this flowcell in the candidates tsv
  PATH_FILE=$(awk -F'\t' -v fc="$FC" '$2 ~ fc {print $2; exit}' /data1/xavierj/carlos/bsi_prediction/misc_files/bacteroides_variation/reupload_candidates.tsv)
  if [[ -z "$PATH_FILE" ]]; then
    echo -e "$FC\tNOT_FOUND\t"
    continue
  fi
  if [[ ! -f "$PATH_FILE" ]]; then
    echo -e "$FC\tFILE_MISSING\t$PATH_FILE"
    continue
  fi
  HEADER=$(zcat "$PATH_FILE" 2>/dev/null | head -1)
  INSTRUMENT=$(echo "$HEADER" | cut -d: -f1 | sed 's/^@//')
  echo -e "$FC\t$INSTRUMENT\t$HEADER"
done
