#!/bin/bash
#SBATCH --mem=1G
#SBATCH -c 1
#SBATCH --time=00:20:00
#SBATCH --error=log/bacteroides_pul/ncbi_fix_headers_%j.err
#SBATCH --output=log/bacteroides_pul/ncbi_fix_headers_%j.out
#SBATCH --partition=cpu

set -euo pipefail

ROOT=/data1/xavierj/carlos/bsi_prediction/document/manuscript/ncbi/mags/batches
TEMP_FILE=
trap 'if [[ -n "$TEMP_FILE" ]]; then rm -f "$TEMP_FILE"; fi' EXIT

for BATCH in 22 23; do
    for FASTA in "$ROOT/batch_${BATCH}/fasta/"*.fna; do
        if ! awk '/^>/ {identifier=substr($1,2); if (length(identifier)>50) exit 1}' "$FASTA"; then
            TEMP_FILE=$(mktemp "${FASTA}.XXXXXX")
            awk '/^>/ {
                original=substr($1,2)
                identifier=original
                if (length(identifier)>50) sub(/_cov_.*/, "", identifier)
                if (identifier!=original) {
                    print FILENAME, original, "->", identifier > "/dev/stderr"
                    $0=">" identifier substr($0,length(original)+2)
                }
            } {print}' "$FASTA" > "$TEMP_FILE"
            awk '/^>/ {
                identifier=substr($1,2)
                if (!length(identifier) || length(identifier)>50 || identifier ~ /[^A-Za-z0-9_.:*#\/-]/ || seen[identifier]++) exit 1
            }' "$TEMP_FILE"
            cmp <(grep -v '^>' "$FASTA") <(grep -v '^>' "$TEMP_FILE")
            chmod --reference="$FASTA" "$TEMP_FILE"
            mv "$TEMP_FILE" "$FASTA"
            TEMP_FILE=
            printf 'FIXED %s\n' "$FASTA"
        fi
        awk '/^>/ {
            identifier=substr($1,2)
            if (!length(identifier) || length(identifier)>50 || identifier ~ /[^A-Za-z0-9_.:*#\/-]/ || seen[identifier]++) exit 1
        }' "$FASTA"
    done
    printf 'VALIDATED batch_%s\n' "$BATCH"
done