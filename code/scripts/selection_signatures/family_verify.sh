#!/bin/bash
#SBATCH --job-name=family_verify
#SBATCH --output=analyses/selection_signatures/logs/family_verify_%j.out
#SBATCH --error=analyses/selection_signatures/logs/family_verify_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
ROOT=/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery
awk -F '\t' '
  FNR > 1 {
    for (i = 2; i <= NF; i++) {
      if ($i == 0) zero++
      pairs++
    }
  }
  END {printf "matrix_cells\t%d\nzero_overlap_cells\t%d\n", pairs, zero}
' "${ROOT}"/tasks/*/clust_*/overlap.tsv
