#!/bin/bash
# ============================================================================
# Stage the data-preparation outputs as inputs of Supplementary Figures S9A and S9B
# ============================================================================
# Copies the outputs of the data-preparation scripts 05 to 09 into the figure-input folder used by Supplementary
# Figures S9A and S9B.
# (The table for Supplementary Figure S3A is written directly to its figure-input folder by
# 04_performanceByEnvironment.py.)
#
# Sources (under 00_data/): Blocked_Cross_Results/CladeB_with_CladeA_genes/
# Destination: Figure_Processed_Data/Supplement/clade_B_with_clade_A_genes/
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Usage (from the repository root):
#   bash 15_supplementaryFigureData/10_stageSupplementFigureInputs.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
SRC="$DATA_ROOT/Blocked_Cross_Results/CladeB_with_CladeA_genes"
DST="$DATA_ROOT/Figure_Processed_Data/Supplement/clade_B_with_clade_A_genes"
missing=0

# ============================================================================
# Copy the Files
# ============================================================================

# copy <source> <destination>: copy one file if it exists, otherwise report it as missing
copy() {
  if [ -f "$1" ]; then
    mkdir -p "$(dirname "$2")"
    cp -f "$1" "$2"
  else
    echo "MISSING: $1"
    missing=1
  fi
}

copy "$SRC/per_genome_predictions_A674.csv"       "$DST/predictions_cladeA_genes.csv"
copy "$SRC/per_genome_predictions_B_allgenes.csv" "$DST/predictions_cladeB_all_genes.csv"
copy "$SRC/bootstrap_summary.csv"                 "$DST/overall_metrics_bootstrap.csv"

[ "$missing" -eq 0 ] && echo "Inputs staged in $DST" || { echo "Some inputs are missing (see above)."; exit 1; }
