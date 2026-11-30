#!/bin/bash
# ============================================================================
# Collect the SHAP Files of the Final Round
# ============================================================================
# The gene-filtering steps read the per-genomovar, per-environment SHAP files of the final
# environment grouping (round 6, the nine-environment grouping) from one folder that contains
# only those files. This script links them into Blocked_Models/Clade<X>/SHAP_Values/.
#
# Argument: A or B (clade)
# Inputs:  00_data/Blocked_Models/Clade<X>/round6/shap_features_*.csv
#          (05_blockedXGboostModels/cladeA_drivers or cladeB_drivers)
# Outputs: 00_data/Blocked_Models/Clade<X>/SHAP_Values/shap_features_*.csv  (symbolic links)
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   bash 06_processModelOutputs/00_collectFinalRoundShap.sh A
#   bash 06_processModelOutputs/00_collectFinalRoundShap.sh B
# ============================================================================

set -euo pipefail

# ============================================================================
# Set Paths
# ============================================================================

CLADE="${1:?Usage: 00_collectFinalRoundShap.sh A|B}"
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
FINAL_ROUND="$DATA_ROOT/Blocked_Models/Clade$CLADE/round6"
SHAP_DIR="$DATA_ROOT/Blocked_Models/Clade$CLADE/SHAP_Values"

# ============================================================================
# Link the SHAP Files
# ============================================================================

mkdir -p "$SHAP_DIR"
n=0
for f in "$FINAL_ROUND"/shap_features_*.csv; do
    [ -e "$f" ] || { echo "No SHAP files found in $FINAL_ROUND" >&2; exit 1; }
    ln -sf "$f" "$SHAP_DIR/$(basename "$f")"
    n=$((n + 1))
done
echo "Clade $CLADE: linked $n SHAP files into $SHAP_DIR"
