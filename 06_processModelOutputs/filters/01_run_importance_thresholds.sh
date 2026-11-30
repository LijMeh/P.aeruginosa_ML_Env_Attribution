#!/bin/bash
# ============================================================================
# Run the SHAP Processing at Two Importance Thresholds for Both Clades
# ============================================================================
# Runs 03_processShapBestModel.R for Clade A and Clade B at two importance thresholds (IMPORTANCE_T = 0, i.e. no
# threshold, and 0.001), four runs in parallel.
# Each run reads the inputs listed in the header of 03_processShapBestModel.R and writes
# Gene_Filter_Results/Clade<X>/importance_<T>/ under $ENV_ATTRIBUTION_DATA/00_data.
# Logs and run_status.txt (exit status and run time of each run) are written to Gene_Filter_Results/logs/.
# Next steps: 02_export.R (rds to csv), 03_check_gene_sets.py, 05_addGeneDataToSHAP.R (importance_0.001),
# 04_apply_study_confinement_filter.py.
#
# Requires: R with the packages loaded by 00_R_configs/00_setup.R.
# Usage (from the repository root):
#   ENV_ATTRIBUTION_DATA=/path/to/data_dir [THREADS=16] bash 06_processModelOutputs/filters/01_run_importance_thresholds.sh
# ============================================================================

# ============================================================================
# Set Paths and Threads
# ============================================================================
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"

THREADS=${THREADS:-16}
export R_DATATABLE_NUM_THREADS=$THREADS OMP_NUM_THREADS=$THREADS

LOGS="$DATA_ROOT/Gene_Filter_Results/logs"
mkdir -p "$LOGS"
rm -f "$LOGS/run_status.txt"

# ============================================================================
# Run the Four Clade / Threshold Combinations in Parallel
# ============================================================================

# Each run logs to its own file and appends its exit status and run time to run_status.txt
for c in A B; do
  for T in 0 0.001; do
    (
      s=$(date +%s)
      CLADE=$c IMPORTANCE_T=$T Rscript 06_processModelOutputs/03_processShapBestModel.R > "$LOGS/run_${c}_T${T}.log" 2>&1
      echo "run ${c}_T${T} exit $? after $(( $(date +%s) - s )) s" >> "$LOGS/run_status.txt"
    ) &
  done
done
wait
