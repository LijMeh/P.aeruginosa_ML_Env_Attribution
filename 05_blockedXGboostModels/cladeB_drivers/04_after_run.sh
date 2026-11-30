#!/bin/bash
# ============================================================================
# Clade B blocked models: steps after the model run
# ============================================================================
# Waits until 02_run_all.py has finished, resumes once if models are missing,
# merges and checks the per-model results and computes per-class accuracy by round.
# No round is selected by this script.
#
# Requires: python and Rscript on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
#   PROCESSES, THREADS  parallel processes and threads per process for the
#                       resume step (defaults 10 and 15)
# Inputs:  00_data/Blocked_Models/CladeB/<round>/   (02_run_all.py)
# Outputs: 00_data/Blocked_Cross_Results/CladeB/ (after_run.log, checks_report.md,
#          checks_per_model.csv, cladeB_round_env_accuracy.csv)
# Run from the repository root:
#   bash 05_blockedXGboostModels/cladeB_drivers/04_after_run.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
OUT="$DATA_ROOT/Blocked_Models/CladeB"
RES="$DATA_ROOT/Blocked_Cross_Results/CladeB"
DRV=05_blockedXGboostModels/cladeB_drivers
PY=python
mkdir -p "$RES"
L="$RES/after_run.log"

# ============================================================================
# Wait for the Model Run
# ============================================================================

# Poll every minute until no 02_run_all.py process is left
while pgrep -f "cladeB_drivers/02_run_al[l].py" > /dev/null; do
  sleep 60
done
echo "$(date +%T) blocked-model run ended" >> $L

# ============================================================================
# Merge and Check the Results
# ============================================================================

$PY -W ignore $DRV/03_merge_and_checks.py >> $L 2>&1
rc=$?

# If the checks report problems, resume the missing models once and check again
if [ $rc -ne 0 ]; then
  echo "$(date +%T) checks reported problems; resuming missing models once (${PROCESSES:-10} processes x ${THREADS:-15} threads)" >> $L
  $PY -W ignore $DRV/02_run_all.py --processes "${PROCESSES:-10}" --threads "${THREADS:-15}" >> "$RES/run_all_resume.log" 2>&1
  $PY -W ignore $DRV/03_merge_and_checks.py >> $L 2>&1
  rc=$?
fi
echo "$(date +%T) checks exit code $rc" >> $L

# ============================================================================
# Per-Class Accuracy by Round
# ============================================================================

ROUNDS_DIR="$OUT" OUT_CSV="$RES/cladeB_round_env_accuracy.csv" Rscript 06_processModelOutputs/blockedAccuracy/07_evaluate_blocked_rounds.R > "$RES/accuracy_R.log" 2>&1
echo "$(date +%T) R accuracy exit code $?" >> $L
echo "$(date +%T) after-run steps finished (checks exit code $rc)" >> $L
