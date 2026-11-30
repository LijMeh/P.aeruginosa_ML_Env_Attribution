#!/bin/bash
# ============================================================================
# Clone-Matched Baseline Folds
# ============================================================================
# Runs the clone-matched baseline folds (05_clone_matched_folds.py), Clade A then Clade B; run after run_folds.sh (needs
# Study_Tests/Clade<X>/folds.csv and predictions.csv).
#
# Output: Study_Tests/Clade{A,B}/clone_matched/, run_clone_<clade>.log, marker file CLONE_DONE (or CLONE_FAILED_<clade>)
#   in Study_Tests/.
# Usage (from the repository root):
#   ENV_ATTRIBUTION_DATA=<dir containing 00_data> bash 12_studyTestsAndTransfer/studyHeldOut/run_clone.sh
# ============================================================================

# ============================================================================
# Set Paths and Parameters
# ============================================================================
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
ST="$DATA_ROOT/Study_Tests"
PY=python
S=12_studyTestsAndTransfer/studyHeldOut
rm -f "$ST/CLONE_DONE"

# ============================================================================
# Run Clade A, Then Clade B
# ============================================================================
for c in A B; do
  mkdir -p "$ST/Clade$c"
  $PY -W ignore $S/05_clone_matched_folds.py $c 10 10 5 > "$ST/Clade$c/run_clone.log" 2>&1 || {
    echo failed > "$ST/CLONE_FAILED_$c"
    exit 1
  }
done

echo done > "$ST/CLONE_DONE"
