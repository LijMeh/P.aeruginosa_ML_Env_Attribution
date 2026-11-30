#!/bin/bash
# ============================================================================
# Leave-One-Study-Out Folds with the Final Gene Sets Fixed
# ============================================================================
# Runs the leave-one-study-out folds with the final gene sets fixed, plus matched random-genome folds
# (01_study_folds.py), Clade A then Clade B; 10 workers x 10 threads. The Test set is not read.
#
# Output: Study_Tests/Clade{A,B}/ (folds.csv, predictions.csv), run_<clade>.log, marker file FOLDS_DONE in Study_Tests/.
# Usage (from the repository root):
#   ENV_ATTRIBUTION_DATA=<dir containing 00_data> bash 12_studyTestsAndTransfer/studyHeldOut/run_folds.sh
# ============================================================================

# ============================================================================
# Set Paths and Parameters
# ============================================================================
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
ST="$DATA_ROOT/Study_Tests"
PY=python
S=12_studyTestsAndTransfer/studyHeldOut

# ============================================================================
# Run Clade A, Then Clade B
# ============================================================================
# ok stays 1 only if both clades finish without error.
ok=1
for c in A B; do
  mkdir -p "$ST/Clade$c"
  $PY -W ignore $S/01_study_folds.py $c 20 10 10 5 > "$ST/Clade$c/run_folds.log" 2>&1 || ok=0
done

[ $ok = 1 ] && echo done > "$ST/FOLDS_DONE"
