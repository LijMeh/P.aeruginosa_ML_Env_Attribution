#!/bin/bash
# ============================================================================
# Run the Study-Held-Out Tests
# ============================================================================
# Runs the study-held-out tests on the final gene sets for Clade A and Clade B, in this order:
#   1. run_folds.sh   study folds with matched random-genome folds (01_study_folds.py)
#   2. run_clone.sh   clone-matched baseline folds (05_clone_matched_folds.py); it reads the folds and
#                     predictions written by step 1, so the two steps run one after the other
# Inputs:  Final_Genes/Clade<X>/, Final_Classifier/Clade<X>/final_model_training_record.json, Model_Input/
#          (see the headers of the scripts)
# Outputs: Study_Tests/Clade{A,B}/ (study folds, clone_matched/); marker files in Study_Tests/
#          (FOLDS_DONE, CLONE_DONE, STUDY_TESTS_DONE)
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   bash 12_studyTestsAndTransfer/studyHeldOut/run_all_studyHeldOut.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
ST="$DATA_ROOT/Study_Tests"
S=12_studyTestsAndTransfer/studyHeldOut

# ============================================================================
# Run the Tests
# ============================================================================

mkdir -p "$ST"
rm -f "$ST/FOLDS_DONE" "$ST/CLONE_DONE" "$ST/STUDY_TESTS_DONE"
bash $S/run_folds.sh && bash $S/run_clone.sh && echo all_done > "$ST/STUDY_TESTS_DONE"
