#!/bin/bash
# ============================================================================
# Cross-Clade Tests on the Final Gene Sets and Final Classifiers
# ============================================================================
# (1) The final classifier of each clade is applied to the Test set of the other clade (01_cross_apply.py).
# (2) The final recipe is retrained on one clade's genomes with the OTHER clade's final gene set and evaluated once on
#     its own Test set (final_classifier_fit_evaluate.py fit / evaluate).
# Recipe (as for the final classifier): balanced class weights, accuracy objective, --trials 1 (the first,
# default-parameter trial only), fixed 100 rounds, no Monitor set, seed 42. The joint matrix full_labelled.parquet is
# used for both clades.
#
# Inputs (under 00_data/):
#   Final_Genes/Clade{A,B}/shap_genes_of_interest_blocked_model.csv
#   Final_Classifier/Clade{A,B}/
#   Model_Input/{full_labelled.parquet, full_labelled_ids.csv}
#   Model_Input/Clade{A,B}/testTrainMetadata.csv
# Output: Cross_Clade_Tests/{apply_modelA_on_TestB, apply_modelB_on_TestA, retrain_B_with_A_genes, retrain_A_with_B_genes}/
#   (logs, commands.txt, CHAIN_DONE) and marker file ALL_DONE.
# Environment variables: ENV_ATTRIBUTION_DATA (directory containing 00_data); THREADS = threads per retrain (default 30).
# Usage (from the repository root):
#   ENV_ATTRIBUTION_DATA=<dir containing 00_data> bash 12_studyTestsAndTransfer/crossClade/run_cross_tests.sh
# ============================================================================

# ============================================================================
# Set Paths and Parameters
# ============================================================================
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"

PY=python
F=06_processModelOutputs/finalClassifier/final_classifier_fit_evaluate.py
Q=$DATA_ROOT/Model_Input
R=$DATA_ROOT/Cross_Clade_Tests
THREADS=${THREADS:-30}
mkdir -p "$R"

MA=$Q/CladeA/testTrainMetadata.csv
MB=$Q/CladeB/testTrainMetadata.csv

# ============================================================================
# Apply Each Final Classifier to the Other Clade's Test Set
# ============================================================================
$PY -W ignore 12_studyTestsAndTransfer/crossClade/01_cross_apply.py A "$R/apply_modelA_on_TestB" > "$R/apply_modelA_on_TestB.log" 2>&1 || exit 1
$PY -W ignore 12_studyTestsAndTransfer/crossClade/01_cross_apply.py B "$R/apply_modelB_on_TestA" > "$R/apply_modelB_on_TestA.log" 2>&1 || exit 1

# ============================================================================
# Retrain with the Other Clade's Final Gene Set (Both Retrains in Parallel)
# ============================================================================
# retrain <name> <meta> <genes>: fit, then evaluate once on the Test set; CHAIN_DONE marks success.
retrain() {
  OUT=$R/$1
  mkdir -p "$OUT"
  ARGS="--meta $2 --genes $3 --matrix $Q/full_labelled.parquet --ids $Q/full_labelled_ids.csv --out $OUT --threads $THREADS --rounds 100 --trials 1 --no-monitor --objective accuracy --class-weights"
  echo "$PY -W ignore $F fit $ARGS ; $PY -W ignore $F evaluate $ARGS" > "$OUT/commands.txt"
  $PY -W ignore $F fit $ARGS > "$OUT/run_fit.log" 2>&1 &&
    $PY -W ignore $F evaluate $ARGS > "$OUT/run_evaluate.log" 2>&1 &&
    echo done > "$OUT/CHAIN_DONE"
}

retrain retrain_B_with_A_genes "$MB" "$DATA_ROOT/Final_Genes/CladeA/shap_genes_of_interest_blocked_model.csv" &
retrain retrain_A_with_B_genes "$MA" "$DATA_ROOT/Final_Genes/CladeB/shap_genes_of_interest_blocked_model.csv" &
wait

echo ALL_DONE > "$R/ALL_DONE"
