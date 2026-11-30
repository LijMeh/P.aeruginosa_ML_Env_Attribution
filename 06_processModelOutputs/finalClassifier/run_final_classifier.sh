#!/bin/bash
# ============================================================================
# Fit and Evaluate the Final Classifier of One Clade
# ============================================================================
# Fits and evaluates the final classifier of one clade on the final gene set (output of
# filters/04_apply_study_confinement_filter.py).
# Settings: default XGBoost parameters (--trials 1 runs only the first, untuned Optuna trial, which uses the default
# parameters), balanced sample weights, accuracy objective, fixed 100 boosting rounds, no Monitor set (Train and Monitor
# genomes together train the model), seed 42. The Test genomes are evaluated once, after fitting.
#
# Inputs ($ENV_ATTRIBUTION_DATA/00_data/):
#   Final_Genes/Clade<X>/shap_genes_of_interest_blocked_model.csv   final gene list (column gene)
#   Model_Input/Clade<X>/testTrainMetadata.csv                      Genome, Niche, Genomovar_Cluster, Test_Train
#   Clade A: Model_Input/full_labelled.parquet + full_labelled_ids.csv;  Clade B: Model_Input/CladeB/matrix.parquet + ids.csv
# Outputs in Final_Classifier/Clade<X>/:
#   final_model.ubj, final_model_training_record.json, final_model_test_metrics.csv, final_model_fpr.csv,
#   final_model_tpr.csv, final_model_raw_probs.csv, commands.txt, run_fit.log, run_evaluate.log,
#   and a CHAIN_DONE (or FAILED) marker file.
#
# Requires: Python with xgboost, optuna, scikit-learn, pandas, pyarrow.
# Usage (from the repository root):
#   ENV_ATTRIBUTION_DATA=/path/to/data_dir [THREADS=30] bash 06_processModelOutputs/finalClassifier/run_final_classifier.sh A|B
# ============================================================================

# ============================================================================
# Set Paths and Parameters
# ============================================================================
CLADE=${1:?Usage: run_final_classifier.sh A|B}
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
THREADS=${THREADS:-30}

F=06_processModelOutputs/finalClassifier/final_classifier_fit_evaluate.py
G=$DATA_ROOT/Final_Genes/Clade$CLADE/shap_genes_of_interest_blocked_model.csv

# Clade A and Clade B keep their feature matrix and genome IDs in different files
if [ "$CLADE" = "A" ]; then
  IN="--meta $DATA_ROOT/Model_Input/CladeA/testTrainMetadata.csv --genes $G --matrix $DATA_ROOT/Model_Input/full_labelled.parquet --ids $DATA_ROOT/Model_Input/full_labelled_ids.csv"
else
  D=$DATA_ROOT/Model_Input/CladeB
  IN="--meta $D/testTrainMetadata.csv --genes $G --matrix $D/matrix.parquet --ids $D/ids.csv"
fi

OUT=$DATA_ROOT/Final_Classifier/Clade$CLADE
mkdir -p "$OUT"
ARGS="$IN --out $OUT --threads $THREADS --rounds 100 --trials 1 --no-monitor --objective accuracy --class-weights"

# ============================================================================
# Fit and Evaluate
# ============================================================================

# Record the two commands, then run fit followed by evaluate; a marker file shows whether the chain finished
echo "python -W ignore $F fit $ARGS ; python -W ignore $F evaluate $ARGS" > "$OUT/commands.txt"
python -W ignore $F fit $ARGS > "$OUT/run_fit.log" 2>&1 || { echo failed > "$OUT/FAILED"; exit 1; }
python -W ignore $F evaluate $ARGS > "$OUT/run_evaluate.log" 2>&1 && echo done > "$OUT/CHAIN_DONE" || echo failed > "$OUT/FAILED"
