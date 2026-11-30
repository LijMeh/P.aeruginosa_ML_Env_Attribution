#!/bin/bash
# ============================================================================
# Random-Gene-Set Baseline for the Cross-Clade Retrain
# ============================================================================
# 3 random gene sets per clade (02_random_gene_sets.py; N = size of the other clade's final list), same recipe as
# run_cross_tests.sh; all 6 runs in parallel.
#
# Inputs (under 00_data/):
#   Cross_Clade_Tests/random_sets/random_<X>_n<N>_draw<k>.csv
#   Model_Input/ (matrix, ids, testTrainMetadata.csv per clade)
# Output: Cross_Clade_Tests/random_<X>_n<N>_draw<k>/ (logs, commands.txt, CHAIN_DONE) and marker file RANDOM_ALL_DONE.
# Environment variables: ENV_ATTRIBUTION_DATA (directory containing 00_data); THREADS = threads per run (default 20).
# Usage (from the repository root):
#   ENV_ATTRIBUTION_DATA=<dir containing 00_data> bash 12_studyTestsAndTransfer/crossClade/run_random_baseline.sh
# ============================================================================

# ============================================================================
# Set Paths and Parameters
# ============================================================================
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"

PY=python
F=06_processModelOutputs/finalClassifier/final_classifier_fit_evaluate.py
Q=$DATA_ROOT/Model_Input
R=$DATA_ROOT/Cross_Clade_Tests
THREADS=${THREADS:-20}

# Metadata file per clade
declare -A META=( [A]=$Q/CladeA/testTrainMetadata.csv [B]=$Q/CladeB/testTrainMetadata.csv )

# N = number of genes in the other clade's final gene list
declare -A N=(
  [A]=$(python -c "import pandas as pd; print(pd.read_csv('$DATA_ROOT/Final_Genes/CladeB/shap_genes_of_interest_blocked_model.csv').gene.nunique())")
  [B]=$(python -c "import pandas as pd; print(pd.read_csv('$DATA_ROOT/Final_Genes/CladeA/shap_genes_of_interest_blocked_model.csv').gene.nunique())")
)

# ============================================================================
# Run the Six Retrains in Parallel (Fit, Then Evaluate)
# ============================================================================
for c in A B; do
  for k in 1 2 3; do
    (
      OUT=$R/random_${c}_n${N[$c]}_draw$k
      mkdir -p "$OUT"
      ARGS="--meta ${META[$c]} --genes $R/random_sets/random_${c}_n${N[$c]}_draw$k.csv --matrix $Q/full_labelled.parquet --ids $Q/full_labelled_ids.csv --out $OUT --threads $THREADS --rounds 100 --trials 1 --no-monitor --objective accuracy --class-weights"
      echo "$PY -W ignore $F fit $ARGS ; $PY -W ignore $F evaluate $ARGS" > "$OUT/commands.txt"
      $PY -W ignore $F fit $ARGS > "$OUT/run_fit.log" 2>&1 &&
        $PY -W ignore $F evaluate $ARGS > "$OUT/run_evaluate.log" 2>&1 &&
        echo done > "$OUT/CHAIN_DONE"
    ) &
  done
done
wait

echo ALL_DONE > "$R/RANDOM_ALL_DONE"
