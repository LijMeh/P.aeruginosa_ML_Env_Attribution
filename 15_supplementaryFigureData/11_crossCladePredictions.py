#!/usr/bin/env python3
# ============================================================================
# Predicted environment of every test genome when the final model of one clade is applied to the other clade
# ============================================================================
# Applies the final model of one clade to the test set of the other clade. For each genome of the target clade's test
# set, the predicted environment is the class with the highest probability in the cross-applied final model's output.
#
# Inputs (under 00_data/Cross_Clade_Tests/):
#   apply_modelA_on_TestB/raw_probs.csv and apply_modelB_on_TestA/raw_probs.csv
#       (12_studyTestsAndTransfer/crossClade/01_cross_apply.py; columns Genome_IDs, True, one probability column per
#        environment)
# Outputs (under 00_data/Figure_Processed_Data/Supplement/cross_clade_transfer/):
#   predictions_modelA_on_TestB.csv and predictions_modelB_on_TestA.csv
#       (one row per test genome, columns true and pred); read by
#       07_plotsAndStats/supplement/SupFig_S9A_cross_clade_confusion_matrices.R
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data. Requires pandas.
# Run from the repository root:
#   python 15_supplementaryFigureData/11_crossCladePredictions.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
OUT = DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "cross_clade_transfer"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Predict the Environment of Every Test Genome
# ============================================================================

for src, tgt in (("A", "B"), ("B", "A")):
    p = pd.read_csv(DATA_ROOT / "Cross_Clade_Tests" / f"apply_model{src}_on_Test{tgt}" / "raw_probs.csv")

    # One probability column per environment; the predicted class is the one with the highest probability
    classes = [c for c in p.columns if c not in ("Genome_IDs", "True")]
    pd.DataFrame({"true": p["True"], "pred": p[classes].idxmax(axis=1)}).to_csv(
        OUT / f"predictions_model{src}_on_Test{tgt}.csv", index=False
    )
    print(f"Clade {src} model on the Clade {tgt} test set: {len(p)} genomes")
