#!/usr/bin/env python3
# ============================================================================
# Six confusion matrices for the cross-clade figure
# ============================================================================
# All six matrices are computed from raw per-genome probabilities with the same method.
# Panels:
#   A_to_A, B_to_B                  final classifiers on their own Test sets
#   A_model_on_B, B_model_on_A      final classifiers on the other clade's Test set (01_cross_apply.py)
#   A_features_trained_on_B_tested_on_B, B_features_trained_on_A_tested_on_A
#                                   the final recipe retrained on one clade's genomes with the other clade's final gene
#                                   list and evaluated once on that clade's Test set (run_cross_tests.sh)
#
# Inputs (under 00_data/):
#   Final_Classifier/Clade{A,B}/final_model_raw_probs.csv
#   Cross_Clade_Tests/apply_model{A,B}_on_Test{B,A}/raw_probs.csv
#   Cross_Clade_Tests/retrain_{B_with_A,A_with_B}_genes/final_model_raw_probs.csv
#   Model_Input/Clade{A,B}/testTrainMetadata.csv
# Outputs (Cross_Clade_Tests/figure_data/):
#   cm_<panel>.csv        counts; rows = true class, columns = predicted class
#   summary_metrics.csv
# Environment variable: ENV_ATTRIBUTION_DATA. Requires numpy, pandas, scikit-learn.
# Run from the repository root (the output folder figure_data/ must exist or be created beforehand):
#   python 12_studyTestsAndTransfer/crossClade/02_confusion_data.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import os
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.metrics import accuracy_score, f1_score, balanced_accuracy_score, confusion_matrix

# ============================================================================
# Set Paths and the Six Panels
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

META = {c: str(DATA_ROOT / "Model_Input" / f"Clade{c}" / "testTrainMetadata.csv") for c in "AB"}
CC = str(DATA_ROOT / "Cross_Clade_Tests") + "/"
FC = str(DATA_ROOT / "Final_Classifier") + "/"

# panel name -> (raw probability file, clade whose Test set was scored)
RUN = {
    "A_to_A": (FC + "CladeA/final_model_raw_probs.csv", "A"),
    "B_to_B": (FC + "CladeB/final_model_raw_probs.csv", "B"),
    "A_model_on_B": (CC + "apply_modelA_on_TestB/raw_probs.csv", "B"),
    "B_model_on_A": (CC + "apply_modelB_on_TestA/raw_probs.csv", "A"),
    "A_features_trained_on_B_tested_on_B": (CC + "retrain_B_with_A_genes/final_model_raw_probs.csv", "B"),
    "B_features_trained_on_A_tested_on_A": (CC + "retrain_A_with_B_genes/final_model_raw_probs.csv", "A"),
}

# Class order of the confusion-matrix rows and columns
ORDER = ["Adult CF", "Pediatric CF", "Bronchiectasis", "Hospital", "Aquatic", "Blood", "Urinary", "Wound", "Fecal"]

out = DATA_ROOT / "Cross_Clade_Tests" / "figure_data"
out.mkdir(parents=True, exist_ok=True)
rows = []

# ============================================================================
# Build One Confusion Matrix per Panel from the Per-Genome Probabilities
# ============================================================================
for name, (f, tested) in RUN.items():
    P = pd.read_csv(f)

    # True class of each genome comes from the tested clade's metadata (Genome IDs are matched with '.' replaced by '_')
    m = pd.read_csv(META[tested])
    m["Genome"] = m.Genome.astype(str).str.replace(".", "_", regex=False)
    lab = m.set_index("Genome").Niche.map(fc.NICHE_MAP)

    # probability columns
    cls = [c for c in P.columns if c not in ("Genome_IDs", "True")]
    y = P.Genome_IDs.astype(str).str.replace(".", "_", regex=False).map(lab)
    assert y.notna().all() and set(y) <= set(cls) and set(cls) == set(ORDER)

    if "True" in P:
        # labels stored in the file must agree with the metadata
        assert (P["True"].values == y.values).all()

    # Predicted class = column with the highest probability; matrix rows = true class, columns = predicted class
    pred = P[cls].idxmax(axis=1)
    cm = pd.DataFrame(confusion_matrix(y, pred, labels=ORDER), index=ORDER, columns=ORDER)
    cm.to_csv(out / f"cm_{name}.csv")

    rows.append(dict(
        panel=name,
        tested_on=f"Test_{tested}",
        n=len(y),
        accuracy=accuracy_score(y, pred),
        macro_f1=f1_score(y, pred, average="macro"),
        balanced_accuracy_adjusted=balanced_accuracy_score(y, pred, adjusted=True),
    ))

# ============================================================================
# Summary Table
# ============================================================================
S = pd.DataFrame(rows)
S.round(4).to_csv(out / "summary_metrics.csv", index=False)
print(S.round(3).to_string(index=False))
