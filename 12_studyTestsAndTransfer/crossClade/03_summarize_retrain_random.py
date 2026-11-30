#!/usr/bin/env python3
# ============================================================================
# Test-set accuracy of every cross-clade retraining
# ============================================================================
# Summarises each clade's final model on its own Test set, the clade retrained with the other clade's final gene set,
# and the clade retrained with random gene sets of that size (three draws each).
# Every row is computed from the raw per-genome probabilities of one evaluation on the Test set of the clade whose
# genomes were used for training. Predicted class = highest probability; accuracy, macro F1 and chance-adjusted balanced
# accuracy (0 = chance) are computed as in 02_confusion_data.py. The random-gene-set rows are summarised by their range
# over the draws.
#
# Inputs (under 00_data/):
#   Final_Classifier/Clade{A,B}/final_model_raw_probs.csv
#   Cross_Clade_Tests/retrain_{A_with_B,B_with_A}_genes/final_model_raw_probs.csv   (run_cross_tests.sh)
#   Cross_Clade_Tests/random_<X>_n<N>_draw<k>/final_model_raw_probs.csv, X in A,B, k = 1..3   (run_random_baseline.sh)
#   Model_Input/Clade{A,B}/testTrainMetadata.csv   (true class of each Test genome)
# Outputs (under 00_data/Cross_Clade_Tests/figure_data/):
#   retrain_and_random_summary.csv    one row per run: run, clade, gene_set, n, accuracy, macro_f1,
#                                     balanced_accuracy_adjusted
#   retrain_and_random_range.csv      per clade and gene set (own list, other clade's list, random sets): minimum, mean
#                                     and maximum over the runs
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data. Requires numpy, pandas, scikit-learn.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/crossClade/03_summarize_retrain_random.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import re
import sys
from pathlib import Path
import pandas as pd
from sklearn.metrics import accuracy_score, f1_score, balanced_accuracy_score

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
sys.path.insert(0, "06_processModelOutputs/finalClassifier")
# NICHE_MAP: metadata niche label -> environment class
import final_classifier_compare as fc

CC = DATA_ROOT / "Cross_Clade_Tests"
META = {c: DATA_ROOT / "Model_Input" / f"Clade{c}" / "testTrainMetadata.csv" for c in "AB"}

# ============================================================================
# List the Runs to Summarise
# ============================================================================
# (run name, clade whose Test set is scored, gene-set type, raw probability file)
runs = [
    (f"{c} own final genes", c, "own", DATA_ROOT / "Final_Classifier" / f"Clade{c}" / "final_model_raw_probs.csv")
    for c in "AB"
]
runs += [
    (f"{c} retrained with {o} final genes", c, "other", CC / f"retrain_{c}_with_{o}_genes" / "final_model_raw_probs.csv")
    for c, o in (("A", "B"), ("B", "A"))
]
for d in sorted(CC.glob("random_[AB]_n*_draw*")):
    m = re.fullmatch(r"random_([AB])_n(\d+)_draw(\d+)", d.name)
    runs.append((f"{m[1]} random set {m[2]} genes, draw {m[3]}", m[1], f"random_{m[2]}", d / "final_model_raw_probs.csv"))

# ============================================================================
# Compute the Metrics of Every Run
# ============================================================================
labels = {}
rows = []
for name, c, kind, f in runs:
    # True class of each Test genome of clade c (read once per clade)
    if c not in labels:
        m = pd.read_csv(META[c])
        m["Genome"] = m.Genome.astype(str).str.replace(".", "_", regex=False)
        labels[c] = m.set_index("Genome").Niche.map(fc.NICHE_MAP)

    P = pd.read_csv(f)
    cls = [x for x in P.columns if x not in ("Genome_IDs", "True")]
    y = P.Genome_IDs.astype(str).str.replace(".", "_", regex=False).map(labels[c])
    assert y.notna().all() and set(y) <= set(cls), f"unmatched Test genomes in {f}"

    pred = P[cls].idxmax(axis=1)
    rows.append(dict(
        run=name,
        clade=f"Clade {c}",
        gene_set=kind,
        n=len(y),
        accuracy=accuracy_score(y, pred),
        macro_f1=f1_score(y, pred, average="macro"),
        balanced_accuracy_adjusted=balanced_accuracy_score(y, pred, adjusted=True),
    ))

# ============================================================================
# Write Outputs
# ============================================================================
S = pd.DataFrame(rows)
out = CC / "figure_data"
out.mkdir(parents=True, exist_ok=True)
S.round(4).to_csv(out / "retrain_and_random_summary.csv", index=False)

# range over the runs of each gene-set type (the random sets have three draws)
S["set_type"] = S.gene_set.str.replace(r"random_\d+", "random", regex=True)
R = S.groupby(["clade", "set_type"], sort=False)[["accuracy", "macro_f1", "balanced_accuracy_adjusted"]].agg(["min", "mean", "max"])
R.columns = [f"{a}_{b}" for a, b in R.columns]
R.round(4).reset_index().to_csv(out / "retrain_and_random_range.csv", index=False)

print(S.drop(columns="set_type").round(4).to_string(index=False))
print()
print(R.round(4).to_string())
