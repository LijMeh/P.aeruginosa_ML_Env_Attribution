#!/usr/bin/env python3
# ============================================================================
# Within-fold one-vs-rest AUROC per class
# ============================================================================
# Within-fold one-vs-rest AUROC per class (no pooling across folds, so different models are not mixed).
# For each fold and class k: positives = held-out genomes of class k, negatives = the other held-out genomes of that
# fold; only testable genomes (true class has >= 20 genomes left in training); a class is scored in a fold only if there
# are >= 10 positives and >= 10 negatives. Each study fold is paired with its own 5 matched random folds (same genomes
# per class): paired difference = study AUROC - mean random AUROC.
#
# Inputs:
#   Study_Tests/Clade<X>/[clone_matched/]{predictions.csv, folds.csv}
# Outputs (same folder):
#   within_fold_auroc_by_fold.csv, within_fold_auroc_paired.csv, within_fold_auroc_per_class.csv
# Environment variable: ENV_ATTRIBUTION_DATA. Requires numpy, pandas, scikit-learn.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/studyHeldOut/04_within_fold_auroc.py A|B|A_clone|B_clone
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import os
import numpy as np
import pandas as pd
from pathlib import Path

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
from sklearn.metrics import roc_auc_score

# ============================================================================
# Load Predictions and Fold Records
# ============================================================================
c = sys.argv[1]
# minimum positives and negatives for a class to be scored in a fold
MINP = 10
# a class needs at least this many training genomes in a fold for its held-out genomes to count
MINTR = 20
d = DATA_ROOT / "Study_Tests" / f"Clade{c[0]}" / ("clone_matched" if c.endswith("_clone") else "")

P = pd.read_csv(d / "predictions.csv")
F = pd.read_csv(d / "folds.csv")
classes = [x for x in P.columns if x not in ("Genome", "submitter", "fold_type", "draw", "true", "pred")]

# ---- Flag testable genomes ----
# A fold is identified by study|fold_type|draw.
F["key"] = F.submitter + "|" + F.fold_type + "|" + F.draw.astype(str)
P["key"] = P.submitter + "|" + P.fold_type + "|" + P.draw.astype(str)
tr = F.set_index("key")[[f"train_{x}" for x in classes]]
tr.columns = classes
P["ok"] = [tr.loc[k, t] >= MINTR for k, t in zip(P.key, P.true)]

# ============================================================================
# AUROC of Every Class in Every Fold
# ============================================================================
rows = []
for (s, ft, dr), g in P[P.ok].groupby(["submitter", "fold_type", "draw"]):
    for k in classes:
        pos = (g.true == k).values
        npos, nneg = int(pos.sum()), int((~pos).sum())
        if npos >= MINP and nneg >= MINP:
            rows.append(dict(
                submitter=s,
                fold_type=ft,
                draw=dr,
                cls=k,
                n_pos=npos,
                n_neg=nneg,
                auroc=roc_auc_score(pos, g[k].values),
            ))

B = pd.DataFrame(rows)
B.round(4).to_csv(d / "within_fold_auroc_by_fold.csv", index=False)

# ============================================================================
# Pair Each Study Fold with the Mean of Its Random Folds
# ============================================================================
sub = B[B.fold_type == "submitter"].set_index(["submitter", "cls"]).auroc.rename("auroc_submitter")
rnd = B[B.fold_type == "random"].groupby(["submitter", "cls"]).auroc.mean().rename("auroc_random_mean")
J = pd.concat([sub, rnd], axis=1).dropna().reset_index()
J["diff"] = J.auroc_submitter - J.auroc_random_mean
J.round(4).to_csv(d / "within_fold_auroc_paired.csv", index=False)

# ============================================================================
# Per-Class Summary
# ============================================================================
pc = J.groupby("cls").agg(
    n_folds=("diff", "size"),
    submitter_median=("auroc_submitter", "median"),
    submitter_min=("auroc_submitter", "min"),
    submitter_max=("auroc_submitter", "max"),
    random_median=("auroc_random_mean", "median"),
    diff_median=("diff", "median"),
).reset_index()
pc = pc.set_index("cls").reindex(classes).reset_index()
pc.round(3).to_csv(d / "within_fold_auroc_per_class.csv", index=False)

print(f"Clade {c}")
print(pc.round(3).to_string(index=False))
