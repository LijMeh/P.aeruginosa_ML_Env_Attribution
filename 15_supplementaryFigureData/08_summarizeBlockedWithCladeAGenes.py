#!/usr/bin/env python3
# ============================================================================
# Summarise the blocked cross-validation of Clade B with the Clade A final genes
# ============================================================================
# Summarises the genomovar-blocked cross-validation of Clade B with the Clade A final genes and compares it with the
# blocked models of Clade B that use all genes (same genomovars, same genomes).
#
# Inputs (under 00_data/):
#   Blocked_Models/CladeB_with_CladeA_genes/round6/holdout_stats_Cluster_*.csv (22/23) and
#   Blocked_Models/CladeB/round6/holdout_stats_Cluster_*.csv (05_blockedXGboostModels/cladeB_drivers)
#       one row per withheld genomovar with True Labels and Predicted Labels
# Outputs (Blocked_Cross_Results/CladeB_with_CladeA_genes/):
#   per_genome_predictions_A674.csv and per_genome_predictions_B_allgenes.csv   columns genomovar, true, pred
#   summary_blocked_metrics.csv    accuracy, macro F1, chance-adjusted balanced accuracy, majority-class accuracy
#   per_class_recall_long.csv, per_class_recall.csv
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/. Requires numpy, pandas, scikit-learn.
# Usage (from the repository root):
#   python 15_supplementaryFigureData/08_summarizeBlockedWithCladeAGenes.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import ast
import glob
import os
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.metrics import accuracy_score, f1_score, balanced_accuracy_score, confusion_matrix

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
OUT = DATA_ROOT / "Blocked_Cross_Results" / "CladeB_with_CladeA_genes"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Read the Held-out Predictions
# ============================================================================

# One row per genome (genomovar, true label, predicted label) from all holdout_stats files of a folder
def load(d):
    rows = []
    for f in sorted(glob.glob(f"{d}/holdout_stats_Cluster_*.csv")):
        m = pd.read_csv(f, index_col=0)
        for k, r in m.iterrows():
            tl = ast.literal_eval(r["True Labels"])
            pl = ast.literal_eval(r["Predicted Labels"])
            rows += [dict(genomovar=k.replace("_holdout", ""), true=t, pred=p) for t, p in zip(tl, pl)]
    return pd.DataFrame(rows)

# ============================================================================
# Compute Metrics for Both Feature Sets
# ============================================================================

sets = {
    "Clade A final genes (674)": DATA_ROOT / "Blocked_Models" / "CladeB_with_CladeA_genes" / "round6",
    "Clade B all genes (round 6)": DATA_ROOT / "Blocked_Models" / "CladeB" / "round6",
}
out = []
pc = []
cm = {}

for name, d in sets.items():
    P = load(d)
    if not len(P):
        continue
    P.to_csv(OUT / f"per_genome_predictions_{'A674' if '674' in name else 'B_allgenes'}.csv", index=False)

    # Overall metrics and the accuracy of always predicting the commonest class
    cls = sorted(set(P.true))
    maj = P.true.value_counts().iloc[0] / len(P)
    out.append(dict(
        feature_set=name,
        genomovars=P.genomovar.nunique(),
        genomes=len(P),
        accuracy=accuracy_score(P.true, P.pred),
        macro_f1=f1_score(P.true, P.pred, average="macro"),
        balanced_accuracy_adjusted=balanced_accuracy_score(P.true, P.pred, adjusted=True),
        balanced_accuracy_raw=balanced_accuracy_score(P.true, P.pred),
        majority_class_accuracy=maj,
    ))

    # Recall per class
    r = P.assign(ok=P.true == P.pred).groupby("true").agg(n=("ok", "size"), recall=("ok", "mean"))
    r["feature_set"] = name
    pc.append(r.reset_index())

# ============================================================================
# Write Outputs
# ============================================================================

S = pd.DataFrame(out)
S.to_csv(OUT / "summary_blocked_metrics.csv", index=False)

R = pd.concat(pc)
R.to_csv(OUT / "per_class_recall_long.csv", index=False)

W = R.pivot(index="true", columns="feature_set", values="recall")
W["n_genomes"] = R.groupby("true").n.first()
W.to_csv(OUT / "per_class_recall.csv")

pd.set_option("display.width", 220)
print(S.round(3).to_string(index=False))
print(W.round(2).to_string())
