#!/usr/bin/env python3
# ============================================================================
# Uncertainty and chance level of the blocked cross-validation of Clade B with the Clade A genes
# ============================================================================
# Overall metrics for Supplementary Figure S9B.
# (1) Genomovar bootstrap (1,000 resamples of the withheld genomovars, same resample for both feature sets, seed 42):
#     95% intervals for accuracy, macro F1 and chance-adjusted balanced accuracy, and for the paired difference
#     (Clade A genes minus Clade B all genes).
# (2) Chance level: 1,000 shuffles of the true labels among the pooled genomes (accuracy and adjusted balanced accuracy
#     of the same predictions). The shuffle does not model the clustering of genomes into lineages, so the genomovar
#     bootstrap interval is the more cautious one.
#
# Inputs (Blocked_Cross_Results/CladeB_with_CladeA_genes/):
#   per_genome_predictions_A674.csv, per_genome_predictions_B_allgenes.csv (08_summarizeBlockedWithCladeAGenes.py)
# Output (same folder):
#   bootstrap_summary.csv   columns metric, A674, A674_lo, A674_hi, B_all, B_all_lo, B_all_hi, diff, diff_lo, diff_hi
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/. Requires numpy, pandas, scikit-learn.
# Usage (from the repository root):
#   python 15_supplementaryFigureData/09_bootstrapBlockedMetrics.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.metrics import accuracy_score, f1_score, balanced_accuracy_score

# ============================================================================
# Load Predictions
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
D0 = DATA_ROOT / "Blocked_Cross_Results" / "CladeB_with_CladeA_genes"

a = pd.read_csv(D0 / "per_genome_predictions_A674.csv")
b = pd.read_csv(D0 / "per_genome_predictions_B_allgenes.csv")
rs = np.random.default_rng(42)
gv = sorted(a.genomovar.unique())

# Accuracy, macro F1 and adjusted balanced accuracy of one prediction table
met = lambda d: (
    accuracy_score(d.true, d.pred),
    f1_score(d.true, d.pred, average="macro"),
    balanced_accuracy_score(d.true, d.pred, adjusted=True),
)

# ============================================================================
# Genomovar Bootstrap
# ============================================================================

# Predictions split by genomovar, so that whole genomovars can be resampled
ga = {g: d for g, d in a.groupby("genomovar")}
gb = {g: d for g, d in b.groupby("genomovar")}
R = []

# Same resample of genomovars for both feature sets
for _ in range(1000):
    s = rs.choice(gv, len(gv), replace=True)
    A = pd.concat([ga[g] for g in s])
    B = pd.concat([gb[g] for g in s])
    R.append((*met(A), *met(B)))

R = np.array(R)
lab = ["accuracy", "macro_f1", "balanced_accuracy_adjusted"]
rows = []

# Observed value and 95% interval per metric, for both feature sets and their difference
for i, l in enumerate(lab):
    pa, pb, dd = R[:, i], R[:, 3 + i], R[:, i] - R[:, 3 + i]
    m = met(a)[i], met(b)[i]
    rows.append(dict(
        metric=l,
        A674=m[0],
        A674_lo=np.percentile(pa, 2.5),
        A674_hi=np.percentile(pa, 97.5),
        B_all=m[1],
        B_all_lo=np.percentile(pb, 2.5),
        B_all_hi=np.percentile(pb, 97.5),
        diff=m[0] - m[1],
        diff_lo=np.percentile(dd, 2.5),
        diff_hi=np.percentile(dd, 97.5),
    ))

# ============================================================================
# Chance Level by Label Shuffling
# ============================================================================

sh = []
for _ in range(1000):
    t = rs.permutation(a.true.values)
    sh.append((accuracy_score(t, a.pred), balanced_accuracy_score(t, a.pred, adjusted=True)))
sh = np.array(sh)
obs = met(a)

# Row for the shuffle null (columns reused: observed value, 95% interval, share of shuffles at or above the observed value)
rows.append(dict(
    metric="shuffle null for the A674 predictions (accuracy; adjusted balanced accuracy)",
    A674=obs[0],
    A674_lo=np.percentile(sh[:, 0], 2.5),
    A674_hi=np.percentile(sh[:, 0], 97.5),
    B_all=obs[2],
    B_all_lo=np.percentile(sh[:, 1], 2.5),
    B_all_hi=np.percentile(sh[:, 1], 97.5),
    diff=(sh[:, 0] >= obs[0]).mean(),
    diff_lo=(sh[:, 1] >= obs[2]).mean(),
    diff_hi=np.nan,
))

# ============================================================================
# Write Output
# ============================================================================

D = pd.DataFrame(rows)
D.to_csv(D0 / "bootstrap_summary.csv", index=False)
pd.set_option("display.width", 250)
print(D.round(3).to_string(index=False))
