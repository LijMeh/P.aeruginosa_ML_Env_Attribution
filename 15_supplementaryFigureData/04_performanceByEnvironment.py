#!/usr/bin/env python3
# ============================================================================
# Per-environment performance of the final models and of the genomovar-blocked cross-validation, with null levels
# ============================================================================
# Table for Supplementary Figure S3A. For each clade and each of the nine environments: the number of genomes, the
# number called correctly, the share called correctly (recall) and the null level (share of all predictions of that
# evaluation that fall in the environment, i.e. the recall expected if labels were assigned in proportion to how often
# each environment is predicted). Two evaluations: the final test (confusion matrices of the final classifiers on their
# own Test sets) and the blocked cross-validation (out-of-fold predictions of the round-6 blocked models, one model per
# withheld genomovar, Train genomes only).
#
# Inputs (under 00_data/):
#   Cross_Clade_Tests/figure_data/cm_A_to_A.csv, cm_B_to_B.csv
#       (12_studyTestsAndTransfer/crossClade/02_confusion_data.py)
#   Blocked_Models/Clade{A,B}/round6/holdout_stats_Cluster_*.csv
#       (05_blockedXGboostModels/cladeA_drivers and cladeB_drivers; rows Cluster_N_holdout,
#        columns True Labels, Predicted Labels)
# Output:
#   Figure_Processed_Data/Supplement/performance_by_environment/performance_by_environment.csv
#       columns clade, env, final_n, final_correct, final_recall, final_null, blocked_n, blocked_correct,
#       blocked_recall, blocked_null
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/. Requires numpy, pandas.
# Usage (from the repository root):
#   python 15_supplementaryFigureData/04_performanceByEnvironment.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import glob
import ast
from pathlib import Path
import pandas as pd
import numpy as np

# ============================================================================
# Set Paths and Class Names
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
ORDER = ["Adult CF", "Pediatric CF", "Bronchiectasis", "Hospital", "Aquatic", "Blood", "Urinary", "Wound", "Fecal"]
MAP = {
    "CF": "Adult CF",
    "Early CF": "Pediatric CF",
    "Early.CF": "Pediatric CF",
    "Hospital Environment": "Hospital",
    "Rectal/Feces": "Fecal",
    "Rectal-Feces": "Fecal",
}
nm = lambda x: MAP.get(x, x)

OUT = DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "performance_by_environment"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Compute Final-Test and Blocked Performance per Environment
# ============================================================================

rows = []
for c in ("A", "B"):
    # ---- Final test: confusion matrix of the final classifier ----
    cm = pd.read_csv(DATA_ROOT / "Cross_Clade_Tests" / "figure_data" / f"cm_{c}_to_{c}.csv", index_col=0).loc[ORDER, ORDER]
    tot = cm.values.sum()

    # ---- Blocked cross-validation: out-of-fold true and predicted labels of all withheld genomovars ----
    t, pr = [], []
    for f in sorted(glob.glob(str(DATA_ROOT / "Blocked_Models" / f"Clade{c}" / "round6" / "holdout_stats_Cluster_*.csv"))):
        d = pd.read_csv(f, index_col=0)
        d = d[d.index.astype(str).str.endswith("_holdout")]
        for _, r in d.iterrows():
            t += [nm(x) for x in ast.literal_eval(r["True Labels"])]
            pr += [nm(x) for x in ast.literal_eval(r["Predicted Labels"])]
    t, pr = pd.Series(t), pd.Series(pr)
    print(
        f"Clade {c}: blocked genomes {len(t)}, overall accuracy {(t.values == pr.values).mean():.3f}; "
        f"final test genomes {int(tot)}, overall accuracy {np.trace(cm.values) / tot:.3f}"
    )

    # ---- One row per environment: counts, recall and null level for both evaluations ----
    for e in ORDER:
        rows.append(dict(
            clade=c,
            env=e,
            final_n=int(cm.loc[e].sum()),
            final_correct=int(cm.loc[e, e]),
            final_recall=cm.loc[e, e] / cm.loc[e].sum(),
            final_null=cm[e].sum() / tot,
            blocked_n=int((t == e).sum()),
            blocked_correct=int(((t == e) & (pr == e)).sum()),
            blocked_recall=((t == e) & (pr == e)).sum() / (t == e).sum(),
            blocked_null=(pr == e).mean(),
        ))

# ============================================================================
# Write Output
# ============================================================================

R = pd.DataFrame(rows)
R.round(4).to_csv(OUT / "performance_by_environment.csv", index=False)
pd.set_option("display.width", 220)
print(R.round(3).to_string(index=False))
