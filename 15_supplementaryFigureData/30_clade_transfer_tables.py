#!/usr/bin/env python3
# ============================================================================
# Tables behind Figure S9 and Dataset S1 sheet 8a: transfer of each clade's final model to the other clade
# ============================================================================
# Transfer of each clade's final model to the other clade's Test set.
# Three tables are written from the confusion matrices of 12_studyTestsAndTransfer/crossClade/02_confusion_data.py:
#   summary:     accuracy, macro F1 and chance-adjusted balanced accuracy of the final model of each clade on its own
#                Test set (A_to_A, B_to_B) and on the other clade's Test set (A_model_on_B, B_model_on_A);
#   per_environment: for each transfer panel and environment, the number of genomes of the environment (true), the
#                number called correctly, the accuracy (recall = called correctly / true), the number of predictions
#                that fall in the environment and the null accuracy (that number as a share of all predictions, i.e.
#                the recall expected if predictions were assigned to genomes at random with the model's own class
#                frequencies);
#   confusion:   the confusion-matrix counts (rows = true environment, columns = predicted environment) with row
#                totals.
# Environments are listed in the order of the figure. The retrained-model comparisons are summarised by
# 12_studyTestsAndTransfer/crossClade/03_summarize_retrain_random.py.
#
# Inputs (under 00_data/Cross_Clade_Tests/figure_data/):
#   summary_metrics.csv, cm_A_model_on_B.csv, cm_B_model_on_A.csv
# Outputs (same folder):
#   clade_transfer_summary.csv, clade_transfer_per_environment.csv, clade_transfer_confusion_counts.csv
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data. Requires pandas.
# Run from the repository root:
#   python 15_supplementaryFigureData/30_clade_transfer_tables.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Set Paths and Parameters
# ============================================================================
FD = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data" / "Cross_Clade_Tests" / "figure_data"
ENVS = ["Aquatic", "Hospital", "Adult CF", "Pediatric CF", "Bronchiectasis", "Blood", "Urinary", "Fecal", "Wound"]
PANELS = [("A", "Clade A model on Test B", "A_model_on_B"), ("B", "Clade B model on Test A", "B_model_on_A")]

# ============================================================================
# Summary Table
# ============================================================================
S = pd.read_csv(FD / "summary_metrics.csv")
S[S.panel.isin(["A_to_A", "B_to_B", "A_model_on_B", "B_model_on_A"])].to_csv(FD / "clade_transfer_summary.csv", index=False)

# ============================================================================
# Per-environment and Confusion Tables
# ============================================================================

# ---- One block per transfer panel: per-environment accuracy and confusion counts ----
per_env, conf = [], []
for tag, title, name in PANELS:
    cm = pd.read_csv(FD / f"cm_{name}.csv", index_col=0).loc[ENVS, ENVS]
    n = int(cm.values.sum())
    for e in ENVS:
        true_n, hit, pred_n = int(cm.loc[e].sum()), int(cm.loc[e, e]), int(cm[e].sum())
        per_env.append({
            "Panel": tag,
            "Model and test": title,
            "Environment": e,
            "Genomes of the environment (true)": true_n,
            "Called correctly": hit,
            "Accuracy (recall)": round(hit / true_n, 4),
            "Null accuracy (share of all predictions that fall in the environment)": round(pred_n / n, 4),
            "Predictions that fall in the environment": pred_n,
        })
        row = {"Panel": tag, "Model and test": title, "True environment": e}
        row.update({f"Predicted: {p}": int(cm.loc[e, p]) for p in ENVS})
        row["Row total"] = true_n
        conf.append(row)
    print(f"{title}: overall accuracy {cm.values.diagonal().sum() / n:.4f} over {n} genomes")

# ============================================================================
# Write Outputs
# ============================================================================
P, C = pd.DataFrame(per_env), pd.DataFrame(conf)
P.to_csv(FD / "clade_transfer_per_environment.csv", index=False)
C.to_csv(FD / "clade_transfer_confusion_counts.csv", index=False)
print(S.round(4).to_string(index=False))
print(P.to_string(index=False))
