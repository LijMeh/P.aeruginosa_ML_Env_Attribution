#!/usr/bin/env python3
# ============================================================================
# Cross-clade application of the final classifier
# ============================================================================
# Applies the final classifier of one clade to the Test set of the OTHER clade (no training, no tuning).
# Test genomes come from the target clade's testTrainMetadata.csv (Test_Train == Test; same nine classes); features
# come from the joint matrix full_labelled.parquet (all genes of the source model must be present as columns; a
# missing column stops the run).
# Metrics as in 06_processModelOutputs/finalClassifier/final_classifier_fit_evaluate.py (evaluate).
#
# Inputs (under 00_data/):
#   Final_Classifier/Clade<source>/{final_model.ubj, final_model_training_record.json}
#   Model_Input/Clade<target>/testTrainMetadata.csv
#   Model_Input/{full_labelled.parquet, full_labelled_ids.csv}
# Outputs (in the output directory; run_cross_tests.sh uses Cross_Clade_Tests/apply_model<source>_on_Test<target>/):
#   metrics.csv, per_class.csv, confusion_matrix_counts.csv, raw_probs.csv
# Environment variable: ENV_ATTRIBUTION_DATA. Requires numpy, pandas, pyarrow, xgboost, scikit-learn.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/crossClade/01_cross_apply.py <source clade A|B> <output directory>
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import os
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import xgboost as xgb
from sklearn.metrics import f1_score, accuracy_score, balanced_accuracy_score, roc_auc_score, confusion_matrix

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# ---- Arguments and paths: source clade (model) and target clade (Test set) ----
src, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
tgt = "B" if src == "A" else "A"

# per clade: (testTrainMetadata.csv path, final classifier directory)
M = {c: (str(DATA_ROOT / "Model_Input" / f"Clade{c}" / "testTrainMetadata.csv"),
         str(DATA_ROOT / "Final_Classifier" / f"Clade{c}")) for c in "AB"}
Q = str(DATA_ROOT / "Model_Input") + "/"

rec = json.loads(Path(M[src][1], "final_model_training_record.json").read_text())
# class order of the model's output columns; gene list = model features
classes, genes = rec["classes"], rec["genes"]

# ============================================================================
# Target Test Genomes
# ============================================================================
# Genome IDs use '_' in the matrix ids; keep only genomes of the nine classes that are in the Test set.
meta = pd.read_csv(M[tgt][0])
meta["Genome"] = meta.Genome.astype(str).str.replace(".", "_", regex=False)
meta = meta[meta.Niche.isin(fc.NICHE_MAP) & (meta.Test_Train == "Test")].reset_index(drop=True)

ids = pd.read_csv(Q + "full_labelled_ids.csv").strain_id.astype(str).str.strip().tolist()
# genome id -> row of the joint matrix
pos = {g: i for i, g in enumerate(ids)}
assert meta.Genome.isin(pos).all(), "target Test genomes missing from the joint matrix"

# ============================================================================
# Feature Matrix
# ============================================================================
# Rows = Test genomes (in meta order), columns = the source model's genes (presence/absence).
tb = pq.read_table(Q + "full_labelled.parquet", columns=genes)
X = np.column_stack([tb.column(g).to_numpy() for g in genes]).astype(np.float32)[[pos[g] for g in meta.Genome]]

# ============================================================================
# Predict with the Source Clade's Saved Model (No Refit)
# ============================================================================
# P: rows = Test genomes, columns = classes (predicted probabilities); uses boosting rounds up to the saved best iteration.
model = xgb.Booster()
model.load_model(str(Path(M[src][1], "final_model.ubj")))
P = model.predict(xgb.DMatrix(X), iteration_range=(0, rec["best_iteration"] + 1))
assert P.shape == (len(meta), len(classes)) and set(fc.NICHE_MAP[n] for n in meta.Niche) <= set(classes)

# true class index
y = np.array([classes.index(fc.NICHE_MAP[n]) for n in meta.Niche])
# predicted class index
pred = P.argmax(1)

# ============================================================================
# Overall Metrics
# ============================================================================
# share_predicted_largest_class: fraction of genomes assigned to the most frequently predicted class.
# genes_absent_in_all_test_genomes: model genes with no presence in any target Test genome.
met = {
    "model": f"final classifier clade {src}",
    "tested_on": f"Test_{tgt}",
    "n_test": int(len(meta)),
    "n_genes": len(genes),
    "accuracy": accuracy_score(y, pred),
    "macro_f1": f1_score(y, pred, average="macro"),
    "balanced_accuracy_adjusted": balanced_accuracy_score(y, pred, adjusted=True),
    "share_predicted_largest_class": float(np.bincount(pred, minlength=len(classes)).max() / len(pred)),
    "genes_absent_in_all_test_genomes": int((X.sum(0) == 0).sum()),
}
pd.DataFrame([met]).to_csv(out / "metrics.csv", index=False)

# ============================================================================
# Per-Class Table
# ============================================================================
# Counts, recall, and one-vs-rest AUROC (NaN when a class is absent or is the only class).
cnt = np.bincount(y, minlength=len(classes))
pc = pd.DataFrame({
    "class": classes,
    "n_true": cnt,
    "n_predicted": np.bincount(pred, minlength=len(classes)),
    "recall": [((pred == i) & (y == i)).sum() / cnt[i] if cnt[i] else np.nan for i in range(len(classes))],
    "auroc": [roc_auc_score((y == i).astype(int), P[:, i]) if 0 < cnt[i] < len(y) else np.nan
              for i in range(len(classes))],
})
pc.to_csv(out / "per_class.csv", index=False)

# Confusion matrix counts: rows = true class, columns = predicted class
pd.DataFrame(
    confusion_matrix(y, pred, labels=range(len(classes))),
    index=classes,
    columns=classes,
).to_csv(out / "confusion_matrix_counts.csv")

# ============================================================================
# Per-Genome Probabilities
# ============================================================================
rp = pd.DataFrame(P, columns=classes)
rp.insert(0, "Genome_IDs", meta.Genome.values)
rp.insert(1, "True", [classes[i] for i in y])
rp.to_csv(out / "raw_probs.csv", index=False)

print(pd.DataFrame([met]).T.to_string())
print(pc.round(3).to_string(index=False))
