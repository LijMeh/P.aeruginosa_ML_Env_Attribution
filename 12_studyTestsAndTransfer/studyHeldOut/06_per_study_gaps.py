#!/usr/bin/env python3
# ============================================================================
# Per-study table of the study stress test
# ============================================================================
# Per-study table of the study stress test: accuracy with each study withheld against two baselines, and the gap to each
# baseline, for one clade (Dataset S1, sheets 3a and 3b).
#
# Definitions. Study = Assembly Submitter with >= 20 genomes in the nine classes (the Train and Monitor pool). Gap =
# accuracy with the study withheld minus the mean accuracy of a baseline on the same genomes (per class, the same
# number of genomes), accuracy being taken over testable genomes only (the true class keeps >= 20 training genomes in
# the fold).
#   Random baseline: 5 folds that withhold random genomes (01_study_folds.py).
#   Clone-matched baseline: 5 folds that withhold whole clone clusters (genomes at >= 99.99% ANI) until the per-class
#   count of the study fold is reached (05_clone_matched_folds.py).
#   Clone share in training = share of the withheld genomes whose clone cluster also has a genome in training; reported
#   for the study fold and as the mean over its 5 clone-matched folds, which shows how closely the baseline reproduces
#   the loss of clone relatives. The random folds keep most clone relatives in training (not tabulated here).
#
# Inputs (under 00_data/):
#   Study_Tests/Clade<X>/fold_summary.csv                          (from 02_summarize.py <X>)
#   Study_Tests/Clade<X>/clone_matched/{fold_summary.csv, predictions.csv}
#                                                                  (from 02_summarize.py <X>_clone and
#                                                                  05_clone_matched_folds.py)
#   Model_Input/Clade<X>/testTrainMetadata.csv                     (Genome, Niche, Test_Train)
#   Model_Input/comprehensive_split_metadata.csv                   (Genome_ID, Clone_Cluster)
# The class mapping NICHE_MAP is imported from 06_processModelOutputs/finalClassifier/final_classifier_compare.py.
# Output: Study_Tests/Tables/per_study_<X>.csv, one row per study, ordered by number of genomes withheld:
#   study, n_heldout, main_class, main_class_share, accuracy_study_withheld, random_mean, random_min, random_max,
#   gap_random, clone_matched_mean, clone_matched_min, clone_matched_max, gap_clone_matched,
#   clone_share_in_training_study, clone_share_in_training_clone_matched.
#   Studies without a scored gap keep empty accuracy and gap fields.
# Environment variable: ENV_ATTRIBUTION_DATA (directory containing 00_data). Requires numpy, pandas, xgboost (imported by
#   the classifier module).
# Run from the repository root (run 01_study_folds.py, 05_clone_matched_folds.py, then 02_summarize.py A|B and
# A_clone|B_clone first):
#   python 12_studyTestsAndTransfer/studyHeldOut/06_per_study_gaps.py A|B
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# ============================================================================
# Set Paths
# ============================================================================
clade = sys.argv[1]
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
BASE = DATA_ROOT / "Study_Tests" / f"Clade{clade}"
OUT = DATA_ROOT / "Study_Tests" / "Tables"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Fold Summaries
# ============================================================================
# Study folds against random folds, and against clone-matched folds.
r = pd.read_csv(BASE / "fold_summary.csv")[[
    "submitter", "n", "accuracy_submitter_fold", "random_mean", "random_min", "random_max",
    "gap_submitter_minus_random", "main_class", "main_class_share",
]]
k = pd.read_csv(BASE / "clone_matched" / "fold_summary.csv")[
    ["submitter", "random_mean", "random_min", "random_max", "gap_submitter_minus_random"]
]
k.columns = ["submitter", "clone_matched_mean", "clone_matched_min", "clone_matched_max", "gap_clone_matched"]

# ============================================================================
# Clone Share in Training: Study Fold Against Its Clone-Matched Folds
# ============================================================================
# Pool = Train and Monitor genomes of the nine classes. Genome IDs use '_' in the model tables and '.' in the split metadata.
cm = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Clone_Cluster"],
    low_memory=False,
)
cm["Genome"] = cm.Genome_ID.astype(str).str.replace(".", "_", regex=False)

m = pd.read_csv(DATA_ROOT / "Model_Input" / f"Clade{clade}" / "testTrainMetadata.csv")
m["Genome"] = m.Genome.astype(str).str.replace(".", "_", regex=False)
m = m[m.Niche.isin(fc.NICHE_MAP) & m.Test_Train.isin(["Train", "Monitor"])].merge(cm[["Genome", "Clone_Cluster"]], on="Genome")
clone = m.set_index("Genome").Clone_Cluster
pool = set(m.Genome)

# For every fold: share of the withheld genomes whose clone cluster also has a genome in training
P = pd.read_csv(BASE / "clone_matched" / "predictions.csv", usecols=["Genome", "submitter", "fold_type", "draw"])
rows = []
for (s, ft, dr), g in P.groupby(["submitter", "fold_type", "draw"]):
    held = list(g.Genome)
    train_clones = set(clone[list(pool - set(held))])
    rows.append(dict(
        submitter=s,
        kind="study" if ft == "submitter" else "clone_matched",
        share=clone[held].isin(train_clones).mean(),
    ))
X = pd.DataFrame(rows)

share = pd.concat([
    X[X.kind == "study"].set_index("submitter").share.rename("clone_share_in_training_study"),
    X[X.kind == "clone_matched"].groupby("submitter").share.mean().rename("clone_share_in_training_clone_matched"),
], axis=1).reset_index()

# ============================================================================
# Assemble and Write
# ============================================================================
d = r.merge(k, on="submitter", how="left").merge(share, on="submitter", how="left")
d = d.rename(columns={
    "n": "n_heldout",
    "accuracy_submitter_fold": "accuracy_study_withheld",
    "gap_submitter_minus_random": "gap_random",
    "random_mean": "random_mean",
    "random_min": "random_min",
    "random_max": "random_max",
    "submitter": "study",
})
d = d.sort_values("n_heldout", ascending=False, kind="stable")
d.to_csv(OUT / f"per_study_{clade}.csv", index=False)
print(f"Clade {clade}: {len(d)} studies, {int(d.gap_random.notna().sum())} with a scored gap -> {OUT / f'per_study_{clade}.csv'}")
