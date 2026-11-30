#!/usr/bin/env python3
# ============================================================================
# Per-class table of the study stress test and submitter composition of each class
# ============================================================================
# Per-class table of the study stress test and submitter composition of each class, for one clade (Dataset S1, sheets 3d
# and 3e; Fig. S4B text numbers).
# Per class (environment): genomes in the Train and Monitor pool, number of submitters, share of the genomes from the
# largest submitter; recall with the study withheld (pooled over all scored study folds) against the clone-matched folds
# (mean, minimum and maximum over the 5 draws of the pooled recall); and the within-fold one-vs-rest AUROC (median,
# minimum, maximum over the scored study folds; median of the paired clone-matched value and of the paired difference).
# A class is scorable in a fold only with >= 20 training genomes left, >= 10 positives and >= 10 negatives among the
# withheld genomes; classes without a scorable fold have empty AUROC fields.
#
# Inputs (under 00_data/):
#   Figure_Processed_Data/Supplement/submitter_composition/pool_class_submitter_<X>.csv
#                                       (from 15_supplementaryFigureData/13_pool_class_submitter_tables.py)
#   Study_Tests/Clade<X>/clone_matched/{per_class.csv, within_fold_auroc_per_class.csv}
#                                       (from 02_summarize.py <X>_clone and 04_within_fold_auroc.py <X>_clone)
# Output:
#   Study_Tests/Tables/per_class_<X>.csv     columns cls, genomes, submitters, top_submitter_share,
#                                            n_heldout_genomes_scored, recall_submitter,
#                                            recall_clone_matched_mean/_min/_max, n_folds,
#                                            auroc_submitter_median/_min/_max, auroc_clone_matched_median,
#                                            auroc_median_paired_difference; values rounded to 3 decimals
# Environment variable: ENV_ATTRIBUTION_DATA (directory containing 00_data). Requires pandas.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/studyHeldOut/08_per_class_tables.py A|B
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import sys
from pathlib import Path
import pandas as pd

# ============================================================================
# Set Paths
# ============================================================================
clade = sys.argv[1]
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
BASE = DATA_ROOT / "Study_Tests" / f"Clade{clade}" / "clone_matched"
OUT = DATA_ROOT / "Study_Tests" / "Tables"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Submitter Composition of Each Class in the Training Pool
# ============================================================================
pool = pd.read_csv(
    DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "submitter_composition" / f"pool_class_submitter_{clade}.csv"
)
comp = pool.groupby("cls").agg(
    genomes=("n", "sum"),
    submitters=("submitter", "nunique"),
    top_submitter_share=("n", "max"),
).reset_index()
comp["top_submitter_share"] = comp.top_submitter_share / comp.genomes

# ============================================================================
# Recall with the Study Withheld Against the Clone-Matched Folds
# ============================================================================
# The clone-matched draws are stored as 'random' draws.
pc = pd.read_csv(BASE / "per_class.csv")[[
    "cls", "n_true_submitter", "recall_submitter", "recall_random_mean", "recall_random_min", "recall_random_max",
]]
pc = pc.rename(columns={
    "n_true_submitter": "n_heldout_genomes_scored",
    "recall_random_mean": "recall_clone_matched_mean",
    "recall_random_min": "recall_clone_matched_min",
    "recall_random_max": "recall_clone_matched_max",
})

# ============================================================================
# Within-Fold AUROC
# ============================================================================
# Study folds paired with their own clone-matched folds.
au = pd.read_csv(BASE / "within_fold_auroc_per_class.csv").rename(columns={
    "submitter_median": "auroc_submitter_median",
    "submitter_min": "auroc_submitter_min",
    "submitter_max": "auroc_submitter_max",
    "random_median": "auroc_clone_matched_median",
    "diff_median": "auroc_median_paired_difference",
})

# ============================================================================
# Combine and Write
# ============================================================================
out = comp.merge(pc, on="cls", how="left").merge(au, on="cls", how="left").round(3)
out.to_csv(OUT / f"per_class_{clade}.csv", index=False)
print(out.to_string(index=False))
