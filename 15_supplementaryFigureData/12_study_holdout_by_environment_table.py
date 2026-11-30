#!/usr/bin/env python3
# ============================================================================
# Recall per environment when one study is held out, with random-genome and clone-matched controls (Clade A)
# ============================================================================
# Table for Supplementary Figure S4A.
#
# For every environment and every tested study fold, and pooled over the study folds of the environment, the script
# computes
#   - recall_study_withheld: share of the study's genomes of that environment called correctly when the study (assembly
#     submitter) is withheld from training;
#   - phylo_matched_*: mean, minimum and maximum over the 5 clone-matched control folds of the same recall (whole clone
#     clusters are withheld, with the same number of genomes per class as the study fold);
#   - random_genomes_*: the same for the 5 control folds of randomly chosen genomes (close relatives stay in training).
# A class is scored in a fold only if at least 20 of its genomes remain in training. For the pooled row of an
# environment, the control values are the mean (and range) over the 5 draws of the pooled recall.
#
# Inputs (under 00_data/Study_Tests/CladeA/, written by 12_studyTestsAndTransfer/studyHeldOut/01_study_folds.py and
# 05_clone_matched_folds.py):
#   predictions.csv, folds.csv                 study folds and random-genome folds (fold_type 'submitter' and 'random')
#   clone_matched/predictions.csv, folds.csv   study folds and clone-matched folds (clone-matched rows carry fold_type
#                                              'random')
# Output:
#   00_data/Figure_Processed_Data/Supplement/study_holdout/study_holdout_by_environment.csv
#       columns: environment; study (assembly submitter, or "All tested folds (pooled)"); genomes_held_out;
#       recall_study_withheld; phylo_matched_mean/_min/_max; random_genomes_mean/_min/_max; pooled (True for the pooled
#       row of an environment).
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<directory containing 00_data> python 15_supplementaryFigureData/12_study_holdout_by_environment_table.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
from pathlib import Path
import numpy as np
import pandas as pd

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
STUDY = DATA_ROOT / "Study_Tests" / "CladeA"
OUT = DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "study_holdout"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Helper: Scored Predictions of a Fold Set
# ============================================================================

def scored_predictions(folder):
    """Predictions of a fold set, restricted to the classes with at least 20 genomes left in training; ok = called correctly."""
    P = pd.read_csv(folder / "predictions.csv", usecols=["submitter", "fold_type", "draw", "true", "pred"])
    F = pd.read_csv(folder / "folds.csv")

    # Number of training genomes per class and fold, in long format
    tr = F.melt(
        id_vars=["submitter", "fold_type", "draw"],
        value_vars=[c for c in F.columns if c.startswith("train_")],
        var_name="true",
        value_name="train_n",
    )
    tr["true"] = tr.true.str.replace("train_", "", regex=False)

    # Keep only classes with at least 20 genomes left in training
    P = P.merge(tr, on=["submitter", "fold_type", "draw", "true"], how="left")
    assert P.train_n.notna().all()
    P = P[P.train_n >= 20].copy()
    P["ok"] = (P.true == P.pred).astype(float)
    return P

# ============================================================================
# Study Folds Against the Clone-Matched Control
# ============================================================================

P = scored_predictions(STUDY / "clone_matched")
rows = []
for env, g in P.groupby("true"):
    s = g[g.fold_type == "submitter"]
    r = g[g.fold_type == "random"]

    # One row per study: recall with the study withheld and the range over the control draws
    for sub, gs in s.groupby("submitter"):
        rr = r[r.submitter == sub].groupby("draw").ok.mean()
        rows.append(dict(
            env=env,
            submitter=sub,
            n=len(gs),
            study=gs.ok.mean(),
            ctrl_mean=rr.mean() if len(rr) else np.nan,
            ctrl_min=rr.min() if len(rr) else np.nan,
            ctrl_max=rr.max() if len(rr) else np.nan,
            n_draws=len(rr),
        ))

    # Pooled row over all tested study folds of the environment
    if len(s):
        pd_ = r.groupby("draw").ok.mean()
        rows.append(dict(
            env=env,
            submitter="All tested folds (pooled)",
            n=len(s),
            study=s.ok.mean(),
            ctrl_mean=pd_.mean(),
            ctrl_min=pd_.min(),
            ctrl_max=pd_.max(),
            n_draws=len(pd_),
        ))

T = pd.DataFrame(rows)
T["pooled"] = T.submitter.str.startswith("All tested")
T = T.round(4)

# ============================================================================
# Random-Genome Control (Close Relatives Stay in Training)
# ============================================================================

P = scored_predictions(STUDY)
P = P[P.fold_type == "random"]
rows = []

# Per environment and study
for (env, sub), g in P.groupby(["true", "submitter"]):
    d = g.groupby("draw").ok.mean()
    rows.append(dict(env=env, submitter=sub, rand_mean=d.mean(), rand_min=d.min(), rand_max=d.max(), rand_draws=len(d)))

# Pooled over the studies of each environment
for env, g in P.groupby("true"):
    d = g.groupby("draw").ok.mean()
    rows.append(dict(
        env=env,
        submitter="All tested folds (pooled)",
        rand_mean=d.mean(),
        rand_min=d.min(),
        rand_max=d.max(),
        rand_draws=len(d),
    ))

R = pd.DataFrame(rows)
T = T.merge(R, on=["env", "submitter"], how="left").round(4)

# ============================================================================
# Write the Table in the Layout Read by the Figure Script
# ============================================================================

o = pd.DataFrame({
    "environment": T.env,
    "study": T.submitter,
    "genomes_held_out": T.n,
    "recall_study_withheld": T.study,
    "phylo_matched_mean": T.ctrl_mean,
    "phylo_matched_min": T.ctrl_min,
    "phylo_matched_max": T.ctrl_max,
    "random_genomes_mean": T.rand_mean,
    "random_genomes_min": T.rand_min,
    "random_genomes_max": T.rand_max,
    "pooled": T.pooled,
})
o.round(4).to_csv(OUT / "study_holdout_by_environment.csv", index=False)
print(o.shape, int(o.pooled.sum()), "pooled rows ->", OUT / "study_holdout_by_environment.csv")
