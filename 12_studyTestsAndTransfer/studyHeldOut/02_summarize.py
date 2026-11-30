#!/usr/bin/env python3
# ============================================================================
# Summaries of the study-held-out folds versus matched random-genome folds
# ============================================================================
# Summaries of the study-held-out folds versus matched random-genome folds (or clone-matched folds), per clade.
# Argument A_clone / B_clone summarises the clone-matched baseline of 05_clone_matched_folds.py.
# Testable genome: its true class has >= 20 training genomes left after the holdout (otherwise the class is flagged
# 'not testable' in that fold and excluded from the class-level numbers).
#
# Inputs:
#   Study_Tests/Clade<X>/[clone_matched/]{predictions.csv, folds.csv}
# Outputs (same folder):
#   fold_summary.csv         one row per study
#   per_class.csv            pooled recall and AUROC per class, study folds versus random draws
#   per_class_by_draw.csv
# Environment variable: ENV_ATTRIBUTION_DATA (directory containing 00_data). Requires numpy, pandas, scikit-learn.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/studyHeldOut/02_summarize.py A|B|A_clone|B_clone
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
# Argument "A" / "B" reads the matched random-genome baseline; "A_clone" / "B_clone" reads the clone_matched folder.
c = sys.argv[1]
d = DATA_ROOT / "Study_Tests" / f"Clade{c[0]}" / ("clone_matched" if c.endswith("_clone") else "")
P = pd.read_csv(d / "predictions.csv")
F = pd.read_csv(d / "folds.csv")

# probability columns
classes = [x for x in P.columns if x not in ("Genome", "submitter", "fold_type", "draw", "true", "pred")]
# a class needs at least this many training genomes in a fold for its held-out genomes to count
MINTR = 20

# ============================================================================
# Flag Testable Genomes
# ============================================================================
# A fold is identified by study|fold_type|draw. A held-out genome is testable if its true class keeps >= MINTR training
# genomes in that fold.
F["key"] = F.submitter + "|" + F.fold_type + "|" + F.draw.astype(str)
P["key"] = P.submitter + "|" + P.fold_type + "|" + P.draw.astype(str)
tr = F.set_index("key")[[f"train_{x}" for x in classes]]
tr.columns = classes
P["train_n_true"] = [tr.loc[k, t] for k, t in zip(P.key, P.true)]
P["testable"] = P.train_n_true >= MINTR
P["correct"] = P.true == P.pred


# ============================================================================
# Per-Fold Accuracy (Testable Genomes Only): Study Folds Versus Random Draws
# ============================================================================
def acc(g):
    return pd.Series({
        "n": len(g),
        "n_testable": int(g.testable.sum()),
        "accuracy_testable": g[g.testable].correct.mean() if g.testable.any() else np.nan,
    })


fs = P.groupby(["submitter", "fold_type", "draw"]).apply(acc).reset_index()
sub = fs[fs.fold_type == "submitter"].set_index("submitter")
rnd = (
    fs[fs.fold_type == "random"]
    .groupby("submitter")
    .accuracy_testable
    .agg(random_mean="mean", random_min="min", random_max="max")
)

# Most common true class of each study's held-out genomes and the share of genomes it covers
top = P[P.fold_type == "submitter"].groupby("submitter").true.agg(lambda s: s.value_counts().index[0])
share = P[P.fold_type == "submitter"].groupby("submitter").true.agg(lambda s: s.value_counts().iloc[0] / len(s))

out = sub.join(rnd).join(top.rename("main_class")).join(share.rename("main_class_share"))
out["gap_submitter_minus_random"] = out.accuracy_testable - out.random_mean
out.rename(columns={"accuracy_testable": "accuracy_submitter_fold"}).round(3).to_csv(d / "fold_summary.csv")


# ============================================================================
# Pooled Per-Class Recall and One-vs-Rest AUROC
# ============================================================================
def per_class(df):
    r = []
    for k in classes:
        g = df[df.testable]
        pos = (g.true == k)
        n = int(pos.sum())
        r.append(dict(
            cls=k,
            n_true=n,
            recall=(g[pos].pred == k).mean() if n else np.nan,
            # AUROC needs both positives and negatives
            auroc=roc_auc_score(pos, g[k]) if 0 < n < len(g) else np.nan,
        ))
    return pd.DataFrame(r)


a = per_class(P[P.fold_type == "submitter"]).assign(set="submitter folds")
b = [
    per_class(P[(P.fold_type == "random") & (P.draw == k)]).assign(set=f"random draw {k}")
    for k in sorted(P[P.fold_type == "random"].draw.unique())
]
allb = pd.concat(b)
allb.round(3).to_csv(d / "per_class_by_draw.csv", index=False)

# Summarise the random draws per class (mean and range across draws), then place them next to the study-fold values
rm = allb.groupby("cls").agg(
    n_true_random=("n_true", "mean"),
    recall_random_mean=("recall", "mean"),
    recall_random_min=("recall", "min"),
    recall_random_max=("recall", "max"),
    auroc_random_mean=("auroc", "mean"),
).reset_index()
pc = (
    a.drop(columns="set")
    .rename(columns={"recall": "recall_submitter", "auroc": "auroc_submitter", "n_true": "n_true_submitter"})
    .merge(rm, on="cls")
)
pc.round(3).to_csv(d / "per_class.csv", index=False)

# ============================================================================
# Console Summary
# ============================================================================
print(f"Clade {c}: {len(sub)} submitter folds; not fully testable folds: {int((sub.n_testable < sub.n).sum())}")
print(pc.round(3).to_string(index=False))
print(out.round(3).sort_values("gap_submitter_minus_random").to_string())
tot = P[P.testable]
print("overall accuracy (testable genomes): submitter folds %.3f | random folds %.3f" % (
    tot[tot.fold_type == "submitter"].correct.mean(),
    tot[tot.fold_type == "random"].correct.mean(),
))
