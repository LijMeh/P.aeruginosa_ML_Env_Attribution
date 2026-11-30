#!/usr/bin/env python3
# ============================================================================
# Leave-one-study-out test with the final gene set fixed, plus matched random-genome folds
# ============================================================================
# Leave-one-study-out test with the final gene set fixed, plus matched random-genome folds, for one clade.
# Only the Train and Monitor genomes of the nine classes are used (the Test set is not read). The classifier is refit
# for every fold with the final recipe: balanced class weights, a fixed 100 boosting rounds, seed 42, and the clade's
# final-classifier hyperparameters from final_model_training_record.json (no re-tuning per fold; the gene set is fixed
# to the final list).
# Folds: one per study (Assembly Submitter) with >= min_genomes genomes in the nine classes; held out = all genomes of
# that study. Baseline: per study, `draws` random folds with the same number of genomes per class (sampled from all
# genomes of that class), same recipe.
#
# Inputs (under 00_data/):
#   Model_Input/Clade<X>/testTrainMetadata.csv
#   Model_Input/{full_labelled.parquet, full_labelled_ids.csv, comprehensive_split_metadata.csv}
#   Final_Genes/Clade<X>/shap_genes_of_interest_blocked_model.csv      (final gene list)
#   Final_Classifier/Clade<X>/final_model_training_record.json
# Outputs (Study_Tests/Clade<X>/):
#   folds.csv, predictions.csv (one row per held-out genome and fold), DONE (marker)
# Summaries: 02_summarize.py, 04_within_fold_auroc.py.
# Environment variable: ENV_ATTRIBUTION_DATA (directory containing 00_data). Requires numpy, pandas, xgboost, pyarrow,
#   scikit-learn.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/studyHeldOut/01_study_folds.py A|B [min_genomes=20] [workers=10] [threads=10] [draws=5]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc
import final_classifier_fit_evaluate as ff

# ============================================================================
# Command-Line Arguments and Paths
# ============================================================================
clade = sys.argv[1]
# minimum genomes for a study to become a fold
NMIN = int(sys.argv[2]) if len(sys.argv) > 2 else 20
# parallel worker processes (one fold per task)
WORK = int(sys.argv[3]) if len(sys.argv) > 3 else 10
# threads per model fit
THR = int(sys.argv[4]) if len(sys.argv) > 4 else 10
# random matched folds per study
DRAWS = int(sys.argv[5]) if len(sys.argv) > 5 else 5

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
# joint presence/absence matrix full_labelled.parquet and its ids
Q = str(DATA_ROOT / "Model_Input") + "/"
CFG = {
    c: dict(
        meta=str(DATA_ROOT / "Model_Input" / f"Clade{c}" / "testTrainMetadata.csv"),
        genes=str(DATA_ROOT / "Final_Genes" / f"Clade{c}" / "shap_genes_of_interest_blocked_model.csv"),
        rec=str(DATA_ROOT / "Final_Classifier" / f"Clade{c}" / "final_model_training_record.json"),
    )
    for c in "AB"
}[clade]
out = DATA_ROOT / "Study_Tests" / f"Clade{clade}"
out.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Fit Recipe
# ============================================================================
# Class list, hyperparameters and gene list come from the training record.
rec = json.loads(Path(CFG["rec"]).read_text())
classes = rec["classes"]
HP = rec["tuned_params"]
# fixed number of boosting rounds in every fold
fc.ROUNDS = 100
# balanced class weights
fc.WEIGHTS = True

# ============================================================================
# Load Genomes and the Fixed Gene Set
# ============================================================================
# Train + Monitor genomes (rows) and the fixed gene set (columns of X; 0/1 presence/absence).
meta, X, genes = ff.load_rows(
    SimpleNamespace(
        meta=CFG["meta"],
        genes=CFG["genes"],
        matrix=Q + "full_labelled.parquet",
        ids=Q + "full_labelled_ids.csv",
    ),
    ["Train", "Monitor"],
)
assert genes == rec["genes"] and not (meta.Test_Train == "Test").any()

# ---- Attach the study (Assembly Submitter) of each genome ----
# Genome IDs use '_' in the model tables and '.' in the split metadata, hence the replace().
sub = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Assembly Submitter"],
    low_memory=False,
)
sub["Genome"] = sub.Genome_ID.astype(str).str.replace(".", "_", regex=False)
meta = meta.merge(sub[["Genome", "Assembly Submitter"]], on="Genome", how="left")
assert meta["Assembly Submitter"].notna().all()

# ============================================================================
# Class Labels, Studies and Folds
# ============================================================================
# Integer class labels, study labels, and the list of studies large enough to hold out.
# class index per genome
y = np.array([classes.index(fc.NICHE_MAP[n]) for n in meta.Niche])
# study per genome
S = meta["Assembly Submitter"].values
nc = len(classes)
cnt = pd.Series(S).value_counts()
subs = list(cnt[cnt >= NMIN].index)
print(
    f"Clade {clade}: {len(meta)} genomes, {len(genes)} genes, {len(cnt)} submitters, {len(subs)} with >= {NMIN} genomes "
    f"({int(cnt[subs].sum())} genomes)",
    flush=True,
)


def folds():
    """Yield (study, fold type, draw number, held-out row indices): the study fold (draw 0), then DRAWS random folds."""
    for s in subs:
        H = np.flatnonzero(S == s)
        yield (s, "submitter", 0, H)

        for k in range(1, DRAWS + 1):
            # Random baseline: for each class, sample as many genomes (from all genomes of that class) as the study holds out.
            rng = np.random.default_rng(k * 7919 + subs.index(s))
            R = []
            for c in range(nc):
                n = int((y[H] == c).sum())
                pool = np.flatnonzero(y == c)
                R.append(rng.choice(pool, min(n, len(pool)), replace=False) if n else np.array([], int))
            yield (s, "random", k, np.concatenate(R))


def run(f):
    """Fit on all genomes outside the held-out set and predict class probabilities for the held-out genomes."""
    s, kind, k, H = f
    tr = np.setdiff1d(np.arange(len(y)), H)
    # seed 42
    m = fc.fit(HP, X[tr], y[tr], None, None, nc, THR, 42)
    # rows = held-out genomes, columns = classes
    P = m.predict(__import__("xgboost").DMatrix(X[H]), iteration_range=(0, 100))
    ntr = np.bincount(y[tr], minlength=nc)

    # predictions: one row per held-out genome with identifying columns, true and predicted class, then one probability per class
    d = pd.DataFrame(P, columns=classes)
    d.insert(0, "Genome", meta.Genome.values[H])
    d.insert(1, "submitter", s)
    d.insert(2, "fold_type", kind)
    d.insert(3, "draw", k)
    d.insert(4, "true", [classes[i] for i in y[H]])
    d.insert(5, "pred", [classes[i] for i in P.argmax(1)])

    # fold record: sizes and per-class counts of training and held-out genomes
    return d, dict(
        submitter=s,
        fold_type=kind,
        draw=k,
        n_heldout=len(H),
        n_train=len(tr),
        **{f"train_{c}": int(ntr[i]) for i, c in enumerate(classes)},
        **{f"held_{c}": int((y[H] == i).sum()) for i, c in enumerate(classes)},
    )


# ============================================================================
# Run All Folds and Write Outputs
# ============================================================================
if __name__ == "__main__":
    import multiprocessing as mp

    fl = list(folds())
    print(len(fl), "fits", flush=True)

    res = []
    with ProcessPoolExecutor(WORK, mp_context=mp.get_context("fork")) as ex:
        for i, r in enumerate(ex.map(run, fl)):
            res.append(r)
            if i % 10 == 0:
                print(f"{i + 1}/{len(fl)}", flush=True)

    # ---- Write outputs ----
    pd.concat([r[0] for r in res]).to_csv(out / "predictions.csv", index=False)
    pd.DataFrame([r[1] for r in res]).to_csv(out / "folds.csv", index=False)
    (out / "DONE").write_text("done\n")
    print("done")
