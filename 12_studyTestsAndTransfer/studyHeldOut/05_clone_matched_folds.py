#!/usr/bin/env python3
# ============================================================================
# Clone-matched baseline for the study-held-out folds
# ============================================================================
# Clone-matched baseline for the study-held-out folds, for one clade.
# For each study fold (>= 20 genomes), per class c with n_c held-out genomes: add random whole clone clusters
# (restricted to the genomes of class c) while the total stays <= n_c (greedy, random order); the held-out fold is the
# union over classes.
# The baseline therefore holds out whole clones (no clone is split between training and held-out genomes of that class)
# with about the same number of genomes per class as the study fold; achieved and target counts are saved in
# folds_clone.csv.
# Same recipe as 01_study_folds.py (balanced weights, fixed 100 rounds, seed 42, the clade's final-classifier
# hyperparameters; Train and Monitor genomes only).
#
# Inputs: as 01_study_folds.py, plus Study_Tests/Clade<X>/{folds.csv, predictions.csv} from that script.
# Outputs:
#   Study_Tests/Clade<X>/clone_matched/{predictions.csv, folds.csv}   the study-fold rows of 01_study_folds.py plus the
#                                       clone-matched rows labelled fold_type 'random' (so that 02_summarize.py and
#                                       04_within_fold_auroc.py run on argument '<clade>_clone'), DONE (marker)
#   Study_Tests/Clade<X>/folds_clone.csv
# Environment variable: ENV_ATTRIBUTION_DATA. Requires numpy, pandas, xgboost, pyarrow, scikit-learn.
# Run from the repository root (run 01_study_folds.py first):
#   python 12_studyTestsAndTransfer/studyHeldOut/05_clone_matched_folds.py A|B [workers=10] [threads=10] [draws=5]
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
# parallel worker processes (one fold per task)
WORK = int(sys.argv[2]) if len(sys.argv) > 2 else 10
# threads per model fit
THR = int(sys.argv[3]) if len(sys.argv) > 3 else 10
# clone-matched random folds per study fold
DRAWS = int(sys.argv[4]) if len(sys.argv) > 4 else 5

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
base = DATA_ROOT / "Study_Tests" / f"Clade{clade}"
out = base / "clone_matched"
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
assert genes == rec["genes"]

# ---- Attach the clone cluster of each genome ----
# Genome IDs use '_' in the model tables and '.' in the split metadata, hence the replace().
cm = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Clone_Cluster"],
    low_memory=False,
)
cm["Genome"] = cm.Genome_ID.astype(str).str.replace(".", "_", regex=False)
meta = meta.merge(cm[["Genome", "Clone_Cluster"]], on="Genome", how="left")
assert meta.Clone_Cluster.notna().all()

# ============================================================================
# Class Labels, Clone Clusters and the Study Folds to Be Matched
# ============================================================================
# class index per genome
y = np.array([classes.index(fc.NICHE_MAP[n]) for n in meta.Niche])
nc = len(classes)
# clone cluster per genome
CL = meta.Clone_Cluster.values

SF = pd.read_csv(base / "folds.csv")
SF = SF[SF.fold_type == "submitter"]
subs = list(SF.submitter)

# units[c] = list of clone clusters of class c; each is an array of row indices (a clone is only moved as a whole)
units = [[np.flatnonzero((y == c) & (CL == u)) for u in np.unique(CL[y == c])] for c in range(nc)]


def folds():
    """Yield (study, 'random', draw number, held-out row indices): clone-matched folds for each study fold."""
    for i, r in enumerate(SF.to_dict("records")):
        # target number of held-out genomes per class
        tgt = [int(r[f"held_{c}"]) for c in classes]

        for k in range(1, DRAWS + 1):
            rng = np.random.default_rng(k * 104729 + i)
            H = []
            for c in range(nc):
                if tgt[c] == 0:
                    continue
                # Greedy fill: take whole clone clusters of class c in random order while the total stays <= target.
                acc = 0
                for j in rng.permutation(len(units[c])):
                    u = units[c][j]
                    if acc + len(u) <= tgt[c]:
                        H.append(u)
                        acc += len(u)
                    if acc == tgt[c]:
                        break
            yield (r["submitter"], "random", k, np.concatenate(H))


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
    cl_tr = set(CL[tr])

    # fold record; share_clone_in_training = fraction of held-out genomes whose clone cluster also occurs in the training genomes
    return d, dict(
        submitter=s,
        fold_type=kind,
        draw=k,
        n_heldout=len(H),
        n_train=len(tr),
        share_clone_in_training=float(np.mean([c in cl_tr for c in CL[H]])),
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
    # folds_clone.csv holds only the clone-matched folds; clone_matched/ combines the study-fold rows with the clone-matched rows.
    newF = pd.DataFrame([r[1] for r in res])
    newF.to_csv(base / "folds_clone.csv", index=False)
    P0 = pd.read_csv(base / "predictions.csv")
    F0 = pd.read_csv(base / "folds.csv")
    pd.concat([P0[P0.fold_type == "submitter"]] + [r[0] for r in res]).to_csv(out / "predictions.csv", index=False)
    pd.concat([F0[F0.fold_type == "submitter"], newF]).to_csv(out / "folds.csv", index=False)
    (out / "DONE").write_text("done\n")
    print("done")
