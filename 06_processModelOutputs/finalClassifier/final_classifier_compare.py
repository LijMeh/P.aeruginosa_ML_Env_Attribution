#!/usr/bin/env python3
# ============================================================================
# Final Classifier: Defaults versus Optuna (Nested Cross-Validation)
# ============================================================================
# Final classifier, defaults versus Optuna: nested 5-fold cross-validation on the Train and Monitor genomes (never the
# Test group).
#
# Outer folds hold out whole genomovars (StratifiedGroupKFold on class, grouped by genomovar). Inside each outer fold a
# monitor set of whole genomovars (about 10% of the outer-training genomes) is kept out of the tree fitting and used only
# for early stopping. Arm D fits the default parameters (max_depth 6, eta 0.3, up to --rounds (default 200) rounds, 20
# early-stopping rounds). Arm T runs Optuna (TPE, seed 42, baseline first, N trials) on the outer-training genomes
# without the monitor set, scored by the median accuracy over 5 inner folds grouped by genomovar, then refits the best
# parameters with the same early stopping. Both arms predict the held-out outer fold.
#
# Inputs:
#   --meta    columns Genome, Niche, Genomovar_Cluster, Test_Train (Train / Monitor / Test)
#   --genes   column gene
#   --matrix  parquet with one column per gene (rows in the order of ids, column strain_id)
#   --ids     genome IDs of the matrix rows
#   Rows labelled Test are never read from the matrix.
# Outputs (in --out): per-genome predictions, per-class accuracy by arm, tuned parameters, a report.
#   --folds runs only the listed outer folds (several processes can share one --out); the tables are written once all
#   folds exist.
# Run from the repository root:
#   python 06_processModelOutputs/finalClassifier/final_classifier_compare.py --meta testTrainMetadata.csv --genes genes.csv
#     --matrix matrix.parquet --ids ids.csv --out DIR [--trials 25] [--outer 5] [--threads 16] [--seed 42] [--rounds 200]
#     [--folds 0,1]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import argparse
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import xgboost as xgb
import optuna as opt
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import f1_score

# ============================================================================
# Constants
# ============================================================================

# NICHE_MAP: Niche label in the metadata -> environment class used by the classifier (several spellings of the same
# niche are accepted; niches not listed are excluded). Also imported by other scripts.
NICHE_MAP = {
    "Bronchiectasis": "Bronchiectasis",
    "CF": "Adult CF",
    "early.CF": "Pediatric CF",
    "Early CF": "Pediatric CF",
    "Urinary": "Urinary",
    "Wound": "Wound",
    "Blood": "Blood",
    "Aquatic": "Aquatic",
    "Ocean": "Aquatic",
    "Hospital Environment": "Hospital",
    "Hospital.Environment": "Hospital",
    "Rectal/Feces": "Fecal",
    "Rectal-Feces": "Fecal",
}

# the default XGBoost settings used as the untuned arm (D)
DEFAULTS = {"max_depth": 6, "learning_rate": 0.3}

# BASELINE: untuned parameter values entered as the first Optuna trial; the near-zero values (1e-8) are the lower bounds
# of the search ranges in sample().
BASELINE = {
    "learning_rate": 0.3,
    "max_depth": 6,
    "min_child_weight": 1,
    "gamma": 1e-8,
    "subsample": 1.0,
    "colsample_bytree": 1.0,
    "reg_lambda": 1.0,
    "alpha": 1e-8,
    "scale_pos_weight": 1.0,
}

ROUNDS, STOP = 200, 20  # ROUNDS is replaced by --rounds
WEIGHTS = False  # replaced by --class-weights (balanced sample weights, because the classes differ in size)


# ============================================================================
# Functions
# ============================================================================

# ---- Load the training data ----
def load(args):
    """Read metadata, gene list and presence/absence matrix; keep Train and Monitor genomes only (Test genomes are never loaded).

    Returns meta (one row per genome), X (genomes x genes, float32 0/1), y (class index per genome), the sorted class names and the gene names.
    """
    meta = pd.read_csv(args.meta)
    meta["Genome"] = meta.Genome.astype(str).str.replace(".", "_", regex=False)    # matrix IDs use '_'
    meta = meta[meta.Niche.isin(NICHE_MAP) & meta.Test_Train.isin(["Train", "Monitor"])].copy()
    assert not (meta.Test_Train == "Test").any()

    genes = list(pd.read_csv(args.genes).gene.unique())
    ids = pd.read_csv(args.ids).strain_id.astype(str).str.strip().tolist()
    pos = {g: i for i, g in enumerate(ids)}    # genome ID -> row of the matrix
    lost = int((~meta.Genome.isin(pos)).sum())
    assert lost == 0, f"{lost} metadata genomes are not in the matrix ids"

    meta = meta.reset_index(drop=True)
    cols = pq.read_table(args.matrix, columns=genes)
    X = np.column_stack([cols.column(g).to_numpy() for g in genes]).astype(np.float32)[[pos[g] for g in meta.Genome]]
    classes = sorted(set(NICHE_MAP[n] for n in meta.Niche))
    y = np.array([classes.index(NICHE_MAP[n]) for n in meta.Niche])
    return meta, X, y, classes, genes


# ---- XGBoost parameters ----
def params(hp, nclass, nthread, seed):
    """XGBoost parameters: multi-class probabilities (softprob), log-loss for early stopping, histogram tree method; hp holds the tuned values."""
    return {
        "objective": "multi:softprob",
        "num_class": nclass,
        "eval_metric": "mlogloss",
        "tree_method": "hist",
        "nthread": nthread,
        "seed": seed,
        "verbosity": 0,
        **hp,
    }


# ---- Training matrix ----
def dm_of(X, y):
    """DMatrix of the training data; with --class-weights each genome gets a weight inversely proportional to its class size."""
    if WEIGHTS:
        from sklearn.utils.class_weight import compute_sample_weight
        return xgb.DMatrix(X, label=y, weight=compute_sample_weight(class_weight="balanced", y=y))
    return xgb.DMatrix(X, label=y)


# ---- Model fitting ----
def fit(hp, Xa, ya, Xm, ym, nclass, nthread, seed):
    """Train a model on (Xa, ya). With a monitor set (Xm, ym), stop early when its log-loss has not improved for STOP rounds.

    Without a monitor set, train exactly ROUNDS rounds and record the last round as best_iteration.
    """
    if Xm is None:
        m = xgb.train(params(hp, nclass, nthread, seed), dm_of(Xa, ya), num_boost_round=ROUNDS, verbose_eval=False)
        m.set_attr(best_iteration=str(ROUNDS - 1))
        return m

    da, dm = dm_of(Xa, ya), xgb.DMatrix(Xm, label=ym)
    m = xgb.train(
        params(hp, nclass, nthread, seed),
        da,
        num_boost_round=ROUNDS,
        evals=[(da, "train"), (dm, "monitor")],
        early_stopping_rounds=STOP,
        verbose_eval=False,
    )
    return m


# ---- Prediction ----
def predict(m, X):
    """Predicted class index per row, using only the boosting rounds up to the best iteration."""
    return m.predict(xgb.DMatrix(X), iteration_range=(0, m.best_iteration + 1)).argmax(axis=1)


# ---- Monitor split ----
def monitor_split(groups, rng, frac=0.10):
    """Boolean mask selecting whole genomovars (random order) until about `frac` of the genomes are covered; used as the early-stopping monitor set."""
    gv = np.array(sorted(set(groups)))
    order = rng.permutation(gv)
    size = pd.Series(groups).value_counts()
    need = frac * len(groups)
    take, n = [], 0
    for g in order:
        if n >= need:
            break
        take.append(g)
        n += int(size[g])
    return np.isin(groups, take)


# ---- Optuna search space ----
def sample(trial):
    """Optuna search space. Learning rate and the regularisation terms are sampled on a log scale because they span orders of magnitude."""
    return {
        "learning_rate": trial.suggest_float("learning_rate", 0.01, 0.3, log=True),
        "max_depth": trial.suggest_int("max_depth", 3, 20),
        "min_child_weight": trial.suggest_int("min_child_weight", 1, 10),
        "gamma": trial.suggest_float("gamma", 1e-8, 1.0, log=True),
        "subsample": trial.suggest_float("subsample", 0.5, 1.0),
        "colsample_bytree": trial.suggest_float("colsample_bytree", 0.5, 1.0),
        "reg_lambda": trial.suggest_float("reg_lambda", 1e-8, 1.0, log=True),
        "alpha": trial.suggest_float("alpha", 1e-8, 1.0, log=True),
        "scale_pos_weight": trial.suggest_float("scale_pos_weight", 1e-3, 1.0, log=True),
    }


# ---- Optuna tuning ----
def tune(Xf, yf, gf, Xm, ym, nclass, trials, nthread, seed, objective_metric="accuracy"):
    """Optuna (TPE) search on the genomes (Xf, yf), scored inside 5 inner folds that keep whole genomovars (gf) together.

    Each trial's score is the median over the 5 inner folds of accuracy (or macro F1). The baseline parameters are the first trial.
    Returns the best parameters, the best score and the baseline's score.
    """
    inner = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed).split(Xf, yf, gf))

    def objective(trial):
        hp = sample(trial)
        acc = []
        for a, v in inner:
            m = fit(hp, Xf[a], yf[a], Xm, ym, nclass, nthread, seed)
            pv = predict(m, Xf[v])
            acc.append(
                float(f1_score(yf[v], pv, average="macro", zero_division=0))
                if objective_metric == "macro_f1"
                else float(np.mean(pv == yf[v]))
            )
        return float(np.median(acc))

    opt.logging.set_verbosity(opt.logging.WARNING)
    study = opt.create_study(direction="maximize", sampler=opt.samplers.TPESampler(seed=seed))
    study.enqueue_trial(BASELINE)
    study.optimize(objective, n_trials=trials, n_jobs=1)
    return study.best_params, study.best_value, study.trials[0].value


# ---- Markdown table ----
def md(d):
    """Render a DataFrame as a Markdown table."""
    return "\n".join(
        ["| " + " | ".join(map(str, d.columns)) + " |", "|" + "---|" * len(d.columns)]
        + ["| " + " | ".join(map(str, r)) + " |" for r in d.itertuples(index=False)]
    )


# ============================================================================
# Main
# ============================================================================
def main():
    # ---- Arguments and data ----
    ap = argparse.ArgumentParser()
    [ap.add_argument(f"--{k}", required=True) for k in ("meta", "genes", "matrix", "ids", "out")]
    ap.add_argument("--trials", type=int, default=25)
    ap.add_argument("--outer", type=int, default=5)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--rounds", type=int, default=200)
    ap.add_argument("--folds", default="")
    args = ap.parse_args()

    global ROUNDS
    ROUNDS = args.rounds
    out = Path(args.out)
    (out / "folds").mkdir(parents=True, exist_ok=True)

    meta, X, y, classes, genes = load(args)
    g = meta.Genomovar_Cluster.values    # genomovar of each genome; whole genomovars stay together in a fold
    nc = len(classes)
    print(f"genomes {len(meta)} | genes {len(genes)} | classes {nc} | genomovars {len(set(g))}", flush=True)

    # ---- Outer folds: arm D (defaults) and arm T (tuned) on each ----
    outer = list(StratifiedGroupKFold(n_splits=args.outer, shuffle=True, random_state=args.seed).split(X, y, g))
    todo = [int(x) for x in args.folds.split(",")] if args.folds else list(range(args.outer))
    for i, (tr, te) in enumerate(outer):
        if i not in todo:
            continue
        f = out / "folds" / f"fold{i}.json"    # one result file per fold, so folds can be run in separate processes
        if f.exists():
            print(f"fold {i} already done", flush=True)
            continue
        t0 = time.time()

        # fi: genomes used to fit the trees; mi: monitor genomovars used only for early stopping; te: held-out outer fold.
        mon = monitor_split(g[tr], np.random.default_rng(args.seed + i))
        fi, mi = tr[~mon], tr[mon]

        # Arm D: default parameters
        mD = fit(DEFAULTS, X[fi], y[fi], X[mi], y[mi], nc, args.threads, args.seed)
        pD = predict(mD, X[te])

        # Arm T: Optuna-tuned parameters, refitted with the same early stopping
        best, bval, base = tune(X[fi], y[fi], g[fi], X[mi], y[mi], nc, args.trials, args.threads, args.seed)
        mT = fit(best, X[fi], y[fi], X[mi], y[mi], nc, args.threads, args.seed)
        pT = predict(mT, X[te])

        rec = {
            "fold": i,
            "n_fit": int(len(fi)),
            "n_monitor": int(len(mi)),
            "n_held_out": int(len(te)),
            "held_out_genomovars": int(len(set(g[te]))),
            "best_iteration_D": int(mD.best_iteration),
            "best_iteration_T": int(mT.best_iteration),
            "optuna_best_inner_accuracy": bval,
            "optuna_baseline_inner_accuracy": base,
            "tuned_params": best,
            "genomes": meta.Genome.values[te].tolist(),
            "true": y[te].tolist(),
            "pred_D": pD.tolist(),
            "pred_T": pT.tolist(),
            "seconds": round(time.time() - t0),
        }
        f.write_text(json.dumps(rec))
        print(
            f"fold {i}: held-out {len(te)} genomes, D acc {np.mean(pD == y[te]):.3f}, "
            f"T acc {np.mean(pT == y[te]):.3f}, {rec['seconds']} s",
            flush=True,
        )

    # ---- Summary tables (written only when every outer fold has a result file) ----
    missing = [i for i in range(args.outer) if not (out / "folds" / f"fold{i}.json").exists()]
    if missing:
        print(f"folds still missing: {missing}; tables are written when all folds are done", flush=True)
        return
    recs = [json.loads((out / "folds" / f"fold{i}.json").read_text()) for i in range(args.outer)]

    # predictions.csv: one row per genome with its true class and the predictions of arm D and arm T.
    P = pd.DataFrame([
        {"fold": r["fold"], "Genome": a, "true": classes[t], "pred_D": classes[d], "pred_T": classes[q]}
        for r in recs
        for a, t, d, q in zip(r["genomes"], r["true"], r["pred_D"], r["pred_T"])
    ])
    P.to_csv(out / "predictions.csv", index=False)

    # per-class accuracy = share of the class's held-out genomes predicted correctly; the last row pools all genomes.
    rows = []
    for c in classes + ["ALL (overall, reference only)"]:
        s = P if c.startswith("ALL") else P[P.true == c]
        rows.append({
            "class": c,
            "genomes": len(s),
            "acc_D": float(np.mean(s.pred_D == s.true)),
            "acc_T": float(np.mean(s.pred_T == s.true)),
        })
    pc = pd.DataFrame(rows)
    pc["T_minus_D"] = pc.acc_T - pc.acc_D
    pc.to_csv(out / "per_class_accuracy.csv", index=False)

    # per_fold.csv: fold sizes, best iterations, Optuna scores and the tuned parameters of each fold
    pf = pd.DataFrame([
        {
            k: r[k]
            for k in (
                "fold", "n_fit", "n_monitor", "n_held_out", "held_out_genomovars", "best_iteration_D", "best_iteration_T",
                "optuna_best_inner_accuracy", "optuna_baseline_inner_accuracy", "seconds",
            )
        } | r["tuned_params"]
        for r in recs
    ])
    pf.to_csv(out / "per_fold.csv", index=False)

    # report.md: the two tables above in Markdown
    (out / "report.md").write_text(
        "# Defaults (D) vs Optuna (T): nested CV on Train and Monitor genomes\n"
        "Accuracy = share of the class's held-out genomes predicted correctly (whole genomovars held out).\n\n"
        + md(pc.round(3))
        + "\n\n## Per fold\n"
        + md(pf.round(3))
        + "\n"
    )
    print(pc.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
