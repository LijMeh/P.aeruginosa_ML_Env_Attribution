#!/usr/bin/env python3
# ============================================================================
# Final Classifier with Optuna-Tuned Parameters (Fit and Evaluate Phases)
# ============================================================================
# Final classifier with Optuna-tuned parameters, in two phases.
#
# fit:      tunes on the Train genomes (Optuna: TPE with --seed, baseline first, --trials trials, median over 5 inner
#           folds grouped by genomovar of the --objective metric, accuracy or macro F1), then refits the best parameters
#           and saves the model, the parameters and a training record. Test rows are never read.
#           Default design: early stopping (20 rounds, up to --rounds) on a Monitor set of whole Train genomovars, the
#           final model trains on the Train genomes only.
#           --no-monitor: Train and Monitor genomes together train the model for exactly --rounds rounds, no early
#           stopping.
#           --class-weights: balanced sample weights (compute_sample_weight("balanced")) in the tuning folds and the
#           final fit.
#           --defaults: skips tuning and uses the default parameters (max_depth 6, eta 0.3).
# evaluate: loads the saved model and predicts the Test genomes once (refuses a second evaluation of the same output
#           folder unless --allow-repeat); writes the files read by the figure scripts in 07_plotsAndStats into --out:
#             final_model_test_metrics.csv  test-set metrics with true and predicted labels
#             final_model_fpr.csv, final_model_tpr.csv  ROC curve points per environment
#             final_model_raw_probs.csv  predicted probability per test genome and environment
#           The fit phase writes final_model.ubj and final_model_training_record.json into --out.
#
# Standard locations ($ENV_ATTRIBUTION_DATA/00_data/):
#   --out    Final_Classifier/Clade<X>
#   --genes  Final_Genes/Clade<X>/shap_genes_of_interest_blocked_model.csv
#   --meta   Model_Input/Clade<X>/testTrainMetadata.csv
#   run_final_classifier.sh sets all of them.
# Uses the helpers of final_classifier_compare.py (same folder).
# Run from the repository root:
#   python 06_processModelOutputs/finalClassifier/final_classifier_fit_evaluate.py {fit|evaluate} --meta testTrainMetadata.csv
#     --genes genes.csv --matrix matrix.parquet --ids ids.csv --out DIR [--trials 25] [--threads 30] [--rounds 1000]
#     [--seed 42] [--defaults] [--objective accuracy|macro_f1] [--no-monitor] [--class-weights]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import argparse
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import xgboost as xgb
from sklearn.metrics import f1_score, accuracy_score, balanced_accuracy_score, roc_curve

sys.path.insert(0, str(Path(__file__).resolve().parent))
import final_classifier_compare as fc    # NICHE_MAP, DEFAULTS, tune(), fit() and the module settings ROUNDS / WEIGHTS


# ============================================================================
# Functions
# ============================================================================

# ---- Load genomes and their presence/absence rows ----
def load_rows(args, groups):
    """Load the genomes whose Test_Train value is in `groups`, with their presence/absence rows.

    Returns meta (one row per genome), X (genomes x genes, float32 0/1) and the gene names.
    Only the requested groups are read from the matrix, so the fit phase never touches Test genomes.
    """
    meta = pd.read_csv(args.meta)
    meta["Genome"] = meta.Genome.astype(str).str.replace(".", "_", regex=False)    # matrix IDs use '_'
    meta = meta[meta.Niche.isin(fc.NICHE_MAP) & meta.Test_Train.isin(groups)].copy()

    genes = list(pd.read_csv(args.genes).gene.unique())
    ids = pd.read_csv(args.ids).strain_id.astype(str).str.strip().tolist()
    pos = {g: i for i, g in enumerate(ids)}    # genome ID -> row of the matrix
    lost = int((~meta.Genome.isin(pos)).sum())
    assert lost == 0, f"{lost} metadata genomes are not in the matrix ids"

    meta = meta.reset_index(drop=True)
    cols = pq.read_table(args.matrix, columns=genes)
    X = np.column_stack([cols.column(g).to_numpy() for g in genes]).astype(np.float32)[[pos[g] for g in meta.Genome]]
    return meta, X, genes


# ---- Class order ----
def classes_of(args):
    """Sorted environment classes present among the Train and Monitor genomes (defines the class order of the model)."""
    m = pd.read_csv(args.meta)
    m = m[m.Niche.isin(fc.NICHE_MAP) & m.Test_Train.isin(["Train", "Monitor"])]
    return sorted(set(fc.NICHE_MAP[n] for n in m.Niche))


# ---- Fit phase ----
def fit_phase(args):
    # ---- Load Train / Monitor genomes ----
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    classes = classes_of(args)
    fc.ROUNDS = args.rounds
    fc.WEIGHTS = args.class_weights
    meta, X, genes = load_rows(args, ["Train", "Monitor"])
    assert not (meta.Test_Train == "Test").any()
    y = np.array([classes.index(fc.NICHE_MAP[n]) for n in meta.Niche])    # class index per genome
    g = meta.Genomovar_Cluster.values                                      # whole genomovars stay together in the tuning folds

    # tr: genomes that fit the trees; mo: monitor genomes used only for early stopping (None with --no-monitor).
    tr, mo = np.flatnonzero(meta.Test_Train == "Train"), np.flatnonzero(meta.Test_Train == "Monitor")
    nc = len(classes)
    if args.no_monitor:
        tr, mo = np.concatenate([tr, mo]), None
    print(f"Train {len(tr)} | Monitor {0 if mo is None else len(mo)} | genes {len(genes)} | classes {nc}", flush=True)

    # ---- Tune (or use the defaults) and refit ----
    best, bval, base = (
        (dict(fc.DEFAULTS), None, None)
        if args.defaults
        else fc.tune(
            X[tr], y[tr], g[tr],
            None if mo is None else X[mo],
            None if mo is None else y[mo],
            nc, args.trials, args.threads, args.seed, args.objective,
        )
    )
    model = fc.fit(
        best, X[tr], y[tr],
        None if mo is None else X[mo],
        None if mo is None else y[mo],
        nc, args.threads, args.seed,
    )
    model.save_model(str(out / "final_model.ubj"))

    # ---- Training record (read by the evaluate phase) ----
    rec = {
        "n_train": int(len(tr)),
        "n_monitor": 0 if mo is None else int(len(mo)),
        "no_monitor": bool(args.no_monitor),
        "n_genes": len(genes),
        "genes": genes,
        "classes": classes,
        "tuned_params": best,
        "optuna_best_inner_accuracy": bval,
        "optuna_baseline_inner_accuracy": base,
        "best_iteration": int(model.best_iteration),
        "rounds_trained": int(model.num_boosted_rounds()),
        "trials": 0 if args.defaults else args.trials,
        "objective": args.objective,
        "class_weights": bool(args.class_weights),
        "defaults_only": bool(args.defaults),
        "rounds_cap": args.rounds,
        "seed": args.seed,
    }
    (out / "final_model_training_record.json").write_text(json.dumps(rec, indent=1))
    print("fit done:", {k: v for k, v in rec.items() if k not in ("genes", "classes")}, flush=True)


# ---- Evaluate phase ----
def evaluate_phase(args):
    # ---- Guard: the Test genomes are evaluated once per output folder ----
    out = Path(args.out)
    rec = json.loads((out / "final_model_training_record.json").read_text())
    classes = rec["classes"]
    flag = out / "TEST_EVALUATED"
    if flag.exists() and not args.allow_repeat:
        sys.exit("Test set was already evaluated for this model (TEST_EVALUATED exists); refusing to evaluate again.")

    # ---- Predict the Test genomes ----
    # P: rows = Test genomes, columns = classes (in the order of rec["classes"]); each row is a probability distribution (sums to 1).
    meta, X, genes = load_rows(args, ["Test"])
    assert genes == rec["genes"] and (meta.Test_Train == "Test").all()
    model = xgb.Booster()
    model.load_model(str(out / "final_model.ubj"))
    P = model.predict(xgb.DMatrix(X), iteration_range=(0, rec["best_iteration"] + 1))
    assert P.shape == (len(meta), len(classes)) and np.allclose(P.sum(axis=1), 1, atol=1e-4)
    assert set(fc.NICHE_MAP[n] for n in meta.Niche) <= set(classes)
    y = np.array([classes.index(fc.NICHE_MAP[n]) for n in meta.Niche])
    pred = P.argmax(axis=1)
    nc = len(classes)
    lst = lambda v: "[" + ", ".join(f"'{classes[i]}'" for i in v) + "]"    # class indices -> list of class names written as text

    # ---- Test-set metrics ----
    # "Micro F1" is the support-weighted F1 (average="weighted"). Balanced accuracy is chance-adjusted (adjusted=True):
    # 0 = chance level, 1 = perfect.
    pd.DataFrame({
        "Micro F1": [f1_score(y, pred, average="weighted")],
        "Macro F1": [f1_score(y, pred, average="macro")],
        "Accuracy": [accuracy_score(y, pred)],
        "Balanced Accuracy": [balanced_accuracy_score(y, pred, adjusted=True)],
        "True Labels": [lst(y)],
        "Predicted Labels": [lst(pred)],
    }).to_csv(out / "final_model_test_metrics.csv", index=False)

    # ---- ROC curves (one-vs-rest per class) ----
    # Curves have different lengths; pad with NaN so each class is one column.
    curves = {c: roc_curve((y == i).astype(int), P[:, i], drop_intermediate=False) for i, c in enumerate(classes)}
    n = max(len(v[0]) for v in curves.values())
    pad = lambda v: np.concatenate([v, np.full(n - len(v), np.nan)])
    pd.DataFrame({c: pad(v[0]) for c, v in curves.items()}).to_csv(out / "final_model_fpr.csv")
    pd.DataFrame({c: pad(v[1]) for c, v in curves.items()}).to_csv(out / "final_model_tpr.csv")

    # ---- Per-genome probabilities and the evaluated-once marker ----
    rp = pd.DataFrame(P, columns=classes)
    rp.insert(0, "Genome_IDs", meta.Genome.values)
    rp.to_csv(out / "final_model_raw_probs.csv", index=False)
    flag.write_text("evaluated once\n")

    print(
        f"Test genomes {len(meta)} | accuracy {accuracy_score(y, pred):.4f} | "
        f"macro F1 {f1_score(y, pred, average='macro'):.4f} | "
        f"balanced accuracy (adjusted) {balanced_accuracy_score(y, pred, adjusted=True):.4f}"
    )


# ============================================================================
# Command-Line Entry Point
# ============================================================================
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["fit", "evaluate"])
    [ap.add_argument(f"--{k}", required=True) for k in ("meta", "genes", "matrix", "ids", "out")]
    ap.add_argument("--trials", type=int, default=25)
    ap.add_argument("--threads", type=int, default=30)
    ap.add_argument("--rounds", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--allow-repeat", action="store_true")
    ap.add_argument("--defaults", action="store_true")
    ap.add_argument("--no-monitor", action="store_true")
    ap.add_argument("--class-weights", action="store_true")
    ap.add_argument("--objective", choices=["accuracy", "macro_f1"], default="accuracy")
    a = ap.parse_args()

    fit_phase(a) if a.phase == "fit" else evaluate_phase(a)
