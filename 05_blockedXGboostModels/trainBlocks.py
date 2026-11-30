"""
Blocked (leave-one-genomovar-out) cross-validation with XGBoost.

For each genomovar a model is trained on the Train-split genomes of all other genomovars
(per-model ANOVA selection of the top-k features, optional Optuna hyperparameter search),
then evaluated on the Train-split genomes of the withheld genomovar only. SHAP values are
computed for the same genomes. Evaluation and SHAP use a plain DMatrix, so results do not
depend on which other genomes are in the matrix.

The driver script sets FEATURES, LABELS, SPLITS, HYPOTHESIS (label remapping), NUM_CLASSES,
MPARAM["num_class"], DROP and SEED as module attributes before calling holdout_loop().
This module is imported by cladeA_drivers/01_run_one.py and cladeB_drivers/01_run_one.py.
Requires: xgboost, scikit-learn, optuna, shap, pandas, pyarrow, pyyaml, tqdm (versions in
environment/ENVIRONMENT.txt).
"""

import json
import yaml
from pathlib import Path
import pandas as pd
import re
import numpy as np
from typing import Optional, Sequence, Callable
import copy
from tqdm import tqdm

import optuna as opt
from optuna.trial import Trial, FrozenTrial
from optuna.study import Study

from sklearn.preprocessing import LabelEncoder
from sklearn.feature_selection import VarianceThreshold, SelectKBest
from sklearn.utils.class_weight import compute_sample_weight
import sklearn.metrics as metrics
import xgboost as xgb
from xgboost import DMatrix, QuantileDMatrix
import shap

DROP = {
    "Niche": ['Ear', 'Sputum', 'Plant', 'Skin', 'Throat', 'Upper.Respiratory'],
    "Cluster": []
    }
FEATURES = Path("")
LABELS = Path("")
SPLITS = Path("")
HYPOTHESIS_FILE = Path("")
OUTPUT = Path("")
SEED = 42        # seed for the fold assignment and for XGBoost (None = not seeded)
TPE_SEED = 42      # seed of the Optuna sampler; None draws a fresh random seed

# --------------------------------------------------------------------
# Data loading
# --------------------------------------------------------------------
def load_data(FEATURES, LABELS, SPLITS):
    """
    Load files once - features are huge so reading is slow
    """
    X = pd.read_parquet(FEATURES).sort_index()
    labels = pd.read_parquet(LABELS).sort_index()
    splits = pd.read_parquet(SPLITS)
    return {
        "Features": X,
        "Labels": labels,
        "Splits": splits
    }

def prep_data(X, labels, splits, drops):
    """
    Make the train and val splits based on the `drop` instructions.
    """
    features = X.columns.to_numpy()

    if drops is not None:
        labels = labels.loc[X.index]
        for l, d in drops.items():
            labels = labels[~labels[l].isin(d)]
        X = X.loc[labels.index]
        splits = splits.loc[labels.index]

    # Make splits
    train_mask = splits["split"] == "Train"
    val_mask = splits["split"] == "Val"
    test_mask = splits["split"] == "Test"

    X_train = X[train_mask].to_numpy()
    y_train = labels[train_mask]
    X_val = X[val_mask].to_numpy()
    y_val = labels[val_mask]
    X_test = X[test_mask].to_numpy()
    y_test = labels[test_mask]
    return {
        "Raw": (X, labels),
        "Train": (X_train, y_train),
        "Val": (X_val, y_val),
        "Test": (X_test, y_test),
        "Features": features
        }

def read_yaml(path: Path):
    path = path.with_suffix(".yaml")
    with path.open("r", encoding="utf-8") as f:
        return yaml.safe_load(f)

if HYPOTHESIS_FILE != Path(""):
    HYPOTHESIS = read_yaml(HYPOTHESIS_FILE)
    NUM_CLASSES = len(set(HYPOTHESIS.values()))
else:
    HYPOTHESIS = {}
    NUM_CLASSES = 1

# Training device
GPU_ID = -1

# Model parameters
MPARAM = {
    "booster": "gbtree",
    "device": "cpu" if GPU_ID < 0 else f"cuda:{GPU_ID}",
    "eval_metric": "mlogloss",
    "objective": "multi:softmax",
    "num_class": NUM_CLASSES,
    "tree_method": "hist",
    "verbosity": 0,
    # ---
    "base_score": None,
    "colsample_bylevel": None,
    "colsample_bynode": None,
    "grow_policy": None,
    "interaction_constraints": None,
    "max_bin": None,
    "max_cat_threshold": None,
    "max_cat_to_onehot": None,
    "max_delta_step": None,
    "max_leaves": None,
    "monotone_constraints": None,
    "multi_strategy": None,
    "num_parallel_tree": None,
    "random_state": None,
    "reg_alpha": None,
    "sampling_method": None,
    "validate_parameters": None,
}

# Dmatrix parameters
DPARAM = {
    "max_bin": None,
    "n_jobs": -1,
}

# Training parameters
TPARAM = {
    "num_boost_round": 100,
    "evals": [],
    "early_stopping_rounds": None,
    "evals_result": {},
    "obj": None,
    "custom_metric": None,
    "verbose_eval": True,
    "callbacks": None,
}

# Default hyperparameters
HPARAM = {
    "optimize":0,
    "learning_rate":1e-2,
    "max_depth":3,
    "min_child_weight":1,
    "gamma":1e-8,
    "subsample":0.5,
    "colsample_bytree":0.5,
    "reg_lambda":1e-8,
    "alpha":1e-8,
    "scale_pos_weight":1e-3,
}

# --------------------------------------------------------------------
# Data processing
# --------------------------------------------------------------------
def label_mapping(HYPOTHESIS, labels):
    remap = {l: HYPOTHESIS.get(l, l) for l in labels["Niche"]}
    classes = sorted(set(HYPOTHESIS.values()))
    le = LabelEncoder().fit(classes)
    encode = lambda c: int(le.transform([c])[0])
    encoder = {l: encode(c) for l, c in remap.items()}
    decoder = {encode(c): c for c in classes}
    return encoder, decoder

def encode_labels(encoder, y):
    return y["Niche"].map(encoder).to_numpy()

def decode_labels(decoder, codes):
    return pd.Series(codes).map(decoder).to_numpy()

def best_features(X, y, encoder, k: int = 20000):
    """Reduce features to top k ANOVA F-scores."""
    # Compute non-constant features.
    non_constant = np.var(np.asarray(X, dtype=np.float64), axis=0) > 0
    X = X[:, non_constant]

    # Compute high ANOVA F-value features
    k = min(k, X.shape[1])
    high_anova_f = SelectKBest(k=k).fit(X, y)
    high_anova_f = high_anova_f.get_support()

    # Intersect features
    nc_subset = non_constant[non_constant]
    nc2anova_map = nc_subset * high_anova_f
    mask = non_constant
    mask[np.where(non_constant)[0]] = nc2anova_map
    return mask

def create_dmatrix(
    X: np.ndarray,
    y: Optional[np.ndarray],
    feature_names: Optional[Sequence[str]] = None,
    weight: Optional[np.ndarray] = None,
    max_bin: Optional[int] = None,
    n_jobs: int = -1,
) -> DMatrix:
    param = {
        "data": X,
        "label": y,
        "feature_names": feature_names,
        "weight": weight,
        "nthread": n_jobs,
    }
    try:
        return QuantileDMatrix(**param, max_bin=max_bin, ref=None)
    except TypeError:
        return DMatrix(**param)


def create_eval_dmatrix(X, y, feature_names=None, n_jobs=-1, **_):
    return DMatrix(X, label=y, feature_names=feature_names, nthread=n_jobs)


# --------------------------------------------------------------------
# Hyperparameter Tuning (skipped when HPARAM["optimize"] == 0)
# --------------------------------------------------------------------
class Fold(object):
    def __init__(self, X: np.ndarray, y: np.ndarray):
        self.X, self.y = X, y
        self.mask = np.zeros(len(self.y), dtype=bool)

    def extend(self, idx: np.ndarray):
        """Extend fold subsample with samples at idx."""
        self.mask[idx] = True

    @property
    def train(self) -> xgb.DMatrix:
        X = self.X[~self.mask]
        y = self.y[~self.mask]
        w = compute_sample_weight(class_weight="balanced", y=y)
        return create_dmatrix(X, y, weight=w, **DPARAM)

    @property
    def validate(self) -> xgb.DMatrix:
        X = self.X[self.mask]
        y = self.y[self.mask]
        return create_eval_dmatrix(X, y, **DPARAM)


def stratified_kfold(
    y: np.ndarray,
    X: np.ndarray,
    splits: int = 5
    ) -> list[Fold]:
    """Split samples into k folds with uniform class proportions."""
    rng = np.random.default_rng(SEED)
    folds = [Fold(X, y) for _ in range(splits)]
    for code in np.unique(y):
        idx = np.flatnonzero(y == code)
        rng.shuffle(idx)
        for fold, part in zip(folds, np.array_split(idx, splits)):
            fold.extend(part)
    return folds


def print_trial(_: Study, trial: FrozenTrial):
    print(f"Trial {trial.number}: value={trial.value}, params={trial.params}", flush=True)


def sample_hparam(trial: Trial):
    return {
        "learning_rate":trial.suggest_float(
            "learning_rate", 0.01, 0.3, log=True
        ),
        "max_depth":trial.suggest_int("max_depth", 3, 20),
        "min_child_weight":trial.suggest_int("min_child_weight", 1, 10),
        "gamma":trial.suggest_float("gamma", 1e-8, 1.0, log=True),
        "subsample":trial.suggest_float("subsample", 0.5, 1.0),
        "colsample_bytree":trial.suggest_float("colsample_bytree", 0.5, 1.0),
        "reg_lambda":trial.suggest_float("reg_lambda", 1e-8, 1.0, log=True),
        "alpha":trial.suggest_float("alpha", 1e-8, 1.0, log=True),
        "scale_pos_weight":trial.suggest_float(
            "scale_pos_weight", 1e-3, 1.0, log=True
        ),
    }

def model_params(hparam: dict) -> dict:
    """Booster parameters for a hyperparameter set, including the seed when SEED is set."""
    return MPARAM | DPARAM | hparam | ({"seed": SEED} if SEED is not None else {})


def objective(trial: Trial, folds: list[Fold]) -> float:
    """Median accuracy across the folds for one sampled hyperparameter set."""
    params = model_params(sample_hparam(trial))
    scores = []
    for fold in folds:
        model = xgb.train(params, fold.train, xgb_model=None, **TPARAM)
        dvalid = fold.validate
        scores.append(accuracy_score(dvalid.get_label(), model.predict(dvalid)))
    return float(np.median(scores))


def optimize(
    hparam: dict,
    X: np.ndarray,
    y: np.ndarray,
    verbose: bool = False,
):
    """Bayesian hyperparameter search (Optuna, TPE sampler) scored by median fold accuracy.

    The first trial is the baseline hyperparameter set in `hparam`; `hparam["optimize"]`
    is the total number of trials. X holds the already selected features, y the encoded labels.
    """
    log_kind = opt.logging.INFO if verbose else opt.logging.WARNING
    log_callback = [print_trial] if verbose else []
    opt.logging.set_verbosity(log_kind)

    pruner = opt.pruners.MedianPruner(n_warmup_steps=10)
    sampler = opt.samplers.TPESampler(seed=TPE_SEED)
    study = opt.create_study(
        study_name="optuna-optimizer",
        direction="maximize",
        pruner=pruner,
        sampler=sampler,
    )
    study.enqueue_trial({k: v for k, v in hparam.items() if k != "optimize"})
    folds = stratified_kfold(y, X, splits=5)
    study.optimize(
        lambda trial: objective(trial, folds),
        n_trials=hparam["optimize"],
        n_jobs=1,
        callbacks=log_callback,
        show_progress_bar=False,
    )
    return study.best_params | {"optimize": hparam["optimize"]}


# --------------------------------------------------------------------
# Training
# --------------------------------------------------------------------
def train(
    X: np.ndarray,
    features: np.ndarray,
    y: pd.DataFrame,
    k: int,
    encoder: Callable,
    hparam: dict
    ):
    y = encode_labels(encoder, y)
    top_features = best_features(X, y, encoder, k)
    X = X[:, top_features]
    f = features[top_features].tolist()

    if hparam.get("optimize", 0) > 0:
        hparam = optimize(hparam, X, y)

    w = compute_sample_weight(class_weight="balanced", y=y)
    dtrain = create_dmatrix(X, y, f, w, **DPARAM)
    params = model_params(hparam)

    clf = xgb.train(
            params,
            dtrain,
            xgb_model=None,
            **TPARAM,
        )
    return top_features, clf, hparam


# --------------------------------------------------------------------
# Evaluation
# --------------------------------------------------------------------
# Despite its name, this returns the support-weighted F1 (average="weighted"): the mean of the per-class F1
# scores weighted by class size. It is stored in the output column "Micro F1" and reported as the weighted F1.
def micro_f1_score(true, pred) -> float:
    return metrics.f1_score(true, pred, average="weighted")


def macro_f1_score(true, pred) -> float:
    return metrics.f1_score(true, pred, average="macro")


def accuracy_score(true, pred) -> float:
    return metrics.accuracy_score(true, pred)


def balanced_accuracy_score(true, pred) -> float:
    return metrics.balanced_accuracy_score(true, pred, adjusted=True)

def eval(
    clf,
    X: np.ndarray,
    y: pd.DataFrame,
    top_features: np.ndarray,
    encoder: Callable,
    *metrics: Callable
    ):
    X = X[:, top_features]
    y = encode_labels(encoder, y)
    f = clf.feature_names
    deval = create_eval_dmatrix(X, y, f, **DPARAM)
    true = deval.get_label()
    pred = clf.predict(deval)
    metrics = map(lambda dist: dist(true, pred), metrics)
    return pred, metrics


# --------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------
def filter_genomovars(labels: pd.DataFrame, splits: Optional[pd.DataFrame] = None, genomovar_col: str = "Cluster"):
    """Genomovars to hold out: every genomovar with at least one genome in `labels`.

    If `splits` (a frame with a "split" column, indexed like `labels`) is given, only
    genomovars with at least one Train-split genome are returned.
    """
    if splits is not None:
        labels = labels[splits.reindex(labels.index)["split"].eq("Train")]
    return list(labels[genomovar_col].unique())


def calculate_shap(
    model,
    encoder,
    X,
    y,
    features,
    feature_names,
    dparam
    ):
    # Set model and inputs
    X = X[:, features]
    X = X.reshape(X.shape[0], X.shape[-1])
    y = encode_labels(encoder, y)
    f = feature_names
    dmatrix = create_eval_dmatrix(X, y, f, **dparam)
    # Shap explanation
    explainer = shap.TreeExplainer(model)
    explanation = explainer(dmatrix)
    explanation.data = explanation.data.toarray() if hasattr(explanation.data, "toarray") else explanation.data
    explanation.feature_names = f
    return explanation

def shap_to_df(
    model,
    name,
    explanation,
    labels: pd.DataFrame,
    save_path: Path,
    decoder: Optional[dict] = None,
    ):
    """
    Saves the SHAP values of an evaluated model. SHAP values are saved
    as a set csv file. 1 csv for every label the model classifies to.
    So, if there are 10 classes and 1000 samples, there will be 10 csv
    files with 1000 samples worth of SHAP values each.
    """
    if decoder is not None:
        classes_by_code = decoder
    else:
        remap = {l: HYPOTHESIS.get(l, l) for l in labels["Niche"]}
        classes = sorted(dict.fromkeys(remap.values()))
        classes_by_code = dict(enumerate(classes))
    genomes = labels.index
    n_labels = explanation.values.shape[2]
    all_frames = []
    for n in range(n_labels):
        col_names = explanation.feature_names
        frame = pd.DataFrame(explanation.values[:,:,n], columns=col_names)
        frame.index = genomes
        frame.to_csv(save_path / 'shap_features_{}_niche_{}.csv'.format(name, classes_by_code[n].replace("/", "-")))
        all_frames.append(frame)
    return all_frames

def holdout_loop(
    hparam: dict,
    holdout_genomovars: list[str],
    output: str | Path,
    metrics_stem: str = "holdout_stats",
    ):
    """
    Trains a model for each genomovar in ``holdout_genomovars``, blind to that genomovar,
    and evaluates it on the Train-split genomes of the withheld genomovar only. SHAP values
    are calculated for the same genomes, one csv per environment class.

    Args:
        hparam (dict): Model hyperparameters; ``hparam["optimize"] > 0`` runs a per-model search
        holdout_genomovars (list[str]): Genomovars to withhold, one model each
        output (str | Path): Folder for output artifacts
        metrics_stem (str): Filename stem of the metrics parquet/csv written by this call
    """
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    loaded_data = load_data(FEATURES, LABELS, SPLITS)
    all_genomovar = loaded_data["Labels"]["Cluster"].unique().tolist()
    features = loaded_data["Features"].columns.to_numpy()
    single_cluster_filter = copy.deepcopy(DROP)     # removes the withheld genomovar
    holdout_filter = copy.deepcopy(DROP)            # removes every genomovar except the withheld one

    metrics_df = pd.DataFrame(
        columns=[
            "Micro F1",
            "Macro F1",
            "Accuracy",
            "Balanced Accuracy",
            "True Labels",
            "Predicted Labels",
            ]
        )
    for genomovar in tqdm(holdout_genomovars):
        single_cluster_filter["Cluster"] = [genomovar]
        holdout_filter["Cluster"] = [alt_g for alt_g in all_genomovar if alt_g != genomovar]
        main_data = prep_data(loaded_data["Features"], loaded_data["Labels"], loaded_data["Splits"], single_cluster_filter)
        X_train, y_train = main_data["Train"]
        encoder, decoder = label_mapping(HYPOTHESIS, y_train)

        top_features, model, hparam_used = train(
            X_train,
            features,
            y_train,
            k = 20000,
            encoder = encoder,
            hparam = hparam
        )

        model.save_model(str(output / f"{genomovar}_holdout.ubj"))
        with open(output / f"{genomovar}_holdout_hparam.json", "w") as fh:
            json.dump(hparam_used, fh)

        holdout_data = prep_data(loaded_data["Features"], loaded_data["Labels"], loaded_data["Splits"], holdout_filter)
        X_holdout, y_holdout = holdout_data["Train"]
        if len(y_holdout) == 0:
            print(f"{genomovar} has no Train-split genomes - skipping")
            continue

        pred, (f1, mf1, acc, bacc) = eval(
            model,
            X_holdout,
            y_holdout,
            top_features,
            encoder,
            micro_f1_score,
            macro_f1_score,
            accuracy_score,
            balanced_accuracy_score
            )

        pred_labels = decode_labels(decoder, pred)
        metrics_df.loc[genomovar + "_holdout"] = [
            f1,
            mf1,
            acc,
            bacc,
            str(list(y_holdout["Niche"].map(lambda l: HYPOTHESIS.get(l, l)))),
            str(list(pred_labels)),
        ]

        shap_values = calculate_shap(
            model,
            encoder,
            X_holdout,
            y_holdout,
            top_features,
            features[top_features].tolist(),
            DPARAM
        )
        shap_to_df(
            model,
            genomovar,
            shap_values,
            y_holdout,
            output,
            decoder=decoder,
            )

    metrics_df.to_parquet(output / f"{metrics_stem}.parquet")
    metrics_df.to_csv(output / f"{metrics_stem}.csv")
