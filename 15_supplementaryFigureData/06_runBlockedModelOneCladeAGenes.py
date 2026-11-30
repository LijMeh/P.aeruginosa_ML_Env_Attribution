#!/usr/bin/env python3
# ============================================================================
# Train and evaluate ONE genomovar-blocked model of Clade B with the Clade A final genes as the only features
# ============================================================================
# Same recipe as 05_blockedXGboostModels/cladeB_drivers/01_run_one.py (trainBlocks.py, Optuna TPE with 5 stratified
# folds, balanced class weights, SEED 42, one withheld genomovar per model, Train_B genomes only, round definition from
# 05_blockedXGboostModels/rounds_cladeB/), with one difference: the feature table is
# Model_Input/CladeB/Blocked_CladeAGenes/features.parquet (05_buildCladeAGeneFeatureTable.py). Labels and splits are
# those of Model_Input/CladeB/Blocked/.
#
# Output:
#   Blocked_Models/CladeB_with_CladeA_genes/<round>/   holdout_stats_<genomovar>.csv = completion marker, model,
#                                                      hyperparameters, SHAP csvs
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Usage (from the repository root):
#   python 15_supplementaryFigureData/06_runBlockedModelOneCladeAGenes.py <round_name> <genomovar> <threads> [out_root]
# ============================================================================

# ============================================================================
# Arguments and Thread Settings
# ============================================================================

import sys
import os
import time

round_name, genomovar, THREADS = sys.argv[1], sys.argv[2], int(sys.argv[3])

# Limit the numerical libraries to the requested number of threads (set before they are imported)
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = str(THREADS)

# ============================================================================
# Import Libraries
# ============================================================================

from pathlib import Path

sys.path.insert(0, "05_blockedXGboostModels/cladeB_drivers")
import clade_b_common as C

sys.path.insert(0, str(C.TRAIN_DIR))
import trainBlocks as T

assert T.SEED == 42

import json
import random

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
OUT = DATA_ROOT / "Blocked_Models" / "CladeB_with_CladeA_genes"
out = (Path(sys.argv[4]) if len(sys.argv) > 4 else OUT) / round_name
out.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Configure the Training Module
# ============================================================================

hyp = C.hypothesis(round_name)

# Feature table with the Clade A genes; labels and splits of the Clade B blocked models
T.FEATURES, T.LABELS, T.SPLITS = (
    DATA_ROOT / "Model_Input" / "CladeB" / "Blocked_CladeAGenes" / "features.parquet",
    C.W / "labels.parquet",
    C.W / "splits.parquet",
)

# Class grouping of this round and model settings
T.HYPOTHESIS_FILE = C.ROUNDS / round_name
T.HYPOTHESIS = hyp
T.NUM_CLASSES = len(set(hyp.values()))
T.MPARAM["num_class"] = T.NUM_CLASSES
T.MPARAM["device"] = "cpu"
T.DPARAM["n_jobs"] = THREADS
T.DROP = {"Niche": C.drop_niches(round_name), "Cluster": []}

assert genomovar in C.round_genomovars(round_name), f"{genomovar} has no Train genome in the classes of {round_name}"

# ============================================================================
# Train and Evaluate the Model
# ============================================================================

# Seed of the Optuna TPE sampler, drawn at random and recorded next to the model
tpe_seed = random.SystemRandom().randrange(2**31)
T.TPE_SEED = tpe_seed
(out / f"{genomovar}_tpe_seed.json").write_text(json.dumps({"round": round_name, "genomovar": genomovar, "tpe_seed": tpe_seed}))

t0 = time.time()
T.holdout_loop({**T.HPARAM, "optimize": 5}, [genomovar], out, metrics_stem=f"holdout_stats_{genomovar}")
print(f"{round_name} {genomovar}: finished in {time.time()-t0:.0f}s", flush=True)
