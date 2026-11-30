#!/usr/bin/env python3
# ============================================================================
# Clade A: train and evaluate one blocked model
# ============================================================================
# Trains and evaluates ONE blocked model (one withheld genomovar) of one round with trainBlocks.py.
# Uses holdout_loop with optimize = 5 (Optuna TPE with the default hyperparameters as the first trial, sampler seed
# drawn fresh per model and written to <genomovar>_tpe_seed.json, 5 stratified folds, median accuracy), ANOVA top
# 20,000 features, SEED 42, plain DMatrix evaluation and SHAP on the Train-split genomes of the withheld genomovar
# only. Same settings as the Clade B driver (05_blockedXGboostModels/cladeB_drivers/01_run_one.py).
#
# Inputs:
#   00_data/Model_Input/CladeA/Blocked/{features,labels,splits}.parquet   Train_A genomes only
#                                                    (04_modelInputPrep/15_buildBlockedInputsCladeA.py)
#   05_blockedXGboostModels/round<N>.yaml            round definition
# Output:
#   00_data/Blocked_Models/CladeA/<round>/   model, hyperparameters, SHAP csvs,
#                                            holdout_stats_<genomovar>.csv = completion marker
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 05_blockedXGboostModels/cladeA_drivers/01_run_one.py <round_name> <genomovar> <threads> [out_root]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import os
import time

# ============================================================================
# Set Arguments and Thread Limits
# ============================================================================
round_name, genomovar, THREADS = sys.argv[1], sys.argv[2], int(sys.argv[3])

# Limit the number of threads used by numerical libraries
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = str(THREADS)

# Shared definitions of the Clade A drivers and the training module
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import clade_a_common as C
sys.path.insert(0, str(C.TRAIN_DIR))
import trainBlocks as T
assert T.SEED == 42
import json
import random

# ============================================================================
# Configure the Training Module
# ============================================================================
out = (Path(sys.argv[4]) if len(sys.argv) > 4 else C.OUT) / round_name
out.mkdir(parents=True, exist_ok=True)
hyp = C.hypothesis(round_name)

# Input files and round definition
T.FEATURES, T.LABELS, T.SPLITS = C.W / "features.parquet", C.W / "labels.parquet", C.W / "splits.parquet"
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

# Sampler seed: not a fixed seed, drawn fresh for every model run and recorded
tpe_seed = random.SystemRandom().randrange(2**31)
T.TPE_SEED = tpe_seed
(out / f"{genomovar}_tpe_seed.json").write_text(
    json.dumps({"round": round_name, "genomovar": genomovar, "tpe_seed": tpe_seed})
)

t0 = time.time()
T.holdout_loop({**T.HPARAM, "optimize": 5}, [genomovar], out, metrics_stem=f"holdout_stats_{genomovar}")
print(f"{round_name} {genomovar}: finished in {time.time()-t0:.0f}s", flush=True)
