# ============================================================================
# Clade B blocked models: shared definitions
# ============================================================================
# Shared definitions for the Clade B blocked models: paths, round loading, genomovar lists
# (same rule as trainBlocks.filter_genomovars).
#
# Paths (ENV_ATTRIBUTION_DATA = directory that contains 00_data/):
#   W          00_data/Model_Input/CladeB/Blocked/      features.parquet, labels.parquet, splits.parquet
#   ROUNDS     05_blockedXGboostModels/rounds_cladeB/   round definitions (one .yaml per round)
#   OUT        00_data/Blocked_Models/CladeB/           models, hyperparameters, SHAP tables, per-round statistics
#   RESULTS    00_data/Blocked_Cross_Results/CladeB/    run progress, checks and accuracy tables
#   TRAIN_DIR  folder that contains trainBlocks.py
# Imported by 01_run_one.py, 02_run_all.py and 03_merge_and_checks.py in this folder.
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import pandas as pd
import yaml

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
TRAIN_DIR = Path(__file__).resolve().parent.parent
W = DATA_ROOT / "Model_Input" / "CladeB" / "Blocked"
ROUNDS = TRAIN_DIR / "rounds_cladeB"
OUT = DATA_ROOT / "Blocked_Models" / "CladeB"
RESULTS = DATA_ROOT / "Blocked_Cross_Results" / "CladeB"
ROUND_NAMES = sorted(p.stem for p in ROUNDS.glob("*.yaml"))


# ============================================================================
# Functions
# ============================================================================

# Mapping of Niche labels to classes for one round (read from the round's yaml file)
def hypothesis(round_name):
    return yaml.safe_load((ROUNDS / f"{round_name}.yaml").read_text())


# Niche labels that are not among the round's classes and are therefore dropped
def drop_niches(round_name, labels=None):
    labels = pd.read_parquet(W / "labels.parquet") if labels is None else labels
    return sorted(set(labels.Niche.unique()) - set(hypothesis(round_name).keys()))


def round_genomovars(round_name):
    """Genomovars with at least one Train-split genome among the round's classes (all genomes in the files are Train_B)."""
    labels = pd.read_parquet(W / "labels.parquet")
    splits = pd.read_parquet(W / "splits.parquet")
    valid = labels[~labels.Niche.isin(drop_niches(round_name, labels))]
    return sorted(valid[splits.reindex(valid.index)["split"].eq("Train")].Cluster.unique())
