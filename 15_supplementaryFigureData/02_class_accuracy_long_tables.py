#!/usr/bin/env python3
# ============================================================================
# Long-format class accuracy tables for Supplementary Figures S2A (Clade A) and S2B (Clade B)
# ============================================================================
# Converts the per-round, per-class accuracy tables of the blocked cross-validation into one row per class and round
# (rounds 1 to 6; classes that are not part of a round are left out). Original environment labels are mapped to the
# class names used in the paper. Accuracy is rounded to six decimals; genomes is the number of genomes of the class
# that were withheld and scored.
#
# Inputs (under 00_data/Blocked_Cross_Results/):
#   CladeA/cladeA_round_env_accuracy.csv and CladeB/cladeB_round_env_accuracy.csv
#       (06_processModelOutputs/blockedAccuracy/07_evaluate_blocked_rounds.R, run with CLADE=A and CLADE=B;
#        columns round, ENV, n, accuracy)
# Outputs:
#   00_data/Figure_Processed_Data/Supplement/class_selection_rounds/class_accuracy_by_round_Clade{A,B}.csv
#       columns class, round, accuracy, genomes
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 15_supplementaryFigureData/02_class_accuracy_long_tables.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths and Class Names
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
BC = DATA_ROOT / "Blocked_Cross_Results"
OUT = DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "class_selection_rounds"
OUT.mkdir(parents=True, exist_ok=True)

# Map the original environment labels to the class names used in the paper
MAP = {
    "CF": "Adult CF",
    "Early CF": "Pediatric CF",
    "Early.CF": "Pediatric CF",
    "Rectal/Feces": "Fecal",
    "Rectal-Feces": "Fecal",
    "Gastrointestinal": "Fecal",
    "Hospital Environment": "Hospital",
    "Hospital.Environment": "Hospital",
    "Waste.Water": "Waste Water",
    "Built.Environment": "Built Environment",
}
nm = lambda x: MAP.get(x, x)
RN = [f"round{i}" for i in range(1, 7)]

# ============================================================================
# Convert and Write the Long Tables
# ============================================================================

for c in "AB":
    d = pd.read_csv(BC / f"Clade{c}" / f"clade{c}_round_env_accuracy.csv")
    d = d[d["round"].isin(RN)].copy()

    # Class names as in the paper; round as a number 1 to 6
    d["class"] = d.ENV.map(nm)
    d["round"] = d["round"].str.replace("round", "").astype(int)
    d = d.assign(accuracy=d.accuracy.round(6), genomes=d.n.astype(int))[["class", "round", "accuracy", "genomes"]].sort_values(
        ["class", "round"]
    )

    d.to_csv(OUT / f"class_accuracy_by_round_Clade{c}.csv", index=False)
    print(f"Clade {c}: {len(d)} rows, {d['class'].nunique()} classes")
