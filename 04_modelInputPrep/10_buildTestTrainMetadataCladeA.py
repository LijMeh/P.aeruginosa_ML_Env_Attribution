#!/usr/bin/env python3
# ============================================================================
# Build the train / monitor / test metadata table of the Clade A final classifier
# ============================================================================
# Test_Train labels: Test = genomes of the reserved Clade A test split (split_final == Test_A).
# Train = Clade A training genomes (split_final == Train_A) minus the monitor genomovars.
# Monitor = whole training genomovars chosen at random (seed 42) until they hold at least 10% of the
# training genomes that are in the feature matrix and in the nine classes (Ocean is merged into Aquatic).
# The monitor set is used only for early stopping. Labels are the Niche values of the split metadata.
#
# Input:
#   Model_Input/comprehensive_split_metadata.csv   columns Genome_ID, Genome_ID_original, Clade, Niche,
#                                                  Genomovar_Cluster, split_final, in_feature_matrix
# Outputs (under 00_data/Model_Input/CladeA/):
#   testTrainMetadata.csv                       columns Genome, Clade, Niche, Genomovar_Cluster, Test_Train
#   FinalClassifier/testTrainMetadata.csv       identical copy for the final classifier
#   FinalClassifier/split_counts_by_niche.csv   genome counts per class and set
#   FinalClassifier/monitor_genomovars.csv      chosen monitor genomovars
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 04_modelInputPrep/10_buildTestTrainMetadataCladeA.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MI = DATA_ROOT / "Model_Input"
OUT = MI / "CladeA" / "FinalClassifier"
ROOT = MI / "CladeA"
OUT.mkdir(parents=True, exist_ok=True)

NINE = {
    "Bronchiectasis", "CF", "early.CF", "Urinary", "Wound", "Blood", "Aquatic", "Ocean", "Hospital.Environment",
    "Rectal/Feces",
}

# ============================================================================
# Load Data
# ============================================================================
c = pd.read_csv(MI / "comprehensive_split_metadata.csv")

# Clade A genomes of the training and test splits
a = c[(c.Clade == "CladeA") & c.split_final.isin(["Train_A", "Test_A"])].copy()

# ============================================================================
# Choose the Monitor Genomovars
# ============================================================================

# Eligible genomes: Train_A genomes in the feature matrix and in the nine classes
elig = a[(a.split_final == "Train_A") & a.in_feature_matrix.astype(bool) & a.Niche.isin(NINE)]

rng = np.random.default_rng(42)
gv = sorted(elig.Genomovar_Cluster.unique())
order = rng.permutation(gv)
size = elig.groupby("Genomovar_Cluster").size()
need = 0.10 * len(elig)
mon, n = [], 0

# Add whole genomovars in random order until they hold at least 10% of the eligible genomes
for g in order:
    if n >= need:
        break
    mon.append(g)
    n += int(size[g])

# ============================================================================
# Write Outputs
# ============================================================================

# ---- Test_Train labels ----
a["Test_Train"] = np.where(
    a.split_final == "Test_A",
    "Test",
    np.where(a.Genomovar_Cluster.isin(mon), "Monitor", "Train"),
)
out = a[["Genome_ID_original", "Clade", "Niche", "Genomovar_Cluster", "Test_Train"]].rename(
    columns={"Genome_ID_original": "Genome"}
)
out.to_csv(OUT / "testTrainMetadata.csv", index=False)
out.to_csv(ROOT / "testTrainMetadata.csv", index=False)

# ---- Monitor size ----
e = a.merge(elig[["Genome_ID"]].assign(ok=True), on="Genome_ID", how="left")
e["ok"] = e.ok.fillna(False)
print(
    "monitor genomovars", len(mon),
    "| monitor genomes (in matrix, nine classes)", int(e[(e.Test_Train == "Monitor") & e.ok].shape[0]),
    "of", len(elig), "Train_A eligible",
)

# ---- Genome counts per class and set ----
s = (
    a[a.Test_Train.isin(["Train", "Monitor"]) & a.in_feature_matrix.astype(bool) & a.Niche.isin(NINE)]
    .groupby(["Niche", "Test_Train"])
    .size()
    .unstack(fill_value=0)
)
s["Test"] = (
    a[(a.Test_Train == "Test") & a.in_feature_matrix.astype(bool) & a.Niche.isin(NINE)]
    .groupby("Niche")
    .size()
)
print(s.to_string())
s.to_csv(OUT / "split_counts_by_niche.csv")

# ---- Monitor genomovars ----
pd.Series(sorted(mon)).to_csv(OUT / "monitor_genomovars.csv", index=False, header=["Genomovar_Cluster"])
