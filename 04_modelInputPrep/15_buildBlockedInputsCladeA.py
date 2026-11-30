#!/usr/bin/env python3
# ============================================================================
# Build the input files of the blocked Clade A models
# ============================================================================
# Inputs of the blocked Clade A models (05_blockedXGboostModels/trainBlocks.py, drivers in cladeA_drivers/).
# Genomes: Clade A training genomes (split_final == Train_A) that are in the feature matrix and have a Niche label.
# Test_A genomes are not written, so no Test_A genome can reach the training scripts. Which Niche labels are used
# (and which are dropped) is set per round by the round definition (05_blockedXGboostModels/round<N>.yaml), not here.
#
# Inputs:
#   Model_Input/comprehensive_split_metadata.csv   columns Genome_ID, Clade, Niche, Genomovar_Cluster, split_final,
#                                                  in_feature_matrix
#   Model_Input/full_labelled.parquet              cached feature matrix (13_cacheFullFeatureMatrix.py)
#   Model_Input/full_labelled_ids.csv              row ids of the cached feature matrix (13_cacheFullFeatureMatrix.py)
# Outputs (under 00_data/Model_Input/CladeA/Blocked/):
#   features.parquet   int8, index Genome_ID
#   labels.parquet     Niche (raw label), Cluster (genomovar)
#   splits.parquet     split = Train (all rows)
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 04_modelInputPrep/15_buildBlockedInputsCladeA.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import time
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MI = DATA_ROOT / "Model_Input"
W = MI / "CladeA" / "Blocked"
W.mkdir(parents=True, exist_ok=True)
t0 = time.time()

# ============================================================================
# Select Genomes
# ============================================================================
t = pd.read_csv(MI / "comprehensive_split_metadata.csv")

# Train_A genomes that are in the feature matrix and have a Niche label
A = t[(t.split_final == "Train_A") & t.in_feature_matrix & t.Niche.notna()].set_index("Genome_ID")
print("Train_A genomes in the feature matrix with a Niche label:", len(A))

# ============================================================================
# Extract Features from the Cached Matrix
# ============================================================================

# ---- Row positions of the selected genomes in the cache ----
ids = pd.read_csv(MI / "full_labelled_ids.csv").strain_id.str.strip().tolist()
pos = {g: i for i, g in enumerate(ids)}
assert all(g in pos for g in A.index), "genomes missing from the matrix cache"

# ---- Fill the feature array column by column ----
tbl = pq.read_table(MI / "full_labelled.parquet")
cols = tbl.column_names[1:]
X = np.empty((len(A), len(cols)), np.int8)
rows = [pos[g] for g in A.index]
for j, c in enumerate(cols):
    X[:, j] = tbl.column(c).to_numpy()[rows]
del tbl

# ============================================================================
# Write Outputs
# ============================================================================
idx = pd.Index(A.index, name="Genome_ID")
pd.DataFrame(X, index=idx, columns=cols).to_parquet(W / "features.parquet")
pd.DataFrame({"Niche": A.Niche.values, "Cluster": A.Genomovar_Cluster.values}, index=idx).to_parquet(W / "labels.parquet")
pd.DataFrame({"split": ["Train"] * len(A)}, index=idx).to_parquet(W / "splits.parquet")
print(f"written in {time.time()-t0:.0f}s: features {X.shape}; genomovars {A.Genomovar_Cluster.nunique()}")
print("Niche counts in Train_A:", A.Niche.value_counts().to_dict())
