#!/usr/bin/env python3
# ============================================================================
# Build the final-classifier inputs of Clade B
# ============================================================================
# Builds the final-classifier inputs of Clade B (nine-class grouping of round 6).
# Train = Train_B genomes minus the Monitor genomes. Monitor = whole Train_B genomovars chosen at random (seed 42)
# until they hold at least 10% of the Train_B genomes in the nine classes (used only for early stopping).
# Test = Test_B (the reserved test split).
#
# Inputs:
#   <genes.csv>   command-line argument; has a column "gene"
#   Model_Input/comprehensive_split_metadata.csv
#   Model_Input/CladeB/Blocked/features.parquet and Model_Input/CladeB/Test/features_testB.parquet
#                 (from 11_buildBlockedInputsCladeB.py)
#   05_blockedXGboostModels/rounds_cladeB/round6.yaml   the class grouping
# Outputs (under 00_data/Model_Input/CladeB/):
#   testTrainMetadata.csv   columns Genome, Clade, Niche, Genomovar_Cluster, Test_Train (Train / Monitor / Test)
#   matrix.parquet          one column per listed gene; rows = Train_B genomes, then Test_B genomes
#   ids.csv                 column strain_id, same row order as matrix.parquet
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 04_modelInputPrep/12_buildFinalInputsCladeB.py <genes.csv>
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

# ============================================================================
# Set Paths and Load Inputs
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MI = DATA_ROOT / "Model_Input"
CB = MI / "CladeB"
ROUNDS = Path(__file__).resolve().parent.parent / "05_blockedXGboostModels" / "rounds_cladeB"
D = CB
D.mkdir(parents=True, exist_ok=True)

# Genes to keep (column "gene" of the file given on the command line)
genes = list(pd.read_csv(sys.argv[1]).gene.unique())

# Class grouping of round 6 and the split metadata
hyp = yaml.safe_load((ROUNDS / "round6.yaml").read_text())
t = pd.read_csv(MI / "comprehensive_split_metadata.csv")
b = t[(t.Clade == "CladeB") & t.split_final.isin(["Train_B", "Test_B"])].copy()

# ============================================================================
# Choose the Monitor Genomovars
# ============================================================================

# Eligible genomes: Train_B genomes in the nine classes
elig = b[(b.split_final == "Train_B") & b.Niche.isin(hyp.keys())]

rng = np.random.default_rng(42)
order = rng.permutation(sorted(elig.Genomovar_Cluster.unique()))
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
b["Test_Train"] = np.where(
    b.split_final == "Test_B",
    "Test",
    np.where(b.Genomovar_Cluster.isin(mon), "Monitor", "Train"),
)
out = b[["Genome_ID", "Clade", "Niche", "Genomovar_Cluster", "Test_Train"]].rename(columns={"Genome_ID": "Genome"})
out.to_csv(D / "testTrainMetadata.csv", index=False)

# ---- Feature matrix: Train_B rows, then Test_B rows ----
tr = pd.read_parquet(CB / "Blocked" / "features.parquet", columns=genes)
te = pd.read_parquet(CB / "Test" / "features_testB.parquet", columns=genes)
M = pd.concat([tr, te])
assert M.index.is_unique and set(M.index) == set(b.Genome_ID)
M.reset_index(drop=True).to_parquet(D / "matrix.parquet")
pd.DataFrame({"strain_id": M.index}).to_csv(D / "ids.csv", index=False)

# ---- Summary ----
e = out[out.Niche.isin(hyp.keys())]
print(
    "genes", len(genes),
    "| matrix rows", len(M),
    "| monitor genomovars", len(mon),
    "| nine-class genomes by set:", e.Test_Train.value_counts().to_dict(),
)
print(pd.crosstab(e.Niche, e.Test_Train).to_string())
