#!/usr/bin/env python3
# ============================================================================
# Build the input files of the blocked Clade B models
# ============================================================================
# Builds the input files of the blocked Clade B models (05_blockedXGboostModels/trainBlocks.py).
# Reads Model_Input/comprehensive_split_metadata.csv (Clade B rows, split_final, Niche) and the feature table
# Model_Input/ModelInput_NoDuplicates.csv (read-only). Genomes: Clade B, split_final in {Train_B, Test_B}, present in
# the feature table. All other genomes are excluded.
#
# Outputs (under 00_data/Model_Input/CladeB/):
#   Blocked/features.parquet, Blocked/labels.parquet, Blocked/splits.parquet
#       Train_B genomes only (so no Test_B genome can reach the training script); split = Train
#   Test/features_testB.parquet, Test/labels_testB.parquet
#       Test_B genomes, kept apart for the final classifier (never read by the training scripts)
# Checks: row counts, ID overlap, and equality with the cached matrix Model_Input/full_labelled.parquet
# (13_cacheFullFeatureMatrix.py) for all genomes that are in both (all columns).
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 04_modelInputPrep/11_buildBlockedInputsCladeB.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as pc
import pyarrow.parquet as pq

# ============================================================================
# Set Paths
# ============================================================================

# ---- Paths, output folders and a timestamped log helper ----
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MI = DATA_ROOT / "Model_Input"
W = MI / "CladeB" / "Blocked"       # training inputs (Train_B only)
WT = MI / "CladeB" / "Test"         # held-out Test_B inputs
W.mkdir(parents=True, exist_ok=True)
WT.mkdir(parents=True, exist_ok=True)
t0 = time.time()
log = lambda *a: print(f"[{time.time()-t0:5.0f}s]", *a, flush=True)
CSV = str(MI / "ModelInput_NoDuplicates.csv")
CACHE = MI

# ============================================================================
# Select Genomes
# ============================================================================

# ---- Select Clade B genomes of the Train_B / Test_B splits ----
t = pd.read_csv(MI / "comprehensive_split_metadata.csv")
B = t[(t.Clade == "CladeB") & t.split_final.isin(["Train_B", "Test_B"])].set_index("Genome_ID")
log("Clade B genomes in Train_B/Test_B:", B.split_final.value_counts().to_dict())

# ============================================================================
# Read and Match the Feature Table
# ============================================================================

# ---- Read the feature table ----
# Read only the header first to get the gene column names, then read the whole table with every
# gene column typed as int8 (presence/absence 0/1) to keep memory use low.
import csv
names = next(csv.reader(open(CSV)))
assert names[0] == "Genome_ID"
genes = names[1:]
log("feature table columns:", len(genes))
types = {n: pa.int8() for n in genes}
types["Genome_ID"] = pa.string()
tbl = pc.read_csv(CSV, convert_options=pc.ConvertOptions(column_types=types),
                  read_options=pc.ReadOptions(use_threads=True, block_size=64 << 20))
log("feature table read:", tbl.num_rows, "rows")

# ---- Match genomes between metadata and feature table ----
# Genome IDs in the feature table use '.', metadata IDs use '_'; convert before matching.
# pos maps genome ID -> row number in the feature table. Every selected genome must be present.
gid = np.array([x.replace(".", "_") for x in tbl.column("Genome_ID").to_pylist()])
assert len(set(gid)) == len(gid)
pos = {g: i for i, g in enumerate(gid)}
missing = [g for g in B.index if g not in pos]
log("Train_B/Test_B genomes missing from the feature table:", len(missing))
B = B[B.index.isin(pos)]
assert len(missing) == 0
log("after join:", B.split_final.value_counts().to_dict())
# Informational: genomes for which the Niche label differs from the bronchiectasis-mapped label.
diff = B[B.Niche != B.Niche_BronchMapped]
log("genomes whose Niche differs from Niche_BronchMapped:", len(diff), diff.split_final.value_counts().to_dict(), "|", diff.Niche.value_counts().to_dict())


def write(sub, fdir, tag):
    """Write features (genomes x genes, int8) and labels (Niche, genomovar Cluster) for the genomes in `sub`."""
    rows = [pos[g] for g in sub.index]
    X = np.empty((len(rows), len(genes)), np.int8)
    # Fill column by column; the Arrow table is column-oriented, so this avoids converting the whole table to pandas.
    for j, c in enumerate(genes):
        X[:, j] = tbl.column(c).to_numpy()[rows]
    idx = pd.Index(sub.index, name="Genome_ID")
    pd.DataFrame(X, index=idx, columns=genes).to_parquet(fdir / f"features{tag}.parquet")
    pd.DataFrame({"Niche": sub.Niche.values, "Cluster": sub.Genomovar_Cluster.values}, index=idx).to_parquet(fdir / f"labels{tag}.parquet")
    return X, idx


# ============================================================================
# Write Outputs
# ============================================================================

# ---- Write training (Train_B) and held-out (Test_B) inputs ----
Xtr, idx = write(B[B.split_final == "Train_B"], W, "")
pd.DataFrame({"split": ["Train"] * len(idx)}, index=idx).to_parquet(W / "splits.parquet")
log("Train_B written:", Xtr.shape, "| genomovars:", B[B.split_final == "Train_B"].Genomovar_Cluster.nunique())
Xte, idt = write(B[B.split_final == "Test_B"], WT, "_testB")
log("Test_B written:", Xte.shape)

# ============================================================================
# Checks
# ============================================================================

# ---- Check: equality with the cached matrix for genomes in both ----
# For every genome present both here and in the cached full matrix, all shared gene columns must be identical.
cid = pd.read_csv(CACHE / "full_labelled_ids.csv").strain_id.str.strip().tolist()
cpos = {g: i for i, g in enumerate(cid)}
both = [g for g in list(idx) + list(idt) if g in cpos]
log("genomes also in the cache:", len(both))
ct = pq.read_table(CACHE / "full_labelled.parquet")
cset = set(ct.column_names)
bad = 0
allX = {g: i for i, g in enumerate(list(idx) + list(idt))}
Xall = np.vstack([Xtr, Xte])
ri = [allX[g] for g in both]    # row numbers in the matrix built here
rc = [cpos[g] for g in both]    # row numbers in the cached matrix
for j, c in enumerate(genes):
    if c in cset:
        bad += int((Xall[ri, j] != ct.column(c).to_numpy()[rc]).sum())
log("entries differing from the cached matrix (all columns, genomes in both):", bad)
assert bad == 0
log("Niche counts in Train_B:", B[B.split_final == "Train_B"].Niche.value_counts().to_dict())
