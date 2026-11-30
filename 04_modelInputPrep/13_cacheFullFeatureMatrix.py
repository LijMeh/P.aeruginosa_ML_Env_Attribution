#!/usr/bin/env python3
# ============================================================================
# Cache the full pan-genome presence/absence matrix of the labelled genomes
# ============================================================================
# Caches the full pan-genome presence/absence matrix for the labelled Clade A and Clade B genomes as int8 parquet.
# Reads Model_Input/ModelInput_NoDuplicates.csv with the multi-threaded Arrow CSV reader (all feature columns as int8;
# first column Genome_ID, dots replaced by underscores) and keeps the genomes listed as Clade A or Clade B with a
# non-missing environment in Model_Input/genome_labels.csv (columns strain_id, environment, clade, genomovar).
# The cache can be regenerated at any time.
#
# Outputs (under 00_data/Model_Input/):
#   full_labelled.parquet     feature matrix of the labelled genomes (zstd-compressed)
#   full_labelled_ids.csv     column strain_id, same row order as the parquet
#   labels_labelled.csv       the labelled rows of genome_labels.csv
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 04_modelInputPrep/13_cacheFullFeatureMatrix.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import time
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as pc
import pyarrow.parquet as pq

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
W = DATA_ROOT / "Model_Input"
W.mkdir(parents=True, exist_ok=True)
MI = str(W / "ModelInput_NoDuplicates.csv")

# ============================================================================
# Load Labels
# ============================================================================
lab = pd.read_csv(W / "genome_labels.csv", dtype={"strain_id": str}).set_index("strain_id")

# Keep Clade A and Clade B genomes with a non-missing environment
lab = lab[lab.clade.isin(["CladeA", "CladeB"]) & lab.environment.notna()]
lab.to_csv(W / "labels_labelled.csv")
print("labelled genomes:", lab.clade.value_counts().to_dict())

# ============================================================================
# Read the Feature Table
# ============================================================================
t0 = time.time()

# All feature columns as int8, the genome ID column as string
names = pd.read_csv(MI, nrows=0).columns.tolist()
types = {n: pa.int8() for n in names[1:]}
types[names[0]] = pa.string()
tbl = pc.read_csv(
    MI,
    convert_options=pc.ConvertOptions(column_types=types),
    read_options=pc.ReadOptions(block_size=1 << 28, use_threads=True),
)
print(f"read {tbl.num_rows} x {tbl.num_columns} in {time.time() - t0:.0f}s")

# ============================================================================
# Write Outputs
# ============================================================================

# ---- Keep the labelled genomes and write the parquet ----
ids = pd.Series(tbl.column(0).to_pylist()).str.replace(".", "_", regex=False)
keep = np.where(ids.isin(lab.index))[0]
sub = tbl.take(pa.array(keep))
pq.write_table(sub, W / "full_labelled.parquet", compression="zstd")
print("kept", sub.num_rows, "genomes; wrote parquet in", f"{time.time() - t0:.0f}s")

# ---- Row order of the parquet ----
pd.Series(ids.iloc[keep].values, name="strain_id").to_csv(W / "full_labelled_ids.csv", index=False)
