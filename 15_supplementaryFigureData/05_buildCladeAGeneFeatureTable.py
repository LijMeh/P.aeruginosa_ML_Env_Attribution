#!/usr/bin/env python3
# ============================================================================
# Restrict the Clade B blocked-model feature table to the final gene set of Clade A
# ============================================================================
# Input of the Clade B blocked cross-validation with Clade A genes (Supplementary Figure S9). The Clade A gene set was
# selected with Clade A data only, so it carries no information from Clade B genomes.
#
# Inputs (under 00_data/):
#   Model_Input/CladeB/Blocked/features.parquet                    Train_B genomes x all genes
#   Final_Classifier/CladeA/final_model_training_record.json       key "genes": the final gene list of Clade A
# Outputs:
#   Model_Input/CladeB/Blocked_CladeAGenes/features.parquet        same layout and genome index, only the Clade A genes
#   Blocked_Cross_Results/CladeB_with_CladeA_genes/clade_A_final_genes_used.csv   the gene list
# Labels and splits are read unchanged from Model_Input/CladeB/Blocked/ by the later steps.
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Usage (from the repository root):
#   python 15_supplementaryFigureData/05_buildCladeAGeneFeatureTable.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import json
from pathlib import Path
import pandas as pd

# ============================================================================
# Load the Clade A Gene List and the Clade B Feature Table
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"

# Final gene list of Clade A
g = json.load(open(DATA_ROOT / "Final_Classifier" / "CladeA" / "final_model_training_record.json"))["genes"]
assert len(g) == 674 and len(set(g)) == 674

# Keep only these genes in the Clade B feature table
X = pd.read_parquet(DATA_ROOT / "Model_Input" / "CladeB" / "Blocked" / "features.parquet", columns=g)
print("restricted features:", X.shape, "index name:", X.index.name)
assert list(X.columns) == g

# ============================================================================
# Write Outputs
# ============================================================================

out_f = DATA_ROOT / "Model_Input" / "CladeB" / "Blocked_CladeAGenes"
out_r = DATA_ROOT / "Blocked_Cross_Results" / "CladeB_with_CladeA_genes"
out_f.mkdir(parents=True, exist_ok=True)
out_r.mkdir(parents=True, exist_ok=True)

X.to_parquet(out_f / "features.parquet")
pd.Series(g, name="gene").to_csv(out_r / "clade_A_final_genes_used.csv", index=False)
