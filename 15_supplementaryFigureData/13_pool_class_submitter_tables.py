#!/usr/bin/env python3
# ============================================================================
# Genomes per environment and submitter in the training pool of each clade (input of Supplementary Figure S4B)
# ============================================================================
# The pool is the set of genomes with split label Train or Monitor whose environment belongs to one of the nine classes
# of the final classifier. For each clade, the genomes are counted per class and assembly submitter.
#
# Inputs (under 00_data/Model_Input/):
#   Clade<A|B>/testTrainMetadata.csv          columns Genome, Niche, Test_Train
#   comprehensive_split_metadata.csv          columns Genome_ID, Assembly Submitter
# The class mapping NICHE_MAP is imported from 06_processModelOutputs/finalClassifier/final_classifier_compare.py.
# Outputs (under 00_data/Figure_Processed_Data/Supplement/submitter_composition/):
#   pool_class_submitter_A.csv and pool_class_submitter_B.csv   columns cls, submitter, n
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<directory containing 00_data> python 15_supplementaryFigureData/13_pool_class_submitter_tables.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# ============================================================================
# Set Paths and Load the Submitter Table
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
O = DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "submitter_composition"
O.mkdir(parents=True, exist_ok=True)

# Assembly submitter of every genome; genome names written with "_" instead of "."
t = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Assembly Submitter"],
    low_memory=False,
)
t["Genome"] = t.Genome_ID.astype(str).str.replace(".", "_", regex=False)

# ============================================================================
# Count Genomes per Class and Submitter in Each Clade
# ============================================================================

for c in ["A", "B"]:
    m = pd.read_csv(DATA_ROOT / "Model_Input" / f"Clade{c}" / "testTrainMetadata.csv")
    m["Genome"] = m.Genome.astype(str).str.replace(".", "_", regex=False)

    # Training pool: Train or Monitor genomes of the nine classes
    m = m[m.Niche.isin(fc.NICHE_MAP) & m.Test_Train.isin(["Train", "Monitor"])].copy()
    m["cls"] = m.Niche.map(fc.NICHE_MAP)

    # Attach the submitter and count
    m = m.merge(t[["Genome", "Assembly Submitter"]], on="Genome")
    m = m.rename(columns={"Assembly Submitter": "submitter"})
    m.groupby(["cls", "submitter"]).size().rename("n").reset_index().to_csv(O / f"pool_class_submitter_{c}.csv", index=False)
    print(f"Clade {c}: {len(m)} genomes ->", O / f"pool_class_submitter_{c}.csv")
