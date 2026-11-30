#!/usr/bin/env python3
# ============================================================================
# Build the Metadata Table for the Blocked-Model Processing (One Clade)
# ============================================================================
# Builds the metadata table for the blocked-model processing (03_processShapBestModel.R), for one clade (A or B).
# Writes Model_Input/Clade<X>/blockedModelInputMetadata.csv: the Train_<X> genomes of the nine classes of round 6
# (the final nine-environment grouping: 05_blockedXGboostModels/round6.yaml for Clade A,
# 05_blockedXGboostModels/rounds_cladeB/round6.yaml for Clade B), with Test_Train = Train.
#
# Inputs:
#   $ENV_ATTRIBUTION_DATA/00_data/Model_Input/comprehensive_split_metadata.csv
# Outputs:
#   Model_Input/Clade<X>/blockedModelInputMetadata.csv
#       columns: Genome_ID, Clade, Niche, Genomovar_Cluster, Clone_Cluster, Assembly Submitter, Test_Train
# Run from the repository root:
#   python 06_processModelOutputs/featureClusters/00_build_blocked_metadata.py <A|B>
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import sys
from pathlib import Path
import pandas as pd
import yaml

# ============================================================================
# Set Paths
# ============================================================================

# Clade given on the command line (A or B)
X = sys.argv[1].upper()
assert X in ("A", "B"), "argument must be A or B"

REPO = Path(__file__).resolve().parents[2]
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
ROUND6 = REPO / "05_blockedXGboostModels" / ("round6.yaml" if X == "A" else "rounds_cladeB/round6.yaml")

d = DATA_ROOT / "Model_Input" / f"Clade{X}"
d.mkdir(parents=True, exist_ok=True)

# ============================================================================
# Load Data
# ============================================================================
hyp = yaml.safe_load(ROUND6.read_text())
t = pd.read_csv(DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv")

# ============================================================================
# Select Train Genomes of the Round-6 Classes
# ============================================================================

# Keep the clade's training genomes whose niche is one of the nine round-6 classes
m = t[(t.Clade == f"Clade{X}") & (t.split_final == f"Train_{X}") & t.Niche.isin(hyp.keys())].copy()
m["Test_Train"] = "Train"

cols = ["Genome_ID", "Clade", "Niche", "Genomovar_Cluster", "Clone_Cluster", "Assembly Submitter", "Test_Train"]
m = m[cols]

# ============================================================================
# Write Outputs
# ============================================================================
m.to_csv(d / "blockedModelInputMetadata.csv", index=False)

print(
    f"Clade {X}: metadata rows (Train_{X} genomes in the nine round-6 classes):", len(m),
    "| genomovars:", m.Genomovar_Cluster.nunique(),
    "| missing submitter:", int(m["Assembly Submitter"].isna().sum()),
    "| niches:", m.Niche.value_counts().to_dict(),
)
