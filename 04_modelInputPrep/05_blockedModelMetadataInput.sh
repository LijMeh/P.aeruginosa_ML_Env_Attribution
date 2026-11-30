#!/bin/bash
# ============================================================================
# Prep metadata for use with model
# ============================================================================
# This script assigns Env grouping for use in the model, and filters out
# the final set of genomes, such that, before running the model, the input is 
# filtered to ONLY genomes in this metadata file. 
#
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Input:   00_data/Model_Input/testTrainMetadata.csv  (02_splitTestTrain.sh)
# Outputs: 00_data/Model_Input/envBlockedMetadata.csv        metadata with Env_Cluster_1 ... 6
#          00_data/Model_Input/blockedModelInputMetadata.csv  Clade A training genomes with an Env_Cluster_1 class
# Run from the repository root:
#   bash 04_modelInputPrep/05_blockedModelMetadataInput.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

# Path to metadata with test/train labels
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
metadata="$DATA_ROOT/Model_Input/testTrainMetadata.csv"

# Env Block Groupings
blocked_metadata="$DATA_ROOT/Model_Input/envBlockedMetadata.csv"

# Output metadata for model input
model_input_metadata="$DATA_ROOT/Model_Input/blockedModelInputMetadata.csv"

# ============================================================================
# Add Environment Clusters
# ============================================================================

python 04_modelInputPrep/00_addEnvClusters.py "$metadata" "$blocked_metadata"

# ============================================================================
# Filter Metadata for Blocked Model Input
# ============================================================================

python <<EOF
import pandas as pd

# Load blocked metadata with environment clusters
metadata = pd.read_csv("$blocked_metadata")

# Filter for CladeA only
metadata = metadata[metadata['Clade'] == 'CladeA']

# Filter for Training set only
metadata = metadata[metadata['Test_Train'] == 'Train']

# Filter to remove NAs in Env_Cluster_1 (dropped environments)
metadata = metadata[metadata['Env_Cluster_1'].notna()]

# Export filtered metadata
metadata.to_csv("$model_input_metadata", index=False)

print(f"Filtered metadata exported: {len(metadata)} genomes")

EOF

