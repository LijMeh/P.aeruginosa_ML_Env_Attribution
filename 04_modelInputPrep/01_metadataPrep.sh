#!/bin/bash
# ============================================================================
# Update Metadata
# ============================================================================
# Updates the metadata with Clade, Genomovar, and Clone details
#
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Inputs:  00_data/Model_Input/rawMetadata.csv  (01_metadataPrep/02_filterGenomeMetadata.py)
#          00_data/ANI_Clusters/fastANI_output/cladeAssignment.csv           (03_pangenomics/04_assignClades.sh)
#          00_data/ANI_Clusters/fastANI_output/ANI_cluster_99.99_output.csv  (clones)
#          00_data/ANI_Clusters/fastANI_output/ANI_cluster_99.5_output.csv   (genomovars)
# Output:  00_data/Model_Input/aniMetadata.csv
# Run from the repository root:
#   bash 04_modelInputPrep/01_metadataPrep.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
input_metadata="$DATA_ROOT/Model_Input/rawMetadata.csv"

clade_file="$DATA_ROOT/ANI_Clusters/fastANI_output/cladeAssignment.csv"
clone_file="$DATA_ROOT/ANI_Clusters/fastANI_output/ANI_cluster_99.99_output.csv"
genomovar_file="$DATA_ROOT/ANI_Clusters/fastANI_output/ANI_cluster_99.5_output.csv"

output_metadata="$DATA_ROOT/Model_Input/aniMetadata.csv"

# ============================================================================
# Update Metadata
# ============================================================================
python <<EOF
import pandas as pd

# Load the raw metadata
metadata = pd.read_csv("$input_metadata")

# Load the clade, clone, and genomovar assignments
clade_assignments = pd.read_csv("$clade_file")
clone_assignments = pd.read_csv("$clone_file").rename(columns={"Cluster": "Clone"})
genomovar_assignments = pd.read_csv("$genomovar_file").rename(columns={"Cluster": "Genomovar"})

# Merge the clade, clone, and genomovar assignments into the metadata
metadata = metadata.merge(clade_assignments[['Genome', 'Clade']], on='Genome', how='left')
metadata = metadata.merge(clone_assignments[['Genome', 'Clone']], on='Genome', how='left')
metadata = metadata.merge(genomovar_assignments[['Genome', 'Genomovar']], on='Genome', how='left') 

# Save the updated metadata
metadata.to_csv("$output_metadata", index=False)

EOF