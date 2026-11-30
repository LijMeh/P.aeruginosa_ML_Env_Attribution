#!/bin/bash
# ============================================================================
# Assign Genomovars
# ============================================================================
# This script takes the fastANI output and identifies genomovars at a 99.5%
# ANI threshold (based on Conrad et al. 2024, Nat Coms).
#
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Input:   00_data/ANI_Clusters/fastANI_output/processed_merged_fastANI_output.csv
# Output:  00_data/ANI_Clusters/fastANI_output/ANI_cluster_99.5_output.csv (Genome, Cluster)
# Run from the repository root:
#   bash 03_pangenomics/06_assignGenomovar.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

# Input fastANI output file
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
fastani_output_file="$DATA_ROOT/ANI_Clusters/fastANI_output/processed_merged_fastANI_output.csv"

# Output path for filtered fastANI output
filtered_fastani_output_path="$DATA_ROOT/ANI_Clusters/fastANI_output"

# ============================================================================
# Identify Genomovars
# ============================================================================

# ANI threshold to cluster
ani=99.5

python 03_pangenomics/00_clusterANI.py -i "$fastani_output_file" -o "$filtered_fastani_output_path" -t "$ani" -p "${THREADS:-10}"
