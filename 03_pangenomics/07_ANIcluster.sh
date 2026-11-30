#!/bin/bash
# ============================================================================
# ANI Clustering
# ============================================================================
# This script takes the fastANI output and identifies clusters at multiple
# ANI thresholds: 15 evenly spaced values from 99.5% to 99.99% (rounded to two
# decimals: 99.50, 99.54, 99.57, ..., 99.75, ..., 99.96, 99.99) plus 99.33%.
# Fig. 1C and Fig. S1D read five of them: 99.33, 99.5, 99.75, 99.96 and 99.99;
# the genomovar (99.5) and clone (99.99) assignments are the same two files.
#
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Input:   00_data/ANI_Clusters/fastANI_output/processed_merged_fastANI_output.csv
# Output:  00_data/ANI_Clusters/fastANI_output/ANI_clusters/ANI_<threshold>/ANI_cluster_<threshold>_output.csv
# Run from the repository root:
#   bash 03_pangenomics/07_ANIcluster.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

# Input fastANI output file
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
fastani_output_file="$DATA_ROOT/ANI_Clusters/fastANI_output/processed_merged_fastANI_output.csv"

# Output path for ANI clustering results
filtered_fastani_output_path="$DATA_ROOT/ANI_Clusters/fastANI_output/ANI_clusters"

# ============================================================================
# Identify Clusters Across ANI Thresholds
# ============================================================================

mkdir -p "$filtered_fastani_output_path"

# Number of parallel jobs
num_jobs=16
if [ "$num_jobs" -lt 1 ]; then num_jobs=1; fi

# Function to run clusterANI.py for a given threshold
run_cluster() {
    ani="$1"
    ani_rounded=$(printf "%.2f" "$ani")
    out_dir="${filtered_fastani_output_path}/ANI_${ani_rounded}"
    mkdir -p "$out_dir"
    echo "Clustering at ANI threshold: $ani_rounded%"
    python 03_pangenomics/00_clusterANI.py -i "$fastani_output_file" -o "$out_dir" -t "$ani_rounded" -p 10
}

export -f run_cluster
export fastani_output_file
export filtered_fastani_output_path

# Specify range and number of steps
ani_start=99.5
ani_end=99.99
ani_steps=15

# Generate the threshold sequence using awk: 15 evenly spaced values from the start
# to the end value, plus the 99.33% threshold (98 + 6 * (99.99 - 98) / 9), the lowest
# threshold used by Fig. 1C and Fig. S1D.
seq_list=$(awk -v start="$ani_start" -v end="$ani_end" -v steps="$ani_steps" \
    'BEGIN{for(i=0;i<steps;i++) printf "%.8f\n", start+i*(end-start)/(steps-1); printf "%.8f\n", 98+6*(end-98)/9}')

# Run clustering in parallel across all thresholds
echo "$seq_list" | xargs -P "$num_jobs" -I {} bash -c 'run_cluster "$@"' _ {}