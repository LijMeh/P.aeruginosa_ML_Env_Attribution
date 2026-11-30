#!/bin/bash
# ============================================================================
# Package Genomes
# ============================================================================
# Copies train/test set of genomes for Clades A and B and then zips them.
#
# Requires: pigz on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Inputs:  00_data/Model_Input/cladeA_metadata_TestTrain.csv, cladeB_metadata_TestTrain.csv
#          00_data/Genome_Data/genomes/fna_files/filt_genomes/*.fna
# Output:  00_data/Genome_Data/genomes/fna_files/Train_Test_Splits/Clade{A,B}_{Train,Test}/*.fna.gz
# Run from the repository root:
#   bash 04_modelInputPrep/03_packageGenomes.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

# Path to Clade A metadata with test/train labels
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
CladeA="$DATA_ROOT/Model_Input/cladeA_metadata_TestTrain.csv"

# Path to Clade B metadata with test/train labels
CladeB="$DATA_ROOT/Model_Input/cladeB_metadata_TestTrain.csv"

# Source directory containing filtered genomes
src_dir="$DATA_ROOT/Genome_Data/genomes/fna_files/filt_genomes"

# Destination directory for organized train/test splits
dest_dir="$DATA_ROOT/Genome_Data/genomes/fna_files/Train_Test_Splits"

# ============================================================================
# Copy and Package Genomes
# ============================================================================

mkdir -p "$dest_dir/CladeA_Test" "$dest_dir/CladeA_Train" "$dest_dir/CladeB_Test" "$dest_dir/CladeB_Train"
awk -F',' 'NR>1 {print $1, $7}' "$CladeA" | while read -r genome_id test_train; do
    genome_file="${genome_id}.fna"
    if [[ $test_train == "Test" ]]; then
        cp "$src_dir/$genome_file" "$dest_dir/CladeA_Test/"
    else
        cp "$src_dir/$genome_file" "$dest_dir/CladeA_Train/"
    fi
done

awk -F',' 'NR>1 {print $1, $7}' "$CladeB" | while read -r genome_id test_train; do
    genome_file="${genome_id}.fna"
    if [[ $test_train == "Test" ]]; then
        cp "$src_dir/$genome_file" "$dest_dir/CladeB_Test/"
    else
        cp "$src_dir/$genome_file" "$dest_dir/CladeB_Train/"
    fi
done

find "$dest_dir/CladeA_Test" -type f ! -name '*.gz' -exec pigz {} +
find "$dest_dir/CladeA_Train" -type f ! -name '*.gz' -exec pigz {} +
find "$dest_dir/CladeB_Test" -type f ! -name '*.gz' -exec pigz {} +
find "$dest_dir/CladeB_Train" -type f ! -name '*.gz' -exec pigz {} +