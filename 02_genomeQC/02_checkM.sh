#!/bin/bash
# ============================================================================
# Script to run CheckM on downloaded genomes for P. aeruginosa
# ============================================================================
# This script runs CheckM on the downloaded genome sequences to assess their quality.
# CheckM is optional: most genomes on NCBI already carry CheckM completeness and
# contamination values.
#
# Requires: CheckM on PATH (with its reference data directory).
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
#   CHECKM_DATA_PATH (optional) CheckM reference data; default 00_data/Genome_Data/checkM
# Inputs:  00_data/Genome_Data/genomes/ncbi_dataset/data/  (01_downloadGenomes.sh)
#          00_data/Genome_Data/pAeruginosa.ms              CheckM marker set file
# Outputs: 00_data/Genome_Data/genomes/fna_files/unfilt_genomes/  genomes renamed GCA_<n>_<v>.fna
#          00_data/Genome_Data/genomes/fna_files/CheckM_Output/output.tsv
# Run from the repository root:
#   bash 02_genomeQC/02_checkM.sh
# ============================================================================

# ============================================================================
# Set Paths 
# ============================================================================

# Directory containing the folders with .fna files
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
source_directory="$DATA_ROOT/Genome_Data/genomes/ncbi_dataset/data"
# Directory to copy the .fna files to
destination_directory="$DATA_ROOT/Genome_Data/genomes/fna_files"

# ============================================================================
# Relocate Genomes
# ============================================================================

# Create the destination directory if it doesn't exist
mkdir -p "$destination_directory/unfilt_genomes"

# Find and copy all .fna files from the source directory to the destination directory
find "$source_directory" -type f -name "*.fna" -exec cp {} "$destination_directory/unfilt_genomes" \;

# Count the number of folders in the source directory
num_folders=$(find "$source_directory" -mindepth 1 -maxdepth 1 -type d | wc -l)

echo "Number of folders in the source directory: $num_folders"

# Count the number of .fna files copied to the destination directory
num_files=$(find "$destination_directory/unfilt_genomes" -type f -name "*.fna" | wc -l)

echo "Number of .fna files copied to the destination directory: $num_files"
echo "All .fna files have been copied to $destination_directory/unfilt_genomes"

# ============================================================================
# Rename Genomes to Consistent Standard
# ============================================================================

echo "Running run_rename_genomes"

# Directory containing the files
binpath="$destination_directory/unfilt_genomes"

# Check if any .fna files exist
if [ ! "$(ls -A "$binpath"/*.fna 2>/dev/null)" ]; then
    echo "No .fna files found in "$binpath""
fi

# Loop through all .fna files in the directory
for file in "$binpath"/*.fna; do
    if [ -f "$file" ]; then
        # Extract the base name of the file
        basename=$(basename "$file")
        
        # Extract the GCA part and version, replacing . with _
        gca_part=$(echo "$basename" | sed -E 's/(GCA_[0-9]+\.[0-9]+).*/\1/' | tr '.' '_')
        
        # Rename the file
        mv "$file" "$binpath/$gca_part.fna"
        
        echo "Renamed $basename to $gca_part.fna"
    fi
done

# ============================================================================
# Run checkM 
# ============================================================================
# All genomes are processed in one CheckM run; for more than about 10,000 genomes,
# split the files into batches.
# CheckM reference data is read from CHECKM_DATA_PATH (default: 00_data/Genome_Data/checkM).

reference_file="$DATA_ROOT/Genome_Data/pAeruginosa.ms"

cd $destination_directory

export CHECKM_DATA_PATH="${CHECKM_DATA_PATH:-$DATA_ROOT/Genome_Data/checkM}"

binpath="$destination_directory/unfilt_genomes"
output="$destination_directory/CheckM_Output"

mkdir -p "$output"

# Get the total number of available cores
total_cores=$(nproc)

checkm analyze $reference_file -t "$total_cores" -x fna "$binpath" "$output"

checkm qa $reference_file -t "$total_cores" -o 2 --tab_table "$output" > "${output}/output.tsv"

echo "CheckM analysis complete"

# Count the number of folders in the CheckM_Output directory
num_output_folders=$(find "$output/bins" -mindepth 1 -maxdepth 1 -type d | wc -l)
echo "Number of folders in the CheckM_Output directory: $num_output_folders"