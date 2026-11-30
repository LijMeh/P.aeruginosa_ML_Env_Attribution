#!/bin/bash
# ============================================================================
# Script Runs Bakta
# ============================================================================
# This script runs Bakta on the genomes that passed the checkM quality filter. 
#
# Requires: Bakta (with its database) and GNU parallel on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Inputs:  00_data/Genome_Data/genomes/fna_files/filt_genomes/*.fna
#          00_data/Genome_Data/bakta_db/db   Bakta database
# Output:  00_data/Genome_Data/bakta_annotations/<genome>/  one folder per genome
# Run from the repository root:
#   bash 03_pangenomics/01_bakta.sh
# ============================================================================

# ============================================================================
# Set Paths 
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
pathToGenomes="$DATA_ROOT/Genome_Data/genomes/fna_files/filt_genomes"
baktaDB="$DATA_ROOT/Genome_Data/bakta_db/db"
baktaOutput="$DATA_ROOT/Genome_Data/bakta_annotations"

# ============================================================================
# Run Bakta
# ============================================================================

cd $pathToGenomes # location of fasta files

# Number of cores per Bakta run
coresPerRun=2

# Get the number of available cores and divide by the number of cores per run
numCores=$(($(nproc) / coresPerRun))

export baktaDB baktaOutput

# Use GNU Parallel to run the jobs in parallel
ls *.fna | parallel -j $numCores 'basename=$(basename {} .fna); echo "Processing: $basename"; bakta --db $baktaDB --threads '"$coresPerRun"' -o "$baktaOutput"/"${basename}" --force {}'