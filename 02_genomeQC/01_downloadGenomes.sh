#!/bin/bash
# ============================================================================
# Script to download genomes for P. aeruginosa
# ============================================================================
# This script uses the assembly accessions from the filtered metadata to download
# the corresponding genome sequences from NCBI.
#
# Requires: NCBI datasets command-line tool and unzip on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Inputs:  00_data/Genome_Data/assemblyAccessions.txt (01_metadataPrep/02_filterGenomeMetadata.py): all accessions to download;
#          optionally 00_data/Genome_Data/genomesToDownload.txt, a subset of it (space- or newline-separated), which is used instead when present
# Output:  00_data/Genome_Data/genomes/  (NCBI dataset layout, ncbi_dataset/data/...)
# Run from the repository root:
#   bash 02_genomeQC/01_downloadGenomes.sh
# ============================================================================

# ============================================================================
# Set Paths 
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
input_file="$DATA_ROOT/Genome_Data/assemblyAccessions.txt"
download_folder="$DATA_ROOT/Genome_Data/genomes"
genomesToDownload="$DATA_ROOT/Genome_Data/genomesToDownload.txt"
[ -f "$genomesToDownload" ] || genomesToDownload="$input_file"

# ============================================================================
#  Download Genomes
# ============================================================================

mkdir -p $download_folder

datasetsInput=$(<$genomesToDownload)

datasets download genome accession $datasetsInput --dehydrated --filename $download_folder/new_PA.zip

unzip $download_folder/new_PA.zip -d $download_folder/

datasets rehydrate --directory $download_folder/