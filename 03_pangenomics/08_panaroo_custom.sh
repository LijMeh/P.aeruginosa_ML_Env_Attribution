#!/bin/bash
# ============================================================================
# Run Panaroo
# ============================================================================
# This script runs a custom implementation of Panaroo on a set of GFF files.
# Specifically, it enforces a STRICT 100% protein identity clustering threshold
# by turning off the refind mode and manually setting strict clustering parameters
# throughout the pipeline, including in sections that are not usually exposed to
# the user. 
#
# Requires: Panaroo (version in environment/ENVIRONMENT.txt) on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
#   PANAROO_ENV  optional micromamba environment that provides panaroo
#   THREADS      number of threads (default 200)
# Inputs:  00_data/Genome_Data/bakta_annotations/*/*.gff3  (01_bakta.sh)
# Outputs: 00_data/Genome_Data/gff/*.gff3   (annotations moved to one folder)
#          00_data/Model_Input/panarooOutput/   Panaroo results, including gene_presence_absence.Rtab
# Run from the repository root:
#   bash 03_pangenomics/08_panaroo_custom.sh
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"

# ============================================================================
# Move GFF files to a single directory
# ============================================================================

mkdir -p "$DATA_ROOT/Genome_Data/gff"

find "$DATA_ROOT/Genome_Data/bakta_annotations" -name "*.gff3" -type f -exec mv {} "$DATA_ROOT/Genome_Data/gff/" \;

# ============================================================================
# Run Panaroo
# ============================================================================

if [ -n "${PANAROO_ENV:-}" ]; then
    eval "$(micromamba shell hook --shell bash)"
    micromamba activate "$PANAROO_ENV"
fi

panaroo \
    -i "$DATA_ROOT"/Genome_Data/gff/*.gff3 \
    -o "$DATA_ROOT/Model_Input/panarooOutput" \
    --clean-mode strict \
    --threshold 1.0 \
    --family_threshold 1.0 \
    --len_dif_percent 1.0 \
    --family_len_dif_percent 1.0 \
    --refind-mode off \
    --threads "${THREADS:-200}" \
    --merge_paralogs \
    --remove-invalid-genes
