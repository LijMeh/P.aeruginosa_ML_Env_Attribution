#!/bin/bash
# ============================================================================
# Process Panaroo Output
# ============================================================================
# Processes the output from Panaroo and prepares it for model input.
#
# Requires: Python with pandas (see environment/ENVIRONMENT.txt).
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
#   MAMBA_ENV  optional micromamba environment to activate before running
# Input:   00_data/Model_Input/panarooOutput/gene_presence_absence.Rtab  (03_pangenomics/08_panaroo_custom.sh)
# Outputs (in 00_data/Model_Input/): grouped_gene_presence_absence.csv, grouped_gene_info.csv,
#          ModelInput.csv, Unique_Feature_Duplicates.csv, ModelInput_NoDuplicates.csv
# Run from the repository root:
#   bash 04_modelInputPrep/04_processPanarooOutput.sh
# ============================================================================

if [ -n "${MAMBA_ENV:-}" ]; then
    eval "$(micromamba shell hook --shell bash)"
    micromamba activate "$MAMBA_ENV"
fi

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
script_path="04_modelInputPrep"
input_path="$DATA_ROOT/Model_Input/panarooOutput"
output_path="$DATA_ROOT/Model_Input"

if [ ! -d "${output_path}" ]; then
    mkdir -p "${output_path}"
fi

echo "Processing Panaroo output..."

python ${script_path}/00_processPanarooOutput.py ${input_path} ${output_path}

echo "Removing duplicates..."

python ${script_path}/00_removeDuplicates.py ${output_path}

