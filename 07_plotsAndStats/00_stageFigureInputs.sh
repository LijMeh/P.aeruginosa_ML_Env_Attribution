#!/bin/bash
# ============================================================================
# Stage the Figure Input Files
# ============================================================================
# Copies the outputs of the analysis stages into 00_data/Figure_Processed_Data/, the folder the figure scripts read from.
# Missing source files are reported at the end; the script exits with status 1 if any is missing.
#
# Sources (all under 00_data/): Model_Input/, Final_Classifier/, Final_Genes/, Reference_Genes/, Mutation_Calling/models/,
#   Phylogeny/, ANI_Clusters/fastANI_output/ANI_clusters/, Phenotypes/.
# Destination layout: see the table "Input files" in 07_plotsAndStats/README.md.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Run from the repository root:
#   bash 07_plotsAndStats/00_stageFigureInputs.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
FP="$DATA_ROOT/Figure_Processed_Data"
missing=0

# ============================================================================
# Define the Copy Helper
# ============================================================================

# Copies one file, creating the destination folder; a missing source is reported and counted.
copy() { # copy <source> <destination>
  if [ -f "$1" ]; then
    mkdir -p "$(dirname "$2")"
    cp -f "$1" "$2"
  else
    echo "MISSING: $1"
    missing=1
  fi
}

# ============================================================================
# Stage the Per-Clade Files
# ============================================================================

for c in A B; do
  copy "$DATA_ROOT/Model_Input/Clade$c/testTrainMetadata.csv" "$FP/Clade$c/testTrainMetadata.csv"

  for f in final_model_fpr.csv final_model_tpr.csv final_model_raw_probs.csv final_model_test_metrics.csv; do
    copy "$DATA_ROOT/Final_Classifier/Clade$c/$f" "$FP/Clade$c/final_model/$f"
  done

  copy "$DATA_ROOT/Final_Genes/Clade$c/shap_genes_annotated.csv" "$FP/Clade$c/shap_genes_annotated.csv"
  copy "$DATA_ROOT/Final_Genes/Clade$c/final_genes_by_env.csv" "$FP/Clade$c/final_genes_by_env.csv"
  copy "$DATA_ROOT/Reference_Genes/Clade$c/gene_names.csv" "$FP/Clade$c/gene_names.csv"
  copy "$DATA_ROOT/Reference_Genes/Clade$c/feature_label_class.csv" "$FP/Clade$c/feature_label_class.csv"
  copy "$DATA_ROOT/Mutation_Calling/models/Clade$c/mutation_models_Clade$c.RDS" "$FP/Clade$c/mutation_models.RDS"
  copy "$DATA_ROOT/Phylogeny/phylo_filtered_rooted_treedata_$c.RDS" "$FP/Clade$c/phylo_filtered_rooted_treedata.RDS"
  copy "$DATA_ROOT/Phylogeny/consenTrait_data_$c.RDS" "$FP/Clade$c/consenTrait_data.RDS"
done

# ============================================================================
# Stage the ANI Groups and Experimental Phenotypes
# ============================================================================

# ANI group assignments at the five thresholds shown in Fig 1C
for t in 99.33 99.5 99.75 99.96 99.99; do
  src=$(find "$DATA_ROOT/ANI_Clusters/fastANI_output/ANI_clusters" -name "ANI_cluster_${t}_output.csv" 2>/dev/null | head -n 1)
  copy "${src:-$DATA_ROOT/ANI_Clusters/fastANI_output/ANI_clusters/ANI_$t/ANI_cluster_${t}_output.csv}" "$FP/ANI_Clusters/ANI_cluster_${t}_output.csv"
done

for f in experimental_metadata.csv experimental_tree.rds pgls_env_tests.csv pgls_pairwise.csv; do
  copy "$DATA_ROOT/Phenotypes/$f" "$FP/Experimental_Phenotypes/$f"
done

# ============================================================================
# Report the Result
# ============================================================================

[ "$missing" -eq 0 ] && echo "All figure inputs staged in $FP" || { echo "Some inputs are missing (see above)."; exit 1; }
