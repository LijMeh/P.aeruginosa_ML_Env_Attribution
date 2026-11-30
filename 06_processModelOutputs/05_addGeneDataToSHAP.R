# ============================================================================
# Process extra data for SHAP genes
# ============================================================================
# Adds annotation and cluster information to the genes of the gene set produced
# by 03_processShapBestModel.R, so that the final figures and tables can use them.
#
# The SHAP results of the blocked models (Train genomes only) are used, so that
# the Test genomes are reserved for validation and not used in the analysis.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Gene_Filter_Results/Clade<CLADE>/importance_<IMPORTANCE_T>/niche_results.rds   (03_processShapBestModel.R)
#   Model_Input/gene_presence_absence_summary.csv                                    gene annotation (Gene, Non.unique.Gene.name, Annotation, ...)
# Outputs (in Gene_Filter_Results/Clade<CLADE>/importance_<IMPORTANCE_T>/):
#   genes_dropped_no_mean_abs_shap.csv, shap_genes_annotated_blocked_model.rds / .csv,
#   shap_genes_of_interest_blocked_model.csv (gene list), shap_genes_avg_across_envs_blocked_model.csv
# Environment variables: ENV_ATTRIBUTION_DATA, CLADE (A or B, required), IMPORTANCE_T (default 0.001, as in 03_processShapBestModel.R)
# Usage (from the repository root): CLADE=A Rscript 06_processModelOutputs/05_addGeneDataToSHAP.R
# ============================================================================

# ---- Load Required Packages ----
library(here)

source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_setup.R"))

# ---- Clade and result folder ----
CLADE <- Sys.getenv("CLADE")
stopifnot(CLADE %in% c("A", "B"))
IMPORTANCE_T <- as.numeric(Sys.getenv("IMPORTANCE_T", "0.001"))
filter_dir <- data_here("00_data", "Gene_Filter_Results", paste0("Clade", CLADE), sprintf("importance_%g", IMPORTANCE_T))

# ---- Load Data ----

results <- readRDS(file.path(filter_dir, "niche_results.rds"))

# Flatten all combined_data from results into one dataframe
results_flat <- lapply(names(results), function(nm) {
  results[[nm]]$combined_data %>%
    mutate(Env = nm, .after = gene)
}) %>% bind_rows()

gene_presence_absence_summary <- read.csv(
  data_here("00_data", "Model_Input", "gene_presence_absence_summary.csv")
) %>% as_tibble()

# ---- Drop genes without a mean_abs_shap value (never present in an evaluated genome) ----
genes_without_shap <- results_flat %>% filter(is.na(mean_abs_shap)) %>% pull(gene) %>% unique()
write.csv(data.frame(gene = genes_without_shap), file.path(filter_dir, "genes_dropped_no_mean_abs_shap.csv"), row.names = FALSE)
results_flat <- results_flat %>% filter(!gene %in% genes_without_shap)

# ---- Join extra data to SHAP results ----
results_flat_annotated <- results_flat %>%
  left_join(gene_presence_absence_summary, by = c("gene" = "Gene"))

# ---- Process cluster info ----

# For each cluster, get Annotation from the gene with the longest protein length
annotation_inferred_df <- results_flat_annotated %>%
  filter(!is.na(aa_cluster)) %>%
  group_by(aa_cluster) %>%
  filter(aa_length == max(aa_length, na.rm = TRUE)) %>%
  slice(1) %>%  # in case of ties, take the first
  ungroup() %>%
  select(aa_cluster, Annotation) %>%
  rename(Annotation_Inferred = Annotation)

# Join annotation_inferred_df
results_flat_clustered <- results_flat_annotated %>%
  left_join(annotation_inferred_df, by = "aa_cluster")


# Remove columns with .x/.y suffixes if they exist
dup_cols <- names(results_flat_clustered)[stringr::str_ends(names(results_flat_clustered), "\\.x") | 
                                                  stringr::str_ends(names(results_flat_clustered), "\\.y")]
if (length(dup_cols) > 0) {
  base_names <- unique(sub("[.]x$|[.]y$", "", dup_cols))
  for (bn in base_names) {
    x_col <- paste0(bn, ".x")
    y_col <- paste0(bn, ".y")
    if (x_col %in% names(results_flat_clustered)) {
      results_flat_clustered[[bn]] <- results_flat_clustered[[x_col]]
    } else if (y_col %in% names(results_flat_clustered)) {
      results_flat_clustered[[bn]] <- results_flat_clustered[[y_col]]
    }
  }
  results_flat_clustered <- results_flat_clustered %>% select(-all_of(dup_cols))
}

# Infer gene name by cluster: for each cluster, if any gene has a non-NA Non.unique.Gene.name, assign to all in cluster
if ("Non.unique.Gene.name" %in% colnames(results_flat_clustered)) {
  gene_name_map <- results_flat_clustered %>%
    filter(!is.na(aa_cluster)) %>%
    group_by(aa_cluster) %>%
    summarise(gene_name_cluster_inferred = first(na.omit(Non.unique.Gene.name)), .groups = "drop")
  
  results_flat_clustered <- results_flat_clustered %>%
    left_join(gene_name_map, by = "aa_cluster")
}

results_flat_clustered %>% filter(Env == "Adult CF") %>% arrange(desc(mean_abs_shap)) %>% head(10)

results_flat_clustered %>% colnames()

# ---- Export ----

saveRDS(
  results_flat_clustered,
  file.path(filter_dir, "shap_genes_annotated_blocked_model.rds")
)

results_flat_clustered_ordered <- results_flat_clustered %>% arrange(desc(mean_abs_shap))

write.csv(
  results_flat_clustered_ordered,
  file.path(filter_dir, "shap_genes_annotated_blocked_model.csv"),
  row.names = FALSE
)

# ---- Get Genes of Intrest for Cluster Validation ----
results_flat_clustered_ordered %>%
    select(gene) %>%
    distinct() %>%
    write.csv(
      file.path(filter_dir, "shap_genes_of_interest_blocked_model.csv"),
      row.names = FALSE
    )

# ---- Output Flat, Non-Redundant Gene List with average SHAP per gene ----

results_flat_clustered %>%
  group_by(gene) %>%
  summarise(
    mean_abs_shap_avg = mean(mean_abs_shap, na.rm = TRUE),
    aa_length = first(aa_length),
    longest_aa = first(longest_aa),
    aa_cluster = first(aa_cluster),
    Annotation_Inferred = first(Annotation_Inferred),
    gene_name_cluster_inferred = first(gene_name_cluster_inferred),
    Presence_Count_AllClasses = first(Presence_Count_AllClasses),
    Absence_Count_AllClasses = first(Absence_Count_AllClasses),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_abs_shap_avg)) %>%
  write.csv(
    file.path(filter_dir, "shap_genes_avg_across_envs_blocked_model.csv"),
    row.names = FALSE
  )
