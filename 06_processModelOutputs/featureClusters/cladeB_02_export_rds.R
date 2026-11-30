# ============================================================================
# Export Clade B Result Tables from .rds to csv
# ============================================================================
# Clade B: exports the result tables of 03_processShapBestModel.R from .rds to csv, including the genes that pass the
# neutral filter (post_neutral_genes_by_env.csv).
#
# Inputs (ENV_ATTRIBUTION_DATA is the directory that contains 00_data):
#   00_data/Gene_Filter_Results/CladeB/importance_<T>/
#       niche_results.rds, niche_results_raw.rds, niche_results_all_failed_passed_flat.rds
# Outputs (written into the same folder):
#   final_genes_by_env.csv, post_neutral_genes_by_env.csv, all_genes_failed_flag.csv
# Run from the repository root:
#   Rscript 06_processModelOutputs/featureClusters/cladeB_02_export_rds.R [importance_threshold = 0.001]
# ============================================================================

# ============================================================================
# Load Libraries
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
})

# ============================================================================
# Set Paths and Arguments
# ============================================================================
a <- commandArgs(trailingOnly = TRUE)
threshold <- if (length(a) >= 1) as.numeric(a[1]) else 0.001

mo <- file.path(
  Sys.getenv("ENV_ATTRIBUTION_DATA", "."), "00_data", "Gene_Filter_Results", "CladeB",
  sprintf("importance_%g", threshold)
)
out <- mo
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# Load and Flatten the Result Lists
# ============================================================================

# ---- Flatten a per-environment list into one table with an Env column ----
flat_list <- function(x)
  bind_rows(lapply(names(x), function(nm) {
    d <- x[[nm]]$combined_data
    if (is.null(d) || nrow(d) == 0) return(NULL)
    as.data.frame(d) %>% mutate(Env = nm, .after = gene)
  }))

fin <- flat_list(readRDS(file.path(mo, "niche_results.rds")))
raw <- flat_list(readRDS(file.path(mo, "niche_results_raw.rds")))
flg <- as.data.frame(readRDS(file.path(mo, "niche_results_all_failed_passed_flat.rds")))

# ============================================================================
# Write Outputs
# ============================================================================
fwrite(fin, file.path(out, "final_genes_by_env.csv"))
fwrite(raw, file.path(out, "post_neutral_genes_by_env.csv"))
fwrite(flg, file.path(out, "all_genes_failed_flag.csv"))

cat(
  "final rows", nrow(fin),
  "| unique final genes", n_distinct(fin$gene),
  "| post-neutral rows", nrow(raw),
  "| flag rows", nrow(flg),
  "| Failed values:", paste(names(table(flg$Failed)), table(flg$Failed), collapse = ", "),
  "\n"
)
cat("final environments:", paste(sort(unique(fin$Env)), collapse = ", "), "\n")
