# ============================================================================
# Data and figure locations
# ============================================================================
# Every script reads its inputs through data_here() and writes its figures
# through fig_here(). Set the two environment variables below (for example in
# the .Renviron file of your home directory) or edit the fallback values in
# this file.
#
#   ENV_ATTRIBUTION_DATA     directory that contains the 00_data/ folder
#   ENV_ATTRIBUTION_FIGURES  directory that receives the figures
#                            (default: <ENV_ATTRIBUTION_DATA>/figures)
# ============================================================================

DATA_PATH <- Sys.getenv("ENV_ATTRIBUTION_DATA", unset = "path/to/data")
if (!dir.exists(DATA_PATH)) {
  stop("Data directory not found: ", DATA_PATH,
       "\nSet ENV_ATTRIBUTION_DATA or edit DATA_PATH in 00_R_configs/config.R")
}

FIG_PATH <- Sys.getenv("ENV_ATTRIBUTION_FIGURES", unset = file.path(DATA_PATH, "figures"))

# Helper functions to build paths inside the data and figure directories
data_here <- function(...) {
  file.path(DATA_PATH, ...)
}

fig_here <- function(...) {
  path <- file.path(FIG_PATH, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}
