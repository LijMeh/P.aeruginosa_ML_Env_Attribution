# Package setup shared by the R scripts. Source 00_R_configs/config.R first
# (it defines FIG_PATH, data_here() and fig_here()).

# Set Posit Package Manager for faster installations on Ubuntu
options(repos = c(CRAN = 'https://packagemanager.posit.co/cran/latest'))

# Load packages (missing packages are reported, never installed)
pkgs <- c("here", "conflicted", "parallel", "tidyverse", "tidyr", "data.table", "dplyr",
          "patchwork", "ggplot2", "ggview", "ggnewscale", "ggimage", "ggforce", "ggrepel",
          "emmeans", "multcomp", "multcompView", "lme4", "ggtree", "ggtreeExtra",
          "AnnotationHub", "ggsankey", "pheatmap")
for (p in pkgs) {
  if (requireNamespace(p, quietly = TRUE)) {
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  } else {
    message("Package not available, skipped: ", p)
  }
}

# Set Defaults

suppressMessages(conflict_prefer_all("dplyr"))
suppressMessages(conflict_prefer_all("tidyverse"))
if (requireNamespace("ggsankey", quietly = TRUE)) conflict_prefer("make_long", "ggsankey")
conflict_prefer("merge", "base")
conflicts_prefer(purrr::map)

save_ggplots <- function(plots, prefix = "plot", out_dir = NULL) {
  # Ensure output directory exists
  # Figures go to ENV_ATTRIBUTION_FIGURES (see config.R), sub-folder "Figures"
  out_dir <- do.call(file.path, c(list(FIG_PATH, "Figures"), as.list(out_dir)))
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  # Helper to save a single plot
  save_one_plot <- function(plot, name) {
    ggsave(
      filename = file.path(out_dir, paste0(name, ".png")),
      plot = plot,
      width = 6,
      height = 4,
      dpi = 300
    )
  }
  
  # If input is a list, save each with its name
  if (is.list(plots)) {
    for (nm in names(plots)) {
      save_one_plot(plots[[nm]], nm)
    }
  } else {
    # Single plot
    save_one_plot(plots, prefix)
  }
}
