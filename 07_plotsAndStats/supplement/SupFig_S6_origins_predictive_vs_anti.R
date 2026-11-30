# ============================================================================
# Supplementary Figure S6 (panels A and B): independent origins of
# environment-linked gene states in predictive and anti-predictive environments
# ============================================================================
# One figure per clade (S6A = Clade A, S6B = Clade B). For each gene state (loss
# of function, presence or absence of a variant feature) with summed SHAP
# importance of at least 0.10, the upper bar is the mean number of independent
# origins per 100 genomes over the environments where the SHAP model links that
# state (predictive); the lower bar is the same mean over the environments where
# the model links the opposite state of the gene (anti-predictive). Environments
# with no SHAP link are not shown. Bars are stacked by environment; a segment's
# width is the environment's value divided by the number of environments in the
# bar, so the segments add up to the mean; numbers give an environment's own
# value when it is 5 or more. Gene states with no independent origins in either
# group are left out. Gene symbols are in italics (PA#### locus tags and group_#
# names upright).
#
# Inputs (written by 11_independentOrigins/10_control_niches.py, which
# run_clade.sh runs for each clade):
#   00_data/Independent_Origins/CladeA/origins/control_niches_long.csv
#   00_data/Independent_Origins/CladeB/origins/control_niches_long.csv
#       one row per gene state and environment: gene, measure, niche,
#       niche_tips, origins, role, control_reason, linked_niche,
#       importance_linked
# Outputs (in the figure directory), each 6.6 x 5.6 in:
#   SupFig_S6A_origins_CladeA.png (300 dpi) and .pdf
#   SupFig_S6B_origins_CladeB.png (300 dpi) and .pdf
# Packages: here, ggplot2, dplyr, readr, tidyr, stringr
# Run from anywhere inside the repository:
#   Rscript 07_plotsAndStats/supplement/SupFig_S6_origins_predictive_vs_anti.R
# ============================================================================

# ============================================================================
# Load Packages and Configuration
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
})
source(here("00_R_configs", "config.R"))

# ---- Environment colours ----
env_col <- c("Adult CF" = "#F3BA36", "Pediatric CF" = "#F7D074", "Bronchiectasis" = "#E36B2E",
             "Hospital" = "#727272", "Aquatic" = "#9CBED2", "Blood" = "#7F4348",
             "Urinary" = "#A8441B", "Wound" = "#C57066", "Fecal" = "#B89C8D")

# ============================================================================
# Define the Figure Function
# ============================================================================

# Draws and saves the figure of one clade from its control_niches_long.csv; `out` is the file name without extension.
make_fig <- function(csv, out) {

  # ---- Read the table: gene symbol, gene state, and predictive / anti-predictive flags per row ----
  d <- read_csv(csv, show_col_types = FALSE) %>%
    mutate(sym = str_remove(gene, " \\(.*\\)$"),
           state = recode(measure, "loss of function" = "loss", "gene present" = "present", "gene absent" = "absent"),
           unit = paste0(sym, " (", state, ")"),
           predictive = role %in% c("linked", "shared"),
           anti = control_reason %in% "opposite state linked")

  # ---- One row per gene state and environment ----
  # An environment is predictive if any row of the gene state links it.
  u <- d %>%
    group_by(unit, niche) %>%
    summarise(origins = first(origins),
              n = first(niche_tips),
              pct = 100 * first(origins) / first(niche_tips),
              predictive = any(predictive),
              anti = any(anti),
              .groups = "drop") %>%
    mutate(anti = anti & !predictive,
           type = ifelse(predictive, "Predictive", ifelse(anti, "Anti-predictive", NA))) %>%
    filter(!is.na(type))

  # ---- Mean origins per 100 genomes for each gene state and group ----
  tot <- u %>%
    group_by(unit, type) %>%
    summarise(total = mean(pct), .groups = "drop") %>%
    pivot_wider(names_from = type, values_from = total, values_fill = 0)

  # ---- Gene states with summed SHAP importance of at least MIN_IMP, ordered by importance ----
  MIN_IMP <- 0.10
  imp <- d %>%
    filter(role == "linked") %>%
    distinct(unit, linked_niche, importance_linked) %>%
    group_by(unit) %>%
    summarise(shap = sum(importance_linked), .groups = "drop")
  keep <- imp %>%
    filter(shap >= MIN_IMP) %>%
    arrange(desc(shap))

  # Gene states with no independent origins in either group have nothing to plot and are left out
  no_origins <- u %>%
    group_by(unit) %>%
    summarise(total = sum(origins), .groups = "drop") %>%
    filter(total == 0) %>%
    pull(unit)
  keep <- keep %>% filter(!unit %in% no_origins)
  ord <- keep$unit
  u <- u %>% filter(unit %in% ord)
  tot <- tot %>% filter(unit %in% ord)

  # ---- Axis labels: gene symbol (italic for gene names), state and summed SHAP importance ----
  shap_lab <- setNames(sprintf("%s  %.2f", ord, keep$shap), ord)
  idx <- setNames(rev(seq_along(ord)), ord)
  mk_expr <- function(unit, shap) {
    sym <- str_remove(unit, " \\(.*$")
    st <- str_extract(unit, "\\(.*\\)$")
    if (grepl("^PA[0-9]+|^group_|PA14_", sym)) parse(text = sprintf("\"%s\"~\"%s\"~\"%.2f\"", sym, st, shap))[[1]]
    else parse(text = sprintf("italic(\"%s\")~\"%s\"~\"%.2f\"", sym, st, shap))[[1]]
  }
  lab_expr <- setNames(lapply(seq_along(ord), function(i) mk_expr(ord[i], keep$shap[i])), ord)

  # ---- Stacked segments: environments in a fixed order within each bar ----
  envs <- names(env_col)
  seg <- u %>%
    group_by(unit, type) %>%
    mutate(k_all = n()) %>%
    ungroup() %>%
    mutate(niche = factor(niche, envs),
           yc = idx[unit] + ifelse(type == "Predictive", 0.2, -0.2)) %>%
    filter(origins > 0) %>%
    arrange(unit, type, niche) %>%
    group_by(unit, type) %>%
    mutate(k = n(), w = pct / first(k_all), xmax = cumsum(w), xmin = xmax - w) %>%
    ungroup()

  # ---- Plot ----
  # Segments are labelled with the environment's own value when it is at least lab_min.
  lab_min <- 5
  p <- ggplot(seg) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = yc - 0.18, ymax = yc + 0.18, fill = niche, alpha = type),
              colour = "white", linewidth = 0.2) +
    geom_text(data = seg %>% filter(pct >= lab_min),
              aes(x = (xmin + xmax) / 2, y = yc, label = sprintf("%.1f", pct)), size = 2.9, colour = "black") +
    scale_fill_manual(values = env_col, breaks = envs, name = NULL) +
    scale_alpha_manual(values = c("Predictive" = 1, "Anti-predictive" = 0.5), name = NULL) +
    scale_y_continuous(breaks = unname(idx), labels = lab_expr[names(idx)], expand = expansion(add = 0.6)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Independent origins per 100 genomes\n(mean over the environments in the group)", y = NULL) +
    guides(fill = guide_legend(nrow = 3, order = 1),
           alpha = guide_legend(order = 2, override.aes = list(fill = "grey40"))) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          legend.position = "bottom",
          legend.box = "vertical",
          legend.text = element_text(size = 9),
          legend.key.size = unit(0.4, "cm"),
          axis.text.y = element_text(size = 10),
          axis.title.x = element_text(size = 10))

  # ---- Save (PNG and PDF) ----
  ggsave(fig_here(paste0(out, ".png")), p, width = 6.6, height = 5.6, dpi = 300, bg = "white")
  ggsave(fig_here(paste0(out, ".pdf")), p, width = 6.6, height = 5.6, bg = "white")
}

# ============================================================================
# Draw the Figure for Each Clade
# ============================================================================
make_fig(data_here("00_data", "Independent_Origins", "CladeA", "origins", "control_niches_long.csv"), "SupFig_S6A_origins_CladeA")
make_fig(data_here("00_data", "Independent_Origins", "CladeB", "origins", "control_niches_long.csv"), "SupFig_S6B_origins_CladeB")
