# ============================================================================
# Helpers for the mutation panels (Figure 3C and the supplementary mutation figures)
# ============================================================================
# The mutation panels show the 15 most important features of each clade (the same
# features as Figure 3A) at the level of the reference gene they were analyzed
# against. These functions find those genes and determine which panel titles are bold.
# Requires: dplyr, readr, and config.R / 00_figure_helpers.R to be sourced.
# ============================================================================

# Reference gene (analysis unit) of each of the n most important features:
# the PAO1 locus when the feature was matched to PAO1, otherwise the feature itself.
# A feature is bold when it differs from the reference (label class Variant or
# Fragment). Returns one row per gene in order of importance.
top_feature_units <- function(clade, n = 15) {
  clade_dir <- data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade))
  shap_table <- readr::read_csv(file.path(clade_dir, "shap_genes_annotated.csv"), show_col_types = FALSE)
  gene_names <- readr::read_csv(file.path(clade_dir, "gene_names.csv"), show_col_types = FALSE)
  label_classes <- readr::read_csv(file.path(clade_dir, "feature_label_class.csv"), show_col_types = FALSE)

  shap_table %>%
    dplyr::group_by(gene) %>%
    dplyr::summarise(global_mean_abs_shap = mean(mean_abs_shap, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(global_mean_abs_shap)) %>%
    dplyr::slice_head(n = n) %>%
    dplyr::left_join(dplyr::select(gene_names, gene, ref_used, PAO1_locus_tag), by = "gene") %>%
    dplyr::left_join(dplyr::select(label_classes, gene, label_class), by = "gene") %>%
    dplyr::mutate(
      unit = ifelse(ref_used == "PAO1" & !is.na(PAO1_locus_tag), PAO1_locus_tag, gene),
      bold = label_class %in% c("Variant", "Fragment")
    ) %>%
    dplyr::distinct(unit, .keep_all = TRUE)
}

# Panel labels (gene names used in the mutation models) of the genes in panel_units
mutation_panel_labels <- function(models, panel_units) {
  unit_labels <- models$input_any %>%
    dplyr::distinct(gene, Gene.Name) %>%
    dplyr::mutate(gene = as.character(gene), Gene.Name = as.character(Gene.Name))
  list(
    all = unit_labels$Gene.Name[match(panel_units$unit, unit_labels$gene)],
    bold = unit_labels$Gene.Name[match(panel_units$unit[panel_units$bold], unit_labels$gene)]
  )
}

# Draw the panel titles of a mutation figure built with facet_wrap on Gene_Label,
# in bold for the labels in bold_labels
style_mutation_strips <- function(plot, bold_labels, ncol) {
  panel_levels <- levels(factor(plot$data$Gene_Label))
  if (!is.null(levels(plot$data$Gene_Label))) panel_levels <- levels(plot$data$Gene_Label)
  faces <- ifelse(panel_levels %in% bold_labels, "bold", "plain")

  plot + ggh4x::facet_wrap2(
    ~ Gene_Label, ncol = ncol,
    strip = ggh4x::strip_themed(text_x = ggh4x::elem_list_text(face = faces))
  )
}
