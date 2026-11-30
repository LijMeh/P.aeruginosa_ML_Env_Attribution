# ============================================================================
# Helper functions shared by the analysis and figure scripts
# ============================================================================
# Loaded with source(here("00_R_configs", "00_functions.R")). Needs dplyr, tidyr,
# stringr, purrr, tibble and ggplot2 to be attached by the calling script;
# lme4, emmeans, multcompView and castor are called with their package prefix.
# Sections:
#   1. Blocked-model evaluation: per-environment accuracy and normalised accuracy
#   2. Niche names: mapping of the original environment labels to class names
#   3. Per-gene mutation models (logistic GLM / GLMER) and their reporting tables
#   4. Constraint depth on the phylogeny (castor::consentrait_depth)
#
# The blocked-model results tables hold one row per model with the columns model
# (e.g. Cluster_<n>_..._holdout or _baseline), True.Labels and Predicted.Labels
# (text lists of quoted environment names, one entry per genome).
# ============================================================================

# ---- Functions for Blocked Model Evaluation ----

# Per-environment accuracy pooled over all models of one type. Labels are parsed out of the
# quoted text lists; blocked = TRUE uses the held-out-block models, FALSE the baseline models.
# Returns n genomes, correct, wrong and accuracy per true environment.
calc_env_accuracy <- function(df, blocked = TRUE) {
  # Filter for isolated models
  if(blocked == TRUE){
    df <- df %>% filter(str_detect(model, "_(isolated|holdout)$"))
    } else {
        df <- df %>% filter(str_detect(model, "_baseline$"))
    }
  
  # For each row, split True and Predicted labels, then compare
  env_results <- lapply(seq_len(nrow(df)), function(i) {
    true_envs <- str_extract_all(df$True.Labels[i], "'([^']+)'")[[1]]
    pred_envs <- str_extract_all(df$Predicted.Labels[i], "'([^']+)'")[[1]]
    # Remove quotes
    true_envs <- gsub("'", "", true_envs)
    pred_envs <- gsub("'", "", pred_envs)
    data.frame(
      ENV = true_envs,
      Correct = true_envs == pred_envs,
      stringsAsFactors = FALSE
    )
  })

  env_results_df <- bind_rows(env_results)

  env_summary <- env_results_df %>%
    group_by(ENV) %>%
    summarise(
      n = n(),
      correct = sum(Correct),
      wrong = n - correct,
      accuracy = correct / n
    ) %>%
    arrange(desc(accuracy))
  
  env_summary
}

# Accuracy rescaled so that 0 = chance and 1 = perfect, with chance = 1 / number of environments.
calc_normalized_accuracy <- function(env_df) {
  num_unique_envs <- env_df %>% distinct(ENV) %>% nrow()
  prob_random <- 100 / num_unique_envs
  
  env_df %>%
    mutate(
      normalized_accuracy = ((accuracy * 100 - prob_random) / (100 - prob_random))
    )
}

# ---- Remap Niche Names Using Standard Mapping ----
# Harmonises the spellings of niche labels (including alternative spellings found in the metadata) to the
# names used in the figures; labels not listed become NA.
remap_niches <- function(niche_vector) {
  niche_map <- c(
    "Bronchiectasis" = "Bronchiectasis",
    "CF" = "Adult CF",
    "early.CF" = "Pediatric CF",
    "Early CF" = "Pediatric CF",
    "Early.CF" = "Pediatric CF",
    "Urinary" = "Urinary",
    "Gastrointestinal" = "Gastrointestinal",
    "Wound" = "Wound",
    "Blood" = "Blood",
    "Aquatic" = "Aquatic",
    "Ocean" = "Aquatic",
    "Hospital Environment" = "Hospital",
    "Hospital.Environment" = "Hospital",
    "Rectal/Feces" = "Fecal",
    "Rectal-Feces" = "Fecal",
    "Rectal.Feces" = "Fecal"
  )
  recode(niche_vector, !!!niche_map, .default = NA_character_)
}

# ---- Fit GLMER Model for Single Gene ----
# Fits Mutated ~ Niche for one gene. With random-effect columns a mixed logistic model
# (lme4::glmer, bobyqa optimizer) with one random intercept per column is used; otherwise a plain logistic GLM.
# Genes are skipped (status 'skipped' with a reason) when they have fewer than 10 genomes, no variation in the
# outcome, only one environment, or a random-effect column with a single level; fitting errors are returned
# as status 'error'. Successful fits return the model, coefficient table and counts per environment.
fit_gene_glmer <- function(gene_name, df_analysis, random_effect_vars = NULL) {
  
  gene_name <- as.character(gene_name)
  random_effect_vars <- random_effect_vars %>%
    unlist(use.names = FALSE) %>%
    as.character()
  random_effect_vars <- unique(random_effect_vars[!is.na(random_effect_vars) & nzchar(trimws(random_effect_vars))])
  use_random_effect <- length(random_effect_vars) > 0
  
  df_gene <- df_analysis %>%
    filter(gene == gene_name) %>%
    droplevels()
  
  cat(strrep("=", 80), "\n")
  cat("ANALYZING GENE:", gene_name, "\n")
  cat(strrep("=", 80), "\n")
  cat("Samples: n =", nrow(df_gene), "\n")
  cat("Mutation rate:", round(mean(df_gene$Mutated), 3), "\n\n")
    
  # Skip if too few samples
  if (nrow(df_gene) < 10) {
    cat("  ✗ Skipped: too few samples\n\n")
    return(list(
      gene = gene_name,
      status = "skipped",
      reason = "too few samples"
    ))
  }
  
  # Check if we have variation in both outcome and predictors
  if (length(unique(df_gene$Mutated)) < 2) {
    cat("  ✗ Skipped: no variation in mutation status\n\n")
    return(list(
      gene = gene_name,
      status = "skipped",
      reason = "no variation in outcome"
    ))
  }
  
  if (dplyr::n_distinct(stats::na.omit(df_gene$Niche)) < 2) {
    cat("  ✗ Skipped: only one environment represented\n\n")
    return(list(
      gene = gene_name,
      status = "skipped",
      reason = "insufficient environment variation"
    ))
  }

  if (use_random_effect && !all(random_effect_vars %in% names(df_gene))) {
    missing_vars <- setdiff(random_effect_vars, names(df_gene))
    cat("  ✗ Skipped: random effect column not found in analysis data\n\n")
    return(list(
      gene = gene_name,
      status = "skipped",
      reason = paste0("random effect column missing: ", paste(missing_vars, collapse = ", "))
    ))
  }

  if (use_random_effect) {
    low_var_cols <- random_effect_vars[vapply(
      random_effect_vars,
      function(v) dplyr::n_distinct(stats::na.omit(df_gene[[v]])) < 2,
      logical(1)
    )]
  } else {
    low_var_cols <- character(0)
  }

  if (length(low_var_cols) > 0) {
    cat("  ✗ Skipped: one or more random-effect groups have only one observed level\n\n")
    return(list(
      gene = gene_name,
      status = "skipped",
      reason = paste0("insufficient random-effect variation: ", paste(low_var_cols, collapse = ", "))
    ))
  }
  
  # ---- Fit the model ----
  # One random intercept per random-effect column; coefficients are on the log-odds scale.
  tryCatch({
    if (use_random_effect) {
      random_terms <- paste0("(1 | `", random_effect_vars, "`)", collapse = " + ")
      model_formula <- as.formula(paste0("Mutated ~ Niche + ", random_terms))

      model <- lme4::glmer(
        model_formula,
        data = df_gene,
        family = binomial(link = "logit"),
        control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)),
        nAGQ = 1
      )
      random_effects <- lme4::ranef(model)
      fixed_effects <- lme4::fixef(model)
    } else {
      model_formula <- Mutated ~ Niche
      model <- glm(
        model_formula,
        data = df_gene,
        family = binomial(link = "logit")
      )
      random_effects <- NULL
      fixed_effects <- coef(model)
    }
    
    cat("  ✓ Model fitted successfully\n\n")
    
    list(
      gene = gene_name,
      status = "success",
      model = model,
      coef_summary = coef(summary(model)),
      fixed_effects = fixed_effects,
      random_effects = random_effects,
      vcov = vcov(model),
      n_obs = nrow(df_gene),
      n_mutated = sum(df_gene$Mutated),
      niche_counts = df_gene %>%
        dplyr::group_by(Niche) %>%
        dplyr::summarise(n_niche = dplyr::n(), n_mutated_niche = sum(Mutated == 1, na.rm = TRUE), .groups = "drop")
    )
    
  }, error = function(e) {
    cat("  ✗ Model fitting failed:", e$message, "\n\n")
    list(
      gene = gene_name,
      status = "error",
      error_message = e$message
    )
  })
}

# ---- Summarize Effects from Fitted GLMER Model ----
# For one fitted gene model: estimated mutation probability per environment (emmeans, response scale)
# and all pairwise environment contrasts with Tukey-adjusted P values. Significance threshold: P < 0.05.
# Returns one row per comparison, or NULL when the model or contrasts are unavailable.
summarize_gene_effects <- function(result_obj, df_analysis, gene_name_lookup) {
  if (is.null(result_obj) || result_obj$status != "success") {
    return(NULL)
  }

  gene_label <- unname(gene_name_lookup[as.character(result_obj$gene)])
  if (length(gene_label) == 0 || is.na(gene_label) || gene_label == "") {
    gene_label <- as.character(result_obj$gene)
  }

  emm_obj <- tryCatch(
    emmeans::emmeans(result_obj$model, ~ Niche),
    error = function(e) NULL
  )
  if (is.null(emm_obj)) {
    return(NULL)
  }

  emm_probs <- tryCatch(
    as.data.frame(summary(emm_obj, type = "response")),
    error = function(e) NULL
  )
  if (is.null(emm_probs) || nrow(emm_probs) < 2) {
    return(NULL)
  }

  prob_col <- dplyr::case_when(
    "prob" %in% names(emm_probs) ~ "prob",
    "response" %in% names(emm_probs) ~ "response",
    "emmean" %in% names(emm_probs) ~ "emmean",
    TRUE ~ NA_character_
  )
  if (is.na(prob_col)) {
    return(NULL)
  }

  prob_tbl <- emm_probs %>%
    transmute(
      Niche = as.character(Niche),
      Probability = as.numeric(.data[[prob_col]])
    )

  pair_tbl <- tryCatch(
    as.data.frame(
      summary(
        emmeans::contrast(emm_obj, method = "pairwise", adjust = "tukey"),
        infer = c(TRUE, TRUE)
      )
    ),
    error = function(e) NULL
  )
  if (is.null(pair_tbl) || nrow(pair_tbl) == 0 || !"contrast" %in% names(pair_tbl)) {
    return(NULL)
  }

  pair_tbl <- pair_tbl %>%
    mutate(
      Comparison_Group = trimws(sub(" - .*", "", contrast)),
      Reference_Group = trimws(sub(".* - ", "", contrast))
    ) %>%
    left_join(
      prob_tbl %>% rename(Comparison_Group = Niche, Comparison_Probability = Probability),
      by = "Comparison_Group"
    ) %>%
    left_join(
      prob_tbl %>% rename(Reference_Group = Niche, Reference_Probability = Probability),
      by = "Reference_Group"
    )

  niche_n_lookup <- if (!is.null(result_obj$niche_counts)) setNames(result_obj$niche_counts$n_niche, as.character(result_obj$niche_counts$Niche)) else NULL

  pair_tbl %>%
    mutate(
      Difference_Percentage_Points = (Comparison_Probability - Reference_Probability) * 100,
      P_Value = .data[["p.value"]],
      Significant = ifelse(!is.na(P_Value) & P_Value < 0.05, "Yes", "No"),
      Direction = ifelse(
        Difference_Percentage_Points > 0,
        "Higher",
        ifelse(Difference_Percentage_Points < 0, "Lower", "No change")
      ),
      Comparison = paste0(Comparison_Group, " vs ", Reference_Group),
      Interpretation = dplyr::case_when(
        Significant == "No" ~ paste0("No significant difference detected for ", Comparison_Group, " vs ", Reference_Group),
        Difference_Percentage_Points > 0 ~ paste0(Comparison_Group, " has a higher mutation probability than ", Reference_Group, " by ", round(abs(Difference_Percentage_Points), 1), " percentage points"),
        Difference_Percentage_Points < 0 ~ paste0(Comparison_Group, " has a lower mutation probability than ", Reference_Group, " by ", round(abs(Difference_Percentage_Points), 1), " percentage points"),
        TRUE ~ paste0(Comparison_Group, " and ", Reference_Group, " have similar mutation probability")
      ),
      Gene = result_obj$gene,
      Gene_Name = gene_label,
      n_Reference_Group = if (is.null(niche_n_lookup)) NA_integer_ else as.integer(unname(niche_n_lookup[Reference_Group])),
      n_Comparison_Group = if (is.null(niche_n_lookup)) NA_integer_ else as.integer(unname(niche_n_lookup[Comparison_Group]))
    ) %>%
    transmute(
      Gene,
      Gene_Name,
      Comparison,
      Reference_Group,
      n_Reference_Group,
      Comparison_Group,
      n_Comparison_Group,
      Reference_Probability = round(Reference_Probability, 3),
      Comparison_Probability = round(Comparison_Probability, 3),
      Difference_Percentage_Points = round(Difference_Percentage_Points, 1),
      Direction,
      Significant,
      P_Value,
      Interpretation
    )
}

# ---- Run Full GLMER Analysis Pipeline ----
# Runs the per-gene mutation models for all genes of df_input (columns gene, Niche, Mut_Status, Gene.Name).
# Mut_Status values in mut_wt_values count as wild type (Mutated = 0); all other non-missing values, or only
# those in mut_case_values when given, count as mutated (Mutated = 1). niche_ref sets the reference environment.
# Returns coefficient and odds-ratio tables (Wald 95% CI), pairwise summaries, the per-gene fits,
# and 'adapted_genes': genes for which every environment coefficient is negative and significant.
run_glmer_analysis <- function(
  df_input,
  reference_name,
  niche_ref = NULL,
  random_effect_var = NULL,
  random_effect_vars = NULL,
  mut_wt_values = "Functional",
  mut_case_values = NULL,
  genes_to_analyze = NULL
) {
  random_effect_vars <- c(random_effect_vars, random_effect_var) %>%
    unlist(use.names = FALSE) %>%
    as.character()
  random_effect_vars <- unique(random_effect_vars[!is.na(random_effect_vars) & nzchar(trimws(random_effect_vars))])
  use_random_effect <- length(random_effect_vars) > 0
  
  cat("\n")
  cat(strrep("=", 80), "\n")
  cat("ANALYZING:", reference_name, "\n")
  cat(strrep("=", 80), "\n\n")
  
  # USER INPUT: Select genes to analyze (NULL = all genes)
  if (is.null(genes_to_analyze)) {
    genes_to_analyze <- df_input$gene %>% unique() %>% as.character()
  }

  # Validate requested reference level (optional)
  if (!is.null(niche_ref) && !(niche_ref %in% unique(df_input$Niche))) {
    stop(paste0("Requested niche_ref '", niche_ref, "' not found in df_input$Niche"))
  }

  # Validate requested random effect columns
  if (use_random_effect && !all(random_effect_vars %in% names(df_input))) {
    missing_vars <- setdiff(random_effect_vars, names(df_input))
    stop(paste0("Requested random_effect_vars not found in df_input: ", paste(missing_vars, collapse = ", ")))
  }

  # Validate mutation definitions
  if (!is.null(mut_case_values) && any(mut_case_values %in% mut_wt_values)) {
    stop("mut_case_values and mut_wt_values overlap. They must define disjoint groups.")
  }

  cat("Model settings:\n")
  cat("  Niche reference level:", ifelse(is.null(niche_ref), "none (existing factor order)", niche_ref), "\n")
  cat("  Random effect variable(s):", if (use_random_effect) paste(random_effect_vars, collapse = ", ") else "none", "\n")
  if (is.null(mut_case_values)) {
    cat("  Mutation definition: Mutated = Mut_Status NOT IN", paste(mut_wt_values, collapse = ", "), "\n\n")
  } else {
    cat("  Mutation definition: Mutated = Mut_Status IN", paste(mut_case_values, collapse = ", "), "\n")
    cat("                     Wild-Type = Mut_Status IN", paste(mut_wt_values, collapse = ", "), "\n")
    cat("                     Other statuses excluded from analysis\n\n")
  }
  
  # ---- Prepare the analysis table ----
  # Niche becomes a factor (relevelled to niche_ref if given); rows with missing outcome, niche or random-effect
  # values are dropped.
  niche_factor <- as.factor(df_input$Niche)
  if (!is.null(niche_ref)) {
    niche_factor <- relevel(niche_factor, ref = niche_ref)
  }

  # Prepare data with user-defined binary mutation status
  df_analysis <- df_input %>%
    mutate(
      Mut_Status_chr = as.character(Mut_Status),
      Mutated = case_when(
        Mut_Status_chr %in% mut_wt_values ~ 0,
        is.null(mut_case_values) & !is.na(Mut_Status_chr) ~ 1,
        !is.null(mut_case_values) & Mut_Status_chr %in% mut_case_values ~ 1,
        TRUE ~ NA_real_
      ),
      Niche = niche_factor,
      gene = as.factor(gene)
    )

  if (use_random_effect) {
    df_analysis <- df_analysis %>%
      mutate(across(all_of(random_effect_vars), as.factor)) %>%
      drop_na(Mutated, Niche, all_of(random_effect_vars))
  } else {
    df_analysis <- df_analysis %>%
      drop_na(Mutated, Niche)
  }

  df_analysis <- df_analysis %>%
    filter(gene %in% genes_to_analyze) %>%
    dplyr::select(-Mut_Status_chr)
  
  cat("Overall data summary:\n")
  cat("  Total observations:", nrow(df_analysis), "\n")
  cat("  Genes:", nlevels(df_analysis$gene), "\n")
  cat("  Environments:", nlevels(df_analysis$Niche), "\n")
  if (use_random_effect) {
    random_group_summary <- paste(
      paste0(random_effect_vars, "=", vapply(random_effect_vars, function(v) nlevels(df_analysis[[v]]), numeric(1))),
      collapse = ", "
    )
    cat("  Random effect groups:", random_group_summary, "\n")
  } else {
    cat("  Random effect groups: not used\n")
  }
  cat("  Overall mutation rate:", round(mean(df_analysis$Mutated), 3), "\n\n")
  
  # ---- Fit one model per gene ----
  # Fit models for selected genes
  results_list <- map(
    unique(df_analysis$gene),
    ~ fit_gene_glmer(.x, df_analysis, random_effect_vars = if (use_random_effect) random_effect_vars else NULL)
  )
  
  names(results_list) <- sapply(results_list, function(x) x$gene)
  
  # Print status summary
  status_summary <- table(sapply(results_list, function(x) x$status))
  cat("\n")
  cat(strrep("=", 80), "\n")
  cat("Model Fitting Summary:\n")
  cat(strrep("=", 80), "\n")
  print(status_summary)
  cat("\n")
  
  # Build a gene-name lookup from the analysis input
  gene_name_lookup <- df_input %>%
    mutate(
      gene = as.character(gene),
      Gene.Name = as.character(Gene.Name)
    ) %>%
    dplyr::select(gene, Gene.Name) %>%
    distinct() %>%
    mutate(Gene.Name = ifelse(is.na(Gene.Name) | Gene.Name == "", gene, Gene.Name)) %>%
    deframe()
  
  # ---- Coefficient tables ----
  # Per gene: coefficient table plus genome counts and a convergence flag (for glmer fits: no lme4 warning
  # messages and optimizer code 0; for glm fits: the glm convergence flag).
  coef_list <- map(results_list, ~{
    if (.x$status == "success") {
      cs <- as.data.frame(.x$coef_summary)
      cs$n_obs <- .x$n_obs
      cs$n_total <- .x$n_obs
      cs$n_mutated <- .x$n_mutated
      cs$n_wt <- .x$n_obs - .x$n_mutated
      cs$Converged <- tryCatch({
        if (inherits(.x$model, "merMod")) {
          is.null(.x$model@optinfo$conv$lme4$messages) && identical(as.integer(.x$model@optinfo$conv$opt), 0L)
        } else {
          isTRUE(.x$model$converged)
        }
      }, error = function(e) NA)
      cs
    } else {
      NULL
    }
  })
  
  # Add significance (P < 0.05), odds ratios and Wald 95% confidence intervals (estimate +/- 1.96 standard errors).
  coef_list <- map(coef_list, ~{
    if (!is.null(.x)) {
      .x <- as.data.frame(.x)
      .x$Significant <- ifelse(.x$`Pr(>|z|)` < 0.05, "Yes", "No")
      .x$Odds_Ratio <- exp(.x$Estimate)
      .x$OR_CI_Lower <- exp(.x$Estimate - 1.96 * .x$`Std. Error`)
      .x$OR_CI_Upper <- exp(.x$Estimate + 1.96 * .x$`Std. Error`)
      .x$term <- rownames(.x)
      .x
    } else {
      NULL
    }
  })

  coef_list_non_null <- coef_list[!vapply(coef_list, is.null, logical(1))]

  if (length(coef_list_non_null) == 0) {
    cat("No models fit successfully. Returning empty result tables.\n\n")

    coef_flat <- tibble(
      Gene = character(),
      Estimate = numeric(),
      `Std. Error` = numeric(),
      `z value` = numeric(),
      `Pr(>|z|)` = numeric(),
      Significant = character(),
      Odds_Ratio = numeric(),
      OR_CI_Lower = numeric(),
      OR_CI_Upper = numeric(),
      term = character(),
      Gene_Name = character(),
      Reference = character(),
      Niche_Reference = character(),
      Random_Effect_Variable = character(),
      Mutation_WT_Definition = character(),
      Mutation_Case_Definition = character()
    )

    interpretation_summary <- tibble(
      Gene = character(),
      Gene_Name = character(),
      Comparison = character(),
      Reference_Group = character(),
      Comparison_Group = character(),
      Reference_Probability = numeric(),
      Comparison_Probability = numeric(),
      Difference_Percentage_Points = numeric(),
      Direction = character(),
      Significant = character(),
      P_Value = numeric(),
      Interpretation = character()
    )

    adapted_genes <- coef_flat

    return(list(
      coef_flat = coef_flat,
      interpretation_summary = interpretation_summary,
      results_list = results_list,
      adapted_genes = adapted_genes,
      settings = list(
        niche_ref = niche_ref,
        random_effect_var = if (length(random_effect_vars) == 1) random_effect_vars else NULL,
        random_effect_vars = random_effect_vars,
        mut_wt_values = mut_wt_values,
        mut_case_values = mut_case_values,
        genes_to_analyze = genes_to_analyze
      )
    ))
  }
  
  # ---- Combine genes into the result tables ----
  # Flatten coef_list and add Gene (PA tag) column
  coef_flat <- map_df(coef_list_non_null, identity, .id = "Gene")
  
  # Map gene identifier to gene name from the input data
  if (!"Gene" %in% names(coef_flat)) {
    coef_flat$Gene <- character(nrow(coef_flat))
  }

  coef_flat <- coef_flat %>%
    mutate(
      Gene_Name = unname(gene_name_lookup[as.character(Gene)]),
      Gene_Name = ifelse(is.na(Gene_Name) | Gene_Name == "", as.character(Gene), Gene_Name)
    )
  
  # Add reference information
  coef_flat <- coef_flat %>%
    mutate(Reference = reference_name, .after = Gene_Name)

  # Add analysis setting metadata
  coef_flat <- coef_flat %>%
    mutate(
      Niche_Reference = niche_ref,
      Random_Effect_Variable = ifelse(use_random_effect, paste(random_effect_vars, collapse = "|"), "NONE"),
      Mutation_WT_Definition = paste(mut_wt_values, collapse = "|"),
      Mutation_Case_Definition = ifelse(
        is.null(mut_case_values),
        "NOT_WT",
        paste(mut_case_values, collapse = "|")
      )
    )

  # Pairwise environment contrasts for every successfully fitted gene.
  interpretation_summary <- map_dfr(
    results_list,
    ~ summarize_gene_effects(.x, df_analysis, gene_name_lookup)
  ) %>%
    mutate(
      Reference = reference_name,
      Niche_Reference = niche_ref,
      Random_Effect_Variable = ifelse(use_random_effect, paste(random_effect_vars, collapse = "|"), "NONE"),
      Mutation_WT_Definition = paste(mut_wt_values, collapse = "|"),
      Mutation_Case_Definition = ifelse(
        is.null(mut_case_values),
        "NOT_WT",
        paste(mut_case_values, collapse = "|")
      ),
      .after = Gene_Name
    )
  
  # Filter genes where ALL environment effects are significant AND negative
  adapted_genes <- coef_flat %>%
    filter(term != "(Intercept)") %>%
    group_by(Gene, Gene_Name) %>%
    filter(all(Estimate < 0) & all(Significant == "Yes")) %>%
    ungroup() %>%
    dplyr::select(Gene, Gene_Name, Reference, everything())
  
  cat("\nAdapted genes (all env. effects significant & negative):\n")
  print(adapted_genes %>% dplyr::select(Gene_Name) %>% distinct())
  cat("\n")
  
  return(list(
    coef_flat = coef_flat,
    interpretation_summary = interpretation_summary,
    results_list = results_list,
    adapted_genes = adapted_genes,
    settings = list(
      niche_ref = niche_ref,
      random_effect_var = if (length(random_effect_vars) == 1) random_effect_vars else NULL,
      random_effect_vars = if (use_random_effect) random_effect_vars else character(0),
      mut_wt_values = mut_wt_values,
      mut_case_values = mut_case_values,
      genes_to_analyze = genes_to_analyze
    )
  ))
}

# ---- Plot Mutation Probabilities with CLD Letters ----
# Dot-and-error-bar plot of the estimated mutation probability per environment, one panel per gene.
# Letters above the points are a compact letter display of the pairwise contrasts (multcompView): environments
# sharing a letter do not differ significantly. Returns the plot and the plotted data.
plot_mutation_probabilities_cld <- function(
  glmer_results,
  genes = NULL,
  niche_colors,
  adjust_method = "tukey",
  ncol = 4
) {
  if (is.null(glmer_results$results_list) || length(glmer_results$results_list) == 0) {
    stop("glmer_results$results_list is empty.")
  }

  pick_first_col <- function(df, candidates) {
    hit <- candidates[candidates %in% names(df)]
    if (length(hit) == 0) {
      return(NA_character_)
    }
    hit[1]
  }

  gene_labels <- glmer_results$interpretation_summary %>%
    dplyr::select(Gene, Gene_Name) %>%
    dplyr::distinct()

  plot_df <- purrr::imap_dfr(glmer_results$results_list, function(res, gene_id) {
    if (is.null(res) || is.null(res$status) || res$status != "success") {
      return(NULL)
    }

    emm_obj <- tryCatch(
      emmeans::emmeans(res$model, ~ Niche),
      error = function(e) NULL
    )
    if (is.null(emm_obj)) {
      return(NULL)
    }

    emm_df <- tryCatch(
      as.data.frame(summary(emm_obj, type = "response")),
      error = function(e) NULL
    )
    if (is.null(emm_df) || nrow(emm_df) == 0) {
      return(NULL)
    }

    prob_col <- pick_first_col(emm_df, c("prob", "response", "emmean"))
    lower_col <- pick_first_col(emm_df, c("asymp.LCL", "lower.CL", "LCL"))
    upper_col <- pick_first_col(emm_df, c("asymp.UCL", "upper.CL", "UCL"))
    if (is.na(prob_col)) {
      return(NULL)
    }

    out <- emm_df %>%
      dplyr::transmute(
        Gene = as.character(gene_id),
        Niche = as.character(Niche),
        Probability = as.numeric(.data[[prob_col]]),
        Lower = if (!is.na(lower_col)) as.numeric(.data[[lower_col]]) else NA_real_,
        Upper = if (!is.na(upper_col)) as.numeric(.data[[upper_col]]) else NA_real_
      ) %>%
      dplyr::mutate(
        Lower = ifelse(is.na(Lower), Probability, Lower),
        Upper = ifelse(is.na(Upper), Probability, Upper)
      )
    pair_tbl <- tryCatch(
      as.data.frame(
        summary(
          emmeans::contrast(emm_obj, method = "pairwise", adjust = adjust_method),
          infer = c(TRUE, TRUE)
        )
      ),
      error = function(e) NULL
    )

    if (!is.null(pair_tbl) && nrow(pair_tbl) > 0 && "contrast" %in% names(pair_tbl) && "p.value" %in% names(pair_tbl)) {
      pair_tbl <- pair_tbl %>%
        dplyr::mutate(
          Comparison_Group = trimws(sub(" - .*", "", contrast)),
          Reference_Group = trimws(sub(".* - ", "", contrast)),
          pair_name = paste0(Comparison_Group, "-", Reference_Group)
        )

      pvals <- pair_tbl$p.value
      names(pvals) <- pair_tbl$pair_name

      cld_letters <- tryCatch(
        multcompView::multcompLetters(pvals)$Letters,
        error = function(e) NULL
      )

      if (!is.null(cld_letters)) {
        letters_df <- tibble::tibble(
          Niche = names(cld_letters),
          CLD = as.character(cld_letters)
        )
        out <- out %>% dplyr::left_join(letters_df, by = "Niche")
      }
    }

    if (!"CLD" %in% names(out)) {
      out <- out %>% dplyr::mutate(CLD = "")
    }

    out
  }) %>%
    dplyr::left_join(gene_labels, by = "Gene") %>%
    dplyr::mutate(
      Gene_Name = ifelse(is.na(Gene_Name) | Gene_Name == "", Gene, Gene_Name),
      Gene_Label = paste0(Gene_Name)
    )

  if (!is.null(genes)) {
    genes_chr <- as.character(genes)
    plot_df <- plot_df %>%
      dplyr::filter(Gene %in% genes_chr | Gene_Name %in% genes_chr)
    
    # Reorder based on input gene order
    gene_order <- tibble(
      Gene = genes_chr,
      gene_order = seq_along(genes_chr)
    ) %>%
      bind_rows(
        tibble(
          Gene = plot_df %>% 
            dplyr::filter(!(Gene %in% genes_chr)) %>% 
            pull(Gene) %>% 
            unique(),
          gene_order = NA_real_
        )
      )
    
    plot_df <- plot_df %>%
      left_join(gene_order, by = "Gene") %>%
      arrange(gene_order, Gene) %>%
      mutate(Gene_Label = factor(Gene_Label, levels = unique(Gene_Label)))
  }

  if (nrow(plot_df) == 0) {
    stop("No data available to plot after filtering.")
  }

  niche_levels <- names(niche_colors)
  plot_df <- plot_df %>%
    dplyr::mutate(
      Niche = factor(Niche, levels = niche_levels),
      Probability = pmax(0, pmin(1, Probability)),
      Lower = pmax(0, pmin(1, Lower)),
      Upper = pmax(0, pmin(1, Upper))
    )

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = Niche, y = Probability, color = Niche)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = Lower, ymax = Upper),
      width = 0.15,
      linewidth = 0.4,
      na.rm = TRUE
    ) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::geom_text(
      ggplot2::aes(y = pmin(1, ifelse(is.na(Upper), Probability, Upper) + 0.05), label = CLD),
      color = "black",
      size = 3.2,
      na.rm = TRUE
    ) +
    ggplot2::facet_wrap(~ Gene_Label, ncol = ncol) +
    ggplot2::scale_color_manual(values = niche_colors, drop = FALSE) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      labels = scales::percent_format(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0.02, 0.14))
    ) +
    ggplot2::labs(
      x = "Environment",
      y = "Estimated mutation probability"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      legend.position = "none",
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )

  list(plot = p, data = plot_df)
}

# ---- Extract Model Details ----
# Coefficient table for supplementary tables: estimates, standard errors, z values, P values, odds ratios
# and their 95% confidence intervals, rounded to 4 decimals.
extract_model_details <- function(glmer_results, df_analysis, analysis_name) {
  "Extract model coefficients with additional statistics for supplementary tables"
  
  coef_flat <- glmer_results %>%
    select(coef_flat) %>%
    mutate(
      OR_95CI = paste0(
        "[",
        round(OR_CI_Lower, 3),
        ", ",
        round(OR_CI_Upper, 3),
        "]"
      ),
      Analysis = analysis_name,
      .after = Gene_Name
    ) %>%
    dplyr::select(
      Gene_Name,
      term,
      Estimate = Estimate,
      `Std. Error` = `Std. Error`,
      `z value` = `z value`,
      `Pr(>|z|)` = `Pr(>|z|)`,
      Odds_Ratio,
      OR_95CI,
      n_total = n_obs,
      Analysis
    ) %>%
    mutate(
      Estimate = round(Estimate, 4),
      `Std. Error` = round(`Std. Error`, 4),
      `z value` = round(`z value`, 4),
      `Pr(>|z|)` = round(`Pr(>|z|)`, 4),
      Odds_Ratio = round(Odds_Ratio, 4)
    )
  
  return(coef_flat)
}

# ---- Extract Exact N Per Group ----
# Number of genomes per gene and environment, split into mutated and wild type.
extract_exact_n_per_group <- function(df_analysis, analysis_name) {
  "Extract exact sample counts per gene per niche per mutation status"
  
  n_per_group <- df_analysis %>%
    group_by(gene, Gene.Name, Niche) %>%
    summarise(
      n_niche = n(),
      n_mutated_niche = sum(Mutated == 1, na.rm = TRUE),
      n_wt_niche = sum(Mutated == 0, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(Gene = gene, Gene_Name = Gene.Name) %>%
    mutate(Analysis = analysis_name, .after = Gene_Name) %>%
    arrange(Gene, Niche)
  
  return(n_per_group)
}

# ---- Extract Pairwise Stats ----
# Pairwise environment comparisons with the number of genomes in each compared group.
extract_pairwise_stats <- function(glmer_results, df_analysis, analysis_name) {
  "Extract pairwise comparisons with sample sizes"
  
  # Get gene-level sample sizes per niche
  n_per_group <- df_analysis %>%
    group_by(gene, Gene.Name, Niche) %>%
    summarise(
      n_niche = n(),
      .groups = "drop"
    ) %>%
    rename(Gene = gene, Gene_Name = Gene.Name)
  
  # Get pairwise stats
  pairwise <- glmer_results$interpretation_summary %>%
    dplyr::select(
      Gene_Name,
      Comparison,
      Reference_Group,
      Comparison_Group,
      Reference_Probability,
      Comparison_Probability,
      Difference_Percentage_Points,
      P_Value,
      Significant
    ) %>%
    left_join(
      n_per_group %>% 
        dplyr::select(Gene_Name, Niche, n_niche) %>%
        rename(Reference_Group = Niche, n_Reference_Group = n_niche),
      by = c("Gene_Name" = "Gene_Name", "Reference_Group" = "Reference_Group")
    ) %>%
    left_join(
      n_per_group %>% 
        dplyr::select(Gene_Name, Niche, n_niche) %>%
        rename(Comparison_Group = Niche, n_Comparison_Group = n_niche),
      by = c("Gene_Name" = "Gene_Name", "Comparison_Group" = "Comparison_Group")
    ) %>%
    mutate(Analysis = analysis_name, .after = Gene_Name) %>%
    arrange(Gene_Name, Comparison)
  
  return(pairwise)
}

# ---- Generate Statistical Methods Summary ----
# Prints a plain-text description of the statistical methods actually used by the fits in glmer_results
# (model, outcome definition, reference level, random effects, estimated marginal means, sample sizes),
# optionally exporting the exact per-gene per-environment counts.
generate_statistical_methods_summary <- function(glmer_results, df_analysis, exact_n_export_path = NULL, print_exact_n_table = FALSE) {
  settings <- glmer_results$settings
  exact_niche_counts <- tibble::tibble()
  
  cat("\n")
  cat(strrep("=", 80), "\n")
  cat("STATISTICAL METHODS SUMMARY\n")
  cat(strrep("=", 80), "\n\n")
  
  cat("MODEL SPECIFICATION:\n")
  cat("  Family: Binomial with logit link\n")
  cat("  Optimizer: bobyqa\n")
  if (length(settings$random_effect_vars) > 0) {
    cat("  Formula: Mutated ~ Niche + (1 | ", paste(settings$random_effect_vars, collapse = ") + (1 | "), ")\n", sep = "")
  } else {
    cat("  Formula: Mutated ~ Niche\n")
  }
  
  cat("\nREPLICATE DEFINITION:\n")
  cat("  Replicates: Each genome (unique isolate) represents one independent replicate.\n")
  cat("  Total genomes analyzed (CladeA): ", nrow(df_analysis) / nlevels(df_analysis$gene), " (average per gene)\n", sep = "")
  
  cat("\nMUTATION OUTCOME DEFINITION:\n")
  cat("  Mutated: Mut_Status NOT IN ", paste(settings$mut_wt_values, collapse = ", "), "\n", sep = "")
  if (!is.null(settings$mut_case_values)) {
    cat("  (Specifically: Mut_Status IN ", paste(settings$mut_case_values, collapse = ", "), ")\n", sep = "")
  }
  
  cat("\nREFERENCE LEVEL:\n")
  cat("  Niche reference: ", ifelse(is.null(settings$niche_ref), "None (alphabetical order)", settings$niche_ref), "\n", sep = "")
  
  cat("\nRANDOM EFFECTS STRUCTURE:\n")
  if (length(settings$random_effect_vars) > 0) {
    cat("  Variables: ", paste(settings$random_effect_vars, collapse = ", "), "\n", sep = "")
  } else {
    cat("  No random effects (GLM used instead of GLMER)\n")
  }
  
  cat("\nFIXED EFFECTS:\n")
  cat("  Intercept: baseline log-odds of mutation at reference niche level\n")
  cat("  Niche coefficients: log-odds ratio relative to reference niche\n")
  cat("  All reported as z-scores with two-tailed p-values\n")
  
  cat("\nESTIMATED MARGINAL MEANS (emmeans):\n")
  cat("  Reported on: Response scale (probability of mutation, 0-1)\n")
  cat("  Confidence intervals: 95%\n")
  cat("  Pairwise comparisons: Tukey adjustment\n")
  cat("  Error bars in plots: 95% CI on probability scale\n")
  
  cat("\nSAMPLE SIZES:\n")
  coef_tbl <- glmer_results$coef_flat %>% 
    filter(term == "(Intercept)") %>%
    select(Gene, Gene_Name, n_total, n_mutated, n_wt, Converged)
  if (nrow(coef_tbl) > 0) {
    cat("  Genes analyzed: ", nrow(coef_tbl), "\n", sep = "")
    cat("  Range of n per gene: ", min(coef_tbl$n_total, na.rm = T), "-", max(coef_tbl$n_total, na.rm = T), "\n", sep = "")
    cat("  Convergence: ", sum(coef_tbl$Converged == TRUE, na.rm = T), " of ", sum(!is.na(coef_tbl$Converged)), " models converged\n", sep = "")

    gene_name_lookup <- coef_tbl %>%
      distinct(Gene, Gene_Name) %>%
      mutate(Gene_Name = ifelse(is.na(Gene_Name) | Gene_Name == "", Gene, Gene_Name))

    exact_niche_counts <- purrr::imap_dfr(glmer_results$results_list, function(res, gene_id) {
      if (is.null(res) || is.null(res$status) || res$status != "success" || is.null(res$niche_counts)) {
        return(NULL)
      }

      res$niche_counts %>%
        mutate(
          Gene = as.character(gene_id),
          n_wt_niche = n_niche - n_mutated_niche
        ) %>%
        select(Gene, Niche, n_niche, n_mutated_niche, n_wt_niche)
    }) %>%
      left_join(gene_name_lookup, by = "Gene") %>%
      mutate(Gene_Name = ifelse(is.na(Gene_Name) | Gene_Name == "", Gene, Gene_Name)) %>%
      select(Gene, Gene_Name, Niche, n_niche, n_mutated_niche, n_wt_niche) %>%
      arrange(Gene_Name, Gene, Niche)

    if (nrow(exact_niche_counts) > 0) {
      if (isTRUE(print_exact_n_table)) {
        cat("\n  Exact per-gene per-niche sample sizes (from results_list[[gene]]$niche_counts):\n")
        print(as.data.frame(exact_niche_counts), row.names = FALSE)
      }

      if (!is.null(exact_n_export_path) && nzchar(trimws(exact_n_export_path))) {
        write.csv(exact_niche_counts, exact_n_export_path, row.names = FALSE)
        cat("\n  Exported exact sample-size table to: ", exact_n_export_path, "\n", sep = "")
      }
    }
  }
  
  cat("\nP-VALUE REPORTING:\n")
  cat("  All p-values reported exactly (not rounded to p < 0.05 or p > 0.05)\n")
  cat("  Significance threshold: α = 0.05 (two-tailed)\n")
  
  cat("\n")
  cat(strrep("=", 80), "\n")
  cat("\n")

  invisible(exact_niche_counts)
}

# ---- Format Publication Stats ----
# Prints and optionally writes the fixed-effects table (intercepts excluded) with rounded values.
format_publication_stats <- function(coef_flat, export_path = NULL) {
  cat("\n")
  cat(strrep("=", 100), "\n")
  cat("PUBLICATION-READY FIXED EFFECTS TABLE (All genes, all terms)\n")
  cat(strrep("=", 100), "\n\n")
  
  pub_table <- coef_flat %>%
    dplyr::filter(term != "(Intercept)") %>%
    dplyr::select(
      Gene_Name, term, Estimate, `Std. Error`, `z value`, `Pr(>|z|)`,
      Odds_Ratio, OR_CI_Lower, OR_CI_Upper,
      n_total, n_mutated, n_wt, Converged
    ) %>%
    dplyr::mutate(
      Estimate = round(Estimate, 4),
      `Std. Error` = round(`Std. Error`, 4),
      `z value` = round(`z value`, 3),
      `Pr(>|z|)` = format(`Pr(>|z|)`, scientific = TRUE, digits = 3),
      Odds_Ratio = round(Odds_Ratio, 3),
      OR_CI_Lower = round(OR_CI_Lower, 3),
      OR_CI_Upper = round(OR_CI_Upper, 3),
      OR_95CI = paste0("[", OR_CI_Lower, ", ", OR_CI_Upper, "]")
    ) %>%
    dplyr::select(
      Gene_Name, term, Estimate, `Std. Error`, `z value`, `Pr(>|z|)`,
      Odds_Ratio, OR_95CI, n_total, n_mutated, n_wt, Converged
    )
  
  print(as.data.frame(pub_table), row.names = FALSE)
  cat("\n")

  if (!is.null(export_path) && nzchar(trimws(export_path))) {
    write.csv(pub_table, export_path, row.names = FALSE)
    cat("  Exported publication stats table to: ", export_path, "\n\n", sep = "")
  }

  invisible(pub_table)
}

# ---- Format Pairwise Comparison Table ----
# Prints and optionally writes the pairwise comparison table with probabilities in percent and differences in
# percentage points (pp).
format_pairwise_comparison_table <- function(interpretation_summary, export_path = NULL) {
  cat("\n")
  cat(strrep("=", 120), "\n")
  cat("PUBLICATION-READY PAIRWISE COMPARISONS TABLE (Tukey-adjusted)\n")
  cat(strrep("=", 120), "\n\n")
  
  comp_table <- interpretation_summary %>%
    dplyr::select(
      Gene_Name, Comparison, Reference_Group, n_Reference_Group,
      Comparison_Group, n_Comparison_Group,
      Reference_Probability, Comparison_Probability,
      Difference_Percentage_Points, `P_Value`, Significant
    ) %>%
    dplyr::mutate(
      Reference_Probability = paste0(round(Reference_Probability * 100, 1), "%"),
      Comparison_Probability = paste0(round(Comparison_Probability * 100, 1), "%"),
      Difference_Percentage_Points = paste0(round(Difference_Percentage_Points, 1), " pp"),
      `P_Value` = format(`P_Value`, scientific = TRUE, digits = 3)
    ) %>%
    dplyr::arrange(Gene_Name, `P_Value`)
  
  print(as.data.frame(comp_table), row.names = FALSE)
  cat("\n")

  if (!is.null(export_path) && nzchar(trimws(export_path))) {
    write.csv(comp_table, export_path, row.names = FALSE)
    cat("  Exported pairwise comparison table to: ", export_path, "\n\n", sep = "")
  }

  invisible(comp_table)
}

# ---- Calculate Constraint Depth ----
# Runs castor::consentrait_depth for one environment: tips of the tree are coded 1 if the genome is from that
# environment and 0 otherwise (metadata rows must be in tip order). The function reports the mean depth of the
# clades in which at least 90% of tips carry the state (min_fraction = 0.9) and a permutation P value
# (10000 permutations). Returns a one-row table, or NULL when all tips or no tips have the state.
calculate_consentrait_depth <- function(niche_value, tree, metadata) {
  
  # Create binary vector: 1 = present, 0 = absent
  # CRITICAL: Must be in exact tree tip order by index
  tip_states <- as.numeric(metadata$Niche == niche_value)
  
  cat(sprintf('\n--- Constraint Depth: %s ---\n', niche_value))
  cat(sprintf('n_present: %d, n_absent: %d\n', sum(tip_states), length(tip_states) - sum(tip_states)))
  
  # Validate: need at least 1 present and 1 absent
  if(sum(tip_states) < 1 || sum(tip_states) == length(tip_states)) {
    warning(sprintf("No variation in trait for %s (all present or all absent)", niche_value))
    return(NULL)
  }
  
  tryCatch({
    # Call consentrait_depth with correct parameters
    result <- castor::consentrait_depth(
      tree = tree,
      tip_states = tip_states,
      min_fraction = 0.9,
      count_singletons = TRUE,
      singleton_resolution = 0,
      weighted = FALSE,
      Npermutations = 10000
    )
    
    cat(sprintf('Mean depth: %.4f\n', result$mean_depth))
    cat(sprintf('Var depth: %.4f\n', result$var_depth))
    cat(sprintf('N positives: %d\n', result$Npositives))
    if(!is.na(result$P)) {
      cat(sprintf('P-value: %.4f\n', result$P))
    }
    
    return(tibble(
      Niche = niche_value,
      Mean_depth = result$mean_depth,
      Var_depth = result$var_depth,
      Min_depth = result$min_depth,
      Max_depth = result$max_depth,
      Npositives = result$Npositives,
      P_value = ifelse(is.null(result$P), NA, result$P),
      Mean_random_depth = result$mean_random_depth
    ))
  }, error = function(e) {
    cat(sprintf('ERROR: %s\n', e$message))
    return(NULL)
  })
}