#!/usr/bin/env python3
# ============================================================================
# Print the Number of Genes Left After Each Gene-Filter Step
# ============================================================================
# Prints the number of genes (protein variants) left after each gene-filter step, per clade.
#
# Steps and how they are counted (a gene is counted once, whatever the number of environments):
#   tested            genes with SHAP values in the blocked models (all genes of the flag table);
#   importance        genes whose mean |SHAP| is at least 0.001 in at least one environment;
#   breadth           important genes minus those that fail the breadth rule, i.e. the SHAP-linked state (presence or
#                     absence) occurs in fewer than 25% of genomovars in an environment where the gene is important;
#   study step 1      genes removed by the study-bias filter (top study at least 50% prevalence and at least 50 percentage
#                     points above the second study; cluster mates of a flagged gene are removed with it), counted among
#                     the important genes, and the genes that remain;
#   study step 2      genes removed by the study-confinement filter (flagged genes and their cluster mates) and the
#                     final genes.
# 03_processShapBestModel.R applies the study-bias filter first and the breadth and importance rules to the genes that
# are left. A gene removed by the study-bias filter is therefore counted under study step 1 even if it would also fail
# breadth, so the breadth count is the number of important genes minus the breadth failures among the genes not removed
# by study step 1.
#
# Inputs ($ENV_ATTRIBUTION_DATA/00_data/):
#   Gene_Filter_Results/Clade<X>/importance_0.001/all_genes_failed_flag.csv
#       one row per gene and environment with columns gene, above_threshold (mean |SHAP| >= 0.001) and Failed
#       (Biased, Breadth, BelowThreshold or No; first match in that order)  (filters/02_export.R)
#   Final_Genes/Clade<X>/study_confinement_genes.csv
#       flagged_confined, cluster_mate_of_flagged, removed per gene  (filters/04_apply_study_confinement_filter.py)
# Outputs:
#   Text_Numbers/filter_step_counts.csv      one row per clade and step, and the same table on the console
# Usage (from the repository root):
#   python 06_processModelOutputs/filters/05_print_filter_counts.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"

# ============================================================================
# Count the Genes Left After Each Step
# ============================================================================
rows = []
for c in "AB":
    # ---- Load the flag table (one row per gene and environment) and collapse it to one row per gene ----
    f = pd.read_csv(
        DATA_ROOT / "Gene_Filter_Results" / f"Clade{c}" / "importance_0.001" / "all_genes_failed_flag.csv",
        usecols=["gene", "above_threshold", "Failed"],
    )
    f["above_threshold"] = f.above_threshold.astype(str).str.upper().eq("TRUE")
    g = f.groupby("gene").agg(important=("above_threshold", "any"), Failed=("Failed", "first"))
    assert f.groupby("gene").Failed.nunique().max() == 1, "Failed must be the same in every environment of a gene"

    # Per-gene table of the study-confinement filter
    s2 = pd.read_csv(DATA_ROOT / "Final_Genes" / f"Clade{c}" / "study_confinement_genes.csv")

    # ---- Counts per step ----
    n_tested = len(g)
    n_imp = int(g.important.sum())
    n_biased = int((g.important & (g.Failed == "Biased")).sum())          # study step 1 (with cluster mates)
    n_breadth_fail = int((g.important & (g.Failed == "Breadth")).sum())
    n_after_breadth = n_imp - n_breadth_fail
    n_after_step1 = int((g.Failed == "No").sum())
    n_flag, n_mate = int(s2.flagged_confined.sum()), int(s2.cluster_mate_of_flagged.sum())
    n_final = int((~s2.removed).sum())
    assert n_after_step1 == n_after_breadth - n_biased == len(s2), "step counts are inconsistent"

    # ---- Add one row per step: clade, step, genes remaining, genes removed in the step ----
    rows += [
        (f"Clade {c}", "tested (with SHAP values)", n_tested, ""),
        (f"Clade {c}", "importance >= 0.001 in at least one environment", n_imp, n_tested - n_imp),
        (f"Clade {c}", "breadth (expected state in >= 25% of genomovars)", n_after_breadth, n_breadth_fail),
        (f"Clade {c}", "study step 1 (study bias, with cluster mates)", n_after_step1, n_biased),
        (f"Clade {c}", f"study step 2 (confinement: {n_flag} genes + {n_mate} cluster mates)", n_final, n_flag + n_mate),
    ]

# ============================================================================
# Write and Print the Table
# ============================================================================
T = pd.DataFrame(rows, columns=["clade", "step", "genes_remaining", "genes_removed_in_step"])
out = DATA_ROOT / "Text_Numbers"
out.mkdir(parents=True, exist_ok=True)
T.to_csv(out / "filter_step_counts.csv", index=False)
print(T.to_string(index=False))
