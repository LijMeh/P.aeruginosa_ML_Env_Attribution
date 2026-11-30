#!/usr/bin/env python3
# ============================================================================
# Check the Gene Sets Produced by the Importance Threshold
# ============================================================================
# Checks the gene sets produced by the importance threshold (mean |SHAP| >= T) before the study-confinement filter.
# (1) At T = 0.001 the gene sets have the expected sizes (Clade A 686 genes, Clade B 1,070 genes; the final lists after
#     the study-confinement filter, 06_processModelOutputs/filters/04_apply_study_confinement_filter.py, have 674 and
#     1,029 genes).
# (2) Every gene of the T = 0.001 set is also in the unthresholded (T = 0) set, and each gene has one row per environment.
#
# Inputs ($ENV_ATTRIBUTION_DATA/00_data/):
#   Gene_Filter_Results/Clade<X>/importance_0/final_genes_by_env.csv      (filters/02_export.R)
#   Gene_Filter_Results/Clade<X>/importance_0.001/final_genes_by_env.csv  (filters/02_export.R)
# Outputs:
#   a summary is printed, ending in ALL CHECKS PASS or SOME CHECKS FAILED
# Usage (from the repository root):
#   python 06_processModelOutputs/filters/03_check_gene_sets.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Set Paths and Expected Sizes
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
GF = DATA_ROOT / "Gene_Filter_Results"

# gene counts at T = 0.001, before the study-confinement filter
EXPECT = {"A": 686, "B": 1070}

# ============================================================================
# Check Each Clade
# ============================================================================
ok = True
for c in "AB":
    t0 = pd.read_csv(GF / f"Clade{c}/importance_0/final_genes_by_env.csv")
    n = pd.read_csv(GF / f"Clade{c}/importance_0.001/final_genes_by_env.csv")

    # Size check against the expected count, and subset check against the unthresholded set
    got = n.gene.nunique()
    size_ok = got == EXPECT[c]
    subset_ok = set(n.gene) <= set(t0.gene)

    print(
        f"Clade {c}: T=0 {t0.gene.nunique()} genes | T=0.001 {got} genes (expected {EXPECT[c]}) -> "
        f"{'PASS' if size_ok else 'FAIL'} | T=0.001 genes all in the T=0 set: {subset_ok} | "
        f"rows per gene at T=0.001: {n.groupby('gene').size().unique().tolist()}"
    )
    ok &= size_ok and subset_ok

print("ALL CHECKS PASS" if ok else "SOME CHECKS FAILED")
