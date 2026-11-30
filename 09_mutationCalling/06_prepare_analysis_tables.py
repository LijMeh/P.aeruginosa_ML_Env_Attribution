#!/usr/bin/env python3
# ============================================================================
# Build the analysis tables for the mutation models
# ============================================================================
# Builds one table per clade, with the genes shown in that clade's SHAP importance figure (Fig 3A), analysed in the
# genomes of that clade.
#
# Gene unit = the whole PAO1 gene (PA locus) for genes with a PAO1 match, the Panaroo-native reference for genes without
# one; several Panaroo features can share one locus (one analysis per locus).
# Status columns are the corrected ones (start-residue artefact removed, see 05_rejoin_and_compare.py); contig splits
# (no status) become 'Alternative function', as in 07_plotsAndStats/Fig3_B.R.
# Output columns follow what the model functions in glmm_functions.R need: gene, Gene.Name, Genome, Niche, Clade,
# Genomovar_Cluster, Mutation, Mut_Status, Mut_Type.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/Mutation_Calling/):
#   per_gene_mutation_status.csv.gz   from 05_rejoin_and_compare.py
#   target_genes.csv                  from 01_target_genes.py
# Outputs (under 00_data/Mutation_Calling/):
#   analysis_input_Clade{A,B}.csv.gz  model input
#   gene_units_{A,B}.csv              one row per analysis unit: label, top feature, rank, category, number of features
#                                     in the unit
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Requires: pandas, numpy.
# Run from the repository root:
#   python 09_mutationCalling/06_prepare_analysis_tables.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import pandas as pd
import numpy as np
from pathlib import Path

# ============================================================================
# Set Paths and Load Data
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
a = pd.read_csv(MC / "per_gene_mutation_status.csv.gz")
t = pd.read_csv(MC / "target_genes.csv")

# ============================================================================
# Build and Write the Analysis Table of Each Clade
# ============================================================================
for c in "AB":
    # ---- Analysis units: one per PAO1 locus, or per Panaroo gene when there is no PAO1 match ----
    g = t[t.clade == c].sort_values("rank").copy()
    g["unit"] = np.where(g.category.isin(["full", "fragment"]), g.pao1_locus, g.gene)
    u = g.drop_duplicates("unit")[["unit", "label", "gene", "rank", "category", "global_mean_abs_shap"]].rename(columns={"gene": "top_feature"})

    # label: symbol or locus tag of the highest-ranked feature of the unit; make labels unique by adding the unit id when two units share a label
    dup = u.label.duplicated(keep=False)
    u["Gene.Name"] = np.where(dup, u.label + " (" + u.unit + ")", u.label)
    u["n_features_in_unit"] = u.unit.map(g.groupby("unit").size())
    u.to_csv(MC / f"gene_units_{c}.csv", index=False)

    # ---- Calls of this clade's genomes for these units, with the corrected status columns ----
    d = a[(a.Clade == f"Clade{c}") & a.unit.isin(u.unit)].copy()
    d["Mutation"] = d.Mutation_corrected
    d["Mut_Type"] = d.Mut_Type_corrected
    split = d.Mutation == "Contig split"
    d["Mut_Status"] = np.where(split, "Alternative function", d.Mut_Status_corrected)
    d = d.merge(u[["unit", "Gene.Name"]], on="unit")
    d = d.rename(columns={"unit": "gene"})
    assert d.groupby(["Genome", "gene"]).size().max() == 1, "duplicate genome-gene rows"

    # ---- Write the model input table ----
    d[["gene", "Gene.Name", "Genome", "Niche", "Clade", "Genomovar_Cluster", "Mutation", "Mut_Status", "Mut_Type"]].to_csv(
        MC / f"analysis_input_Clade{c}.csv.gz", index=False
    )

    # ---- Print a summary ----
    print(
        f"Clade {c}: labelled features {len(g)} -> analysis units {len(u)} ({u.category.value_counts().to_dict()})"
        f" | genomes {d.Genome.nunique()} | rows {len(d)}"
        f" | genomes per environment {d.drop_duplicates('Genome').Niche.value_counts().to_dict()}"
    )
    print("   Mut_Status:", d.Mut_Status.value_counts(dropna=False).to_dict(), "| contig splits:", int(split.sum()), "| genomovars:", d.Genomovar_Cluster.nunique())
