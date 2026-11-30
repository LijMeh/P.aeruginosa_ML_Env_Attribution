#!/usr/bin/env python3
# ============================================================================
# Clone-cluster sampling per environment, next to the ConsenTRAIT result (input of Supplementary Figure S1B)
# ============================================================================
# For each clade (A and B), nine environment classes, and only the analysed genomes (those in the cached gene
# presence/absence matrix), the script counts per environment: genomes, clone clusters, mean and median genomes per
# clone cluster, share of genomes in the largest clone cluster, share of genomes in clone clusters of five or more
# genomes, share of genomes in clone clusters that contain one environment only, genomovars, genomes per genomovar and
# submitters. The ConsenTRAIT similarity and adjusted P value of each environment are added from the ConsenTRAIT table
# of the clade. Clone clusters are nested inside genomovars.
#
# Inputs (under 00_data/):
#   Model_Input/comprehensive_split_metadata.csv   columns Genome_ID, Clade, Niche, Genomovar_Cluster, Clone_Cluster,
#                                                  Assembly Submitter
#   Model_Input/full_labelled_ids.csv              column strain_id: genomes of the cached matrix
#                                                  (04_modelInputPrep/13_cacheFullFeatureMatrix.py)
#   Phylogeny/consenTrait_data_{A,B}.csv           columns Niche, Seq_similarity_pct, P_adj
#                                                  (10_phylogenyAndDepth/02_consentrait.R)
# Outputs (under 00_data/):
#   Figure_Processed_Data/Supplement/clone_sampling/clone_concentration_{A,B}.csv   one row per environment;
#                                                  the tables are also printed.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 15_supplementaryFigureData/01_clone_concentration.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import sys
import numpy as np
import pandas as pd
from pathlib import Path

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"

# ============================================================================
# Load Analysed Nine-Class Genomes
# ============================================================================

# Keep genomes whose niche maps to one of the nine classes and that are in the cached matrix; env = final class (environment).
m = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Clade", "Niche", "Genomovar_Cluster", "Clone_Cluster", "Assembly Submitter"],
    low_memory=False,
)
ids = set(pd.read_csv(DATA_ROOT / "Model_Input" / "full_labelled_ids.csv").strain_id.astype(str).str.strip())
m = m[m.Niche.isin(fc.NICHE_MAP) & m.Genome_ID.isin(ids)].copy()
m["env"] = m.Niche.map(fc.NICHE_MAP)

out = DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "clone_sampling"
out.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 250)

# ============================================================================
# One Table per Clade, One Row per Environment
# ============================================================================

for c in "AB":
    g = m[m.Clade == f"Clade{c}"]
    cs = g.groupby("Clone_Cluster").size()       # genomes per clone cluster (whole clade)
    gs = g.groupby("Genomovar_Cluster").size()   # genomes per genomovar (whole clade)
    # ConsenTRAIT result per environment
    ct = pd.read_csv(DATA_ROOT / "Phylogeny" / f"consenTrait_data_{c}.csv").set_index("Niche")
    rows = []
    clone_env = g.groupby("Clone_Cluster").env.nunique()   # number of environments represented in each clone cluster

    for e, d in g.groupby("env"):
        sz = d.Clone_Cluster.map(cs)
        n = len(d)
        # genomes of this environment per clone cluster
        cl = d.groupby("Clone_Cluster").size().sort_values(ascending=False)
        rows.append(dict(
            environment=e,
            genomes=n,
            clone_clusters=d.Clone_Cluster.nunique(),
            genomes_per_clone_mean=round(n / d.Clone_Cluster.nunique(), 2),
            genomes_per_clone_median=float(cl.median()),
            largest_clone_share_pct=round(100 * cl.iloc[0] / n, 1),
            # share of this environment's genomes that sit in a clone cluster of >= 5 of its genomes
            pct_genomes_in_clone_of_5_or_more=round(
                100 * (d.groupby("Clone_Cluster").Clone_Cluster.transform("size") >= 5).mean(), 1
            ),
            # share of genomes whose clone cluster contains this one environment only
            pct_genomes_in_single_environment_clones=round(100 * (d.Clone_Cluster.map(clone_env) == 1).mean(), 1),
            genomovars=d.Genomovar_Cluster.nunique(),
            genomes_per_genomovar_mean=round(n / d.Genomovar_Cluster.nunique(), 2),
            submitters=d["Assembly Submitter"].nunique(),
            consentrait_similarity_pct=round(ct.loc[e, "Seq_similarity_pct"], 2),
            consentrait_P_adj=round(ct.loc[e, "P_adj"], 4),
        ))

    R = pd.DataFrame(rows).sort_values("genomes", ascending=False)
    R.to_csv(out / f"clone_concentration_{c}.csv", index=False)
    print(
        f"\nClade {c} ({len(g)} labelled genomes, {g.Clone_Cluster.nunique()} clone clusters, "
        f"{g.Genomovar_Cluster.nunique()} genomovars)"
    )
    print(R.to_string(index=False))
