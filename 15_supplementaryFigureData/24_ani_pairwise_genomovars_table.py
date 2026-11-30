#!/usr/bin/env python3
# ============================================================================
# Input table of Figure 5A: pairwise ANI between genomovar representatives
# ============================================================================
# Pairwise ANI between genomovar representatives, within Clade A, within Clade B and between the clades.
# One row per pair of genomovar representatives with the clade group of the pair, the ANI (mean of the two fastANI
# directions) and whether either genome belongs to a divergent Clade A subgroup (03_divergent_clade_a_subgroups.py).
# Pairs involving Clade C are not included.
#
# Inputs (under 00_data/):
#   ANI_Clusters/genomovar_representatives/results/pairwise_pairs.csv
#                                   one row per pair: a, b, ANI, cA, cB   (23_summarise_pairwise_ani.py)
#   Figure_Processed_Data/Supplement/full_tree/genome_groups.csv
#                                   genome, group (03_divergent_clade_a_subgroups.py)
# Output:
#   Figure_Processed_Data/Fig5/ani_pairwise_genomovars.csv   columns group, ANI, divergent_subgroup_involved
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data. Requires pandas.
# Run from the repository root:
#   python 15_supplementaryFigureData/24_ani_pairwise_genomovars_table.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Load Data
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
p = pd.read_csv(DATA_ROOT / "ANI_Clusters" / "genomovar_representatives" / "results" / "pairwise_pairs.csv")
g = pd.read_csv(DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "full_tree" / "genome_groups.csv").set_index("genome").group

# ============================================================================
# Build the Table
# ============================================================================

# ---- Clade group of each pair (pairs involving Clade C get no label and are dropped) ----
label = {("CladeA", "CladeA"): "Within Clade A", ("CladeB", "CladeB"): "Within Clade B", ("CladeA", "CladeB"): "Between Clade A and B"}
p["group"] = [label.get(tuple(sorted((x, y)))) for x, y in zip(p.cA, p.cB)]
p = p[p.group.notna()].copy()

# ---- Flag pairs that involve a divergent Clade A subgroup ----
p["divergent_subgroup_involved"] = p.a.map(g).isin(["Subgroup 2", "Subgroup 3"]) | p.b.map(g).isin(["Subgroup 2", "Subgroup 3"])

# ============================================================================
# Write Output
# ============================================================================
out = DATA_ROOT / "Figure_Processed_Data" / "Fig5"
out.mkdir(parents=True, exist_ok=True)
p["ANI"] = p.ANI.round(3)
p[["group", "ANI", "divergent_subgroup_involved"]].to_csv(out / "ani_pairwise_genomovars.csv", index=False)
print(p.groupby(["group", "divergent_subgroup_involved"]).size().to_string())
