#!/usr/bin/env python3
# ============================================================================
# Pairwise ANI between genomovar representatives: summary within Clade A, within Clade B and between the clades
# ============================================================================
# Reads the fastANI tables of all representatives against each other, gives each unordered pair of genomes one
# value (the mean of the two directions) and labels each pair with the clades of its two genomes.
#
# Inputs (under 00_data/):
#   ANI_Clusters/genomovar_representatives/results/out_*.txt   fastANI tables (22_run_pairwise_representatives_ani.sh)
#   Model_Input/comprehensive_split_metadata.csv               columns Genome_ID, Clade, Genomovar_Cluster
# Outputs (under 00_data/ANI_Clusters/genomovar_representatives/results/):
#   pairwise_pairs.csv     one row per unordered pair (a, b, ANI, n_dir, clades, pair label)
#   pairwise_summary.csv   per pair label: number of pairs, mean, median, 5th and 95th percentile, minimum, maximum
# Environment variable: ENV_ATTRIBUTION_DATA (directory that contains 00_data). Requires numpy and pandas.
# Run from the repository root:
#   python 15_supplementaryFigureData/23_summarise_pairwise_ani.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import glob
import os
import pandas as pd
import numpy as np

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = os.path.join(os.environ.get("ENV_ATTRIBUTION_DATA", "."), "00_data")
P = os.path.join(DATA_ROOT, "ANI_Clusters", "genomovar_representatives", "results") + "/"

# ============================================================================
# Read the fastANI Tables
# ============================================================================

# ---- All fastANI tables, with genome names taken from the file paths (self comparisons removed) ----
d = pd.concat([
    pd.read_csv(f, sep="\t", header=None, names=["q", "r", "ANI", "matches", "total"])
    for f in sorted(glob.glob(P + "out_*.txt"))
])
d["gq"] = d.q.map(lambda p: os.path.basename(p).replace(".fna", ""))
d["gr"] = d.r.map(lambda p: os.path.basename(p).replace(".fna", ""))
d = d[d.gq != d.gr]

# ---- Clade and genomovar of every genome ----
m = pd.read_csv(
    os.path.join(DATA_ROOT, "Model_Input", "comprehensive_split_metadata.csv"),
    usecols=["Genome_ID", "Clade", "Genomovar_Cluster"],
    low_memory=False,
)
m["g"] = m.Genome_ID.astype(str).str.replace(".", "_", regex=False)
cl = dict(zip(m.g, m.Clade))
gv = dict(zip(m.g, m.Genomovar_Cluster))
d["cq"] = d.gq.map(cl)
d["cr"] = d.gr.map(cl)
d["vq"] = d.gq.map(gv)
d["vr"] = d.gr.map(gv)

# ============================================================================
# Summarise the Pairs
# ============================================================================

# ---- One value per unordered pair: mean of the two directions ----
d["a"] = d[["gq", "gr"]].min(axis=1)
d["b"] = d[["gq", "gr"]].max(axis=1)
u = d.groupby(["a", "b"]).agg(
    ANI=("ANI", "mean"),
    n_dir=("ANI", "size"),
    cq=("cq", "first"),
    cr=("cr", "first"),
).reset_index()

# ---- Label each pair by the clades of its two genomes ----
u["cA"] = u.a.map(cl)
u["cB"] = u.b.map(cl)
u["pair"] = np.where(
    u.cA == u.cB,
    u.cA.fillna("") + " within",
    u[["cA", "cB"]].apply(lambda r: " - ".join(sorted(r)), axis=1),
)
u.to_csv(P + "pairwise_pairs.csv", index=False)

# ---- Summary per pair label ----
S = u.groupby("pair").ANI.agg(
    pairs="size",
    mean="mean",
    median="median",
    p5=lambda s: s.quantile(.05),
    p95=lambda s: s.quantile(.95),
    min="min",
    max="max",
).round(2).reset_index()
S.to_csv(P + "pairwise_summary.csv", index=False)

# ============================================================================
# Print Summary
# ============================================================================
pd.set_option("display.width", 200)
print(S.to_string(index=False))
print("pairs with both directions:", int((u.n_dir == 2).sum()), "of", len(u))
