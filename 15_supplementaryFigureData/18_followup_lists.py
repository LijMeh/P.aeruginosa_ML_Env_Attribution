#!/usr/bin/env python3
# ============================================================================
# Member-level comparison lists for the strains without a genomovar representative at ANI >= 99.5%
# ============================================================================
# Member-level comparison lists for strains that have no genomovar representative at ANI >= 99.5%: the reference set is
# all member genomes of their three best candidate genomovars (from placement.csv) plus the 47 strains.
#
# Inputs (under 00_data/):
#   Phenotypes/ani_placement/results/placement.csv and lists/strain_map.csv
#                                        (17_assign_genomovar.py, 15_pick_representatives.py)
#   Model_Input/comprehensive_split_metadata.csv
#   Genome_Data/genomes/fna_files/filt_genomes/
# Outputs (under 00_data/Phenotypes/ani_placement/lists/):
#   followup_query_strains.txt
#   followup_ref_members.txt     members + the 47 strains
#   followup_members.csv
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<directory containing 00_data> python 15_supplementaryFigureData/18_followup_lists.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import pandas as pd
import os
from pathlib import Path

# ============================================================================
# Set Paths and Load Data
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
A = str(DATA_ROOT / "Phenotypes" / "ani_placement") + "/"
FNA = str(DATA_ROOT / "Genome_Data" / "genomes" / "fna_files" / "filt_genomes") + "/"

P = pd.read_csv(A + "results/placement.csv")
pm = pd.read_csv(A + "lists/strain_map.csv").set_index("strain")
m = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    low_memory=False,
    usecols=["Genome_ID", "Clade", "Genomovar_Cluster", "Clone_Cluster"],
)

# ============================================================================
# Candidate Genomovars and Their Members
# ============================================================================

# ---- Strains without a representative hit and their three best candidate genomovars ----
need = P[P.status.str.startswith("no")]
cand = set()
for _, r in need.iterrows():
    cand |= {r.best_genomovar, r.second_genomovar, r.third_genomovar}

# ---- All member genomes of the candidate genomovars ----
mem = m[m.Genomovar_Cluster.isin(cand)].copy()
mem["fna"] = FNA + mem.Genome_ID + ".fna"
mem.to_csv(A + "lists/followup_members.csv", index=False)

# ============================================================================
# Write Lists
# ============================================================================
open(A + "lists/followup_query_strains.txt", "w").write("\n".join(pm.file[need.strain]) + "\n")
open(A + "lists/followup_ref_members.txt", "w").write("\n".join(list(mem.fna) + list(pm.file)) + "\n")
print(len(need), "strains;", len(mem), "members +", len(pm), "strains as references")
