#!/usr/bin/env python3
# ============================================================================
# Group assignment of every genome for the full-tree figure
# ============================================================================
# Assigns every genome to Clade A, Clade B, Clade C or one of the two divergent Clade A subgroups.
#
# Clade A genomes are the genomes closest (highest ANI) to the PAO1 reference (03_pangenomics/04_assignClades.sh). A
# small set of Clade A genomovars lies between P. aeruginosa and P. paraeruginosa: their ANI to PAO1 is below that of
# every Clade B genome. These genomes are the divergent Clade A subgroups. Subgroup 3 is the more distant one (ANI to
# PAO1 below 97.75%), subgroup 2 the rest. The subgroups are used as part of Clade A in all analyses.
#
# Inputs (under 00_data/ANI_Clusters/fastANI_output/):
#   reference_Output.txt             fastANI output of every genome against PAO1, PA14 and PA7 (tab separated, no
#                                    header: reference, genome, ANI, matches, fragments)
#   cladeAssignment.csv              Genome, Clade (CladeA, CladeB, CladeC)   (03_pangenomics/04_assignClades.sh)
#   ANI_cluster_99.5_output.csv      Genome, Cluster: genomovar (99.5% ANI group) of every genome
#                                    (03_pangenomics/06_assignGenomovar.sh)
# Outputs:
#   00_data/Figure_Processed_Data/Supplement/full_tree/genome_groups.csv   genome, clade, genomovar, group, ANI_PAO1
#   00_data/ANI_Clusters/divergent_clade_a_genomovars.csv                  genomovar, group, genomes, mean ANI to PAO1
#                                                                          and PA14 (used by 60_.. / Fig5_A)
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data. Requires pandas.
# Run from the repository root:
#   python 15_supplementaryFigureData/03_divergent_clade_a_subgroups.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Set Paths and Parameters
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
F = DATA_ROOT / "ANI_Clusters" / "fastANI_output"

SUBGROUP_3_BELOW = 97.75   # ANI to PAO1 (%) separating the two divergent subgroups

# ============================================================================
# Load ANI, Clade and Genomovar Tables
# ============================================================================

# fastANI results: reduce the paths to reference and genome names
ref = pd.read_csv(F / "reference_Output.txt", sep="\t", header=None, names=["reference", "genome", "ANI", "matches", "fragments"])
ref["reference"] = ref.reference.map(lambda p: os.path.basename(p).split("_")[0])
ref["genome"] = ref.genome.map(lambda p: os.path.basename(p).replace(".fna", ""))

# One ANI value per genome against PAO1 and PA14
ani = (
    ref.pivot_table(index="genome", columns="reference", values="ANI", aggfunc="mean")[["PAO1", "PA14"]]
    .rename(columns={"PAO1": "ANI_PAO1", "PA14": "ANI_PA14"})
    .reset_index()
)

clade = pd.read_csv(F / "cladeAssignment.csv")
clade["genome"] = clade.Genome.str.replace(".fna", "", regex=False)
gv = pd.read_csv(F / "ANI_cluster_99.5_output.csv")
gv["genome"] = gv.Genome.str.replace(".fna", "", regex=False)

# ============================================================================
# Assign Groups
# ============================================================================

d = (
    clade[["genome", "Clade"]]
    .merge(gv[["genome", "Cluster"]], on="genome", how="left")
    .merge(ani, on="genome", how="left")
    .rename(columns={"Clade": "clade", "Cluster": "genomovar"})
)

# Lowest ANI to PAO1 among Clade B genomes
cutoff = d[d.clade == "CladeB"].ANI_PAO1.min()
d["group"] = d.clade.map({"CladeA": "Clade A", "CladeB": "Clade B", "CladeC": "Clade C"})

# Clade A genomes below the Clade B cutoff are divergent (subgroup 2); the most distant ones are subgroup 3
div = (d.clade == "CladeA") & (d.ANI_PAO1 < cutoff)
d.loc[div, "group"] = "Subgroup 2"
d.loc[div & (d.ANI_PAO1 < SUBGROUP_3_BELOW), "group"] = "Subgroup 3"

# ============================================================================
# Write Outputs
# ============================================================================

out = DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "full_tree"
out.mkdir(parents=True, exist_ok=True)
d[["genome", "clade", "genomovar", "group", "ANI_PAO1"]].to_csv(out / "genome_groups.csv", index=False)

# Summary of the divergent genomovars
s = (
    d[d.group.isin(["Subgroup 2", "Subgroup 3"])]
    .groupby(["genomovar", "group"])
    .agg(genomes=("genome", "size"), mean_ANI_PAO1=("ANI_PAO1", "mean"), mean_ANI_PA14=("ANI_PA14", "mean"))
    .reset_index()
)
s.round(3).to_csv(DATA_ROOT / "ANI_Clusters" / "divergent_clade_a_genomovars.csv", index=False)

print(d.group.value_counts().to_string())
print("divergent genomovars:", len(s), "(genomovars with genomes in both subgroups:", int(s.genomovar.duplicated().sum()), ")")
