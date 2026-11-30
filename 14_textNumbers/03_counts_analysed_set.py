#!/usr/bin/env python3
# ============================================================================
# Genome counts restricted to the analysed genomes
# ============================================================================
# Counts restricted to the ANALYSED genomes: genomes that are not in the gene presence/absence matrix are excluded
# (in_feature_matrix = True in comprehensive_split_metadata.csv; Clade A 8,628 genomes, 6,589 of them in the nine
# classes; Clade B 2,771 and 1,769; the 180 genomes outside the matrix, 59 of them with a nine-class label, are
# excluded). Run after 02_summaries.py.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Model_Input/comprehensive_split_metadata.csv
#   Text_Numbers/assembly_level/assembly_parsed.csv    (from 02_summaries.py)
# Outputs (under Text_Numbers/):
#   niche_counts_by_clade.csv                  raw categories by clade
#   final_class_counts_by_clade.csv            analysed set; overwrites the all-genome table written by 02_summaries.py
#   assembly_level_by_clade_nine_class.csv     analysed set; overwrites the all-genome table written by 02_summaries.py
#   analysed_set_summary.txt
# Requires: pandas.
# Run from the repository root:
#   python 14_textNumbers/03_counts_analysed_set.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import sys
import os
import pandas as pd
from pathlib import Path

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
R = str(DATA_ROOT / "Text_Numbers") + "/"

# ============================================================================
# Load Metadata and Keep Only Genomes in the Gene Presence/Absence Matrix
# ============================================================================

# Genome_ID uses '_' where the NCBI accession has '.'; the last '_' is turned back into '.' to give the accession.
m = pd.read_csv(DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv", low_memory=False)
m["accession"] = m.Genome_ID.astype(str).str.rsplit("_", n=1).str.join(".")
full = m                                   # all genomes, kept for the "excluded" counts below
m = m[m.in_feature_matrix].copy()          # analysed genomes

# ============================================================================
# Counts per Raw Niche Category and per Final Class, by Clade (Analysed Genomes)
# ============================================================================

# Raw categories that are not in the nine-class mapping are labelled "not used".
t = pd.crosstab(m.Niche, m.Clade)
t["total"] = t.sum(axis=1)
t["final_class"] = [fc.NICHE_MAP.get(i, "not used") for i in t.index]
t.sort_values("total", ascending=False).to_csv(R + "niche_counts_by_clade.csv")

# Counts of the nine final classes
fin = m[m.Niche.isin(fc.NICHE_MAP)].assign(final_class=lambda d: d.Niche.map(fc.NICHE_MAP))
F = pd.crosstab(fin.final_class, fin.Clade)
F["total"] = F.sum(axis=1)
F.to_csv(R + "final_class_counts_by_clade.csv")

# ============================================================================
# Assembly Level of the Nine-Class Genomes of Clades A and B (n)
# ============================================================================

# Genomes without a record in assembly_parsed.csv show as "missing".
d = pd.read_csv(R + "assembly_level/assembly_parsed.csv")
j = m[["accession", "Clade", "Niche"]].merge(d, on="accession", how="left")
n = j[j.Niche.isin(fc.NICHE_MAP) & j.Clade.isin(["CladeA", "CladeB"])]
L = pd.crosstab(n.assembly_level.fillna("missing"), n.Clade, margins=True)
L.to_csv(R + "assembly_level_by_clade_nine_class.csv")

# ============================================================================
# Text Summary: One Line per Reported Number
# ============================================================================

lines = [
    f"analysed genomes (in the feature matrix): Clade A {int((m.Clade=='CladeA').sum())}, Clade B {int((m.Clade=='CladeB').sum())}, Clade C {int((m.Clade=='CladeC').sum())}; excluded {len(full)-len(m)} of {len(full)}",
    f"nine-class genomes: Clade A {int(F.CladeA.sum())}, Clade B {int(F.CladeB.sum())} (full metadata: {int(full[full.Niche.isin(fc.NICHE_MAP)&(full.Clade=='CladeA')].shape[0])}, {int(full[full.Niche.isin(fc.NICHE_MAP)&(full.Clade=='CladeB')].shape[0])})",
    "assembly level of the nine-class genomes (Clade A + Clade B): "
    + ", ".join(f"{k} {int(v)} ({100*v/len(n):.1f}%)" for k, v in n.assembly_level.fillna("missing").value_counts().items()),
    "per clade: "
    + "; ".join(
        f"{c}: " + ", ".join(f"{k} {int(v)}" for k, v in n[n.Clade == c].assembly_level.fillna("missing").value_counts().items())
        for c in ("CladeA", "CladeB")
    ),
    "nine-class genomes: contigs median %.0f (IQR %.0f-%.0f, max %.0f); N50 median %.0f kb; CheckM completeness median %.1f%% (min %.1f%%); contamination median %.2f%% (max %.2f%%)"
    % (
        n.contigs.median(),
        n.contigs.quantile(0.25),
        n.contigs.quantile(0.75),
        n.contigs.max(),
        n.n50.median() / 1e3,
        n.checkm_completeness.median(),
        n.checkm_completeness.min(),
        n.checkm_contamination.median(),
        n.checkm_contamination.max(),
    ),
    "genomovars: Clade A analysed genomes "
    + str(m[m.Clade == "CladeA"].Genomovar_Cluster.nunique())
    + " (nine-class "
    + str(fin[fin.Clade == "CladeA"].Genomovar_Cluster.nunique())
    + "); Clade B analysed genomes "
    + str(m[m.Clade == "CladeB"].Genomovar_Cluster.nunique())
    + " (nine-class "
    + str(fin[fin.Clade == "CladeB"].Genomovar_Cluster.nunique())
    + ")",
]
open(R + "analysed_set_summary.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
print()
print(F.to_string())
