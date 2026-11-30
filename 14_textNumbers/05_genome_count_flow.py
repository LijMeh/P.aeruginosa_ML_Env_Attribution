#!/usr/bin/env python3
# ============================================================================
# Genome count flow: from quality control to the analysed set
# ============================================================================
# Genome count flow: from the genomes that passed quality control to the analysed set.
#
# Every genome of the metadata table is placed in one of three groups:
#   not annotated  no row in Unique_Feature_Duplicates.csv, i.e. the genome is not among the annotated genomes that
#                  entered the pan-genome (Bakta annotation failed);
#   duplicate      its row in Unique_Feature_Duplicates.csv shares the feature-profile group number with at least one
#                  other genome (all members of such a group are removed by 04_modelInputPrep/00_removeDuplicates.py);
#   analysed       its feature-profile group has a single member, so it is a row of ModelInput_NoDuplicates.csv
#                  (in_feature_matrix = True).
# The counts are given overall and per clade, together with the number of genomes in the nine environment classes
# (Niche in the classifier's NICHE_MAP) among the analysed genomes. The groups are cross-checked against the
# in_feature_matrix column of the metadata.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Model_Input/comprehensive_split_metadata.csv    columns Genome_ID, Clade, Niche, in_feature_matrix
#   Model_Input/Unique_Feature_Duplicates.csv       columns Genome_ID, Feature_Duplicate; written by
#                                                   04_modelInputPrep/00_removeDuplicates.py
# Outputs (under Text_Numbers/):
#   genome_count_flow.csv    one row per step and clade
#   genome_count_flow.txt    the printed text
# Requires: pandas.
# Run from the repository root:
#   python 14_textNumbers/05_genome_count_flow.py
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
# Set Paths and Load Data
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
OUT = DATA_ROOT / "Text_Numbers"
OUT.mkdir(parents=True, exist_ok=True)

m = pd.read_csv(DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv", low_memory=False)
d = pd.read_csv(DATA_ROOT / "Model_Input" / "Unique_Feature_Duplicates.csv")

# ============================================================================
# Status of Every Genome
# ============================================================================

group_size = d.groupby("Feature_Duplicate").Genome_ID.transform("size")
annotated = set(d.Genome_ID)
duplicated = set(d.Genome_ID[group_size > 1])
m["status"] = "analysed"
m.loc[m.Genome_ID.isin(duplicated), "status"] = "duplicate"
m.loc[~m.Genome_ID.isin(annotated), "status"] = "not annotated"

# Every genome of the duplicate table must be in the metadata, and the groups must agree with in_feature_matrix.
assert annotated <= set(m.Genome_ID), "genomes of Unique_Feature_Duplicates.csv missing from the metadata"
assert ((m.status == "analysed") == m.in_feature_matrix.astype(bool)).all(), "status disagrees with in_feature_matrix"
m["nine_class"] = m.Niche.isin(fc.NICHE_MAP)

# ============================================================================
# Table: One Row per Step, One Column per Clade
# ============================================================================

clades = ["CladeA", "CladeB", "CladeC"]


# row(): counts of the genomes selected by mask per clade, followed by the total
def row(label, mask):
    c = m[mask].Clade.value_counts()
    return [label] + [int(c.get(k, 0)) for k in clades] + [int(mask.sum())]


an = m.status == "analysed"
rows = [
    row("passed quality control (all genomes in the metadata)", m.status.notna()),
    row("not annotated (annotation failed)", m.status == "not annotated"),
    row("annotated (entered the pan-genome)", m.status != "not annotated"),
    row("removed as duplicates (identical feature profile)", m.status == "duplicate"),
    row("not analysed (not annotated + duplicates)", m.status != "analysed"),
    row("analysed (in the gene presence/absence matrix)", an),
    row("analysed, in the nine environment classes", an & m.nine_class),
    row("analysed, not in the nine classes", an & ~m.nine_class),
]
T = pd.DataFrame(rows, columns=["step", "Clade A", "Clade B", "Clade C", "total"])
T.to_csv(OUT / "genome_count_flow.csv", index=False)

# ============================================================================
# Text Summary
# ============================================================================

a, b = (int(T.loc[5, "Clade A"]), int(T.loc[5, "Clade B"]))
lines = [
    f"genomes passed quality control: {len(m)}",
    f"analysed genomes: {int(an.sum())} (Clade A {a}, Clade B {b}, Clade C {int(T.loc[5, 'Clade C'])})",
    f"retained in the nine environment classes (Clade A + Clade B): {int(T.loc[6, 'Clade A'] + T.loc[6, 'Clade B'])} "
    f"(Clade A {int(T.loc[6, 'Clade A'])}, Clade B {int(T.loc[6, 'Clade B'])}; Clade C {int(T.loc[6, 'Clade C'])} further genomes are outside the study clades)",
    f"not analysed: {int(T.loc[4, 'total'])} = {int(T.loc[3, 'total'])} duplicates + {int(T.loc[1, 'total'])} not annotated",
    f"  Clade A: {int(T.loc[4, 'Clade A'])} not analysed = {int(T.loc[3, 'Clade A'])} duplicates + {int(T.loc[1, 'Clade A'])} not annotated",
    f"  Clade B: {int(T.loc[4, 'Clade B'])} not analysed = {int(T.loc[3, 'Clade B'])} duplicates + {int(T.loc[1, 'Clade B'])} not annotated",
    f"genomes in the tree per clade: Clade A {int(T.loc[0, 'Clade A'])}, Clade B {int(T.loc[0, 'Clade B'])}, Clade C {int(T.loc[0, 'Clade C'])}",
    f"annotated genomes (input of the pan-genome): {int(T.loc[2, 'total'])}",
]
(OUT / "genome_count_flow.txt").write_text("\n".join(lines) + "\n")
print(T.to_string(index=False))
print()
print("\n".join(lines))
