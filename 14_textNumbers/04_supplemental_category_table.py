#!/usr/bin/env python3
# ============================================================================
# Supplemental table of genome counts per original niche category and per final class
# ============================================================================
# Supplemental table of genome counts per ORIGINAL niche category and per final class. The original categories are split
# into those excluded BEFORE modelling and the 17 that entered the niche-mapping rounds (rounds 1 to 12 of the blocked
# cross-validation); among the 17, categories dropped during the rounds are separated from those kept in the final nine
# classes. The six categories that entered no round (Sputum, Ear, Throat, Plant, Skin, Upper.Respiratory) were excluded
# beforehand for methods reasons (for example, the origin of sputum genomes cannot be determined; too few samples in the
# Ear, Throat, Skin and Upper.Respiratory environments and too few Plant genomes).
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Model_Input/allGenomesAllNichesMetadata.csv      original metadata: Genome_ID, Niche; 23 original labels, two
#                                                    misspelled; no Bronchiectasis
#   Model_Input/comprehensive_split_metadata.csv     current Niche, Clade, in_feature_matrix
#   Model_Input/Niche_Mapping/NicheMapping_Bronch_Round{1..12}.py   the niche-mapping file of each round
#   NICHE_MAP (the final nine classes, equal to the round-11 classes) is read from
#   06_processModelOutputs/finalClassifier/final_classifier_compare.py.
# Counts are for the analysed genomes (in the gene matrix: A 8,628, B 2,771, C 38).
# Outputs (under Text_Numbers/):
#   SupTable_genome_counts.xlsx    sheets A_original_categories, B_final_classes, C_flow
#   SupTable_genome_counts_by_category.csv, SupTable_genome_counts_by_final_class.csv, SupTable_genome_counts_flow.csv
#                                  the same three tables as CSV
# Requires: pandas, openpyxl.
# Run from the repository root:
#   python 14_textNumbers/04_supplemental_category_table.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import re
import ast
import os
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths and Read the Nine-Class Mapping
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"

# the nine-class mapping is read from the source file (importing it needs the modelling libraries)
NICHE_MAP = next(
    ast.literal_eval(n.value)
    for n in ast.parse(open("06_processModelOutputs/finalClassifier/final_classifier_compare.py").read()).body
    if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "NICHE_MAP"
)
R = str(DATA_ROOT / "Text_Numbers") + "/"
MAPDIR = str(DATA_ROOT / "Model_Input" / "Niche_Mapping") + "/"

# ============================================================================
# Original Niche Label of Every Genome
# ============================================================================

# Genome IDs use '_' in the split metadata and '.' in the original metadata, hence the replace().
o = pd.read_csv(
    DATA_ROOT / "Model_Input" / "allGenomesAllNichesMetadata.csv",
    low_memory=False,
    usecols=["Genome_ID", "Niche"],
).rename(columns={"Niche": "orig"})
o["Genome_ID"] = o.Genome_ID.astype(str).str.replace(".", "_", regex=False)

# ============================================================================
# Analysed Genomes with Original Label, Current Niche and Final Class
# ============================================================================

# Analysed genomes = genomes in the gene matrix
m = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    low_memory=False,
    usecols=["Genome_ID", "Clade", "Niche", "in_feature_matrix"],
)
m = m[m.in_feature_matrix].merge(o, on="Genome_ID", how="left")
assert m.orig.notna().all() and len(m) == 11437
m["final_class"] = m.Niche.map(NICHE_MAP).fillna("not used")   # "not used" = niche not among the nine classes

# ============================================================================
# Category Lists
# ============================================================================

# orig17 = original categories evaluated in the niche-mapping rounds; `before` = categories excluded before modelling, with the reason.
orig17 = [
    "CF", "early.CF", "Lung", "Pneumonia", "Urinary", "Wound", "Burn", "Blood", "Eye", "Terrestrial", "Aquatic", "Animal", "Ocean",
    "Built.Environment", "Hospital.Environment", "Rectal/Feces", "Waste.Water",
]
before = {
    "Sputum": "The origin of the sputum genomes cannot be determined (the sample source is not reliable).",
    "Plant": "Too few genomes.",
    "Ear": "Too few samples in the environment.",
    "Throat": "Too few samples in the environment.",
    "Skin": "Too few samples in the environment.",
    "Upper.Respiratory": "Too few samples in the environment.",
}
assert len(orig17) == 17 and set(m.orig) == set(orig17) | set(before)   # every original label is accounted for

# ============================================================================
# Grouping of Each Category in Niche-Mapping Rounds 1 to 12
# ============================================================================

# Each round file maps original categories to class names; a commented-out entry (or one marked DROPPED) or a missing entry
# means the category is dropped in that round. Consecutive rounds with the same label are merged into one segment.
hist = {}
for c in orig17:
    labs = []   # label of category c in each of the 12 rounds
    for r in range(1, 13):
        t = open(f"{MAPDIR}NicheMapping_Bronch_Round{r}.py").read()
        mm = re.search(rf"^(\s*)(#\s*DROPPED\s*|#\s*)?'{re.escape(c)}'\s*:\s*'([^']*)'", t, flags=re.M)
        labs.append("dropped" if (mm and mm.group(2)) else (mm.group(3) if mm else "dropped"))
    segs = []   # (first round, last round, label)
    s0 = 0
    for i in range(1, 13):
        if i == 12 or labs[i] != labs[s0]:
            segs.append((s0 + 1, i, labs[s0]))
            s0 = i
    segs[-1] = (segs[-1][0], 12, segs[-1][2]) if segs[-1][1] != 12 else segs[-1]
    hist[c] = "; ".join((f"round {a}" if a == b else f"rounds {a}-{b}") + f": {l}" for a, b, l in segs)

# Round in which each dropped category left the model classes
dropped_round = {"Burn": 10, "Eye": 10, "Terrestrial": 10, "Animal": 10, "Built.Environment": 10, "Waste.Water": 10, "Lung": 11, "Pneumonia": 11}

# ============================================================================
# Table A: One Row per Original Category
# ============================================================================

rows = []
for c in orig17 + list(before):
    d = m[m.orig == c]
    cnt = {k: int((d.Clade == f"Clade{k}").sum()) for k in "ABC"}   # genomes per clade
    fcs = d.final_class.value_counts()
    top = ", ".join(f"{k} ({v:,})" for k, v in fcs.items() if k != "not used")   # final classes the genomes ended up in
    if c in before:
        stage, outcome, h = "Excluded before modelling (not in any mapping round)", "Not modelled", ""
    else:
        stage = "Evaluated in the mapping rounds (original 17)"
        h = hist[c]
        used_n = {k: int(v) for k, v in fcs.items() if k != "not used"}
        left = int(fcs.get("not used", 0))
        # Lung and CF contain genomes relabelled Bronchiectasis (a final class) before the rounds
        if c == "Lung":
            outcome = (
                f"{used_n.get('Bronchiectasis', 0):,} genomes were relabelled Bronchiectasis before the rounds (a final class); "
                f"the other {left:,} were dropped from the model classes in round 11 (see the grouping column)"
            )
        elif c == "CF":
            outcome = (
                f"Final class Adult CF ({used_n.get('Adult CF', 0):,}); "
                f"{used_n.get('Bronchiectasis', 0):,} genomes were relabelled Bronchiectasis before the rounds (a final class)"
            )
        elif c in dropped_round:
            outcome = f"Dropped from the model classes in round {dropped_round[c]}" + (" (see the grouping column)" if c == "Pneumonia" else "")
        else:
            outcome = "Final class: " + top
    rows.append(
        {
            "original category": c,
            "stage": stage,
            "Clade A genomes": cnt["A"],
            "Clade B genomes": cnt["B"],
            "Clade C genomes": cnt["C"],
            "total genomes": sum(cnt.values()),
            "outcome": outcome,
            "reason excluded before modelling": before.get(c, ""),
            "grouping in mapping rounds 1 to 12": h,
        }
    )

# Sort: categories evaluated in the rounds first, then those excluded beforehand; larger totals first within each group
A = pd.DataFrame(rows)
A["_o"] = A.stage.str.startswith("Evaluated").map({True: 0, False: 1})
A = A.sort_values(["_o", "total genomes"], ascending=[True, False]).drop(columns="_o")

# ============================================================================
# Table B: One Row per Final Class, with the Original Categories that Contribute to It
# ============================================================================

src = m[m.final_class != "not used"].groupby(["final_class", "orig"]).size().reset_index(name="n")
comp = src.groupby("final_class").apply(
    lambda d: " + ".join(f"{r.orig} ({r.n:,})" for r in d.sort_values("n", ascending=False).itertuples()),
    include_groups=False,
)
fin = m[m.final_class != "not used"]
B = pd.crosstab(fin.final_class, fin.Clade).reindex(columns=["CladeA", "CladeB", "CladeC"], fill_value=0)
B["total"] = B.sum(axis=1)
B = B.rename(columns={"CladeA": "Clade A genomes", "CladeB": "Clade B genomes", "CladeC": "Clade C genomes", "total": "total genomes"})
B.insert(0, "original categories contributing (genomes)", comp)
B = B.reset_index().rename(columns={"final_class": "final class"}).sort_values("total genomes", ascending=False)

# Total row
tot = {"final class": "Total in the nine classes", "original categories contributing (genomes)": ""}
tot.update({c: int(B[c].sum()) for c in ["Clade A genomes", "Clade B genomes", "Clade C genomes", "total genomes"]})
B = pd.concat([B, pd.DataFrame([tot])], ignore_index=True)

# ============================================================================
# Table C: Flow of Genomes from the Gene Matrix to the Final Classes
# ============================================================================

isb = m.orig.isin(before)      # excluded before modelling
used = m.final_class != "not used"   # in the nine classes
C = pd.DataFrame(
    [
        ("Genomes in the gene matrix (analysed)", len(m)),
        ("  excluded before modelling (6 categories: " + ", ".join(before) + ")", int(isb.sum())),
        ("  entered the mapping rounds (the original 17 categories)", int((~isb).sum())),
        ("    dropped from the model classes during the rounds (8 categories: " + ", ".join(dropped_round) + ")", int((~isb & ~used).sum())),
        ("    in the final nine classes", int(used.sum())),
    ],
    columns=["step", "genomes"],
)

# the stages must add up
assert int(isb.sum()) + int((~isb).sum()) == len(m) and int((~isb & ~used).sum()) + int(used.sum()) == int((~isb).sum())

# ============================================================================
# Write CSV and Excel Outputs
# ============================================================================

for d, f in (
    (A, "SupTable_genome_counts_by_category.csv"),
    (B, "SupTable_genome_counts_by_final_class.csv"),
    (C, "SupTable_genome_counts_flow.csv"),
):
    d.to_csv(R + f, index=False)

with pd.ExcelWriter(R + "SupTable_genome_counts.xlsx") as w:
    A.to_excel(w, sheet_name="A_original_categories", index=False)
    B.to_excel(w, sheet_name="B_final_classes", index=False)
    C.to_excel(w, sheet_name="C_flow", index=False)

    # column widths per sheet
    for sh, cw in (
        ("A_original_categories", {"A": 22, "B": 44, "C": 14, "D": 14, "E": 14, "F": 14, "G": 60, "H": 50, "I": 90}),
        ("B_final_classes", {"A": 18, "B": 60, "C": 14, "D": 14, "E": 14, "F": 14}),
        ("C_flow", {"A": 110, "B": 12}),
    ):
        for col, wd in cw.items():
            w.sheets[sh].column_dimensions[col].width = wd

# ============================================================================
# Print the Tables
# ============================================================================

pd.set_option("display.width", 260)
pd.set_option("display.max_colwidth", 70)
print(A.drop(columns=["grouping in mapping rounds 1 to 12"]).to_string(index=False))
print()
print(B.to_string(index=False))
print()
print(C.to_string(index=False))
