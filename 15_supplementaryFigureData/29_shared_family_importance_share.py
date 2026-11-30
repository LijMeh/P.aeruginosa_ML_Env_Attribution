#!/usr/bin/env python3
# ============================================================================
# Share of the total protein-family importance carried by the shared families (Figure 5 legend)
# ============================================================================
# For each clade, the importance of a family is the sum of the global mean |SHAP| of its final genes in that clade
# (0 if the clade selected no gene of the family). A family is 'shared' when both clades selected a gene of it. This
# script reports, per clade, the number of families with importance above 0, the summed importance of the shared
# families, the summed importance of all families, and the share (shared / all). The legend quotes the shares as
# rounded percentages.
#
# Input (under 00_data/Figure_Processed_Data/Fig5/):
#   family_importance_table.csv   columns family, imp_A, imp_B, group;
#                                 written by 15_supplementaryFigureData/25_family_importance_table.py
# Output (same folder):
#   shared_family_importance_share.csv   one row per clade
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data. Requires pandas.
# Run from the repository root:
#   python 15_supplementaryFigureData/29_shared_family_importance_share.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Set Paths and Load Data
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
FIG5 = DATA_ROOT / "Figure_Processed_Data" / "Fig5"
T = pd.read_csv(FIG5 / "family_importance_table.csv")

# ============================================================================
# Compute the Shared Share per Clade
# ============================================================================

# ---- Summed importance of the shared families and of all families, per clade ----
rows = []
for c in "AB":
    imp = T[f"imp_{c}"]
    total = imp.sum()
    shared = imp[T.group == "shared"].sum()
    rows.append({
        "clade": f"Clade {c}",
        "families_with_importance": int((imp > 0).sum()),
        "shared_families": int((T.group == "shared").sum()),
        "importance_shared": shared,
        "importance_total": total,
        "share_shared": shared / total,
        "share_shared_percent": round(100 * shared / total, 1),
    })

# ============================================================================
# Write Output
# ============================================================================
S = pd.DataFrame(rows)
S.to_csv(FIG5 / "shared_family_importance_share.csv", index=False)
print(S.to_string(index=False))
for r in rows:
    print(f"{r['clade']}: shared families carry {100 * r['share_shared']:.0f}% of the total importance")
