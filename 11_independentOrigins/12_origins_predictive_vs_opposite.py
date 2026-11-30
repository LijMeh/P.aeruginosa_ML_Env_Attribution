#!/usr/bin/env python3
# ============================================================================
# Independent origins of a gene state in predictive versus opposite-predictive environments, for both clades
# ============================================================================
# For every gene state (loss of function, or gene present / absent) in the control-niche table of 10_control_niches.py,
# each of the nine environments is put in one group:
#  - Predictive: the SHAP analysis links this state in the environment (roles 'linked' and 'shared');
#  - Anti-predictive: the SHAP analysis links the opposite state of the gene there;
#  - No SHAP link: neither.
# Origins per 100 genomes = 100 x independent origins (reconstructed gains inside lineages >= 80% from the environment,
# one per clone cluster) / genomes of the environment (raw, not rarefied counts).
#
# The mean origins per 100 genomes over the predictive environments is compared with the mean over the anti-predictive
# environments, per state and over the states with a summed SHAP importance >= 0.10 and at least one origin in a group
# with a SHAP link (the states of the figure). A state counts as 'higher in predictive environments' when its
# predictive mean exceeds its anti-predictive mean (states with an anti-predictive environment only).
# The fold change of the focal state is the mean over its predictive environments divided by the mean over its
# anti-predictive environments (for mucA loss of function: Adult CF, Pediatric CF and Bronchiectasis against the six
# remaining environments).
#
# Inputs (under 00_data/Independent_Origins/Clade<X>/origins/, X = A and B):
#   control_niches_long.csv             (10_control_niches.py)
# Outputs:
#   Independent_Origins/Clade<X>/origins/origins_by_state.csv       one row per state x environment
#   Independent_Origins/Clade<X>/origins/origins_state_summary.csv  one row per state
#   Independent_Origins/origins_predictive_vs_opposite_headline.csv
#                                       per clade: states shown, mean origins per 100 genomes in predictive and
#                                       anti-predictive environments, states higher in predictive environments,
#                                       focal-state fold change
# Requires: numpy, pandas.
# Run from the repository root (ENV_ATTRIBUTION_DATA set):
#   python 11_independentOrigins/12_origins_predictive_vs_opposite.py [focal state, default "mucA (loss)"]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import sys
import numpy as np
import pandas as pd
from pathlib import Path

# ============================================================================
# Settings and Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data" / "Independent_Origins"
FOCAL = sys.argv[1] if len(sys.argv) > 1 else "mucA (loss)"
IMP = "State SHAP importance (summed over linked environments)"
MIN_IMP = 0.10          # states with at least this summed importance are the states of the figure

# ============================================================================
# One Row per Gene State x Environment
# ============================================================================

def by_state(path, clade):
    """One row per gene state x environment with its group and origins per 100 genomes."""
    d = pd.read_csv(path)
    sym = d.gene.str.replace(r" \(.*\)$", "", regex=True)
    d["state"] = sym + " (" + d.measure.map({"loss of function": "loss", "gene present": "present", "gene absent": "absent"}) + ")"
    d["pred"] = d.role.isin(["linked", "shared"])
    d["anti"] = (d.control_reason == "opposite state linked") & ~d.pred
    u = d.groupby(["state", "niche"]).agg(
        gene=("gene", "first"),
        genomes=("niche_tips", "first"),
        origins=("origins", "first"),
        pred=("pred", "max"),
        anti=("anti", "max"),
    ).reset_index()
    u["anti"] = u.anti & ~u.pred
    u["Group"] = np.where(u.pred, "Predictive", np.where(u.anti, "Anti-predictive", "No SHAP link"))
    u["Origins per 100 genomes"] = 100 * u.origins / u.genomes

    # Importance of a state = summed importance over the environments where the state is linked.
    imp = (
        d[d.role == "linked"][["state", "linked_niche", "importance_linked"]]
        .drop_duplicates()
        .groupby("state")
        .importance_linked.sum()
        .rename(IMP)
    )
    u = u.join(imp, on="state")
    u["Shown in the figure"] = u[IMP] >= MIN_IMP
    u = u.rename(
        columns={"state": "Gene state", "niche": "Environment", "genomes": "Genomes in the environment", "origins": "Independent origins"}
    ).drop(columns=["pred", "anti"])
    u.insert(0, "Clade", "Clade " + clade)
    return u.sort_values([IMP, "Gene state", "Environment"], ascending=[False, True, True])

# ============================================================================
# One Row per Gene State
# ============================================================================

def state_summary(u):
    """One row per gene state: mean origins per 100 genomes in predictive and in anti-predictive environments."""
    rows = []
    for s, g in u.groupby("Gene state"):
        p = g[g.Group == "Predictive"]
        q = g[g.Group == "Anti-predictive"]
        has_origin = g["Independent origins"].where(g.Group != "No SHAP link", 0).sum() > 0
        rows.append({
            "Clade": g.Clade.iloc[0],
            "Gene state": s,
            "State SHAP importance": g[IMP].iloc[0],
            "Predictive environments": len(p),
            "Mean origins per 100 genomes, predictive": p["Origins per 100 genomes"].mean(),
            "Anti-predictive environments": len(q),
            "Mean origins per 100 genomes, anti-predictive": q["Origins per 100 genomes"].mean() if len(q) else np.nan,
            "Shown in the figure": bool(g["Shown in the figure"].iloc[0]) and bool(has_origin),
        })
    return pd.DataFrame(rows).sort_values(["Clade", "State SHAP importance"], ascending=[True, False])

# ============================================================================
# Per-Clade Tables and Headline Numbers
# ============================================================================

head = []
for clade in "AB":
    folder = DATA_ROOT / f"Clade{clade}" / "origins"
    u = by_state(folder / "control_niches_long.csv", clade)
    s = state_summary(u)
    u.round(4).to_csv(folder / "origins_by_state.csv", index=False)
    s.round(4).to_csv(folder / "origins_state_summary.csv", index=False)

    # States of the figure: predictive versus anti-predictive means.
    shown = s[s["Shown in the figure"]]
    pm = shown["Mean origins per 100 genomes, predictive"]
    am = shown["Mean origins per 100 genomes, anti-predictive"]
    both = shown[shown["Anti-predictive environments"] > 0]
    higher = int((both["Mean origins per 100 genomes, predictive"] > both["Mean origins per 100 genomes, anti-predictive"]).sum())

    # Fold change of the focal state.
    f = s[s["Gene state"] == FOCAL]
    fold = np.nan
    if len(f) and f["Mean origins per 100 genomes, anti-predictive"].iloc[0] > 0:
        fold = f["Mean origins per 100 genomes, predictive"].iloc[0] / f["Mean origins per 100 genomes, anti-predictive"].iloc[0]
    head.append({
        "Clade": clade,
        "States in the table": len(s),
        "States shown (importance >= 0.10 with origins)": len(shown),
        "Mean origins per 100 genomes, predictive (shown states)": pm.mean(),
        "Mean origins per 100 genomes, anti-predictive (shown states)": am.mean(),
        "Shown states with an anti-predictive environment": len(both),
        "of these, predictive mean higher": higher,
        f"Fold change, {FOCAL} (predictive / anti-predictive mean)": fold,
    })

# ============================================================================
# Write the Headline Table
# ============================================================================

H = pd.DataFrame(head)
H.round(4).to_csv(DATA_ROOT / "origins_predictive_vs_opposite_headline.csv", index=False)
print(H.round(3).T.to_string())
