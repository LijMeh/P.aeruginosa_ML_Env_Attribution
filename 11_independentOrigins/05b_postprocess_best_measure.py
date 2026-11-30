#!/usr/bin/env python3
# ============================================================================
# Post-process the derived-state table of 05_top_derived_genes_table.py for one clade
# ============================================================================
# Per row, choose the measure (loss of function where absence is expected and loss-of-function calls exist, otherwise
# gene presence/absence), then add niche genome counts, origins per 100 niche genomes, origins per carrier and the
# enrichment of the state in the niche (prevalence in the niche / prevalence outside; flag at >= 1.5).
#
# Inputs (under 00_data/):
#   Independent_Origins/Clade<X>/origins/top_derived_genes_origins_maintenance.csv
#   Independent_Origins/Clade<X>/inputs/tip_metadata_<X>.csv
# Outputs (same origins folder):
#   top_derived_genes_origins_maintenance_best_measure.csv
#                                       read by 06_rarefied_origins.py, 10_control_niches.py, 11_permutation_null.py
# Environment variable: ENV_ATTRIBUTION_DATA.
# Run from the repository root:
#   python 11_independentOrigins/05b_postprocess_best_measure.py [clade A|B, default A]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import sys
import os
import numpy as np
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths and Load the Table
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
CL = sys.argv[1] if len(sys.argv) > 1 else "A"
R = str(DATA_ROOT / "Independent_Origins" / f"Clade{CL}") + "/"
OUT = R + "origins"
T = pd.read_csv(f"{OUT}/top_derived_genes_origins_maintenance.csv")

# ============================================================================
# Choose the Measure of Each Row
# ============================================================================

def pick(r):
    if r.measure == "loss of function":
        return (
            r.lof_niche_carriers,
            r.lof_prevalence_in_niche,
            r.lof_prevalence_outside,
            r.lof_independent_origins,
            r.lof_single_tip_origins,
            r.lof_origins_5plus_tips,
            r.lof_maintained_pooled,
        )
    return (
        r.pa_niche_carriers,
        r.pa_prevalence_in_niche,
        r.pa_prevalence_outside,
        r.pa_independent_origins,
        r.pa_single_tip_origins,
        r.pa_origins_5plus_tips,
        r.pa_maintained_pooled,
    )

T[["carriers", "prev_niche", "prev_outside", "origins", "single_tip", "origins_5plus", "maintained"]] = T.apply(
    lambda r: pd.Series(pick(r)), axis=1
)

# ============================================================================
# Enrichment and Rates
# ============================================================================

T["maintenance_calculable"] = T.origins_5plus >= 3
T["state_enriched_in_niche"] = T.prev_niche > T.prev_outside
T["enrich"] = T.prev_niche / T.prev_outside.replace(0, np.nan)
T.loc[(T.prev_outside == 0) & (T.prev_niche > 0), "enrich"] = np.inf
T["enriched_1_5x"] = T.enrich >= 1.5

# Niche genome counts and origins per 100 niche genomes / per carrier.
nt = pd.read_csv(R + f"inputs/tip_metadata_{CL}.csv").Niche.value_counts().to_dict()
T["niche_tips"] = T.env.map(nt)
T["origins_per_100_niche_tips"] = 100 * T.origins / T.niche_tips
T["origins_per_carrier"] = T.origins / T.carriers

# ============================================================================
# Write Output
# ============================================================================

T.to_csv(f"{OUT}/top_derived_genes_origins_maintenance_best_measure.csv", index=False)
print(f"Clade {CL}: {len(T)} rows; niche tips {nt}")
