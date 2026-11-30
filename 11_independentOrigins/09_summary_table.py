#!/usr/bin/env python3
# ============================================================================
# Short automatic summary of the origins analysis for one clade
# ============================================================================
# Raw and rarefied origins by niche, and the mucA rows.
#
# Inputs (under 00_data/):
#   Independent_Origins/Clade<X>/origins/rarefied_origins.csv     (from 06_rarefied_origins.py)
# Outputs:
#   SUMMARY.md in the same folder
# Environment variable: ENV_ATTRIBUTION_DATA.
# Run from the repository root:
#   python 11_independentOrigins/09_summary_table.py [clade A|B, default A]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import sys
import os
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths and Load Data
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
CL = sys.argv[1] if len(sys.argv) > 1 else "A"
OUT = str(DATA_ROOT / "Independent_Origins" / f"Clade{CL}" / ("origins"))
M = pd.read_csv(f"{OUT}/rarefied_origins.csv")
N = int(M.rarefied_n.dropna().iloc[0])      # rarefaction size used in 06_rarefied_origins.py

# ============================================================================
# Per-Environment Summary
# ============================================================================

# Median (and range over rows) of raw and rarefied origins and of the rate columns.
g = M.groupby("env").agg(
    n=("niche_tips", "first"),
    rm=("origins", "median"),
    rlo=("origins", "min"),
    rhi=("origins", "max"),
    qm=("rarefied_mean", "median"),
    qlo=("rarefied_mean", "min"),
    qhi=("rarefied_mean", "max"),
    per100=("origins_per_100_niche_tips", "median"),
    percar=("origins_per_carrier", "median"),
    enr=("enriched_1_5x", "sum"),
    calc=("maintenance_calculable", "sum"),
).sort_values("qm", ascending=False)

# ============================================================================
# Markdown Table
# ============================================================================

# One line per environment, ordered by the rarefied median.
L = [
    f"# Independent origins of the top 10 derived-state genes per environment, Clade {CL} (auto-generated)",
    "",
    f"Rarefied to {N} genomes per niche (the smallest niche in this clade), 100 draws. Scripts: `05_top_derived_genes_table.py`, `05b_postprocess_best_measure.py`, `06_rarefied_origins.py`, `09_summary_table.py` (run with `run_clade.sh {CL}`). Method as in `11_independentOrigins/README.md`.",
    "",
    f"| Environment | Niche genomes | Raw origins, median (range) | Rarefied to {N}, median (range) | Raw per 100 genomes | Raw per carrier | Rows with the state at least 1.5x more common in the niche | Rows with maintenance calculable |",
    "|---|---|---|---|---|---|---|---|",
]
for e, r in g.iterrows():
    L.append(
        f"| {e} | {int(r.n):,} | {r.rm:.0f} ({r.rlo:.0f} to {r.rhi:.0f}) | {r.qm:.1f} ({r.qlo:.1f} to {r.qhi:.1f}) | {r.per100:.1f} | {r.percar:.2f} | {int(r.enr)} of 10 | {int(r.calc)} of 10 |"
    )

# ============================================================================
# mucA Rows
# ============================================================================

# The gene is listed separately, one line per environment where it is among the top rows.
mu = M[M.gene.str.startswith("mucA")]
L += [
    "",
    "## mucA rows",
    "",
    f"| Environment | State | Raw origins | Rarefied to {N} (95% range) | Share in niche / elsewhere | Maintained |",
    "|---|---|---|---|---|---|",
]
for _, r in mu.iterrows():
    L.append(
        f"| {r.env} | {r.measure} | {int(r.origins)} | {r.rarefied_mean:.1f} ({r.rarefied_p2_5:.0f} to {r.rarefied_p97_5:.0f}) | {r.prev_niche:.0%} / {r.prev_outside:.0%} | {'n/a' if r.origins_5plus < 3 or pd.isna(r.maintained) else format(r.maintained, '.0%')} |"
    )
if not len(mu):
    L.append("(mucA is not among the top derived-state genes of this clade.)")

# ============================================================================
# Write SUMMARY.md
# ============================================================================

# The first 14 lines are also printed.
open(f"{OUT}/SUMMARY.md", "w").write("\n".join(L) + "\n")
print("\n".join(L[:14]))
