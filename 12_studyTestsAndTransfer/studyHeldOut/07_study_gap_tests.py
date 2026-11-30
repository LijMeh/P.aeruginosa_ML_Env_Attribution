#!/usr/bin/env python3
# ============================================================================
# Tests on the per-study gaps of the study stress test
# ============================================================================
# Tests on the per-study gaps of the study stress test (Dataset S1, sheet 3c); needs 06_per_study_gaps.py A and B.
# Unit of observation: one withheld study with a scored gap. Per clade, three two-sided Wilcoxon signed-rank tests
# (scipy.stats.wilcoxon, default zero handling, which drops zero differences):
#   1. gap against the random baseline, against 0;
#   2. gap against the clone-matched baseline, against 0;
#   3. paired difference between the clone-matched gap and the random gap, on the studies that have both.
# The six P values (3 per clade) form one family and are adjusted together by the Benjamini-Hochberg step-up procedure.
# Studies are treated as independent, so the P values are descriptive.
# For each test the table gives the number of studies, the median and mean of the gaps (or of the paired differences),
# the number of studies below and above 0, the Wilcoxon statistic, the P value and the adjusted P value.
# Gaps are used as stored in per_study_<X>.csv (accuracy differences rounded to 3 decimals by 02_summarize.py).
#
# Input (under 00_data/):
#   Study_Tests/Tables/per_study_{A,B}.csv
# Output:
#   Study_Tests/Tables/summary_tests.csv     columns clade, comparison, n_studies, median, mean, n_below_0, n_above_0,
#                                            wilcoxon_statistic, p_value, p_BH_6_tests
# Environment variable: ENV_ATTRIBUTION_DATA (directory containing 00_data). Requires numpy, pandas, scipy.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/studyHeldOut/07_study_gap_tests.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
T = DATA_ROOT / "Study_Tests" / "Tables"


# ============================================================================
# Helper Functions
# ============================================================================
def bh(p):
    """Benjamini-Hochberg adjusted P values (step-up, monotone, capped at 1)."""
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    adj = np.empty(m)
    prev = 1.0
    # from the largest P value down
    for rank, i in zip(range(m, 0, -1), o[::-1]):
        prev = min(prev, p[i] * m / rank)
        adj[i] = prev
    return adj


def row(clade, name, x):
    st = wilcoxon(x) if (x != 0).any() else None
    return dict(
        clade=f"Clade {clade}",
        comparison=name,
        n_studies=len(x),
        median=x.median(),
        mean=x.mean(),
        n_below_0=int((x < 0).sum()),
        n_above_0=int((x > 0).sum()),
        wilcoxon_statistic=st.statistic if st else np.nan,
        p_value=st.pvalue if st else np.nan,
    )


# ============================================================================
# Run the Three Tests per Clade
# ============================================================================
rows = []
for c in "AB":
    d = pd.read_csv(T / f"per_study_{c}.csv")
    rows.append(row(c, "gap against 0: random genomes", d.gap_random.dropna()))
    rows.append(row(c, "gap against 0: clone-matched", d.gap_clone_matched.dropna()))
    both = d[["gap_clone_matched", "gap_random"]].dropna()
    rows.append(row(c, "paired difference: clone-matched gap minus random gap", both.gap_clone_matched - both.gap_random))

# ============================================================================
# Adjust P Values and Write Output
# ============================================================================
R = pd.DataFrame(rows)
assert len(R) == 6
R["p_BH_6_tests"] = bh(R.p_value.values)
R.to_csv(T / "summary_tests.csv", index=False)

pd.set_option("display.width", 250)
print(R.round(4).to_string(index=False))
