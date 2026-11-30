#!/bin/bash
# ============================================================================
# Run the Independent-Origins Steps for One Clade
# ============================================================================
# Runs the independent-origins steps for one clade, in order: 05 (derived-state table), 05b (best measure per row),
# 06 (rarefied origins), 10 (control niches), 09 (summary).
# The rarefaction size defaults to the smallest niche of the clade: 180 for Clade A (Fecal), 76 for Clade B
# (Pediatric CF).
#
# Requires: the PastML reconstructions of reconstruction/ (Independent_Origins/Clade<X>/pastml_work).
# Output:   Independent_Origins/Clade<X>/origins/ ; log run.log; marker file DONE or FAILED at the end.
# Usage (from the repository root):
#   ENV_ATTRIBUTION_DATA=<dir containing 00_data> bash 11_independentOrigins/run_clade.sh <A|B> [rarefaction size]
# ============================================================================

# ============================================================================
# Set Paths and Parameters
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"

CL=${1:-A}
N=${2:-$([ "$CL" = "B" ] && echo 76 || echo 180)}
PY=python

OUT=$DATA_ROOT/Independent_Origins/Clade$CL/origins
mkdir -p "$OUT"

LOG=$OUT/run.log
S=11_independentOrigins

# ============================================================================
# Run the Steps (Logged to run.log)
# ============================================================================

# Steps run in order and stop at the first failure; DONE or FAILED is written as a marker.
{
  echo "start $(date -u) clade $CL N $N"

  $PY -W ignore $S/05_top_derived_genes_table.py $CL &&
    $PY -W ignore $S/05b_postprocess_best_measure.py $CL &&
    $PY -W ignore $S/06_rarefied_origins.py $CL $N &&
    $PY -W ignore $S/10_control_niches.py $CL $N &&
    $PY -W ignore $S/09_summary_table.py $CL &&
    echo ok > "$OUT/DONE" || echo failed > "$OUT/FAILED"

  echo "end $(date -u)"
} > "$LOG" 2>&1
