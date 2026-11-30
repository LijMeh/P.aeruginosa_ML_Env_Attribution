#!/bin/bash
# ============================================================================
# fastANI Follow-up Comparison
# ============================================================================
# fastANI follow-up comparison (lists from 18_followup_lists.py), both directions, default parameters.
#
# Requires: fastANI 1.34 on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/;  THREADS = number of fastANI threads (default 48).
# Inputs (00_data/Phenotypes/ani_placement/lists/):
#   followup_query_strains.txt, followup_ref_members.txt.
# Outputs (00_data/Phenotypes/ani_placement/fastani_out/):
#   followup_fwd.txt, followup_rev.txt, the two logs and the marker file FOLLOWUP_DONE.
# Run from the repository root:
#   bash 15_supplementaryFigureData/19_run_followup_fastani.sh
# ============================================================================

# ============================================================================
# Set Paths and Parameters
# ============================================================================
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
A="$DATA_ROOT/Phenotypes/ani_placement"
THREADS="${THREADS:-48}"
O=$A/fastani_out
mkdir -p "$O"
rm -f "$O/FOLLOWUP_DONE"

# ============================================================================
# Run fastANI in Both Directions
# ============================================================================
fastANI --ql "$A/lists/followup_query_strains.txt" --rl "$A/lists/followup_ref_members.txt" -t "$THREADS" \
  -o "$O/followup_fwd.txt" > "$O/followup_fwd.log" 2>&1 && \
fastANI --ql "$A/lists/followup_ref_members.txt" --rl "$A/lists/followup_query_strains.txt" -t "$THREADS" \
  -o "$O/followup_rev.txt" > "$O/followup_rev.log" 2>&1 && echo done > "$O/FOLLOWUP_DONE"
