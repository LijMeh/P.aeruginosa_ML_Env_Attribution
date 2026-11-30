#!/bin/bash
# ============================================================================
# fastANI of the 47 analysed experimental strains against one representative genome per genomovar
# ============================================================================
# Runs fastANI in both directions (as in the all-versus-all comparison of 03_pangenomics/02_fastANI.sh: --ql/--rl,
# default parameters).
#
# Requires: fastANI 1.34 on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/;  THREADS = number of fastANI threads (default 48).
# Inputs (00_data/Phenotypes/ani_placement/lists/, from 15_pick_representatives.py):
#   query_strains.txt, ref_reps.txt
# Outputs (00_data/Phenotypes/ani_placement/fastani_out/):
#   strains_vs_reps.txt (strains as query), reps_vs_strains.txt (representatives as query), the two logs,
#   fastani_version.txt and the marker file DONE.
# Run from the repository root:
#   bash 15_supplementaryFigureData/16_run_fastani_representatives.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
A="$DATA_ROOT/Phenotypes/ani_placement"
THREADS="${THREADS:-48}"
O=$A/fastani_out
mkdir -p "$O"
rm -f "$O/DONE"

# ============================================================================
# Run fastANI in Both Directions
# ============================================================================

fastANI --version > "$O/fastani_version.txt" 2>&1

# Strains as query against the representatives, then representatives as query against the strains; DONE marks success of both
fastANI --ql "$A/lists/query_strains.txt" --rl "$A/lists/ref_reps.txt" -t "$THREADS" -o "$O/strains_vs_reps.txt" > "$O/strains_vs_reps.log" 2>&1 && \
fastANI --ql "$A/lists/ref_reps.txt" --rl "$A/lists/query_strains.txt" -t "$THREADS" -o "$O/reps_vs_strains.txt" > "$O/reps_vs_strains.log" 2>&1 && echo done > "$O/DONE"
