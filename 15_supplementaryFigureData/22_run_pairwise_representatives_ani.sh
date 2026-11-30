#!/bin/bash
# ============================================================================
# Pairwise ANI between genomovar representatives (fastANI)
# ============================================================================
# Runs fastANI (version 1.34, default parameters) on all genomovar representatives (one genome per
# genomovar, 506 genomes) against each other. The representatives are split into five chunks; each chunk
# is a job of 30 threads that takes its genomes as queries against the full set of representatives
# (five jobs in parallel, 150 threads in total).
# Input:
#   00_data/Phenotypes/ani_placement/lists/ref_reps.txt   FASTA path of the representative of every genomovar
#                                                         (15_pick_representatives.py)
# The script writes the lists it uses under 00_data/ANI_Clusters/genomovar_representatives/lists/:
#   all_reps.txt                  all genomovar representatives
#   chunk_00.txt ... chunk_04.txt  the representatives split into five query chunks
# Outputs (under 00_data/ANI_Clusters/genomovar_representatives/results/):
#   out_00.txt ... out_04.txt     fastANI tables (query, reference, ANI, matching fragments, total fragments)
#   out_00.log ... out_04.log     fastANI logs
#   timing.txt, DONE              start and end time, completion marker
# Requires: fastANI 1.34 on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   bash 15_supplementaryFigureData/22_run_pairwise_representatives_ani.sh
# Next step: 23_summarise_pairwise_ani.py
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
P="$DATA_ROOT/ANI_Clusters/genomovar_representatives"
mkdir -p "$P/lists" "$P/results"
rm -f "$P/results/DONE"

# ============================================================================
# Split the Representatives into Five Query Chunks
# ============================================================================
cp "$DATA_ROOT/Phenotypes/ani_placement/lists/ref_reps.txt" "$P/lists/all_reps.txt"
split -n l/5 -d -a 2 --additional-suffix=.txt "$P/lists/all_reps.txt" "$P/lists/chunk_"

# ============================================================================
# Run fastANI (Five Jobs in Parallel)
# ============================================================================
date -u +"start %F %T" > "$P/results/timing.txt"

for c in 00 01 02 03 04; do
  fastANI --ql "$P/lists/chunk_$c.txt" --rl "$P/lists/all_reps.txt" -t 30 -o "$P/results/out_$c.txt" > "$P/results/out_$c.log" 2>&1 &
done
wait

date -u +"done %F %T" >> "$P/results/timing.txt"
echo done > "$P/results/DONE"
