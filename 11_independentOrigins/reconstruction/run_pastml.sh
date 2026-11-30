#!/bin/bash
# ============================================================================
# Ancestral-State Reconstruction with PastML
# ============================================================================
# Reconstructs the ancestral state of every character (presence/absence and loss of function of each gene unit) on the pruned tree of each clade with
# PastML (marginal posterior probabilities approximation (MPPA), F81 model; PastML 1.9.51), one process per character (run_pastml_parallel.py). The four sets
# A_pa, A_lof, B_pa, B_lof (presence/absence and loss-of-function characters of Clade A and B) are run one after another.
# Requires: pastml on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
#   PASTML_JOBS   number of concurrent single-thread processes (default 150)
# Inputs (under 00_data/Independent_Origins/Clade<X>/inputs/): tree_<X>.nwk (00_export_trees.R), character_states_{pa,lof}_<X>.csv (01_prepare_inputs.py;
#   one column per character).
# Outputs: Independent_Origins/Clade<X>/pastml_work/<X>_{pa,lof}/<character>/ (named.tree_tree_<X>.nwk: the tree annotated with the reconstructed state
#   of every node; read by steps 05, 06, 10 and 11), pastml_<set>.log, pastml_status.txt, PASTML_ALL_DONE.
# Run from the repository root:
#   bash 11_independentOrigins/reconstruction/run_pastml.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
IO="$DATA_ROOT/Independent_Origins"
RUNNER="11_independentOrigins/reconstruction/run_pastml_parallel.py"
JOBS="${PASTML_JOBS:-150}"

# ============================================================================
# Run PastML for Each Set of Characters
# ============================================================================

mkdir -p "$IO"
for set in A_pa A_lof B_pa B_lof; do
  c=${set%%_*}; k=${set##*_}; D="$IO/Clade$c"
  python "$RUNNER" --tree "$D/inputs/tree_$c.nwk" --character-states "$D/inputs/character_states_${k}_$c.csv" --work-dir "$D/pastml_work/$set" --jobs "$JOBS" > "$D/pastml_$set.log" 2>&1
  echo "$set exit $?" >> "$IO/pastml_status.txt"
done
echo done > "$IO/PASTML_ALL_DONE"
