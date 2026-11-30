#!/bin/bash
# ============================================================================
# Run 02_consentrait.R for Clade A and Clade B
# ============================================================================
# Runs 02_consentrait.R for Clade A and Clade B in parallel (9 class processes each = 18 cores;
# castor::consentrait_depth is single-threaded).
#
# Input:  Phylogeny/phylo_filtered_rooted_treedata_{A,B}.RDS (from 01_prepare_tree_data.R).
# Output: Phylogeny/consenTrait_data_{A,B}.{RDS,csv}, consentrait_{A,B}.log,
#         consentrait_status.txt (one line per clade), CONSENTRAIT_DONE when both finish.
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<dir containing 00_data> bash 10_phylogenyAndDepth/run_consentrait.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
PHY="$DATA_ROOT/Phylogeny"

# ============================================================================
# Run Both Clades in Parallel
# ============================================================================

# Each clade runs in a background subshell; its exit status and run time are appended to consentrait_status.txt
for c in A B; do
  (
    s=$(date +%s)
    Rscript 10_phylogenyAndDepth/02_consentrait.R "$PHY/phylo_filtered_rooted_treedata_$c.RDS" "$PHY/consenTrait_data_$c" 9 > "$PHY/consentrait_$c.log" 2>&1
    echo "clade $c exit $? after $(( $(date +%s) - s )) s" >> "$PHY/consentrait_status.txt"
  ) &
done

wait
echo done > "$PHY/CONSENTRAIT_DONE"
