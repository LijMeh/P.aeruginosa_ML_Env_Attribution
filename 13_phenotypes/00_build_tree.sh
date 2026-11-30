#!/usr/bin/env bash
# ============================================================================
# Build the Parsnp tree of the experimental strains
# ============================================================================
# Tree of the experimental strains (used by 01_build_experimental_data.R, 02_fig4_stats.R, 03_pgls_per_phenotype.R and
# Fig 4): Parsnp core-genome alignment of the strain genomes against the PAO1 reference, tree built by Parsnp's default
# step (RAxML, -m GTRCAT -p 12345, no bootstrap), branch lengths rescaled with harvesttools. Same approach as the
# 11,617-genome tree (03_pangenomics/09_parsnp.sh).
#
# Requires on PATH: Parsnp 2.1.3, RAxML 8.2.13 (called by Parsnp), harvesttools 1.2.
# Inputs (under 00_data/Phenotypes/genomes/): one FASTA file per strain (including PAO1.fasta, PA7.fasta and
#   UCBPP_PA14.fasta). PAO1.fasta is the reference (the same sequence as PAO1_GCA_000006765.1, the reference of the main
#   tree).
# Outputs (under 00_data/Phenotypes/):
#   parsnp_out/   parsnp.tree, parsnp.ggr, parsnp_branchUpdate.tree, ...
#   parsnp.log, harvesttools.log, versions.txt
# Run from the repository root (threads default 32):
#   ENV_ATTRIBUTION_DATA=/path/to/data bash 13_phenotypes/00_build_tree.sh [threads]
# ============================================================================
set -euo pipefail

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data/Phenotypes"
THREADS="${1:-32}"
GENOMES="$DATA_ROOT/genomes"
OUT="$DATA_ROOT/parsnp_out"

# ============================================================================
# Build the Tree
# ============================================================================

# ---- Record the Parsnp version ----
parsnp --version > "$DATA_ROOT/versions.txt" 2>&1

# ---- Core-genome alignment and tree against the PAO1 reference ----
parsnp -r "$GENOMES/PAO1.fasta" -d "$GENOMES" -o "$OUT" -p "$THREADS" > "$DATA_ROOT/parsnp.log" 2>&1

# ---- Rescale the branch lengths ----
harvesttools -i "$OUT/parsnp.ggr" -n "$OUT/parsnp.tree" -u 1 -N "$OUT/parsnp_branchUpdate.tree" > "$DATA_ROOT/harvesttools.log" 2>&1
