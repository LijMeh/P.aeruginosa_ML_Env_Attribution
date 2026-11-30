#!/bin/bash
# ============================================================================
# BLAST the query proteins against the PAO1 and PA14 RefSeq proteins
# ============================================================================
# blastp of the query proteins against the NCBI RefSeq proteins of PAO1 and PA14 (E <= 1e-5 reported; up to 25 targets
# per query so the best accepted hit is never cut off).
#
# Requires: BLAST+ (blastp, makeblastdb; the version is written to results/blast/blast_version.txt) on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data):
#   Reference_Genes/reference/{PAO1,PA14}/*_protein.faa   (00_download_references.sh)
#   Reference_Genes/results/queries.faa                    (02_build_queries.py)
# Outputs:
#   Reference_Genes/results/blast/{PAO1,PA14}_hits.tsv
#   Reference_Genes/results/blast/blast_version.txt
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=/path/to/data_dir bash 08_referenceGeneNames/03_run_blast.sh [threads=8]
# ============================================================================

set -euo pipefail

# ============================================================================
# Set Paths
# ============================================================================

H="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data/Reference_Genes"

# Number of threads (first argument, default 8)
T=${1:-8}
mkdir -p "$H/results/blast"
cd "$H/results/blast"

# ============================================================================
# Run BLAST
# ============================================================================

blastp -version > blast_version.txt

# RefSeq assembly folder of each reference
declare -A ACC=( [PAO1]=GCF_000006765.1_ASM676v1 [PA14]=GCF_000014625.1_ASM1462v1 )

# Build a protein database for each reference, search the queries against it and report the number of queries with a hit
for r in PAO1 PA14; do
  makeblastdb -in "$H/reference/$r/${ACC[$r]}_protein.faa" -dbtype prot -parse_seqids -out db_$r -title $r > makeblastdb_$r.log 2>&1
  blastp -query "$H/results/queries.faa" \
    -db db_$r \
    -evalue 1e-5 \
    -max_target_seqs 25 \
    -num_threads $T \
    -outfmt "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovs" \
    -out ${r}_hits.tsv
  echo "$r: $(cut -f1 ${r}_hits.tsv | sort -u | wc -l) queries with a hit, $(wc -l < ${r}_hits.tsv) hit lines"
done
