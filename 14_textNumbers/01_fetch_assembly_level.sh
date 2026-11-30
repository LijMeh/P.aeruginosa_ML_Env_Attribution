#!/bin/bash
# ============================================================================
# Fetch the NCBI assembly level of every genome
# ============================================================================
# Fetches the NCBI assembly level (and a few assembly fields) for every genome of the collection with
# `datasets summary genome accession` (NCBI Datasets command-line tool, called from PATH), in batches of 200
# accessions, as JSON lines. Network access is required.
#
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Input (under 00_data/):
#   Text_Numbers/assembly_level/all_accessions.txt   one assembly accession per line, in the form
#                                                    GCA_000000000.1 / GCF_000000000.1, i.e. Genome_ID of
#                                                    comprehensive_split_metadata.csv with the last "_" replaced
#                                                    by "."; the list is prepared from that table
# Outputs (under Text_Numbers/assembly_level/):
#   batches/acc_NNN, batches/acc_NNN.jsonl   one summary file per batch; completed batches are skipped on a repeated run
#   assembly_summary.jsonl                   all batches concatenated
#   FETCH_DONE
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<dir containing 00_data> bash 14_textNumbers/01_fetch_assembly_level.sh
# ============================================================================

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"
D=datasets
AL="$DATA_ROOT/Text_Numbers/assembly_level"
B="$AL/batches"
mkdir -p "$B"

# ============================================================================
# Split the Accession List into Batches
# ============================================================================

split -l 200 -d -a 3 "$AL/all_accessions.txt" "$B/acc_"

# ============================================================================
# Fetch the Summary of Each Batch
# ============================================================================

# Batches that already have a non-empty summary are skipped
for f in "$B"/acc_??? ; do
  b=$(basename $f)
  [ -s "$B/$b.jsonl" ] && continue
  timeout 180 $D summary genome accession --inputfile $f --as-json-lines > "$B/$b.jsonl" 2> "$B/$b.err"
  sleep 1
done

# ============================================================================
# Concatenate the Batches
# ============================================================================

cat "$B"/*.jsonl > "$AL/assembly_summary.jsonl"
echo done > "$AL/FETCH_DONE"
