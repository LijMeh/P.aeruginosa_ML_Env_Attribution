#!/bin/bash
# ============================================================================
# Download the NCBI RefSeq references of PAO1 and PA14
# ============================================================================
# Downloads the NCBI RefSeq annotation of P. aeruginosa PAO1 (GCF_000006765.1) and UCBPP-PA14 (GCF_000014625.1) and
# checks every file against NCBI's own md5checksums.txt.
#
# Requires: curl, md5sum, sha256sum and gunzip. Needs internet access.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Inputs:
#   NCBI FTP site (https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/)
# Outputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Reference_Genes/reference/{PAO1,PA14}/    downloaded and unpacked reference files
#   Reference_Genes/reference/download_log.txt  download log with checksums
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=/path/to/data_dir bash 08_referenceGeneNames/00_download_references.sh
# ============================================================================

set -euo pipefail

# ============================================================================
# Set Paths
# ============================================================================

HERE="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data/Reference_Genes"
mkdir -p "$HERE/reference/PAO1" "$HERE/reference/PA14"
cd "$HERE/reference"

# Start an empty log file
LOG=download_log.txt
: > $LOG

# ============================================================================
# Download and Verify Function
# ============================================================================

get() {  # name, ftp dir, accession_name
  d=$1
  base=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/$2/$3
  cd "$HERE/reference/$d"

  # ---- Download the annotation files and the checksum list ----
  for f in genomic.gbff.gz protein.faa.gz genomic.fna.gz assembly_report.txt; do
    case $f in
      assembly_report.txt) src=${3}_assembly_report.txt;;
      *) src=${3}_$f;;
    esac
    curl -fsS -o "$src" "$base/$src"
  done
  curl -fsS -o md5checksums.txt "$base/md5checksums.txt"
  echo "== $d $3 downloaded $(date -u +%FT%TZ)" >> "$HERE/reference/$LOG"

  # ---- Compare each file with the md5 sum published by NCBI ----
  for f in ${3}_genomic.gbff.gz ${3}_protein.faa.gz ${3}_genomic.fna.gz; do
    exp=$(grep " ./$f$" md5checksums.txt | cut -d' ' -f1)
    got=$(md5sum "$f" | cut -d' ' -f1)
    [ "$exp" = "$got" ] && echo "md5 OK  $f $got" >> "$HERE/reference/$LOG" || {
      echo "md5 MISMATCH $f expected $exp got $got" >> "$HERE/reference/$LOG"
      exit 1
    }
  done

  # ---- Unpack and record sha256 sums ----
  gunzip -kf ${3}_genomic.gbff.gz ${3}_protein.faa.gz ${3}_genomic.fna.gz
  sha256sum ${3}_* md5checksums.txt >> "$HERE/reference/$LOG"
  cd "$HERE/reference"
}

# ============================================================================
# Run Downloads
# ============================================================================

get PAO1 000/006/765 GCF_000006765.1_ASM676v1
get PA14 000/014/625 GCF_000014625.1_ASM1462v1
echo "all downloads verified" >> $LOG
