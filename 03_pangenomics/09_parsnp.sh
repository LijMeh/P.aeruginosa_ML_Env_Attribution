#!/bin/bash
# ============================================================================
# Run Parsnp
# ============================================================================
# Builds a core-genome alignment and tree of the filtered genomes with Parsnp,
# using PAO1 as the reference and PA7 as the outgroup.
#
# Requires: Parsnp and harvesttools (version 1.2 or later) on PATH.
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
#   THREADS         number of threads (default 24)
#   genomeListFile  optional text file with the file names (one per line) of the
#                   genomes to include; by default all filtered genomes are used
# Inputs:  00_data/Genome_Data/referenceGenomes/PAO1_GCA_000006765.1_ASM676v1_genomic.fna
#          00_data/Genome_Data/referenceGenomes/PA7_GCA_000017205.1_ASM1720v1_genomic.fna
#          00_data/Genome_Data/genomes/fna_files/filt_genomes/*.fna
# Output:  00_data/Phylogeny/parsnp_output/            Parsnp alignment and tree (parsnp.tree, parsnp.ggr)
#          00_data/Phylogeny/parsnp_branchUpdate.tree  the tree with branch lengths rescaled by harvesttools -u 1
#                                                     (used for the figures and analyses)
# Run from the repository root:
#   bash 03_pangenomics/09_parsnp.sh
# ============================================================================

DATA_ROOT="${ENV_ATTRIBUTION_DATA:?Set ENV_ATTRIBUTION_DATA to the directory that contains 00_data}/00_data"

# Path to the reference genome
referenceGenome="$DATA_ROOT/Genome_Data/referenceGenomes/PAO1_GCA_000006765.1_ASM676v1_genomic.fna"

# Path to the directory containing the query genomes
queryGenomesPath="$DATA_ROOT/Genome_Data/genomes/fna_files/filt_genomes"

# Path to the output directory
outputDirectory="$DATA_ROOT/Phylogeny/parsnp_output"

# Create a variable to store the list of files
genomeFiles=""

if [[ -n "$genomeListFile" ]]; then
    # Read the list of genome base names from the separate .txt file
    mapfile -t genomeList < "$genomeListFile"

    # Loop through each file in the queryGenomesPath directory
    for file in "$queryGenomesPath"/*; do
        # Get the base name of the file
        baseName=$(basename "$file")
        # Check if the base name is in the genome list
        if [[ " ${genomeList[@]} " =~ " ${baseName} " ]]; then
            genomeFiles+="$file "
        fi
    done
else
    # Use all genomes in the queryGenomesPath directory
    for file in "$queryGenomesPath"/*; do
        genomeFiles+="$file "
    done
fi

# Add the hardcoded outgroup genome to the list of genome files
outgroupGenome="$DATA_ROOT/Genome_Data/referenceGenomes/PA7_GCA_000017205.1_ASM1720v1_genomic.fna"
if [[ -f "$outgroupGenome" ]]; then
    genomeFiles+="$outgroupGenome "
else
    echo "Error: Outgroup genome file not found at $outgroupGenome"
    exit 1
fi

# Trim the trailing space
genomeFiles=$(echo $genomeFiles | sed 's/ *$//')

# Create a temporary directory for filtered genomes
tempDir=$(mktemp -d)

# Create symbolic links for the filtered genome files in the temporary directory
for file in $genomeFiles; do
    ln -s "$file" "$tempDir"
done

# Run Parsnp with the temporary directory
parsnp -r "$referenceGenome" -d "$tempDir" -o "$outputDirectory" -p "${THREADS:-24}"

# Clean up the temporary directory
rm -r "$tempDir"

# ============================================================================
# Rescale Branch Lengths
# ============================================================================

# harvesttools -u 1 rescales the branch lengths of the Parsnp tree
harvesttools -i "$outputDirectory/parsnp.ggr" -n "$outputDirectory/parsnp.tree" -u 1 -N "$DATA_ROOT/Phylogeny/parsnp_branchUpdate.tree"
