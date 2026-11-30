#!/usr/bin/env python3
# ============================================================================
# Verify the downloaded NCBI reference genomes
# ============================================================================
# Read-only checks on the downloaded NCBI references.
#
# Three checks are made:
#   (1) md5 checksums against NCBI are verified by 00_download_references.sh (not repeated here).
#   (2) Internal consistency: the CDS translations in each GenBank file equal the protein FASTA; record counts;
#       identity of the assembly (from the assembly report).
#   (3) Cross-check against independent copies of the reference sequences in Reference_Genes/reference_copies/
#       (PAO1_GCA_000006765.1_ASM676v1_genomic.fna, PA14_GCA_000014625.1_ASM1462v1_genomic.fna and PA01_genomic.gbff):
#       genome sequences and, for PAO1, the CDS translations compared by locus tag.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Reference_Genes/reference/           downloaded NCBI references
#   Reference_Genes/reference_copies/    independent copies of the reference sequences
# Outputs:
#   Reference_Genes/results/reference_verification.txt   a copy of everything printed
# Run from the repository root:
#   python 08_referenceGeneNames/01_verify_references.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
from pathlib import Path
from Bio import SeqIO

# ============================================================================
# Set Paths
# ============================================================================

H = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data" / "Reference_Genes"
REF = H / "reference"
SHARED = H / "reference_copies"

# P() prints a line and also records it, so the full report can be written to a text file at the end.
out = []
P = lambda *a: (print(*a), out.append(" ".join(map(str, a))))

# ============================================================================
# Helper Functions
# ============================================================================


def cds(gbff):
    """Return {locus_tag: (protein translation, protein_id)} for every CDS with a translation and a locus tag."""
    d = {}
    for rec in SeqIO.parse(gbff, "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "translation" in f.qualifiers and "locus_tag" in f.qualifiers:
                d[f.qualifiers["locus_tag"][0]] = (
                    f.qualifiers["translation"][0],
                    f.qualifiers.get("protein_id", [""])[0],
                )
    return d


def genome(fa):
    """Return {record id: upper-case nucleotide sequence} for a genome FASTA."""
    return {r.id.split()[0]: str(r.seq).upper() for r in SeqIO.parse(fa, "fasta")}


# ============================================================================
# Internal Consistency of Each Downloaded Reference
# ============================================================================

# The two reference strains and their NCBI RefSeq assembly folders.
sets = {"PAO1": "GCF_000006765.1_ASM676v1", "PA14": "GCF_000014625.1_ASM1462v1"}
data = {}
for name, acc in sets.items():
    d = REF / name
    P(f"\n===== {name} ({acc})")

    # Print the identifying lines of the assembly report (organism, strain, accessions, assembly level).
    rep = (d / f"{acc}_assembly_report.txt").read_text().splitlines()
    P(
        "assembly report:",
        "; ".join(
            l[2:].strip()
            for l in rep
            if l.startswith("# ")
            and any(
                k in l
                for k in (
                    "Organism name",
                    "Infraspecific name",
                    "Assembly name",
                    "RefSeq assembly accession",
                    "GenBank assembly accession",
                    "Assembly level",
                )
            )
        )[:400],
    )
    c = cds(d / f"{acc}_genomic.gbff")
    faa = {r.id: str(r.seq) for r in SeqIO.parse(d / f"{acc}_protein.faa", "fasta")}
    P(
        "CDS with translation and locus_tag in GenBank:",
        len(c),
        "| records in protein FASTA:",
        len(faa),
        "| unique protein ids in GenBank:",
        len({v[1] for v in c.values()}),
    )

    # Match the protein FASTA to the GenBank CDS translations by protein id.
    byprot = {v[1]: v[0] for v in c.values()}
    miss = [p for p in faa if p not in byprot]
    diff = [p for p in faa if p in byprot and byprot[p] != faa[p]]
    P(
        "protein FASTA ids missing from GenBank CDS:",
        len(miss),
        "| sequence differences for shared ids:",
        len(diff),
    )
    g = genome(d / f"{acc}_genomic.fna")
    P("genome sequences:", {k: len(v) for k, v in g.items()})
    data[name] = (c, g)

# ============================================================================
# Cross-Check Against the Optional Second Source
# ============================================================================

P("\n===== cross-check against the shared-resource copies")
for name, fn in (
    ("PAO1", "PAO1_GCA_000006765.1_ASM676v1_genomic.fna"),
    ("PA14", "PA14_GCA_000014625.1_ASM1462v1_genomic.fna"),
):
    # Sequences are compared as sorted lists so that record order and record names do not matter.
    a = list(data[name][1].values())
    b = list(genome(SHARED / fn).values())
    P(
        f"{name} genome vs shared {fn}: records {len(a)} vs {len(b)}; "
        f"sequences identical: {sorted(a) == sorted(b)}; "
        f"lengths {[len(x) for x in a]} vs {[len(x) for x in b]}"
    )

# PAO1 CDS translations compared by locus tag (copy_cds: the independent copy; ncbi_cds: the NCBI download).
copy_cds = cds(SHARED / "PA01_genomic.gbff")
ncbi_cds = data["PAO1"][0]
common = set(copy_cds) & set(ncbi_cds)
P(
    f"PAO1 CDS in the independent copy PA01_genomic.gbff: {len(copy_cds)}; "
    f"NCBI download: {len(ncbi_cds)}; "
    f"locus tags in both: {len(common)}; "
    f"identical translations among shared: {sum(copy_cds[k][0] == ncbi_cds[k][0] for k in common)}; "
    f"only in the copy: {len(set(copy_cds) - set(ncbi_cds))}; "
    f"only in NCBI download: {len(set(ncbi_cds) - set(copy_cds))}"
)

# ============================================================================
# Write the Report
# ============================================================================

(H / "results").mkdir(parents=True, exist_ok=True)
(H / "results/reference_verification.txt").write_text("\n".join(out) + "\n")
