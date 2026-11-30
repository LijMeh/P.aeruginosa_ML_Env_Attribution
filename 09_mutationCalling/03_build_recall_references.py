#!/usr/bin/env python3
# ============================================================================
# Build commonest-allele references for one clade (A or B): the second step of the mutation calling
# ============================================================================
# The first call of the external calling pipeline uses one reference per gene unit: the PAO1 gene, or the Panaroo
# sequence where there is no usable PAO1 match (02_build_reference_fastas.py). Where that reference allele is a minority
# variant within a clade, most genomes of the clade look mutated only because they differ from it. For such units the
# commonest allele of the clade becomes the reference and the pipeline is run again.
#
# Selection (first-run calls, the clade's own genomes; start-residue calls M1V, M1L and M1I are ignored): the commonest
# allele is a full-length sequence variant (not a deletion, disruption or truncation), the reference allele is less than
# half as common as it, and the two differ in frequency by at least 10 percentage points.
#
# Reference: for each selected unit, a genome of the clade that carries the commonest allele is taken, the gene region
# is read from the pipeline's bed file, cut from that genome's FASTA and translated. The protein is accepted when at
# least 80% of the carriers share it (or when it contains a stop, in which case it is reported as a real truncation and
# skipped). For alleles that the pipeline's protein list cannot match (for example in-frame deletions), the most common
# extracted protein among the sampled carriers (at least 10, up to 40 genomes) is accepted when at least 80% of them
# share it.
#
# Argument: A or B.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/...):
#   Mutation_Calling/calling_output/{initial_panel,batch0*}/results/{final_outputs,mutant_calling_output}/...
#                  first-run outputs of the external calling pipeline
#   Model_Input/comprehensive_split_metadata.csv   columns Genome_ID, Clade
#   Genome_Data/fna/<Genome>.fna
# Outputs (under 00_data/Mutation_Calling/):
#   references/recall_<A|B>/{nucl,prot}/<unit>_recall<A|B>_{nucl.fna,prot.faa}
#                  header >unit_recall<A|B>; input of the external re-call
#   recall_scan_clade_<a|b>.csv
#                  every unit with first-run calls: shares of the reference and commonest alleles, allele kind,
#                  selected or not
#   recall_references_clade_<a|b>.csv, recall_references_clade_<a|b>_skipped.csv
# Next steps: run the external pipeline on references/recall_<A|B> for each clade (its output goes to
#   calling_output/recall_<A|B>/), then 04_merge_recalls.py.
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Requires: pandas, biopython.
# Run from the repository root:
#   python 09_mutationCalling/03_build_recall_references.py <A|B>
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import glob
import re
import collections
import os
from pathlib import Path
import pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO

# ============================================================================
# Arguments and Paths
# ============================================================================
LET = sys.argv[1].upper()
assert LET in ("A", "B")
CL = f"Clade{LET}"
TAG = f"recall{LET}"
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
REFS = MC / "references"
CALL = str(MC / "calling_output")

# calling output of the initial panel run
RUN1 = CALL + "/initial_panel/results"

# genome FASTA files <Genome>.fna
GEN = str(DATA_ROOT / "Genome_Data" / "fna") + "/"
OUT = str(REFS / f"recall_{LET}")
for d in ("nucl", "prot"):
    os.makedirs(f"{OUT}/{d}", exist_ok=True)

# ============================================================================
# Genomes of the Chosen Clade
# ============================================================================
# BALL: set of genome names with "_" in place of "."
cm = pd.read_csv(DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv", usecols=["Genome_ID", "Clade"], low_memory=False)
BALL = set(cm[cm.Clade == CL].Genome_ID.astype(str).str.replace(".", "_", regex=False))


# ============================================================================
# Helper Functions
# ============================================================================
def clean(s):
    """Normalise a mutation string: drop start-residue calls (M1V, M1L, M1I); return "WT" when nothing is left."""
    t = [x.strip() for x in str(s).split(",")]
    t = [x for x in t if not re.fullmatch(r"M1[VLI]", x)]
    return ", ".join(t) if t else "WT"


def allele_kind(top):
    """Classify the most common mutation string of a unit as WT, absent/deleted, disrupted or a full-length sequence variant."""
    return "WT" if top == "WT" else "absent/deleted" if re.match(r"(Potential|Full) Deletion|Contig split", top) else "disrupted" if top.startswith("Insertion") else "sequence variant"


# ============================================================================
# Locate the First-run Call Table of Every Unit
# ============================================================================
# first-run call table of every unit
CALLS = {}
for p in glob.glob(RUN1 + "/final_outputs/*/*_funct_no_funct_alt.csv") + glob.glob(CALL + "/batch0*/results/final_outputs/*/*_funct_no_funct_alt.csv"):
    CALLS.setdefault(os.path.basename(os.path.dirname(p)), p)


def find(cur, name):
    """Locate a pipeline output file of unit `cur` (the initial panel or a batch run); raise if it is nowhere."""
    roots = ([RUN1 + f"/mutant_calling_output/{cur}/{cur}"]
             + [f"{b}/{cur}/{cur}" for b in glob.glob(CALL + "/batch0*/results/mutant_calling_output")]
             + [f"{b}/{cur}" for b in glob.glob(CALL + "/batch0*/results/mutant_calling_output")])
    for r in roots:
        if os.path.exists(f"{r}/{name}"):
            return f"{r}/{name}"
    raise FileNotFoundError((cur, name))


# ============================================================================
# Scan: Allele Frequencies within the Clade
# ============================================================================
# Selects the units that need a new reference.
# reference_allele_pct = share of clade genomes called WT (identical to the first-run reference);
# commonest_allele_pct = share carrying the most frequent mutation string.
# A unit is selected when the commonest allele is a full-length sequence variant, the reference allele is less than half
# as common, and the two differ by at least 10 percentage points.
scan = []
for u, p in sorted(CALLS.items()):
    d = pd.read_csv(p, usecols=["Genome", "Mutation"])
    d = d[d.Genome.isin(BALL)]
    if len(d) == 0:
        continue
    m = d.Mutation.map(clean)
    vc = m.value_counts()
    n = len(d)
    top = vc.index[0]
    ref_pct = 100 * (m == "WT").mean()
    top_pct = 100 * vc.iloc[0] / n
    kind = allele_kind(top)
    scan.append(
        dict(
            unit=u,
            clade_genomes=n,
            reference_allele_pct=round(ref_pct, 1),
            commonest_allele_pct=round(top_pct, 1),
            commonest_allele_kind=kind,
            selected=bool(kind == "sequence variant" and ref_pct < top_pct / 2 and top_pct - ref_pct >= 10),
        )
    )
SCAN = pd.DataFrame(scan)
SCAN.to_csv(MC / f"recall_scan_clade_{LET.lower()}.csv", index=False)
UNITS = SCAN[SCAN.selected].unit.tolist()
print(f"{CL}: {len(SCAN)} units scanned, {len(UNITS)} selected for a commonest-allele reference")

# ============================================================================
# Extract the Commonest-allele Sequence of Each Selected Unit from a Carrier Genome
# ============================================================================
rows, skipped = [], []
fallback_units = []
for u in UNITS:
    cur = u

    # ---- Read the call table and the pipeline's files for this unit ----
    try:
        d = pd.read_csv(CALLS[u])
        d = d[d.Genome.isin(BALL)]
        m = d.Mutation.map(clean)
        top = m.value_counts().index[0]

        # genomes carrying the commonest allele
        carriers = d[m == top].Genome.tolist()
        n_top = len(carriers)

        # muts: protein sequences (from the pipeline's clustered mutant proteins) with the number of sequences identical to each;
        # bed: gene region(s) per contig; comb: which contigs of each genome matched the gene (BLAST table, genome and contig columns).
        muts = collections.Counter(str(r.seq) for r in SeqIO.parse(find(cur, f"cd_hit_output/{cur}_muts.faa"), "fasta"))
        bed = pd.read_csv(find(cur, f"{cur}_bed.bed"), sep="\t", header=None, names=["contig", "start", "end", "d1", "d2", "strand"])
        comb = pd.read_csv(find(cur, f"{cur}_complete_combined_blast.txt"), sep="\t", header=None, usecols=[0, 3])
        comb.columns = ["genome", "contig"]
    except Exception as e:
        skipped.append(dict(unit=u, reason=f"inputs not found: {e}"))
        continue

    best = None
    cands = []

    # ---- Try up to 40 carrier genomes ----
    # Cut the gene region out of the genome FASTA (reverse-complement on the minus strand) and translate it.
    for g in carriers[:40]:
        gf = GEN + g + ".fna"
        if not os.path.exists(gf):
            continue
        contigs = set(comb[comb.genome == g].contig)
        seqs = {r.id: str(r.seq) for r in SeqIO.parse(gf, "fasta")}
        for _, b in bed.iterrows():
            cid = b.contig.split(".")[0]
            if cid not in contigs and b.contig not in seqs:
                continue
            s = seqs.get(b.contig) or next((v for k, v in seqs.items() if k.split(".")[0] == cid), None)
            if s is None:
                continue
            nt = s[b.start:b.end]
            nt = str(Seq(nt).reverse_complement()) if b.strand == "-" else nt
            prot = str(Seq(nt).translate())
            if prot.endswith("*"):
                prot = prot[:-1]
            cands.append((g, b.contig, int(b.start), int(b.end), b.strand, nt, prot))

            # Accept the protein when at least 80% of the carriers share it, or when it contains a stop (a real truncation, skipped further below).
            if muts.get(prot, 0) >= 0.8 * n_top or "*" in prot:
                best = (g, b.contig, int(b.start), int(b.end), b.strand, nt, prot)
                break
        if best:
            break

    # Fallback for alleles the pipeline protein list cannot match (for example in-frame deletions): the most common
    # extracted protein among the sampled carriers, accepted only when at least 80% of them share it.
    if not best and cands:
        cnt = collections.Counter(x[6] for x in cands)
        tp, tn = cnt.most_common(1)[0]
        if tn >= 0.8 * len(cands) and len(cands) >= 10:
            best = next(x for x in cands if x[6] == tp)
            fallback_units.append(u)
    if not best:
        skipped.append(dict(unit=u, reason="no extracted region matched the pipeline proteins", top_allele=top[:80]))
        continue

    g, ctg, st, en, sd, nt, prot = best
    if "*" in prot or len(nt) % 3 != 0:
        skipped.append(dict(unit=u, reason="Clade commonest allele is a real truncation (internal stop or length not a multiple of 3)", top_allele=top[:80]))
        continue

    # ---- Write the reference nucleotide and protein FASTA of the unit ----
    open(f"{OUT}/nucl/{u}_{TAG}_nucl.fna", "w").write(f">{u}_{TAG}\n{nt}\n")
    open(f"{OUT}/prot/{u}_{TAG}_prot.faa", "w").write(f">{u}_{TAG}\n{prot}\n")
    rows.append(
        dict(
            unit=u,
            clade_allele_genomes=n_top,
            representative_genome=g,
            contig=ctg,
            start=st,
            end=en,
            strand=sd,
            protein_aa=len(prot),
            nucleotide_length=len(nt),
            starts_with_M=prot.startswith("M"),
        )
    )

# ============================================================================
# Write Tables and Print a Summary
# ============================================================================
pd.DataFrame(rows).to_csv(MC / f"recall_references_clade_{LET.lower()}.csv", index=False)
pd.DataFrame(skipped, columns=["unit", "reason", "top_allele"]).to_csv(MC / f"recall_references_clade_{LET.lower()}_skipped.csv", index=False)
print("accepted by the carrier-consensus fallback:", fallback_units)
print(len(rows), "references written;", len(skipped), "skipped")
print(pd.DataFrame(skipped).reason.str.slice(0, 60).value_counts().to_string() if skipped else "")
