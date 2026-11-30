#!/usr/bin/env python3
# ============================================================================
# Assign a reference gene name to every final gene
# ============================================================================
# Assigns a reference gene (PAO1 locus tag and gene name; PA14 when PAO1 has no accepted hit) to every final gene,
# writes the per-clade tables, and checks that genes of one CD-HIT cluster map to the same reference gene.
#
# Match rule: a hit is accepted at E <= 1e-5 and query coverage >= 50%; it is strong at identity >= 80% and coverage
# >= 80%, otherwise moderate (constants below). Symbol and description are taken from the Pseudomonas Genome Database
# annotation first, then RefSeq, then Panaroo.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Reference_Genes/results/blast/*_hits.tsv             (03_run_blast.sh)
#   Reference_Genes/reference/*/                         GenBank files
#   Reference_Genes/results/query_genes.csv
#   Final_Genes/Clade{A,B}/shap_genes_annotated.csv
#   Reference_Genes/pseudomonas_genome_db/Pseudomonas_aeruginosa_PAO1_107.gff.gz and
#     Pseudomonas_aeruginosa_UCBPP-PA14_109.gff.gz       annotation downloaded from the Pseudomonas Genome Database
#                                                        (pseudomonas.com)
# Outputs:
#   Reference_Genes/results/gene_names_union.csv, cluster_consistency_{A,B}.csv, name_check_{A,B}.csv,
#     assignment_summary.txt
#   Reference_Genes/Clade{A,B}/gene_names.csv           one row per gene of the clade
# Run from the repository root:
#   python 08_referenceGeneNames/04_assign_names.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
from pathlib import Path
import gzip
import urllib.parse as up
import pandas as pd
from Bio import SeqIO

# ============================================================================
# Thresholds and Paths
# ============================================================================

# ---- Thresholds for accepting a BLAST hit (percent identity and query coverage are in percent) ----
EVALUE_MAX, QCOV_MIN = 1e-5, 50.0            # accepted hit: permissive cut-offs for a homology-based assignment
STRONG_PID, STRONG_QCOV = 80.0, 80.0         # strong tier; moderate-tier names are labelled "putative" in display_name

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
H = DATA_ROOT / "Reference_Genes"
R = H / "results"
ACC = {"PAO1": "GCF_000006765.1_ASM676v1", "PA14": "GCF_000014625.1_ASM1462v1"}

# P() prints a line and also records it so the summary can be written to assignment_summary.txt at the end.
out = []
P = lambda *a: (print(*a), out.append(" ".join(map(str, a))))

# ============================================================================
# Helper Function: RefSeq Annotation
# ============================================================================


def annot(ref):
    """Map each RefSeq protein_id of a reference GenBank file to its locus tag, old locus tag, gene name, synonyms and product."""
    d = {}
    for rec in SeqIO.parse(H / f"reference/{ref}/{ACC[ref]}_genomic.gbff", "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "protein_id" in f.qualifiers:
                q = f.qualifiers
                d[q["protein_id"][0]] = {
                    "locus_tag": q.get("locus_tag", [""])[0],
                    "old_locus_tag": ";".join(q.get("old_locus_tag", [])),
                    "gene_name": q.get("gene", [""])[0],
                    "synonyms": ";".join(q.get("gene_synonym", [])),
                    "product": q.get("product", [""])[0],
                }
    return d


# ============================================================================
# Best Accepted BLAST Hit per Query Gene, for Each Reference
# ============================================================================

# Column names of the BLAST tabular output (qcovs = query coverage per subject, in percent).
cols = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qcovs"]
best = {}
for ref in ("PAO1", "PA14"):
    an = annot(ref)
    h = pd.read_csv(R / f"blast/{ref}_hits.tsv", sep="\t", names=cols)
    h["protein_id"] = h.sseqid.str.replace("ref|", "", regex=False).str.rstrip("|")
    miss = set(h.protein_id) - set(an)
    assert not miss, f"{ref}: {len(miss)} hit proteins without annotation, e.g. {sorted(miss)[:3]}"
    h["accepted"] = (h.evalue <= EVALUE_MAX) & (h.qcovs >= QCOV_MIN)

    # Keep the highest-bitscore accepted hit per query gene, then attach the reference annotation.
    ok = h[h.accepted].sort_values(["qseqid", "bitscore"], ascending=[True, False]).drop_duplicates("qseqid")
    ok = ok.join(pd.DataFrame.from_dict(an, orient="index"), on="protein_id")
    best[ref] = ok.set_index("qseqid")
    P(f"{ref}: queries with any hit {h.qseqid.nunique()}; with an accepted hit {len(ok)}")

# ============================================================================
# One Row per Query Gene: Hits in Both References, then Choose the Reference
# ============================================================================

# query_genes.csv lists every gene of the analysis (union of the two clades) with in_A / in_B flags and protein_length.
q = pd.read_csv(R / "query_genes.csv")
rows = []
for g in q.gene:
    rec = {"gene": g}
    for ref in ("PAO1", "PA14"):
        b = best[ref].loc[g] if g in best[ref].index else None
        for k, nm in (
            ("locus_tag", "locus_tag"),
            ("old_locus_tag", "old_locus_tag"),
            ("gene_name", "gene_name"),
            ("product", "product"),
            ("pident", "PID"),
            ("qcovs", "Query_Cov"),
            ("evalue", "evalue"),
            ("bitscore", "bitscore"),
        ):
            rec[f"{ref}_{nm}"] = None if b is None else b[k]
        rec[f"{ref}_accepted"] = b is not None
    rows.append(rec)
t = pd.DataFrame(rows)

# ref_used: PAO1 whenever it has an accepted hit (even if the PA14 hit scores higher), otherwise PA14, otherwise "none".
t["ref_used"] = ["PAO1" if a else "PA14" if b else "none" for a, b in zip(t.PAO1_accepted, t.PA14_accepted)]

# Copy the hit columns of the chosen reference into unprefixed columns.
for k in ("locus_tag", "old_locus_tag", "gene_name", "product", "PID", "Query_Cov", "evalue", "bitscore"):
    t[k] = [r[f"{u}_{k}"] if u != "none" else None for u, (_, r) in zip(t.ref_used, t.iterrows())]
t["synonyms"] = [best[u].loc[g, "synonyms"] if u != "none" else None for g, u in zip(t.gene, t.ref_used)]
t["Aln_length"] = [best[u].loc[g, "length"] if u != "none" else None for g, u in zip(t.gene, t.ref_used)]
t["Gene_Length"] = q.protein_length.values

# tier: strong = identity and coverage both >= 80%; moderate = accepted but weaker; none = no accepted hit.
t["tier"] = [
    "none" if u == "none" else "strong" if (p >= STRONG_PID and c >= STRONG_QCOV) else "moderate"
    for u, p, c in zip(t.ref_used, t.PID, t.Query_Cov)
]

# ============================================================================
# Name Hierarchy: Symbol and Description from 1 Pseudomonas Genome DB, 2 RefSeq, 3 Panaroo
# ============================================================================


def pgd(fn):
    """Read a Pseudomonas Genome Database GFF3. Returns two dicts: gene-feature alias -> name, and CDS-feature locus -> name.
    The PAO1 file is looked up by PAO1 locus tag and the PA14 file by the old PA14_ locus tag (see the loop below)."""
    g, c = {}, {}
    for l in gzip.open(fn, "rt"):
        if l.startswith("#"):
            continue
        p = l.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] not in ("gene", "CDS"):
            continue
        a = {k.lower(): up.unquote(v) for k, v in (kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)}
        if p[2] == "gene":
            g[a.get("alias", "")] = a.get("name", "")
        else:
            c[a.get("locus", "")] = a.get("name", "")
    return g, c


PGD = {
    "PAO1": pgd(H / "pseudomonas_genome_db/Pseudomonas_aeruginosa_PAO1_107.gff.gz"),
    "PA14": pgd(H / "pseudomonas_genome_db/Pseudomonas_aeruginosa_UCBPP-PA14_109.gff.gz"),
}

# Panaroo name and annotation per gene, from the annotated gene tables of both clades.
pan = pd.concat(
    [
        pd.read_csv(
            DATA_ROOT / f"Final_Genes/Clade{c}/shap_genes_annotated.csv",
            usecols=["gene", "Non.unique.Gene.name", "Annotation"],
        ).drop_duplicates("gene")
        for c in "AB"
    ]
)

# Genes present in both clades appear twice; the next line reports whether their Panaroo name/annotation agree between the clade tables.
dup = pan[pan.duplicated("gene", keep=False)].sort_values("gene")
pan = pan.drop_duplicates("gene").set_index("gene")
P(
    "Panaroo name/annotation of genes in both clades identical in the two clade tables:",
    len(dup) == 0
    or bool(
        (dup.groupby("gene")["Non.unique.Gene.name"].nunique(dropna=False) == 1).all()
        and (dup.groupby("gene")["Annotation"].nunique(dropna=False) == 1).all()
    ),
)


# clean(): normalise missing values (None, NaN, "nan", blank) to "" and strip whitespace.
def clean(x):
    return "" if (x is None or (isinstance(x, float) and x != x) or str(x).strip().lower() in ("", "nan")) else str(x).strip()


# Per-gene name columns: the three symbol and description sources, plus the chosen ("best_") values and a display label.
cols = {
    k: []
    for k in (
        "pgd_symbol",
        "refseq_symbol",
        "panaroo_symbol",
        "pgd_product",
        "panaroo_annotation",
        "best_symbol",
        "symbol_source",
        "best_description",
        "description_source",
        "short_label",
        "display_name",
    )
}
for r in t.itertuples():
    ref = r.ref_used
    old = clean(r.old_locus_tag).split(";")[0]

    # Key used to look the gene up in the Pseudomonas Genome Database file: PAO1 locus tag, or the PA14_ locus tag for PA14.
    key = r.locus_tag if ref == "PAO1" else old if ref == "PA14" else ""

    # pg_s / pg_p: Pseudomonas Genome DB symbol and product; rs_*: RefSeq gene name and product; pa_*: Panaroo name and annotation.
    pg_s = clean(PGD[ref][0].get(key, "")) if ref != "none" else ""
    pg_p = clean(PGD[ref][1].get(key, "")) if ref != "none" else ""
    rs_s = clean(r.gene_name)
    rs_p = clean(r.product)
    pa_s = clean(pan.loc[r.gene, "Non.unique.Gene.name"])
    pa_d = clean(pan.loc[r.gene, "Annotation"])

    # First non-empty value in priority order wins; the source label is recorded alongside.
    sym, src = next(((v, n) for v, n in ((pg_s, "Pseudomonas.com"), (rs_s, "RefSeq"), (pa_s, "Panaroo")) if v), ("", ""))
    des, dsrc = next(((v, n) for v, n in ((pg_p, "Pseudomonas.com"), (rs_p, "RefSeq"), (pa_d, "Panaroo")) if v), ("", ""))

    # loc: reference locus tag shown in display_name; refsrc: the symbol came from a reference annotation (not Panaroo).
    loc = (old or r.locus_tag) if ref == "PA14" else (r.locus_tag if ref == "PAO1" else "")
    loc = clean(loc)
    refsrc = src in ("Pseudomonas.com", "RefSeq")

    # Display rules: moderate-tier reference symbols are prefixed "putative"; the locus tag is appended in parentheses.
    # Genes with no symbol fall back to the locus tag (or to the gene ID itself when no reference was matched).
    if sym:
        pre = "putative " if (refsrc and r.tier == "moderate") else ""
        short = pre + sym
        disp = short + (f" ({loc})" if loc and (r.tier == "strong" or refsrc) else "")
    elif ref == "none":
        short = disp = r.gene
    else:
        short = disp = ("putative " if r.tier == "moderate" else "") + loc
    for k, v in zip(cols, (pg_s, rs_s, pa_s, pg_p, pa_d, sym, src, des, dsrc, short, disp)):
        cols[k].append(v)
for k, v in cols.items():
    t[k] = v

# ============================================================================
# Write the Union Table and Print Summary Statistics
# ============================================================================

t = q[["gene", "in_A", "in_B"]].merge(t, on="gene")
front = [
    "gene", "in_A", "in_B", "display_name", "short_label", "best_symbol", "symbol_source", "best_description", "description_source",
    "ref_used", "tier", "locus_tag", "old_locus_tag", "gene_name", "synonyms", "product", "PID", "Aln_length", "Gene_Length",
    "Query_Cov", "evalue", "bitscore",
]
t = t[front + [c for c in t.columns if c not in front]]
t.to_csv(R / "gene_names_union.csv", index=False)

# ---- Symbol and description sources ----
P(
    "\nsymbol source (hierarchy Pseudomonas.com > RefSeq > Panaroo):",
    t.symbol_source.replace("", "none").value_counts().to_dict(),
    "| with a symbol:",
    int(t.best_symbol.ne("").sum()),
    "of",
    len(t),
)
P("description source:", t.description_source.replace("", "none").value_counts().to_dict())

# ---- Agreement between the symbol sources ----
b2 = t[t.pgd_symbol.ne("") & t.refseq_symbol.ne("")]
P("Pseudomonas.com vs RefSeq symbol where both exist: identical", int((b2.pgd_symbol == b2.refseq_symbol).sum()), "of", len(b2))
b3 = t[t.best_symbol.ne("") & t.panaroo_symbol.ne("") & t.symbol_source.ne("Panaroo")]
P(
    "chosen reference symbol vs Panaroo name where both exist (case-insens., before any _variant suffix): agree",
    int(sum(a_.lower() == str(p_).split("_")[0].lower() for a_, p_ in zip(b3.best_symbol, b3.panaroo_symbol))),
    "of",
    len(b3),
)

# ---- Reference used, tiers and genes with hits in both references ----
P("\nreference used (union of", len(t), "genes):", t.ref_used.value_counts().to_dict())
P("tier:", t.tier.value_counts().to_dict())
P(
    "with a gene name:",
    int(t.gene_name.fillna("").ne("").sum()),
    "| PAO1 locus tags are PAxxxx; PA14 are PA14_xxxxx",
)
both = t[t.PAO1_accepted & t.PA14_accepted]
P(
    "genes with accepted hits in both references:",
    len(both),
    "| bitscore of PA14 hit higher than PAO1 hit (PAO1 still used):",
    int((both.PA14_bitscore > both.PAO1_bitscore).sum()),
)

# ============================================================================
# Per-Clade Tables, Cluster Consistency and Name Cross-Check
# ============================================================================

for c in "AB":
    na = pd.read_csv(DATA_ROOT / f"Final_Genes/Clade{c}/shap_genes_annotated.csv")
    keep = [x for x in ("gene", "aa_cluster", "gene_name_cluster_inferred", "Annotation", "Annotation_Inferred") if x in na.columns]
    g = na[keep].drop_duplicates("gene").merge(t.drop(columns=["in_A", "in_B"]), on="gene", how="left")

    # Sanity check: the clade tables hold the expected number of genes and every gene received a ref_used value.
    assert len(g) == (674 if c == "A" else 1029) and g.ref_used.notna().all()
    (H / f"Clade{c}").mkdir(parents=True, exist_ok=True)
    g.to_csv(H / f"Clade{c}" / "gene_names.csv", index=False)
    P(f"\n===== Clade {c}: {len(g)} genes; reference used {g.ref_used.value_counts().to_dict()}; tier {g.tier.value_counts().to_dict()}")

    # ---- Cluster consistency ----
    # For each CD-HIT (amino-acid) cluster with >= 2 listed genes, do all matched genes map to one reference locus?
    cl = g.dropna(subset=["aa_cluster"])
    rows = []
    for k, d in cl.groupby("aa_cluster"):
        if len(d) < 2:
            continue
        loci = d.locus_tag.dropna()
        u = sorted(set(loci))
        st = (
            "all_unmatched" if len(loci) == 0
            else "same_locus" if len(u) == 1 and len(loci) == len(d)
            else "same_locus_some_unmatched" if len(u) == 1
            else "different_loci"
        )
        rows.append({"aa_cluster": k, "n_genes": len(d), "n_matched": len(loci), "status": st, "loci": ";".join(u), "genes": ";".join(d.gene)})
    cc = pd.DataFrame(rows)
    cc.to_csv(R / f"cluster_consistency_{c}.csv", index=False)
    P(
        f"clusters with >= 2 listed genes: {len(cc)}; "
        f"status: {cc.status.value_counts().to_dict() if len(cc) else {}}; "
        f"genes in such clusters: {int(cc.n_genes.sum()) if len(cc) else 0}"
    )

    # ---- Name check ----
    # Compare the name inferred from the gene's cluster with the symbol chosen here.
    nm = g[g.gene_name_cluster_inferred.notna() & g.best_symbol.fillna("").ne("")].copy()
    nm["names_agree"] = nm.gene_name_cluster_inferred.str.lower() == nm.best_symbol.str.lower()
    nm[["gene", "aa_cluster", "gene_name_cluster_inferred", "best_symbol", "symbol_source", "locus_tag", "ref_used", "tier", "names_agree"]].to_csv(
        R / f"name_check_{c}.csv", index=False
    )
    P(f"genes with both a cluster-inferred name and a chosen symbol: {len(nm)}; names agree (case-insensitive): {int(nm.names_agree.sum())}")

# ============================================================================
# Write the Summary
# ============================================================================

P("\nCutoffs:", dict(EVALUE_MAX=EVALUE_MAX, QCOV_MIN=QCOV_MIN, STRONG_PID=STRONG_PID, STRONG_QCOV=STRONG_QCOV))
(R / "assignment_summary.txt").write_text("\n".join(out) + "\n")
