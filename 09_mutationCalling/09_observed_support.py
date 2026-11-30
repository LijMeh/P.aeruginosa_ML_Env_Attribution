#!/usr/bin/env python3
# ============================================================================
# Observed support for the SHAP calls: observed mutation rates per gene unit and environment
# ============================================================================
# For every gene unit with calls, computes the observed loss-of-function rate, any-mutation rate and mutation count per
# environment, compared with the gene's SHAP importance and direction in that environment.
#
# Reads the per-genome call tables of the external calling pipeline (initial panel run and all batches, plus the
# commonest-allele re-calls listed in Mutation_Calling/recalled_units.csv), the nine-class environment labels, and the
# SHAP tables of the final gene sets. The start-residue correction of 05_rejoin_and_compare.py is applied.
#
# Definitions:
#   LoF                  = Mut_Status 'No function' (premature stop, frameshift, full or potential deletion, insertion
#                          or disruption)
#   any mutation         = status other than Functional (contig splits count as alternative function)
#   mutation count       = number of amino-acid changes (comma-separated entries of the mutation string, WT = 0) among
#                          genomes with a sequence-level call (genomes with deletion, insertion/disruption, contig split
#                          or no call are not counted)
#   sequence-level LoF   = 'No function' with type Frameshift, Premature stop or Insertion or disruption
#
# Concordance: for a gene and environment above the importance threshold (T = 0.001), the SHAP direction 'absence
# expected' (negative net predictive value) is concordant with a loss-of-function rate in that environment ABOVE the
# rate in all other genomes of the clade, 'presence expected' with a rate BELOW. Concordant shares are compared with a
# permutation null (environments shuffled among the genomes of the clade, NPERM = 500) and a genomovar cluster
# bootstrap.
# A unit is flagged as an artefact (artefact_flag) when more than 60% of all genomes are 'No function' (nearly every
# genome in every environment, for example oprD: pipeline artefact or gene absence).
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/...):
#   Mutation_Calling/calling_output/initial_panel/results/final_outputs/<unit>/<unit>_funct_no_funct_alt.csv
#   Mutation_Calling/calling_output/batch*/results/final_outputs/...
#                  (written by the external calling pipeline)
#   Mutation_Calling/recalled_units.csv                 optional; columns unit, path
#   Mutation_Calling/references/gene_refs/, Mutation_Calling/calling_output/initial_panel/gene_refs/
#   Model_Input/Clade{A,B}/testTrainMetadata.csv
#   Reference_Genes/results/gene_names_union.csv
#   Final_Genes/Clade{A,B}/shap_genes_annotated.csv     columns gene, Env, mean_abs_shap, Net_Predictive_Value
# Outputs (under 00_data/Mutation_Calling/):
#   observed_by_gene_environment_Clade{A,B}.csv, concordance_summary.csv
#   support_overview_figures/
#                  overview heat maps (SHAP importance, SHAP direction, observed rates and counts for the top 70 units
#                  per clade) and concordance by importance
# The concordance figures of the supplement are drawn from these tables by a separate plotting script that is not part
# of this repository.
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Requires: pandas, numpy, matplotlib; imports final_classifier_compare (NICHE_MAP) from
#   06_processModelOutputs/finalClassifier/.
# Run from the repository root:
#   python 09_mutationCalling/09_observed_support.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import sys
import numpy as np
import pandas as pd
from pathlib import Path

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ============================================================================
# Paths and Settings
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
REFS = f"{MC}/references"
PROJ = f"{MC}/calling_output"
RUN1 = f"{PROJ}/initial_panel"
FIGDIR = f"{MC}/support_overview_figures"

# The nine environment (niche) classes; T = minimum SHAP importance for a gene-environment pair to be tested for concordance;
# NPERM = number of permutations of the environment labels for the null distribution.
ENVS = ["Aquatic", "Hospital", "Adult CF", "Pediatric CF", "Bronchiectasis", "Blood", "Urinary", "Fecal", "Wound"]
T = 0.001
NPERM = 500

# ============================================================================
# Genome Metadata
# ============================================================================
# One row per genome, with its clade, genomovar cluster and nine-class environment (Niche9).
meta = pd.concat(
    [
        pd.read_csv(DATA_ROOT / "Model_Input" / "CladeA" / "testTrainMetadata.csv"),
        pd.read_csv(DATA_ROOT / "Model_Input" / "CladeB" / "testTrainMetadata.csv"),
    ]
)

# genome names in the call tables use "_" instead of "."
meta["Genome"] = meta.Genome.str.replace(".", "_", regex=False)
meta["Niche9"] = meta.Niche.map(fc.NICHE_MAP)
meta = meta[meta.Niche9.notna()].set_index("Genome")

# ============================================================================
# Locate the Call Table of Every Unit
# ============================================================================
# A unit = a PAO1 locus or a Panaroo-native gene.
# Call tables come from the initial panel run; units not in it are taken from the later batch runs.
paths = {}
for u in os.listdir(f"{RUN1}/results/final_outputs"):
    paths[u] = f"{RUN1}/results/final_outputs/{u}/{u}_funct_no_funct_alt.csv"
for b in sorted(d for d in os.listdir(PROJ) if d.startswith("batch") and os.path.isdir(f"{PROJ}/{d}/results/final_outputs")):
    for u in os.listdir(f"{PROJ}/{b}/results/final_outputs"):
        p = f"{PROJ}/{b}/results/final_outputs/{u}/{u}_funct_no_funct_alt.csv"
        if u not in paths and os.path.exists(p):
            paths[u] = p

# Commonest-allele re-call: recalled_units.csv (unit, path) lists the merged call tables of the re-called units
if os.path.exists(MC / "recalled_units.csv"):
    paths.update(dict(pd.read_csv(MC / "recalled_units.csv")[["unit", "path"]].values))

# ============================================================================
# Start-residue Correction
# ============================================================================
# Alternative start codons (GTG, TTG, CTG, ATT, ATC, ATA) are translated as the residue shown here, but the
# reference protein starts with M; the resulting "M1x" change is not a real amino-acid change (see 05_rejoin_and_compare.py).
ALT = {"GTG": "V", "TTG": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I"}


def ref_start(u):
    """First three bases (start codon) of the reference nucleotide sequence used for unit u, or None if no reference file is found."""
    for d in (
        f"{REFS}/gene_refs/Accessory_nucleotide",
        f"{REFS}/gene_refs/PAO1_nucleotide",
        f"{RUN1}/gene_refs/Accessory_nucleotide",
        f"{RUN1}/gene_refs/PAO1_nucleotide",
    ):
        f = f"{d}/{u}_nucl.fna"
        if os.path.exists(f):
            return "".join(l.strip() for l in open(f) if not l.startswith(">"))[:3].upper()


# ============================================================================
# Per-unit Call Parsing
# ============================================================================
def load(u):
    """Read the call table of unit u (rows aligned to meta.index) and return five arrays with one entry per genome:
    loss-of-function (No function), any mutation (status other than Functional), mutation count (NaN when the genome has no
    sequence-level call), has-a-call, and sequence-level loss of function."""
    d = pd.read_csv(paths[u])
    d = d[d.Genome.isin(meta.index)].drop_duplicates("Genome").set_index("Genome").reindex(meta.index)
    m = d.Mutation.astype(object)
    st = d.Mut_Status.astype(object)
    ty = d.Mut_Type.astype(object)

    # tok = the spurious start-residue change (e.g. "M1V") that is removed from the mutation lists below.
    tok = f"M1{ALT[ref_start(u)]}" if ref_start(u) in ALT else None

    # toks: list of mutation entries per genome (the mutation string split at commas); None when there is no call.
    toks = [[x.strip() for x in str(v).split(",")] if isinstance(v, str) else None for v in m]
    if tok:
        new = []
        for t, s in zip(toks, st):
            if t is not None and tok in t:
                t = [x for x in t if x != tok]
                if not t:
                    t = ["WT"]
            new.append(t)
        toks = new

    # A genome whose only change was the start-residue change is wild type: its "Alternative function" status becomes "Functional".
    status = np.array(
        [("Functional" if (t == ["WT"] and isinstance(s, str) and s == "Alternative function") else s) for t, s in zip(toks, st)],
        dtype=object,
    )

    # A contig split (gene broken across contigs) is not a sequence call; it is counted as alternative function.
    split = np.array([t == ["Contig split"] for t in toks])
    status[split] = "Alternative function"

    # seqlevel: genomes with a sequence-level call, i.e. not a deletion, insertion/disruption or contig split, and with a call at all.
    seqlevel = np.array(
        [
            (t is not None)
            and (not split[i])
            and not any(x.startswith(("Full Deletion", "Potential Deletion", "Insertion or disruption")) for x in t)
            for i, t in enumerate(toks)
        ]
    )

    # Mutation count: 0 for wild type, number of listed amino-acid changes for sequence-level calls, NaN otherwise.
    count = np.array([0 if (t == ["WT"]) else len(t) if seqlevel[i] else np.nan for i, t in enumerate(toks)], dtype=float)
    lofseq = np.array(
        [
            (isinstance(s, str) and s == "No function") and (isinstance(t, str) and t in ("Frameshift", "Premature stop", "Insertion or disruption"))
            for s, t in zip(status, ty)
        ]
    )
    return (
        (status == "No function"),
        np.array([isinstance(s, str) and s != "Functional" for s in status]),
        count,
        np.array([isinstance(s, str) for s in status]),
        lofseq,
    )


# ============================================================================
# Map Genes to Units
# ============================================================================
# unit = the PAO1 locus tag when the gene was assigned to PAO1 (08_referenceGeneNames), otherwise the Panaroo gene id.
names = pd.read_csv(DATA_ROOT / "Reference_Genes" / "results" / "gene_names_union.csv").set_index("gene")
names["unit"] = np.where((names.ref_used == "PAO1") & names.locus_tag.notna(), names.locus_tag, names.index)
rng = np.random.default_rng(0)
out_all = []
summ = []

# ============================================================================
# Per Clade: Observed Rates per Unit and Environment, then the Concordance Test
# ============================================================================
for c in "AB":
    na = pd.read_csv(DATA_ROOT / "Final_Genes" / f"Clade{c}" / "shap_genes_annotated.csv")
    na["unit"] = na.gene.map(names.unit)
    clade_g = meta.index[meta.Clade == f"Clade{c}"]

    # positions of this clade's genomes in meta
    idx = np.where(meta.Clade.values == f"Clade{c}")[0]

    # environment label of each genome of the clade
    env = meta.Niche9.values[idx]

    # ---- Units of this clade ----
    # Units ordered by global importance (mean over environments of mean |SHAP|); only units with call results are analysed.
    glob = na.groupby("unit").mean_abs_shap.mean().sort_values(ascending=False)
    units = [u for u in glob.index if u in paths]
    print(f"Clade {c}: units in the list {len(glob)}, with results {len(units)}")

    # ---- Genome-level call matrices ----
    # Matrices with one row per unit and one column per genome of the clade:
    # L loss of function, A any mutation, C mutation count (NaN = no sequence-level call), S has a call, LS sequence-level loss of function.
    L = np.zeros((len(units), len(idx)), bool)
    A = np.zeros_like(L)
    C = np.full((len(units), len(idx)), np.nan)
    S = np.zeros_like(L)
    LS = np.zeros_like(L)
    for i, u in enumerate(units):
        lof, anyv, cnt, has, lofseq = load(u)
        L[i], A[i], C[i], S[i], LS[i] = lof[idx], anyv[idx], cnt[idx], has[idx], lofseq[idx]

    # ---- Observed rates per unit and environment ----
    rows = []

    # Per unit and environment keep the SHAP row with the largest importance (a unit may map from several genes).
    best = na.sort_values("mean_abs_shap", ascending=False).drop_duplicates(["unit", "Env"]).set_index(["unit", "Env"])
    lab = names.loc[na.sort_values("mean_abs_shap", ascending=False).drop_duplicates("unit").set_index("unit").gene, "short_label"]
    lab.index = na.sort_values("mean_abs_shap", ascending=False).drop_duplicates("unit").unit.values
    for i, u in enumerate(units):
        for e in ENVS:
            # genomes of this environment
            m = env == e

            # all other genomes of the clade (the comparison group, "_rest")
            r = ~m
            if m.sum() == 0:
                continue
            cm = C[i][m]
            cr = C[i][r]
            row = dict(
                clade=c,
                unit=u,
                label=lab.get(u, u),
                env=e,
                n=int(m.sum()),
                lof_rate=L[i][m].mean(),
                lof_rate_rest=L[i][r].mean(),
                lofseq_rate=LS[i][m].mean(),
                lofseq_rate_rest=LS[i][r].mean(),
                any_rate=A[i][m].mean(),
                any_rate_rest=A[i][r].mean(),
                mut_count_mean=np.nanmean(cm) if np.isfinite(cm).any() else np.nan,
                mut_count_rest=np.nanmean(cr) if np.isfinite(cr).any() else np.nan,
                n_called=int(np.isfinite(cm).sum()),
            )

            # SHAP importance and direction (npv = net predictive value; negative = absence expected, positive = presence expected).
            b = best.loc[(u, e)] if (u, e) in best.index else None
            row.update(
                shap_importance=b.mean_abs_shap if b is not None else np.nan,
                npv=b.Net_Predictive_Value if b is not None else np.nan,
                global_importance=glob[u],
            )
            rows.append(row)
    d = pd.DataFrame(rows)
    d["overall_lof"] = d.unit.map(dict(zip(units, L.mean(1))))
    d["unit_type"] = d.unit.map(lambda u: "PAO1 gene" if str(u).startswith("PA") and "_" not in str(u) else "Panaroo-native (no PAO1 match)")

    # nearly every genome 'No function' in every environment (for example oprD): pipeline artefact or gene absence
    d["artefact_flag"] = d.overall_lof > 0.6
    gv = meta.Genomovar_Cluster.values[idx]

    # ---- Differences between the environment and the rest, and concordance with the SHAP direction ----
    # d_*: rate in the environment minus rate in all other genomes of the clade (positive = more frequent in the environment).
    d["d_lof"] = d.lof_rate - d.lof_rate_rest
    d["d_lofseq"] = d.lofseq_rate - d.lofseq_rate_rest
    d["d_any"] = d.any_rate - d.any_rate_rest
    d["d_count"] = d.mut_count_mean - d.mut_count_rest

    # Eligible = important enough (>= T), with a SHAP direction, and a non-zero observed difference.
    # Concordant = absence expected (npv < 0) with a higher loss-of-function rate, or presence expected (npv > 0) with a lower rate.
    d["eligible"] = (d.shap_importance >= T) & (d.npv != 0) & d.npv.notna() & (d.d_lof != 0)
    d["concordant"] = np.where(d.eligible, ((d.npv < 0) & (d.d_lof > 0)) | ((d.npv > 0) & (d.d_lof < 0)), np.nan)

    # Same test using sequence-level loss of function only.
    d["eligible_seq"] = (d.shap_importance >= T) & (d.npv != 0) & d.npv.notna() & (d.d_lofseq != 0)
    d["concordant_seq"] = np.where(d.eligible_seq, ((d.npv < 0) & (d.d_lofseq > 0)) | ((d.npv > 0) & (d.d_lofseq < 0)), np.nan)
    d.to_csv(f"{MC}/observed_by_gene_environment_Clade{c}.csv", index=False)
    out_all.append(d)

    # ---- Permutation null: shuffle environments among the genomes of the clade ----
    el = d[d.eligible]
    ui = {u: i for i, u in enumerate(units)}
    ei = {e: k for k, e in enumerate(ENVS)}

    def conc(labels, M=None, sub=None):
        """Share of eligible (unit, environment) pairs in sub that are concordant when genomes carry the environment labels `labels`.
        M is the genome-level call matrix (default L). A pair counts as concordant when the sign of the rate difference is opposite to the sign of npv."""
        M = L if M is None else M
        sub = el if sub is None else sub
        oh = np.zeros((len(idx), 9))

        # one-hot genome x environment
        oh[np.arange(len(idx)), [ei[x] for x in labels]] = 1

        # per unit and environment: number of genomes with the call
        sums = M.astype(float) @ oh
        n = oh.sum(0)
        tot = M.sum(1)[:, None]

        # rate in environment minus rate in the rest
        dd = sums / np.maximum(n, 1) - (tot - sums) / np.maximum(len(idx) - n, 1)
        v = np.array([dd[ui[u], ei[e]] for u, e in zip(sub.unit, sub.env)])
        sg = np.sign(sub.npv.values)
        ok = v != 0
        return float(np.mean((v[ok] * sg[ok]) < 0)) if ok.any() else np.nan

    obs = float(el.concordant.mean())
    null = np.array([conc(rng.permutation(env)) for _ in range(NPERM)])

    # ---- Cluster bootstrap ----
    # Resample whole genomovars (a clone counts once) and recompute the concordant share of the fixed eligible pairs.
    ugv = np.unique(gv)
    gidx = {g: np.where(gv == g)[0] for g in ugv}

    def conc_boot(sub, M=None):
        """One bootstrap replicate of the concordant share: genomovars are drawn with replacement and all their genomes are kept."""
        M = L if M is None else M
        ids = np.concatenate([gidx[g] for g in rng.choice(ugv, len(ugv), replace=True)])
        oh = np.zeros((len(ids), 9))
        oh[np.arange(len(ids)), [ei[x] for x in env[ids]]] = 1
        sums = M[:, ids].astype(float) @ oh
        n = oh.sum(0)
        tot = M[:, ids].sum(1)[:, None]
        dd = sums / np.maximum(n, 1) - (tot - sums) / np.maximum(len(ids) - n, 1)
        v = np.array([dd[ui[u], ei[e]] for u, e in zip(sub.unit, sub.env)])
        sg = np.sign(sub.npv.values)
        ok = v != 0
        return float(np.mean((v[ok] * sg[ok]) < 0)) if ok.any() else np.nan

    def block(label, sub, measure="loss of function (incl. deletions)", M=None, col="concordant"):
        """Summary row for one subset: observed concordant share, 95% genomovar-bootstrap interval (300 replicates)
        and the mean / 95th percentile of the permutation null (200 permutations)."""
        b = np.array([conc_boot(sub, M) for _ in range(300)])
        b = b[np.isfinite(b)]
        nl = np.array([conc(rng.permutation(env), M, sub) for _ in range(200)])
        nl = nl[np.isfinite(nl)]
        obs_ = sub[col].mean()
        return dict(
            clade=c,
            measure=measure,
            subset=label,
            genomovars=len(ugv),
            genomes=len(idx),
            gene_units=sub.unit.nunique(),
            gene_env_pairs=len(sub),
            concordant_share=obs_,
            genomovar_bootstrap_low=np.quantile(b, .025),
            genomovar_bootstrap_high=np.quantile(b, .975),
            null_mean=nl.mean(),
            null_95th=np.quantile(nl, .95),
        )

    # ---- Concordance summary rows ----
    # Subsets of eligible pairs, from all units to PAO1 genes without artefacts and with importance >= 0.01.
    subsets = {
        "all genes with results": el,
        "excluding artefact genes (overall loss of function > 60%)": el[~el.artefact_flag],
        "PAO1 genes only, artefact genes excluded": el[(~el.artefact_flag) & (el.unit_type == "PAO1 gene")],
        "PAO1 genes only, artefact excluded, importance >= 0.01": el[(~el.artefact_flag) & (el.unit_type == "PAO1 gene") & (el.shap_importance >= 0.01)],
    }
    for lab_, sub_ in subsets.items():
        summ.append(block(lab_, sub_))

    # Same subsets for the stricter sequence-level loss-of-function measure.
    els = d[d.eligible_seq]
    strict = {
        "all genes with results": els,
        "PAO1 genes only, artefact genes excluded": els[(~els.artefact_flag) & (els.unit_type == "PAO1 gene")],
        "PAO1 genes only, artefact excluded, importance >= 0.01": els[(~els.artefact_flag) & (els.unit_type == "PAO1 gene") & (els.shap_importance >= 0.01)],
    }
    for lab_, sub_ in strict.items():
        summ.append(block(lab_, sub_, "sequence-level loss of function only (frameshift, premature stop, insertion or disruption)", LS, "concordant_seq"))

    # Overall row: the permutation p-value is (1 + number of null shares >= observed) / (NPERM + 1).
    summ.append(
        dict(
            clade=c,
            genes=len(units),
            eligible_gene_env_pairs=len(el),
            concordant_share=obs,
            null_mean=null.mean(),
            null_95th=np.quantile(null, .95),
            permutation_p=(1 + (null >= obs).sum()) / (NPERM + 1),
        )
    )

    # Concordant share by importance bin (0.001-0.01 and >= 0.01).
    for lo, hi, nm in ((T, 0.01, "0.001-0.01"), (0.01, 9, ">= 0.01")):
        s = el[(el.shap_importance >= lo) & (el.shap_importance < hi)]
        summ.append(dict(clade=c, genes=s.unit.nunique(), eligible_gene_env_pairs=len(s), concordant_share=s.concordant.mean(), importance_bin=nm))

# ============================================================================
# Write the Concordance Summary
# ============================================================================
S_ = pd.DataFrame(summ)
S_.to_csv(f"{MC}/concordance_summary.csv", index=False)
pd.set_option("display.width", 250)
print(S_.round(3).to_string(index=False))

# ============================================================================
# Overview Figures
# ============================================================================
os.makedirs(FIGDIR, exist_ok=True)
D = pd.concat(out_all)


def heat(ax, M, labels, title, cmap, vmin=None, vmax=None):
    """Draw one heat map (rows = units, columns = the nine environments); y labels only on the first panel."""
    im = ax.imshow(M, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_xticks(range(9))
    ax.set_xticklabels(ENVS, rotation=60, ha="right", fontsize=7)
    ax.set_title(title, fontsize=9)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=5.5) if ax.get_subplotspec().is_first_col() else ax.set_yticklabels([])
    return im


# ---- Heat maps of SHAP calls and observed mutations, one figure per clade ----
for c in "AB":
    # The 70 units with the highest global importance; one row per unit in every panel.
    d = D[D.clade == c]
    top = list(d.drop_duplicates("unit").sort_values("global_importance", ascending=False).unit.head(70))
    labs = list(d.drop_duplicates("unit").set_index("unit").loc[top, "label"])
    fig, axs = plt.subplots(1, 5, figsize=(13, 0.2 * len(top) + 1.6), gridspec_kw=dict(wspace=0.08))

    def mat(col):
        return np.array([[d[(d.unit == u) & (d.env == e)][col].mean() for e in ENVS] for u in top])

    sh = mat("shap_importance")
    sg = mat("npv")
    im0 = heat(axs[0], np.log10(np.maximum(sh, 1e-5)), labs, "SHAP importance (log10 mean |SHAP|)", "Purples", -4, -0.5)

    # Direction panel: -1/+1 = sign of npv where importance >= T, 0 otherwise.
    im1 = heat(axs[1], np.sign(sg) * (sh >= T), labs, "SHAP direction (above threshold)\nred = absence expected, blue = presence expected", "RdBu", -1, 1)
    im2 = heat(axs[2], mat("lof_rate"), labs, "Observed loss-of-function rate", "Reds", 0, 0.6)
    im3 = heat(axs[3], mat("any_rate"), labs, "Observed any-mutation rate", "Oranges", 0, 1)
    im4 = heat(axs[4], mat("mut_count_mean"), labs, "Mean mutation count\n(amino-acid changes per genome)", "Greens", 0, 6)
    for im, ax in zip((im0, im2, im3, im4), (axs[0], axs[2], axs[3], axs[4])):
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, orientation="horizontal")
    fig.suptitle(f"Clade {c}: SHAP calls and observed mutations, the {len(top)} most important genes with results", fontsize=10)
    fig.savefig(f"{FIGDIR}/SHAP_vs_observed_mutations_Clade{c}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

# ---- Concordant share by SHAP importance bin, per clade ----
# The dashed line = 0.5, the share expected by chance.
fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
for k, c in enumerate("AB"):
    d = D[(D.clade == c) & D.eligible]
    bins = [0.001, 0.002, 0.005, 0.01, 0.03, 10]
    lab = ["0.001-0.002", "0.002-0.005", "0.005-0.01", "0.01-0.03", ">0.03"]
    g = d.groupby(pd.cut(d.shap_importance, bins, labels=lab), observed=False).concordant.agg(["mean", "size"])
    axs[k].bar(range(len(g)), g["mean"], color="#883268")
    axs[k].axhline(0.5, color="gray", ls="--", lw=1)
    axs[k].set_xticks(range(len(g)))
    axs[k].set_xticklabels([f"{i}\n(n={n})" for i, n in zip(g.index, g["size"])], fontsize=7)
    axs[k].set_ylim(0, 1)
    axs[k].set_ylabel("share concordant with the observed loss-of-function rate")
    axs[k].set_title(f"Clade {c}", fontsize=10)
    axs[k].set_xlabel("SHAP importance of the gene in the environment")
fig.suptitle("SHAP direction vs observed loss-of-function difference (dashed = chance)", fontsize=9)
fig.tight_layout()
fig.savefig(f"{FIGDIR}/concordance_by_importance.png", dpi=200)
plt.close(fig)
print("figures written")
