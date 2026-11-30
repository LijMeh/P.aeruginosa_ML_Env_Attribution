#!/usr/bin/env python3
# ============================================================================
# Clade A: merge the per-model results and check every model
# ============================================================================
# Merges the per-model results of each round into holdout_stats.csv (same format as trainBlocks.py writes) and checks
# every model.
# Checks per model: model file, hyperparameter file, sampler-seed file and SHAP files exist; the True Labels equal the
# withheld genomovar's Train_A genomes mapped to the round's classes (as a multiset); one prediction per genome; every
# predicted class is one of the round's classes; tuned depth in 3-20.
# The script exits with status 1 if any check fails or (without --allow-missing) any model is missing.
#
# Default out-root: 00_data/Blocked_Models/CladeA
# Default results folder: 00_data/Blocked_Cross_Results/CladeA
# Outputs: <out-root>/<round>/holdout_stats.csv, <results>/checks_report.md, <results>/checks_per_model.csv
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 05_blockedXGboostModels/cladeA_drivers/03_merge_and_checks.py [--out-root DIR] [--allow-missing] [--results DIR]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import argparse
import ast
import json
import sys
from collections import Counter
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import clade_a_common as C

# ============================================================================
# Set Paths and Load Inputs
# ============================================================================

# ---- Arguments and shared inputs ----
# C (clade_a_common) supplies the output/result folders, the round names, each round's niche -> class mapping
# (hypothesis), the genomovars withheld in a round, and the niches dropped in a round.
ap = argparse.ArgumentParser()
ap.add_argument("--out-root", default=str(C.OUT))
ap.add_argument("--allow-missing", action="store_true")
ap.add_argument("--results", default=str(C.RESULTS))
a = ap.parse_args()
root, res = Path(a.out_root), Path(a.results)
res.mkdir(parents=True, exist_ok=True)
labels = pd.read_parquet(C.W / "labels.parquet")    # Niche and genomovar Cluster of each training genome
rows, problems, summ = [], [], []    # per-model check rows, problem messages, per-round summary rows

# ============================================================================
# Merge and Check the Models
# ============================================================================

# ---- One round at a time: collect and merge the per-model result files ----
for r in C.ROUND_NAMES:
    hyp = C.hypothesis(r)
    classes = set(hyp.values())
    expected = C.round_genomovars(r)    # one model per withheld genomovar (block)
    found, parts = [], []
    for g in expected:
        f = root / r / f"holdout_stats_{g}.csv"
        if f.exists():
            parts.append(pd.read_csv(f, index_col=0))
            found.append(g)
    missing = sorted(set(expected) - set(found))
    if missing and not a.allow_missing:
        problems.append(f"{r}: {len(missing)} models missing, e.g. {missing[:3]}")
    if not parts:
        summ.append({"round": r, "expected": len(expected), "found": 0})
        continue
    m = pd.concat(parts)
    m.to_csv(root / r / "holdout_stats.csv")
    depth, bad = [], 0

    # ---- Per-model checks ----
    for g in found:
        t = m.loc[g + "_holdout"]
        tl = ast.literal_eval(t["True Labels"])
        pl = ast.literal_eval(t["Predicted Labels"])
        # Expected labels: genomes of the withheld genomovar (excluding niches dropped in this round),
        # mapped to the round's classes. Compared as a multiset, so genome order does not matter.
        sub = labels[(labels.Cluster == g) & ~labels.Niche.isin(C.drop_niches(r, labels))]
        exp = Counter(hyp[n] for n in sub.Niche)
        hp = json.loads((root / r / f"{g}_holdout_hparam.json").read_text())
        depth.append(hp["max_depth"])
        ok = {"model": (root / r / f"{g}_holdout.ubj").exists(),
              "seed_file": (root / r / f"{g}_tpe_seed.json").exists(),
              "shap_files": len(list((root / r).glob(f"shap_features_{g}_niche_*.csv"))) > 0,
              "labels_match": Counter(tl) == exp,
              "one_pred_per_genome": len(pl) == len(tl) == len(sub),
              "pred_in_classes": set(pl) <= classes,
              "depth_3_20": 3 <= hp["max_depth"] <= 20}    # accepted range of the tuned max_depth
        rows.append({"round": r, "genomovar": g, "genomes": len(sub), **ok,
                     **{k: hp[k] for k in ("learning_rate", "max_depth", "min_child_weight", "subsample", "colsample_bytree")}})
        if not all(ok.values()):
            problems.append(f"{r} {g}: failed checks {[k for k, v in ok.items() if not v]}")
    summ.append({"round": r, "expected": len(expected), "found": len(found), "unique_depths": len(set(depth)), "median_depth": float(pd.Series(depth).median())})

# ============================================================================
# Write Outputs
# ============================================================================

# ---- Write per-model table and report ----
pm = pd.DataFrame(rows)
pm.to_csv(res / "checks_per_model.csv", index=False)
s = pd.DataFrame(summ)
# Number of distinct hyperparameter combinations across all models.
hp_unique = int(pm[["learning_rate", "max_depth", "min_child_weight", "subsample", "colsample_bytree"]].drop_duplicates().shape[0]) if len(pm) else 0
rep = ["# Clade A blocked models: merge and checks", "", "```\n" + s.to_string(index=False) + "\n```", "",
       f"models checked: {len(pm)}; distinct hyperparameter sets (5 key parameters): {hp_unique}; problems: {len(problems)}"] + [f"- {p}" for p in problems[:50]]
(res / "checks_report.md").write_text("\n".join(rep) + "\n")
print("\n".join(rep[:3]))
print(s.to_string(index=False))
print(f"models checked {len(pm)} | distinct hyperparameter sets {hp_unique} | problems {len(problems)}")
[print(" -", p) for p in problems[:15]]
sys.exit(1 if problems else 0)
