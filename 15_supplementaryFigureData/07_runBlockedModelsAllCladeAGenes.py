#!/usr/bin/env python3
# ============================================================================
# Run all genomovar-blocked models of Clade B with the Clade A final genes
# ============================================================================
# One process per model; each model is trained by 06_runBlockedModelOneCladeAGenes.py.
#
# Total threads = P x T. A model is done when <out-root>/<round>/holdout_stats_<genomovar>.csv exists; finished models
# are skipped on restart; a failed model is retried once.
# Default out-root: 00_data/Blocked_Models/CladeB_with_CladeA_genes.
# Logs: <out-root>/<round>/logs/<genomovar>.log
# Progress: 00_data/Blocked_Cross_Results/CladeB_with_CladeA_genes/run_progress.log.
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Usage (from the repository root):
#   python 15_supplementaryFigureData/07_runBlockedModelsAllCladeAGenes.py --processes P --threads T [--rounds round6] [--limit N] [--out-root DIR]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import argparse
import os
import subprocess
import sys
import time
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, "05_blockedXGboostModels/cladeB_drivers")
import clade_b_common as C

# ============================================================================
# Arguments and Job List
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"

ap = argparse.ArgumentParser()
ap.add_argument("--processes", type=int, required=True)
ap.add_argument("--threads", type=int, required=True)
ap.add_argument("--rounds", default="")
ap.add_argument("--limit", type=int, default=0)
ap.add_argument("--out-root", default=str(DATA_ROOT / "Blocked_Models" / "CladeB_with_CladeA_genes"))
a = ap.parse_args()

rounds = a.rounds.split(",") if a.rounds else C.ROUND_NAMES
out_root = Path(a.out_root)

# Models without a finished result file
jobs = []
for r in rounds:
    for g in C.round_genomovars(r):
        if not (out_root / r / f"holdout_stats_{g}.csv").exists():
            jobs.append((r, g))
if a.limit:
    jobs = jobs[:a.limit]

res_dir = DATA_ROOT / "Blocked_Cross_Results" / "CladeB_with_CladeA_genes"
res_dir.mkdir(parents=True, exist_ok=True)

print(f"{len(jobs)} models to run, {a.processes} processes x {a.threads} threads", flush=True)
done = [0]
lock = threading.Lock()
t0 = time.time()
prog = open(res_dir / "run_progress.log", "a")

# ============================================================================
# Run the Models
# ============================================================================

# Run one model in a subprocess (two attempts), write its log and record progress
def run(job):
    r, g = job
    (out_root / r / "logs").mkdir(parents=True, exist_ok=True)
    log = out_root / r / "logs" / f"{g}.log"

    for attempt in (1, 2):
        s = time.time()
        with open(log, "a") as fh:
            rc = subprocess.run(
                [sys.executable, "-W", "ignore", str(Path(__file__).resolve().parent / "06_runBlockedModelOneCladeAGenes.py"),
                 r, g, str(a.threads), str(out_root)],
                stdout=fh,
                stderr=subprocess.STDOUT,
            ).returncode
        ok = (out_root / r / f"holdout_stats_{g}.csv").exists()

        with lock:
            done[0] += ok
            msg = (
                f"{time.strftime('%H:%M:%S')} {r} {g} attempt {attempt} rc {rc} ok {ok} {time.time()-s:.0f}s | "
                f"done {done[0]}/{len(jobs)} | elapsed {time.time()-t0:.0f}s"
            )
            print(msg, flush=True)
            prog.write(msg + "\n")
            prog.flush()

        if ok:
            return


with ThreadPoolExecutor(a.processes) as ex:
    list(ex.map(run, jobs))

print("all done", done[0], "of", len(jobs), flush=True)
