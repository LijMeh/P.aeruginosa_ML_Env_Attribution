#!/usr/bin/env python3
# ============================================================================
# Run PastML separately for each character (gene state), one process per character
# ============================================================================
# The description, settings, arguments, outputs and usage are kept in the module docstring below, because the
# argparse help text (--help) is built from it.
# Run from the repository root:
#   python 11_independentOrigins/reconstruction/run_pastml_parallel.py --tree tree.nwk --character-states states.csv --work-dir pastml_work --jobs 100
# ============================================================================

"""Run PastML separately for each character (gene state), one process per character.

PastML reconstructs the ancestral state of one or more discrete characters on a tree. Its optimisation step is CPU-bound Python, so extra threads inside one run
do not speed it up; running one single-thread PastML process per character, many at once, does. Each character gets its own working directory.
Settings: marginal posterior probabilities approximation (MPPA), F81 model, one thread per process (PastML 1.9.51; `pastml` must be on PATH).
Arguments:
  --tree              Newick tree
  --character-states  CSV with the tip identifiers in the first column and one column per character
  --gene-list         optional text file with the characters to reconstruct, one per line (default: every column of the character-state table)
  --work-dir          output folder; one sub-folder per character
  --jobs              number of concurrent processes (default 100)
Output per character: <work-dir>/<character>/named.tree_<tree file name> (the tree annotated with the reconstructed state of every node) and pastml_acr_states.csv.
The run stops with an error message if any character fails.
Usage (from the repository root):
  python 11_independentOrigins/reconstruction/run_pastml_parallel.py --tree tree.nwk --character-states states.csv --work-dir pastml_work --jobs 100"""

# ============================================================================
# Import Libraries
# ============================================================================

import argparse
import csv
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

# ============================================================================
# Run PastML on One Character
# ============================================================================

def run_one_character(character, tree, character_states, work_dir):
    """Run PastML on one character in its own working directory; return (character, success, seconds, error text)."""
    char_dir = Path(work_dir) / character
    char_dir.mkdir(parents=True, exist_ok=True)
    out_path = char_dir / "pastml_acr_states.csv"
    start = time.time()
    result = subprocess.run(
        ["pastml", "-t", str(tree), "-d", str(character_states), "-s", ",", "-i", "0",
         "-c", character, "--prediction_method", "MPPA", "-m", "F81",
         "-o", str(out_path), "--work_dir", str(char_dir), "--threads", "1"],
        capture_output=True, text=True,
    )
    elapsed = time.time() - start
    named_tree = char_dir / f"named.tree_{Path(tree).name}"   # PastML names its annotated tree after the input tree file
    ok = result.returncode == 0 and named_tree.exists()
    return character, ok, elapsed, result.stderr[-2000:] if not ok else None

# ============================================================================
# Main: Run All Characters Concurrently
# ============================================================================

def main():
    # ---- Arguments ----
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tree", required=True)
    p.add_argument("--character-states", required=True)
    p.add_argument("--gene-list")
    p.add_argument("--work-dir", required=True)
    p.add_argument("--jobs", "-j", type=int, default=100)
    args = p.parse_args()

    # ---- Characters to reconstruct ----
    if args.gene_list:
        characters = [l.strip() for l in Path(args.gene_list).read_text().splitlines() if l.strip()]
    else:
        with open(args.character_states) as fh:
            characters = next(csv.reader(fh))[1:]
    print(f"Running PastML on {len(characters)} characters, {args.jobs} concurrent processes (1 thread each)...")

    # ---- Run one process per character and report each result ----
    ok_count, fail_count = 0, 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_one_character, c, args.tree, args.character_states, args.work_dir) for c in characters]
        for i, future in enumerate(as_completed(futures), start=1):
            character, ok, elapsed, err = future.result()
            print(f"[{i}/{len(characters)}] {character}: {'ok' if ok else 'FAILED'} ({elapsed:.0f}s)")
            if ok:
                ok_count += 1
            else:
                fail_count += 1
                print(f"    stderr tail: {err}")

    # ---- Final summary ----
    print(f"\n{ok_count}/{len(characters)} characters completed successfully, {fail_count} failed.")
    if fail_count:
        raise SystemExit(f"{fail_count} character(s) failed; see the messages above before using the results.")


if __name__ == "__main__":
    main()
