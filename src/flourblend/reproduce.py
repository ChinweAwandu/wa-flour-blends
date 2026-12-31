"""Rebuild every table and figure in this repository with one command.

Run:  python -m flourblend.reproduce            (about 25 minutes on two cores)
      python -m flourblend.reproduce --quick    (Monte Carlo with 20 draws, a few minutes)

Each stage runs as its own process, in order, exactly as documented in the README,
and the run stops at the first stage that fails. The raw files are checked against
the checksums in data/raw/SOURCES.json first, so a rebuild either uses the same
bytes as the published results or stops and says which source changed.
"""
import argparse
import subprocess
import sys
import time

from .config import PROCESSED, ROOT

STAGES = [
    ("download and verify sources", "flourblend.download", []),
    ("Stage 1: data pipeline", "flourblend.pipeline", []),
    ("Stage 2: exploration", "flourblend.explore", []),
    ("Stage 3: nutrition science layer", "flourblend.nutrition", []),
    ("Stage 4: optimisation", "flourblend.optimise", []),
    ("Stage 5: validation against the dissertation", "flourblend.dissertation", []),
    ("Stage 6: uncertainty", "flourblend.uncertainty", []),
]

FIGURES = [
    "stage2_nutrients_by_group.png", "stage2_pca.png", "stage2_clusters.png",
    "stage3_food_profiles.png", "stage3_blend_amino_acid_score.png",
    "stage4_pareto_front.png", "stage4_weight_map.png",
    "stage5_validation.png",
    "stage6_constraint_sensitivity.png", "stage6_monte_carlo.png",
]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="20 Monte Carlo draws per scenario instead of 500")
    parser.add_argument("--from-stage", type=int, default=0,
                        help="skip the steps before this one (0 = download, 1 = Stage 1, ...)")
    args = parser.parse_args(argv)
    start = time.time()
    for k, (label, module, extra) in enumerate(STAGES):
        if k < args.from_stage:
            continue
        if module == "flourblend.uncertainty" and args.quick:
            extra = ["--draws", "20"]
        print(f"\n=== {label} ({module}) ===", flush=True)
        t = time.time()
        result = subprocess.run([sys.executable, "-m", module, *extra], cwd=ROOT)
        if result.returncode != 0:
            print(f"\n{label} failed (exit {result.returncode}). Stopping.", file=sys.stderr)
            return result.returncode
        print(f"--- {label}: {time.time() - t:.0f} s", flush=True)
    figure_dir = ROOT / "reports" / "figures"
    missing = [f for f in FIGURES if not (figure_dir / f).exists() or (figure_dir / f).stat().st_mtime < start]
    if missing:
        print("Figures not rebuilt by this run: " + ", ".join(missing), file=sys.stderr)
        return 1
    print(f"\nRebuilt {len(FIGURES)} figures in reports/figures/ and the tables in {PROCESSED.relative_to(ROOT)}/ "
          f"in {time.time() - start:.0f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
