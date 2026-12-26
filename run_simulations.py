#!/usr/bin/env python3
"""One entry point for the two simulation stages of the paper.

Usage (from any directory):
    python3 run_simulations.py smoke|full [1|2|all]

Stage 1  main simulation (python/ctrocin_simulation.py): 3 geometries x 2 outcome
         models x 3 treatment mechanisms x n in {300, 800} x 4 nuisance regimes.
         full: 300 replications per cell; smoke: 2 replications per cell.
Stage 2  measurement-allocation experiment (python/allocation_experiment.py),
         preceded by its independent checks (tests/test_allocation.py).
         The experiment takes a few seconds, so smoke and full both run the
         complete design.

Outputs go to results/<mode>/simulation/ and results/<mode>/allocation/ under
the repository root. Each stage runs in a separate Python process with one
numerical-library thread per worker. SIM_CORES sets the number of worker
processes for stage 1 (default: the Slurm allocation, otherwise at most 4).
No statistical code is changed by this script.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
EXPECTED_ROWS = {  # files and data rows that a complete stage must produce
    1: {"simulation_cf_summary.csv": 144, "simulation_estimator_summary.csv": 576,
        "simulation_overlap_diagnostics.csv": 72},
    2: {"record_allocation_replicates.csv": 900, "record_allocation_summary.csv": 12},
}


def workers_from_environment():
    """Worker processes: SIM_CORES if set, else SLURM_CPUS_PER_TASK, else min(4, CPUs)."""
    allocated = int(os.environ.get("SLURM_CPUS_PER_TASK", "0") or 0)
    default = allocated if allocated > 0 else min(4, os.cpu_count() or 1)
    workers = int(os.environ.get("SIM_CORES", default))
    if workers < 1:
        sys.exit("SIM_CORES must be a positive integer.")
    if allocated > 0 and workers > allocated:
        sys.exit("SIM_CORES exceeds the Slurm allocation.")
    return workers


def run(command, env):
    """Run one driver in its own process and stop on failure."""
    print("Running:", " ".join(str(c) for c in command), flush=True)
    status = subprocess.call([str(c) for c in command], cwd=ROOT, env=env)
    if status != 0:
        sys.exit(f"Driver failed with exit status {status}: {command[1]}")


def check_complete(stage, outdir):
    """Require every output file of a stage with its planned number of rows."""
    for name, rows in EXPECTED_ROWS[stage].items():
        path = outdir / name
        if not path.exists():
            sys.exit(f"Stage {stage} is incomplete: {path} is missing.")
        found = sum(1 for _ in path.open()) - 1
        if found != rows:
            sys.exit(f"Stage {stage} is incomplete: {path} has {found} rows, expected {rows}.")


def main():
    args = sys.argv[1:]
    if not args or len(args) > 2 or args[0] not in ("smoke", "full"):
        sys.exit("Usage: python3 run_simulations.py smoke|full [1|2|all]")
    mode = args[0]
    selection = args[1] if len(args) == 2 else "all"
    if selection not in ("1", "2", "all"):
        sys.exit("Choose stage 1, 2 or all.")
    stages = (1, 2) if selection == "all" else (int(selection),)
    env = dict(os.environ, **{name: "1" for name in THREAD_VARS})
    python = sys.executable
    for stage in stages:
        start = time.time()
        if stage == 1:
            outdir = ROOT / "results" / mode / "simulation"
            reps = 300 if mode == "full" else 2
            workers = workers_from_environment()
            print(f"Stage 1/2: main simulation; mode={mode}; replications={reps}; workers={workers}", flush=True)
            run([python, "python/ctrocin_simulation.py", "--reps", reps, "--workers", workers,
                 "--output-dir", outdir], env)
        else:
            outdir = ROOT / "results" / mode / "allocation"
            print(f"Stage 2/2: measurement allocation; mode={mode}", flush=True)
            run([python, "tests/test_allocation.py"], env)
            run([python, "python/allocation_experiment.py", "--output-dir", outdir], env)
        check_complete(stage, outdir)
        print(f"Finished stage {stage} in {time.time() - start:.1f} s. Results: {outdir}", flush=True)


if __name__ == "__main__":
    main()
