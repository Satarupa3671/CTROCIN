#!/bin/bash
#SBATCH --job-name=ctrocin
#SBATCH --output=ctrocin_%A_%a.log
#SBATCH --error=ctrocin_%A_%a.err
#SBATCH --array=1-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem-per-cpu=3gb
#SBATCH --time=04:00:00

# Submit from the repository root:  sbatch run_slurm.sh
# Array task 1: main simulation (300 replications per cell);
# array task 2: measurement-allocation experiment;
# array task 3: county analysis (TUNING=1 sbatch run_slurm.sh also runs the tuning scripts).
# Each worker uses one numerical-library thread. Add the account and partition options
# required by your site. PYTHON_MODULE and R_MODULE select other environment modules.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the repository root}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1 R_NUM_THREADS=1
echo "Start $(date) on $(hostname), ${SLURM_CPUS_PER_TASK} cores, array task ${SLURM_ARRAY_TASK_ID}"
case "${SLURM_ARRAY_TASK_ID:?Missing array task ID}" in
  1|2)
    if type module >/dev/null 2>&1; then module load "${PYTHON_MODULE:-python}"; fi
    export SIM_CORES="${SIM_CORES:-${SLURM_CPUS_PER_TASK}}"
    python3 run_simulations.py full "${SLURM_ARRAY_TASK_ID}"
    ;;
  3)
    if type module >/dev/null 2>&1; then module load "${R_MODULE:-R}"; fi
    bash run_county_analysis.sh full
    ;;
  *) echo "Unknown array task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1 ;;
esac
echo "End $(date)"
