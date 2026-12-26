#!/bin/bash
# County analysis of the paper: CDC age-at-death distributions and long-term PM2.5.
#
# Usage, from any directory:
#   bash run_county_analysis.sh smoke|full            # checks, estimation, HulC, figures, tables
#   bash run_county_analysis.sh smoke|full figures    # figures, tables and numbers only, from
#                                                     # existing results/<mode>/county/*.rds
#   TUNING=1 bash run_county_analysis.sh full         # also the tuning diagnostics
#
# COUNTY_CORES sets the number of R worker processes (default: the Slurm allocation,
# otherwise 4). Every random draw is seeded per fit, so results do not depend on it.
# The data files must be in data/ with the checksums in data/SHA256SUMS.
# Outputs go to results/<mode>/county/.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
MODE="${1:-}"
STEP="${2:-all}"
if [[ "$MODE" != "smoke" && "$MODE" != "full" ]] || [[ "$STEP" != "all" && "$STEP" != "figures" ]]; then
  echo "Usage: bash run_county_analysis.sh smoke|full [figures]" >&2
  exit 1
fi
command -v Rscript >/dev/null || { echo "Rscript is not on PATH" >&2; exit 1; }

# One numerical thread per R worker; the R scripts read the worker count from
# SLURM_CPUS_PER_TASK, which is set here when the script runs outside Slurm.
export SLURM_CPUS_PER_TASK="${COUNTY_CORES:-${SLURM_CPUS_PER_TASK:-4}}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1 R_NUM_THREADS=1

# The five data files must be present and unchanged. A fresh CDC WONDER export differs
# from the archived file in its query-date note; SKIP_DATA_CHECKSUM=1 skips this check.
if [[ "${SKIP_DATA_CHECKSUM:-0}" != "1" ]]; then
  if command -v sha256sum >/dev/null; then SHA="sha256sum"; else SHA="shasum -a 256"; fi
  ( cd data && $SHA -c SHA256SUMS ) || {
    echo "Data files are missing or differ from data/SHA256SUMS; see data/README.md." >&2; exit 1; }
fi

start=$(date +%s)
echo "County analysis: mode=${MODE}, step=${STEP}, workers=${SLURM_CPUS_PER_TASK}, start $(date)"
Rscript --vanilla R/00_check_packages.R
if [[ "$STEP" == "all" ]]; then
  Rscript --vanilla tests/test_reconstruction.R
  Rscript --vanilla R/04_run.R "$MODE"           # 29 estimation tasks, then HulC for 5 main tasks
fi
Rscript --vanilla R/05_figures.R "$MODE"         # working figures, summary_contrasts.csv
Rscript --vanilla R/06_paper_figures.R "$MODE"   # manuscript figures, numbers_for_text.txt
Rscript --vanilla R/15_envelope_figures.R "$MODE"
Rscript --vanilla R/07_tables.R "$MODE"          # LaTeX rows of the supplementary tables
Rscript --vanilla R/16_data_summaries.R "$MODE"  # sample, deaths, exposure, cutoffs, reconstruction
if [[ "${TUNING:-0}" == "1" ]]; then
  Rscript --vanilla R/08_tuning.R "$MODE"
  Rscript --vanilla R/09_bandwidth_cv.R "$MODE"
  Rscript --vanilla R/10_cap_check.R "$MODE"
  Rscript --vanilla R/12_spread_search.R "$MODE"
  Rscript --vanilla R/14_density_calibration.R "$MODE"
  Rscript --vanilla R/13_compare_settings.R "$MODE"
  Rscript --vanilla R/11_tuning_report.R "$MODE"
fi
echo "Finished county analysis (${MODE}) in $(( $(date +%s) - start )) s. Results: results/${MODE}/county"
