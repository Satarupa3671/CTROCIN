# CTROCIN

Reproduction code for the simulation studies and the county data analysis in **Doubly robust estimation of causal effects for random-object outcomes with continuous treatments**. CTROCIN (continuous-treatment random-object causal inference) estimates the Fréchet exposure–response function, the map from each treatment level to the Fréchet mean of the potential outcome, with a cross-fitted doubly robust estimator in an exact Hilbert representation of the outcome metric. The simulations use distributions, positive-definite matrices and compositions; the application relates 2012 county age-at-death distributions to long-term PM2.5 exposure.

The repository contains the Python simulation code, the R code of the county analysis, one Slurm launcher, a table-reproduction script, this README and small smoke-run examples. It contains no data files and no county-level output: `data/README.md` describes how to obtain the five data files and gives their checksums. Full results, manuscript sources and generated publication files are also excluded. An earlier local-contrast experiment, which the paper does not report, is not included.

## Start here

Run commands from the repository root, where this README is located. There are four entry scripts:

```text
CTROCIN/
├── README.md
├── .gitignore
├── requirements.txt          # Python packages for the simulations
├── run_simulations.py        # Stage 1: main simulation; stage 2: measurement allocation
├── run_county_analysis.sh    # County analysis: checks, estimation, HulC, figures, tables
├── run_slurm.sh              # Submit the simulation, allocation and county jobs to Slurm
├── reproduce_tables.py       # Build the simulation tables from completed runs and check them
├── python/                   # Simulation modules
├── R/                        # County-analysis scripts, numbered in the order they run
├── tests/                    # Independent checks of the allocation and the reconstruction
├── data/                     # README.md and SHA256SUMS only; place the data files here
└── smoke_outputs/            # Small example CSVs and plots; no full results
```

For a first check:

```bash
python3 -m pip install -r requirements.txt
python3 run_simulations.py smoke
# After placing the data files as described in data/README.md:
Rscript -e 'install.packages("xgboost", repos = "https://cloud.r-project.org")'
bash run_county_analysis.sh smoke
```

The instructions below cover the software, the full runs, completion checks and the manuscript tables and figures.

## Simulation and analysis protocols

### Main simulation

Each outcome is generated directly in its exact Hilbert representation, so the estimators act on Euclidean vectors and the Hilbert norm is the Euclidean norm. The code is in `python/ctrocin_simulation.py`.

| Setting | Value |
|---|---|
| Geometries | Distributions under the 2-Wasserstein metric (quantile functions at 31 Gauss–Legendre nodes); 5 × 5 positive-definite matrices under the log-Euclidean metric (`svec(log Y)` in R^15); six-part compositions under the Aitchison metric (isometric log-ratio coordinates in R^5) |
| Outcome models | Distributions: A, a Gaussian location–scale quantile process; B, a randomly signed monotone transport of A that keeps the mean quantile function. Matrices and compositions: two models each, in their coordinates (`gen_spd_outcome()`, `gen_comp_outcome()`) |
| Target | For distributions, Q(u) = 0.50 + 0.15t − 0.10t² + 0.12t³ + 0.72Φ⁻¹(u) |
| Covariates | Six: four standard normal, one equal to ±2 with probability 1/2 each, one uniform on [−3, 3] |
| Treatment mechanisms | GPS 1, Gaussian linear; GPS 2, heavy-tailed location–scale with t₄ errors; GPS 3, nonlinear Gaussian through a centered softplus |
| Sample sizes | n = 300 and 800 |
| Nuisance regimes | C/C, C/M, M/C, M/M: correct (C) or misspecified (M) outcome regression and treatment density, in that order. The misspecified regression is cubic in the dose only; the misspecified density is intercept-only |
| Estimators | Outcome regression (OR), inverse weighting (IPW) and augmented (DR) estimators with full-sample nuisance fits, and the cross-fitted estimator (CF) |
| Kernel and bandwidth | Epanechnikov; h = 0.95 n^(−1/4) |
| Doses | Seven equally spaced doses from −0.45 to 0.45 |
| Integrated regression | 15-point Gauss–Legendre quadrature over the kernel window |
| Density truncation | 0.02 |
| Folds | 5 |
| Replications | 300 per design cell (36 cells, each with the four regimes) |
| Coverage | Wald ellipsoids for two fixed projections (distributions) or three (matrices, compositions); pointwise at 95%, finite grid with the Bonferroni level χ²_q(1 − 0.05/7) |

### Measurement-allocation experiment

The code is in `python/allocation_experiment.py`.

| Setting | Value |
|---|---|
| Design | Distribution Model A, GPS 1, n = 800, C/C, five folds; the covariates, doses and folds of the first 300 replications of that simulation cell |
| Records | 3,200 records for 800 units: one pair per unit, and 800 further pairs to allocate |
| Doses | t = −dh/2 and t′ = dh/2 for separations d = 1/2, 1 and 2 |
| Allocation rules | Equal (two pairs per unit); sum of the two profile risks; contrast of the residual weights alone; contrast of the full fitted weights |
| Criterion | Conditional risk v n⁻² Σᵢ {bᵢ(t) − bᵢ(t′)}² / Nᵢ with v = (π − 1)/2 · 0.72² · exp(0.14²), evaluated analytically |
| Replications | 300 per separation |

### County analysis

The code is in `R/`. The main specification:

| Setting | Value |
|---|---|
| Outcome | 2012 county age-at-death distribution from the CDC WONDER Compressed Mortality File, represented by its quantile function at 500 equally spaced levels |
| Sample | 2,231 contiguous-US counties with mortality, exposure and all covariates |
| Reconstruction | Constant density within each of the 13 CDC age classes; Gompertz shape on [85, 110] with slope 0.1 per year, its level matching the national 85+ death rate in the file (0.137); a missing class receives E(D \| D ≤ 9) for D Poisson with mean equal to the county's class population times the national class death rate |
| Exposure | 2000–2012 average of annual county PM2.5 |
| Adjustment variables (19) | Percentages of Hispanic, Black, white and Asian residents; poverty rate; log median household income; log median home value; owner occupancy; share without a high-school diploma; log population density; median age; population shares aged 0–14 and 65+; smoking rate; mean BMI; summer and winter maximum temperature and maximum relative humidity |
| Groups | Upper quartile of percentage Black residents crossed with upper quartile of median household income: 102, 456, 456 and 1,217 counties |
| Outcome regression | Global linear Fréchet regression of the quantile functions on exposure and the standardized covariates |
| Exposure density | XGBoost conditional mean (200 rounds, depth 3, learning rate 0.05); kernel density of standardized residuals, with scale and shape from inner five-fold out-of-fold residuals; soft floor (f² + 0.01²)^(1/2); weights divided by their mean at each dose |
| Kernel and bandwidth | Epanechnikov; h = 3 sd(T) n^(−1/4) within each analysis |
| Cross-fitting | 10 folds, averaged over 100 random fold partitions (25 in the sensitivity analyses); the covariance adds the spread between partitions |
| Targets | 21 doses at the 5th to 95th exposure percentiles; contrasts 5th − 50th, 50th − 95th and 5th − 95th percentile, lower minus higher dose, in years |
| Inference | Pointwise Wald intervals; simultaneous sup-t band on quantile levels 0.01–0.99; norm test against its weighted chi-square null law; adaptive HulC intervals with median bias from 1,000 subsamples of size n^(2/3) and at least 50 counties per split |

Each sensitivity analysis changes one setting of the all-county analysis and uses 25 partitions:

| Task | Change |
|---|---|
| `previous_main` | The earlier specification: rate imputation, h = sd(T) n^(−1/4), 5 folds, hard floor 0.02, unnormalized weights, in-sample residual density |
| `legacy_bins` | Archived equal bins on [1, 110] with 10 deaths imputed per missing class |
| `impute_rate` | Expected count, capped at 9 |
| `impute_zero`, `impute_nine` | Missing classes set to 0 or 9 deaths |
| `top_uniform_100` | Open class uniform on [85, 100] |
| `smooth_2yr` | Reconstructed density smoothed with a Gaussian kernel, sd 2 years |
| `min_deaths_100` | Counties with at least 100 reported deaths (n = 2,210) |
| `exposure_2012`, `exposure_2000_16` | 2012 exposure, or the 2000–2016 average |
| `bandwidth_rule`, `bandwidth_2`, `bandwidth_4` | h = 1, 2 or 4 times sd(T) n^(−1/4) |
| `folds_5` | Five folds |
| `region_adjusted` | Four Census-region indicators added to the outcome regression |
| `covariates_archived` | The 13 adjustment variables of the earlier analysis |
| `density_hard_02`, `density_soft_02`, `density_none` | Hard floor 0.02 with unnormalized weights; soft floor 0.02; no floor |
| `density_insample` | Exposure density from in-sample residuals |
| `median_strata_*` | Groups cut at the medians instead of the upper quartiles (four tasks) |

The tuning scripts `R/08`–`R/14` choose the number of folds, the bandwidth multiple and the density floor without using the estimated contrasts, intervals or p-values.

## Which script does what?

Only the top-level scripts are entry points. They locate the files in `python/`, `R/` and `tests/` from the repository root.

| Script | Responsibility |
|---|---|
| [`run_simulations.py`](run_simulations.py) | Selects `smoke` or `full`, runs stage 1 (main simulation) and stage 2 (allocation checks and experiment) in separate processes, sets worker and thread counts, and checks the row counts of every output. |
| [`run_county_analysis.sh`](run_county_analysis.sh) | Checks the data checksums and the R package, runs the reconstruction tests, the 29 estimation tasks and HulC, then the figures, tables and text numbers; `figures` rebuilds only the last part from stored results; `TUNING=1` adds the tuning scripts. |
| [`run_slurm.sh`](run_slurm.sh) | Runs the simulation, the allocation experiment and the county analysis as a three-task Slurm array. |
| [`reproduce_tables.py`](reproduce_tables.py) | Reads completed full simulation results, checks their completeness, writes the manuscript's simulation tables to `publication/`, and, given the LaTeX sources, compares every table entry with the manuscript. It does not simulate. |

| File | Responsibility |
|---|---|
| `python/ctrocin_simulation.py` | Data-generating models, nuisance fits, the OR, IPW, DR and cross-fitted estimators, Wald statistics, overlap diagnostics and Monte Carlo summaries. |
| `python/allocation_experiment.py` | Cross-fitted coefficients bᵢ(t), the exact integer allocation and the allocation experiment. |
| `R/00_check_packages.R` | Checks that `xgboost` is installed; installs nothing. |
| `R/01_preprocess.R` | Reads the data, reconstructs the county distributions, merges exposure and covariates, and forms the groups. |
| `R/02_estimator.R` | Nuisance fits, the cross-fitted estimator over repeated fold partitions, Wald intervals, the sup-t band, the norm test and the bandwidth cross-validation. |
| `R/03_hulc.R` | Adaptive HulC intervals. |
| `R/04_run.R` | Task list (5 main analyses, 20 sensitivity analyses, 4 median-cut groups) and the estimation driver. |
| `R/05_figures.R` | Working figures for every task and `summary_contrasts.csv`. |
| `R/06_paper_figures.R` | Manuscript figures and `numbers_for_text.txt`. |
| `R/07_tables.R` | LaTeX rows of the diagnostics and sensitivity tables. |
| `R/15_envelope_figures.R` | Pointwise 95% envelopes on the density scale and `numbers_envelopes.txt`. |
| `R/16_data_summaries.R` | Descriptive summaries of the county data quoted in the text (`numbers_data.txt`); no estimation, so both modes give the same numbers. |
| `R/08_tuning.R`, `R/09_bandwidth_cv.R`, `R/10_cap_check.R`, `R/12_spread_search.R`, `R/14_density_calibration.R` | Tuning diagnostics: folds, bandwidth cross-validation, density floors, spread of the estimated curves and out-of-fold residual density. |
| `R/13_compare_settings.R` | All-county curves under the largest-spread setting and under the chosen one. |
| `R/11_tuning_report.R` | Tuning figure and density-floor table rows. |
| `tests/test_allocation.py` | Checks the allocation, the cross-fitted coefficients and the risk formula by independent calculations. |
| `tests/test_reconstruction.R` | Checks the age reconstruction on an artificial death vector. |

## Steps to reproduce the full outcome

### 1. Obtain the code and prepare Python and R

Clone the repository, or extract the supplied ZIP, and enter its root:

```bash
git clone https://github.com/Satarupa3671/CTROCIN.git
cd CTROCIN
```

The simulations need Python 3 with NumPy, pandas and SciPy; `requirements.txt` pins NumPy 2.0.2, pandas 2.2.3 and SciPy 1.13.1. The county analysis needs R and the package `xgboost`; everything else is base R. The archived county run used R 4.4.2 and xgboost 1.7.8.1. No script installs packages.

```bash
# On HiPerGator, first load the intended modules:
module load python R

python3 -m pip install -r requirements.txt
Rscript -e 'install.packages("xgboost", repos = "https://cloud.r-project.org")'
Rscript R/00_check_packages.R
```

Omit `module load` on a machine without modules. For the county analysis, obtain the five data files and place them as described in `data/README.md`.

### 2. Run the smoke checks

```bash
python3 run_simulations.py smoke
bash run_county_analysis.sh smoke
```

The first command runs the main simulation with 2 replications per cell and the complete allocation experiment, writing to `results/smoke/`. It prints `Finished stage 1` and `Finished stage 2` and exits with status zero. To run one stage, append its number, for example `python3 run_simulations.py smoke 2`. The second command runs all 29 county tasks with 2 partitions, a 200-point quantile grid, 50 boosting rounds and 6 HulC subsamples, writing to `results/smoke/county/`. It ends with `Finished county analysis (smoke)`. Smoke results are software checks, not estimates for the paper. `SIM_CORES` and `COUNTY_CORES` set the number of worker processes.

### 3. Run the full analyses

On Slurm:

```bash
sbatch run_slurm.sh
TUNING=1 sbatch run_slurm.sh      # also runs the tuning scripts in the county task
```

The launcher requests 32 CPUs, 3 GB per CPU and 4 hours per array task. Task 1 is the main simulation, task 2 the allocation experiment and task 3 the county analysis. Each worker uses one numerical-library thread. Add the account and partition options required by your site; `PYTHON_MODULE` and `R_MODULE` select other modules. To run one task, for example the county analysis, use `sbatch --array=3 run_slurm.sh`.

On a local machine:

```bash
SIM_CORES=8 python3 run_simulations.py full
COUNTY_CORES=8 bash run_county_analysis.sh full
TUNING=1 COUNTY_CORES=8 bash run_county_analysis.sh full
```

Keep the default settings for paper reproduction. Measured run times are in the last section.

### 4. Confirm completion

The simulation driver checks that every output file has its planned number of rows (144, 576 and 72 for stage 1; 900 and 12 for stage 2) and stops with an error otherwise. The county driver catches an error in one task, prints `ERROR in <task>` and continues with the other tasks. A complete county run has 29 `.rds` files in `results/full/county/`, the lines `Phase 1 done` and `Total wall time` in its output, and no `ERROR` line. Slurm logs are `ctrocin_JOBID_TASK.log` and `.err` in the repository root.

Neither driver keeps checkpoints within a stage; rerun an interrupted stage or task from the start. The county figures, tables and text numbers can be rebuilt from stored `.rds` files without re-estimation:

```bash
bash run_county_analysis.sh full figures
```

### 5. Build the tables and figures

After the full simulation and allocation stages:

```bash
python3 reproduce_tables.py
# To compare every entry with the manuscript, give the LaTeX sources:
python3 reproduce_tables.py --main path/to/main.tex --supp path/to/supp.tex
```

This reads `results/full/simulation/` and `results/full/allocation/`, checks the design and counts, and writes `publication/`. It neither simulates nor edits the manuscript. With `--main` and `--supp`, each printed number in the simulation tables, the estimator ranges in the main text and the allocation percentages in the text are recomputed at their printed precision; any difference is listed and the script exits with status 1. The county figures, LaTeX rows and text numbers are written by `run_county_analysis.sh`.

## Where to find the results

Generated files follow this structure in both modes:

```text
results/full/
├── simulation/          # simulation_cf_summary.csv, simulation_estimator_summary.csv,
│                        # simulation_overlap_diagnostics.csv, simulation_metadata.json
├── allocation/          # record_allocation_replicates.csv, record_allocation_summary.csv
└── county/
    ├── <task>.rds       # one file per task: settings, estimates, covariances, inference, HulC
    ├── summary_contrasts.csv
    ├── figures/         # working figures for every task
    ├── paper/           # manuscript figures, tables.tex, numbers_for_text.txt, numbers_envelopes.txt,
    │                    # numbers_data.txt
    └── tuning/          # with TUNING=1
publication/             # from reproduce_tables.py: tables/, processed/, check_report.txt
```

The manuscript items, identified by their LaTeX labels, come from these files:

| File | Manuscript item |
|---|---|
| `simulation/simulation_cf_summary.csv` | Main Table `tab:sim-summary`; Supplementary Tables `tab:sim-dist-dr`, `tab:supp-dist-300`, `tab:supp-spd-cf`, `tab:supp-spd-cf-800`, `tab:supp-comp-cf`, `tab:supp-comp-cf-800` |
| `simulation/simulation_estimator_summary.csv` | Supplementary Table `tab:supp-estimator-comparison`; the IRMSE ranges after main Table `tab:sim-summary` |
| `simulation/simulation_overlap_diagnostics.csv` | Supplementary Table `tab:supp-overlap` |
| `allocation/record_allocation_replicates.csv` | Supplementary Table `tab:record-allocation`; the reductions of 33.04% (s.e. 0.21 percentage points) and 0.51% in the main text and Supplementary Section S4: mean paired reduction 100{1 − R(contrast)/R(separate)} over the 300 designs, at separations h/2 and 2h |
| `county/paper/fig_strata_densities.pdf` | Main Figure `fig:data:mort:grp` |
| `county/paper/fig_strata_envelopes.pdf` | Main Figure `fig:data:mort:grp:envelopes` |
| `county/paper/fig_contrasts_<group>.pdf` | The four panels of main Figure `fig:data:mort:grp:contrasts` |
| `county/paper/fig_reconstruction.pdf` | Supplementary Figure `fig:data:mort:recon` |
| `county/paper/fig_all_densities.pdf`, `fig_all_envelopes.pdf`, `fig_all_contrasts.pdf`, `fig_sensitivity.pdf` | Supplementary Figures `fig:data:mort:densities`, `fig:data:mort:envelopes`, `fig:data:mort:contrast`, `fig:data:mort:sensitivity` |
| `county/paper/fig_tuning.pdf` | Supplementary Figure `fig:data:mort:tuning` (with `TUNING=1`) |
| `county/paper/tables.tex` | Supplementary Tables `tab:county-diagnostics` and `tab:county-sensitivity` |
| Output of `R/11_tuning_report.R` | Supplementary Table `tab:county-floor` (with `TUNING=1`) |
| `county/paper/numbers_for_text.txt`, `numbers_envelopes.txt` | Estimates, p-values, interval ranges and envelope ages quoted in the main county subsection and in Supplementary Section S3 |
| `county/paper/numbers_data.txt` | Descriptive numbers of the county data quoted in the main county subsection and in Supplementary Section S3: number of counties, reported and imputed deaths, missing age classes, exposure range, mean and standard deviation, group cutoffs and sizes, and the reconstruction constants |

In the manuscript folder the county figures are named `county_*.pdf` in place of `fig_*.pdf`. The reconstruction figures `county/figures/reconstruction_example.pdf` and `county/paper/fig_reconstruction.pdf` show the data of one county; do not redistribute them.

## Saved smoke examples and reproducibility

`smoke_outputs/` contains the three simulation summaries and the allocation summary from `python3 run_simulations.py smoke`, and `county_summary_contrasts.csv`, `county_strata_densities.pdf` and `county_all_contrasts.pdf` from `bash run_county_analysis.sh smoke`. None of them contains county-level rows. `sessionInfo.txt` and `python_environment.txt` record the software used: R 4.4.2 with xgboost 1.7.8.1, and Python 3.9.6 with NumPy 2.0.2, pandas 2.3.3 and SciPy 1.13.1.

Seeds do not depend on worker scheduling. Each simulation replication has its own seed, 20260821 plus offsets for the geometry, outcome model, treatment mechanism, sample size and replication index; the allocation experiment uses the seeds of the corresponding simulation replications. In the county analysis every fit is seeded (partition r uses seed 2026 + 1000r), and HulC draws all its subsets before the parallel step, so results do not depend on the number of cores. Both drivers set one numerical-library thread per worker. A different BLAS, compiler or platform can change the last printed digits: a rerun of the full simulation matched the archived CSVs exactly except for the tenth significant digit of one integrated squared bias, in two rows that share it.

The comments and documentation in `python/` and `R/` leave the computations unchanged. On the smoke settings, the documented code and the original code give byte-identical simulation CSVs and identical county task files apart from recorded run times; the full simulation is also byte-identical.

Measured run times on a 12-core laptop (Apple M3 Pro):

| Run | Time |
|---|---|
| Simulation smoke, both stages, 4 workers | 10 s |
| County smoke, 6 workers | 2.8 min (estimation and HulC 2.7 min) |
| Main simulation, full, 8 workers | 62 s; one n = 800 distribution cell takes 13.5 s in one process |
| Allocation experiment, full | 5 s |
| County full run, 11 workers | 46 min (29 estimation tasks 34 min, HulC for the five main analyses 12 min; archived run of 2026-12-20) |
| County tuning, 8–11 workers | About 16 min for `R/08`, `R/09` and `R/12` (archived); `R/10`, `R/13` and `R/14` were not timed |
| County figures from stored results (`figures`) | 14 s |

The complete workflow needs about 10 hours of processor time: 4.6 hours for the 29 county estimation tasks (sum of their single-process run times), about 2.2 hours for the HulC intervals, about 2.7 hours for the tuning diagnostics and under 10 minutes for the simulations. On one core it therefore takes more than 8 hours; with more cores the wall time falls nearly in proportion.

The `.gitignore` keeps generated results, publication files, data files, logs and session files out of Git, while retaining the small examples.
