# simulate-measurement-error

Simulation code for a study of how measurement error in IRT-based cognitive scores biases regression estimates, and how well different correction methods remove that bias.

Each replication simulates item responses for four cognitive domains (memory, visuospatial, language and executive functioning) from item parameters calibrated in the ADSP Phenotype Harmonization Consortium data. It then estimates factor scores and regresses each domain on another using eight approaches, ranging from no correction to full Bayesian measurement-error models.

## Quick start

Run everything from the repository root, which every script assumes is the working directory.

1. Install the R packages listed under [Requirements](#requirements), including CmdStan.
2. Run the simulations:
   ```r
   source("parallelizeSimulations.R")
   ```
3. Summarize the results and draw the manuscript figures:
   ```r
   dir.create("Manuscript/Figures", recursive = TRUE, showWarnings = FALSE)
   source("plots-for-manuscript.R")
   ```

## Repository layout

| Path | What it does |
|---|---|
| `parallelizeSimulations.R` | **Entry point.** Runs `doSimulations.R` once per iteration, several at a time, in background R sessions. Resumable. |
| `doSimulations.R` | Runs one iteration: simulates data for every sample-size × effect-size condition, fits all models, standardizes the coefficients and saves the results. |
| `src/simulateMirtFscores.R` | Simulates true scores and item responses, recalibrates each domain with `mirt`, and returns EAP factor scores, their standard errors and a plausible value per person. |
| `src/runModels.R` | Fits the regression models for all eight domain pairings, with convergence checks and sampler diagnostics. |
| `plots-for-manuscript.R` | **Current analysis script.** Loads all output, computes reliabilities and the two disattenuation corrections, and saves the manuscript figures. |
| `compileResults.R` | Older exploratory summary script. Superseded by `plots-for-manuscript.R` (see [Notes](#notes)). |
| `src/simData.R` | Early single-variable prototype. Not used by the current pipeline. |
| `data/` | Item parameters for the four domains (see below). |

### Item parameter files (`data/`)

| Files | Contents |
|---|---|
| `a_m.csv`, `a_v.csv`, `a_l.csv`, `a_e.csv` | Item discriminations (slopes) for memory, visuospatial, language and executive functioning |
| `b_m.csv`, `b_v.csv`, `b_l.csv`, `b_e.csv` | Item thresholds in the traditional IRT parameterization (converted with `mirt::traditional2mirt()`) |
| `RecodedItemName_m.csv`, `ItemStudyName_v.csv`, `ItemStudyName_l.csv`, `ItemStudyName_e.csv` | Item names, in the same row order as the parameter files |

The memory files contain 40 items. `doSimulations.R` drops the 9 alternate-form RAVLT items (names matching `^rav.+b$`), leaving 31. The other domains are used as supplied: 6 visuospatial, 18 language and 23 executive functioning items.

## Simulation design

### Conditions

Each iteration runs a fully crossed 2 × 2 design, set in `doSimulations.R`:

- **Sample size:** N = 100, 500 (`list_N`)
- **Population effect size:** β = .25, .50 (`list_beta`)

The four true scores are drawn from a multivariate normal distribution with unit variances and every pairwise correlation equal to β (a compound-symmetric matrix). Because all variables are standardized and each regression has one predictor, β is both the population correlation and the standardized regression coefficient.

### Data generation (`src/simulateMirtFscores.R`)

For each condition:

1. Draw true scores (θ) for the four domains.
2. Simulate item responses from the fixed item parameters with `mirt::simdata()`.
3. Fit a unidimensional graded response model to each domain separately with `mirt::mirt()`.
4. Estimate EAP factor scores with standard errors (`fscores(full.scores.SE = TRUE)`) and one plausible value per person (`fscores(method = "plausible")`).

The simulated dataset for each condition is written to `simdata/` (see [Outputs](#outputs)).

**Calibration failures.** Occasionally a simulated dataset contains an item with only one observed response category, usually a visuospatial item at N = 100, a consequence of that scale's ceiling effect. `mirt()` cannot estimate such an item, so the function records the failure in `logs/mirt_failures.tsv`, naming the item, and returns `NULL`. `doSimulations.R` then sets `calibration_failed = TRUE` for that condition, skips it and carries on with the iteration's other conditions.

### Regressions

Each condition fits eight regressions, every ordered pairing of memory with each other domain plus language with executive functioning:

| Name in output | Outcome ~ predictor |
|---|---|
| `mem_on_v` | Memory ~ Visuospatial |
| `v_on_mem` | Visuospatial ~ Memory |
| `l_on_mem` | Language ~ Memory |
| `ef_on_mem` | Executive ~ Memory |
| `mem_on_l` | Memory ~ Language |
| `mem_on_ef` | Memory ~ Executive |
| `l_on_ef` | Language ~ Executive |
| `ef_on_l` | Executive ~ Language |

### Methods compared

Six models are fitted in `src/runModels.R`. Two disattenuation corrections are computed afterwards, in `plots-for-manuscript.R`, from the OLS estimates.

| # | Label in figures | Model | Where |
|---|---|---|---|
| 1 | OLS (raw) | `lm(y ~ x)` on EAP factor scores | `runModels.R` |
| 2 | OLS (α-corr) | Model 1 divided by √(α<sub>x</sub>·α<sub>y</sub>), using Cronbach's alpha from the simulated item responses (`psych::alpha()`) | `plots-for-manuscript.R` |
| 3 | OLS (ER-corr) | Model 1 divided by √(r<sub>xx</sub>·r<sub>yy</sub>), using empirical reliability from the factor scores and their standard errors (`mirt::empirical_rxx()`) | `plots-for-manuscript.R` |
| 4 | OLS (PV) | `lm(y_pv ~ x_pv)` on single plausible values | `runModels.R` |
| 5 | Bayes (unadjusted) | `brm(y ~ x)` | `runModels.R` |
| 6 | Bayes (Y-adjusted) | `brm(y \| mi(y_se) ~ x)` | `runModels.R` |
| 7 | Bayes (X-adjusted) | `brm(bf(y ~ mi(x)) + bf(x \| mi(x_se) ~ 1) + set_rescor(FALSE))` | `runModels.R` |
| 8 | Bayes (X- and Y-adjusted) | `brm(bf(y \| mi(y_se) ~ mi(x)) + bf(x \| mi(x_se) ~ 1) + set_rescor(FALSE))` | `runModels.R` |

The `mi()` terms supply each person's EAP standard error as known measurement error. Bayesian models use the brms default priors and the `cmdstanr` backend.

### Convergence and diagnostics (`src/runModels.R`)

- Each Bayesian model starts with 4 chains of 2,000 iterations (half warmup), with `adapt_delta = 0.95` and `max_treedepth = 12`.
- A model is accepted when every R̂ ≤ 1.05 and every bulk and tail ESS ≥ 400.
- If not, it is refit with 6,000 iterations and then 10,000. A model still failing at 10,000 is flagged (`*_pass = FALSE`), and its estimates are set to `NA` when results are compiled.
- For every fitted model, the number of divergent transitions, the number of iterations hitting maximum treedepth and the per-chain E-BFMI are appended to `logs/nuts_diagnostics.tsv`. These are recorded but **not** used as acceptance criteria.

### Standardization (`doSimulations.R`)

All coefficients are standardized as

```
β_std = b · SD_x / sqrt(b² · SD_x² + σ²_resid)
```

where `σ_resid` is the model's residual SD: `sigma()` for `lm` fits, the posterior `sigma` for Bayesian fits. For models that correct the predictor for measurement error, `SD_x` is the model-estimated latent SD of x; otherwise it is the sample SD of the factor scores. The coefficient sits outside the square root, so negative estimates keep their sign.

### Reproducibility

- `parallelizeSimulations.R` substitutes the iteration number for the placeholder `999999999` in `doSimulations.R`. Each iteration then calls `set.seed(iteration_number)`, so a given iteration reproduces exactly.
- Stan models are seeded from the iteration and condition number (`inum_seed` in `runModels.R`).
- To avoid recompiling, the four Stan model structures are compiled once per R session (`buildProtos()`) and refitted with `update(..., recompile = FALSE)`. Compiled executables are cached in `stan_cache/` and shared across sessions.

## Running the simulations

Edit the settings block at the top of `parallelizeSimulations.R`:

| Setting | Default | Meaning |
|---|---|---|
| `start_at` | `1L` | First iteration number |
| `num_sims` | `2002L` | Number of iterations to attempt (2,002 attempts gave 2,000 complete iterations; see below) |
| `resume` | `TRUE` | Skip iterations that already have an `output/simulation<N>.Rds` file |
| `wipe` | `FALSE` | Delete `output/`, `logs/`, `simdata/` and `fits/` before starting (asks for confirmation) |
| `max_jobs` | `floor((cores − 4) / 4)` | Iterations run at once. Each Bayesian fit uses 4 cores. |
| `warm_cache` | `TRUE` | If `stan_cache/` is empty, run the first iteration alone to compile the Stan models before launching parallel jobs |
| `poll_secs` | `5L` | How often to check on running jobs |

Then `source("parallelizeSimulations.R")`.

**Stopping and resuming.** Press Esc to interrupt. Jobs already running get up to 30 minutes to finish. To resume, run the script again with `resume = TRUE` and `wipe = FALSE`, leaving `start_at` and `num_sims` unchanged; completed iterations are skipped. An iteration interrupted partway through starts over, because completion is judged per iteration.

**Failures.** A job that exits with an error is reported in the console and listed in `logs/failed_iterations.txt`. Its log is in `logs/run_<N>.err`. If the first five jobs all fail and none succeed, the script stops. In the published run, 2 of 2,002 iterations failed, leaving 2,000 complete iterations.

Do not edit the `iteration_number <- 999999999` or `num_sims <- 1` lines in `doSimulations.R`; the runner relies on them.

## Outputs

None of these directories are tracked in git.

| Path | Contents |
|---|---|
| `output/simulation<N>.Rds` | Results for iteration N: a named list of 8 tibbles, one per regression, each with one row per N × β condition. Rows hold unstandardized and standardized estimates (`*_est`, `*_est_st`), intercepts, sigmas, posterior P(β < 0) (`*_pp_lt0`), convergence flags (`*_pass`), factor-score means and SDs, and `calibration_failed`. |
| `simdata/simdata_<N>_N=<n>_B=<β>.csv` | The simulated dataset for one condition: true scores, factor scores, standard errors, plausible values and item responses. **Required by `plots-for-manuscript.R`**, which computes reliabilities from these files. |
| `logs/run_<N>.out`, `logs/run_<N>.err` | Console output and errors for each iteration |
| `logs/runModels_log_<N>_<condition>.txt` | Printed model summaries for every fit and retry |
| `logs/nuts_diagnostics.tsv` | Sampler diagnostics, one row per Bayesian fit. Read by `plots-for-manuscript.R`. |
| `logs/mirt_failures.tsv` | Item calibration failures, with the degenerate item(s) |
| `logs/failed_iterations.txt` | Iterations that exited with an error in the most recent run |
| `stan_cache/` | Compiled Stan executables. Keep this between runs to avoid recompiling. |
| `fits/` | Full `brmsfit` objects, saved only if `options(SAVE_FITS = TRUE)` is set. Large; off by default. |

## Analysis and figures (`plots-for-manuscript.R`)

The script:

1. Reads `logs/nuts_diagnostics.tsv` and summarizes divergences and E-BFMI by model.
2. Loads every `output/simulation<N>.Rds`, using the iteration number in the filename as the `sim` identifier.
3. Computes empirical reliability and Cronbach's alpha for each domain in each simulated dataset, and uses them to build the two disattenuation conditions.
4. Computes bias and percent bias against the true β, and summarizes results by method, regression, N and β.
5. Saves figures to `Manuscript/Figures/` as PDF and PNG. Create that folder first, as it is not in the repository.

| File | Content |
|---|---|
| `Reject-VS` | Percentage of acceptable (converged) Bayesian fits in the visuospatial regressions |
| `Bias-VS` (also saved as `Figure 2`) | Bias, regressions involving visuospatial |
| `PctBias-VS` (also `Figure 3`) | Percent bias, regressions involving visuospatial |
| `Bias-NoVS` (also `Figure 4`) | Bias, memory / language / executive functioning regressions |
| `PctBias-NoVS` (also `Figure 5`) | Percent bias, memory / language / executive functioning regressions |
| `RelBias-VS`, `RelBias-NoVS` | Change in absolute bias relative to OLS (raw) |

The script includes a few checks (for example, `range(sim_results$sim)`) whose expected values assume the 2,000-iteration run described above.

## Requirements

- **R** with these packages: `pacman` (loads the rest), `callr`, `brms`, `cmdstanr`, `mirt`, `psych`, `MASS`, `posterior`, `data.table`, `dplyr`, `tidyr`, `purrr`, `magrittr`, `readr`, `stringr`, `forcats`, `hablar`, `progress`, `ggplot2`, `cowplot`, `patchwork`, `ggdist`, `RColorBrewer`, `DT`, `flextable`. `doSimulations.R` also loads `lavaan` and `blavaan`, which the current models do not use.
- **CmdStan.** `cmdstanr` is not on CRAN; install it from the Stan R-universe and then install CmdStan:
  ```r
  install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
  cmdstanr::install_cmdstan()
  ```
- **Compute.** The full run is long. Each Bayesian fit runs 4 chains on 4 cores, and `max_jobs` sets how many iterations run at once; the default uses all but 4 of the machine's cores.

Record `sessionInfo()` and `cmdstanr::cmdstan_version()` for any run you report. Package and CmdStan versions are not pinned in this repository.

## Notes

- `compileResults.R` predates the current pipeline. It does not include the Cronbach's alpha disattenuation condition, uses older method labels, and numbers iterations by their position in the file list rather than by filename, so the iteration it attaches to each row (and to each reliability lookup) may be wrong. Use `plots-for-manuscript.R` for any reported results.
- The header comments in `doSimulations.R` describe "6 different approaches". These are the six fitted models; the two disattenuation corrections are added at the analysis stage.
