# simulate-measurement-error

Simulation code for a study of how measurement error in IRT-based cognitive scores biases regression estimates, and how well different correction methods remove that bias.

Each replication simulates item responses for four cognitive domains (memory, visuospatial, language and executive functioning) from item parameters calibrated in the ADSP Phenotype Harmonization Consortium data. It then estimates factor scores and regresses each domain on another using eight approaches, ranging from no correction to full Bayesian measurement-error models. Every approach that uses factor scores is run twice: once on the usual EAP factor scores and once on re-inflated factor scores (Lai & Hsiao, 2022), which remove the shrinkage of EAP scores so that their error behaves like classical measurement error.

## Quick start

Run everything from the repository root, which every script assumes is the working directory.

1. Install the R packages listed under [Requirements](#requirements), including CmdStan.
2. Run the simulations:
   ```r
   source("parallelizeSimulations.R")
   ```
3. Summarize the results and draw the manuscript figures:
   ```r
   source("plots-for-manuscript.R")
   ```

There are two ways to produce results:

- **Full run** (`mode <- "full"` in `parallelizeSimulations.R`): simulates new data and fits every method to both score types. Set `result_dirs <- c("output")` in `plots-for-manuscript.R`.
- **Re-inflated scores added to an earlier run** (`mode <- "ri_only"`, the current setup for the manuscript): re-uses the datasets the earlier EAP-only run saved in `simdata/`, so nothing is re-simulated. See [Adding re-inflated scores to an earlier run](#adding-re-inflated-scores-to-an-earlier-run).

## Repository layout

| Path | What it does |
|---|---|
| `parallelizeSimulations.R` | **Entry point.** Runs `doSimulations.R` once per iteration, several at a time, in background R sessions. Resumable. |
| `doSimulations.R` | Runs one iteration: simulates data for every sample-size × effect-size condition, computes reliabilities, fits all models and saves the results. |
| `doReinflated.R` | Runs one iteration of the re-inflated-score models only, on the datasets an earlier run saved in `simdata/`. |
| `convertOldOutput.R` | One-time conversion of the earlier EAP-only results into the current output format. |
| `src/simulateMirtFscores.R` | Simulates true scores and item responses, recalibrates each domain with `mirt`, and returns EAP factor scores, re-inflated scores, their standard errors and a plausible value per person. |
| `src/reliability.R` | Empirical reliability of the EAP and re-inflated scores, and Cronbach's alpha, for each domain, plus helpers for reading saved datasets. |
| `src/runModels.R` | Fits every method to every regression on both score types, with convergence checks, standardization and sampler diagnostics. |
| `plots-for-manuscript.R` | **Current analysis script.** Loads all output, summarizes reliability and sampler diagnostics, and saves the manuscript figures. |
| `compileResults.R` | Older exploratory summary script. Superseded by `plots-for-manuscript.R` (see [Notes](#notes)). |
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
5. Re-inflate the EAP scores (Lai & Hsiao, 2022). With the N(0, 1) prior that `mirt` uses, each person's re-inflated score and its standard error are

   ```
   RI    = EAP / (1 − SE²)
   SE_RI = SE / sqrt(1 − SE²)
   ```

   EAP scores are shrunk toward the prior mean, so their error is correlated with the true score. Re-inflated scores undo that shrinkage person by person, giving scores whose error is (approximately) independent of the true score, as the classical measurement-error models assume. If any SE ≥ 1 the transformation is undefined; that condition is logged as a scoring failure and skipped, like a calibration failure.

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

All methods are computed in `src/runModels.R`. Every method except OLS (PV) is run on both score types (`score = "EAP"` and `score = "RI"` in the output); OLS (PV) appears once, with `score = "PV"`. That gives 15 estimates per regression per condition.

| # | Label in figures | `method` | On EAP scores | On re-inflated scores |
|---|---|---|---|---|
| 1 | OLS (raw) | `lm` | `lm(y ~ x)` | same |
| 2 | OLS (α-corr) | `lm_dis_alpha` | Standardized model 1 divided by √(α<sub>x</sub>·α<sub>y</sub>) | same |
| 3 | OLS (ER-corr) | `lm_dis_er` | Standardized model 1 divided by √(r<sub>xx</sub>·r<sub>yy</sub>), EAP empirical reliability | same, re-inflated empirical reliability |
| 4 | OLS (PV) | `pv` | `lm(y_pv ~ x_pv)` on single plausible values | — |
| 5 | Bayes (unadjusted) | `brm_nome` | `brm(y ~ x)` | same |
| 6 | Bayes (Y-adjusted) | `brm_wmey` | `brm(y \| mi(y_se) ~ x)` | `brm(y \| resp_se(y_se, sigma = TRUE) ~ x)` |
| 7 | Bayes (X-adjusted) | `brm_wmex` | `bf(y ~ mi(x)) + bf(x \| mi(x_se) ~ 1)` | `bf(y ~ mi(xl)) + bf(x \| resp_se(x_se) ~ 0 + mi(xl)) + bf(xl \| mi() ~ 1)`, loading fixed at 1 |
| 8 | Bayes (X- and Y-adjusted) | `brm_wmexy` | as 7, with `mi(y_se)` on y | as 7, with `resp_se(y_se, sigma = TRUE)` on y |

`xl` stands for the latent predictor, a column of `NA`s named `x` in the code. All multivariate models use `set_rescor(FALSE)`. The re-inflated X-correction is the two-stage path analysis of Lai and Hsiao (2022): the observed score is modelled as the latent score (loading fixed at 1 with `prior(constant(1), class = "b", resp = "sx")`) plus error with known SD. Otherwise the Bayesian models use the brms default priors and the `cmdstanr` backend.

Reliabilities for the disattenuation corrections (`src/reliability.R`, one value per domain per condition):

- **EAP empirical reliability** (`rel_eap`): `mirt::empirical_rxx()` default, var(EAP) / (var(EAP) + mean(SE²)).
- **Re-inflated empirical reliability** (`rel_ri`): `mirt::empirical_rxx(T_as_X = TRUE)`, 1 − mean(SE_RI²) / var(RI).
- **Cronbach's alpha** (`alpha`): `psych::alpha(check.keys = TRUE)` on the domain's item responses. It does not depend on the score type, but is applied to each score type's OLS estimate.

### Convergence and diagnostics (`src/runModels.R`)

- Each Bayesian model starts with 4 chains of 2,000 iterations (half warmup), with `adapt_delta = 0.95` and `max_treedepth = 12`.
- A model is accepted when every R̂ ≤ 1.05 and every bulk and tail ESS ≥ 400.
- If not, it is refit with 6,000 iterations and then 10,000.
- A model still failing at 10,000 iterations is kept in the output with `pass = FALSE`; `plots-for-manuscript.R` sets its estimates to `NA`.
- For every fitted model, the number of divergent transitions, the number of iterations hitting maximum treedepth and the per-chain E-BFMI are stored in the same output row as its estimate. These are recorded but **not** used as acceptance criteria.
- Parameters fixed by a constant prior (the loading of 1 in the re-inflated X-correction) have no R̂ or ESS and are ignored by the convergence check.

### Standardization (`src/runModels.R`)

All coefficients are standardized as

```
β_std = b · SD_x / sqrt(b² · SD_x² + σ²_resid)
```

where `σ_resid` is the model's residual SD: `sigma()` for `lm` fits, the posterior `sigma` for Bayesian fits. For models that correct the predictor for measurement error, `SD_x` is the model-estimated latent SD of x; otherwise it is the sample SD of the scores. The coefficient sits outside the square root, so negative estimates keep their sign. Posterior parameters are looked up by name (`param_names()` in `runModels.R`), not by position, because the position changes with the model structure.

The disattenuated estimates are standardized only: `est_st` = standardized OLS ÷ √(r<sub>x</sub>·r<sub>y</sub>), and `est` is `NA`.

### Reproducibility

- `parallelizeSimulations.R` substitutes the iteration number for the placeholder `999999999` in `doSimulations.R`. Each iteration then calls `set.seed(iteration_number)`, so a given iteration reproduces exactly.
- Stan models are seeded from the iteration and condition number (`inum_seed` in `runModels.R`).
- To avoid recompiling, the eight Stan model structures (four per score type) are compiled once per R session (`buildProtos()`) and refitted with `update(..., recompile = FALSE)`. Compiled executables are cached in `stan_cache/` and shared across sessions.

## Running the simulations

Edit the settings block at the top of `parallelizeSimulations.R`:

| Setting | Default | Meaning |
|---|---|---|
| `mode` | `"ri_only"` | `"full"` runs `doSimulations.R` (results in `output/`, logs in `logs/`). `"ri_only"` runs `doReinflated.R` (results in `output_ri/`, logs in `logs_ri/`) for the iterations that have an earlier result in `output/`. |
| `start_at` | `1L` | First iteration number |
| `num_sims` | `2002L` | Number of iterations to attempt (2,002 attempts gave 2,000 complete iterations; see below) |
| `resume` | `TRUE` | Skip iterations that already have a result file in this mode's results folder |
| `wipe` | `FALSE` | Delete this mode's results before starting: `output/`, `logs/` and `simdata/` for `"full"`; only `output_ri/` and `logs_ri/` for `"ri_only"`. Asks you to type `yes`, so run the script with `source()`; run as a selection or a background job it aborts. |
| `max_jobs` | `floor((cores − 4) / 4)` | Iterations run at once. Each Bayesian fit uses 4 cores. |
| `warm_cache` | `TRUE` | If this mode has no results yet, run the first iteration alone to compile its Stan models before launching parallel jobs |
| `poll_secs` | `5L` | How often to check on running jobs |

Then `source("parallelizeSimulations.R")`.

**Stopping and resuming.** Press Esc to interrupt. Jobs already running get up to 30 minutes to finish. To resume, run the script again with `resume = TRUE` and `wipe = FALSE`, leaving `start_at` and `num_sims` unchanged; completed iterations are skipped. An iteration interrupted partway through starts over, because completion is judged per iteration.

**Failures.** A job that exits with an error is reported in the console and listed in `logs/failed_iterations.txt`. Its log is in `logs/run_<N>.err`. If the first five jobs all fail and none succeed, the script stops. In the first published run (EAP scores only), 2 of 2,002 iterations failed, leaving 2,000 complete iterations.

Do not edit the `iteration_number <- 999999999` or `num_sims <- 1` lines in `doSimulations.R`, or the `iteration_number` line in `doReinflated.R`; the runner relies on them.

## Adding re-inflated scores to an earlier run

The EAP-only run saved every scored dataset in `simdata/`, including each person's EAP score and standard error. Re-inflated scores are a direct transformation of those, so the re-inflated models can be fitted to the same datasets without simulating or recalibrating anything. Both score types are then compared on the same simulated people.

1. **Convert the earlier results** (once; a few minutes):
   ```r
   source("convertOldOutput.R")
   ```
   This reads `output/`, `simdata/` and `logs/nuts_diagnostics.tsv` and writes `output_eap/` in the current format, leaving the originals untouched. It copies the OLS and Bayesian estimates, recomputes the reliabilities and both disattenuated estimates with the current code, and checks each stored standardized OLS estimate against its dataset. It also corrects the standardized plausible-value estimate: the earlier code divided by the SD of the EAP scores instead of the plausible values (see [Notes](#notes)). `iter_used` and `attempts` were not saved by the earlier run and are `NA`.
2. **Fit the re-inflated models.** In `parallelizeSimulations.R` set `mode <- "ri_only"`, keep `wipe <- FALSE` and `resume <- TRUE`, then `source("parallelizeSimulations.R")`. Each iteration fits 32 Bayesian models per condition (half of a full run) with the same Stan seeds as the earlier run, and writes `output_ri/simulation<N>.Rds`.
3. **Analyse both together.** `plots-for-manuscript.R` has `result_dirs <- c("output_eap", "output_ri")` and uses only iterations present in both.

## Outputs

None of these directories are tracked in git.

| Path | Contents |
|---|---|
| `output/simulation<N>.Rds` | Results for iteration N: a list of three data frames, described below. (Results of the earlier EAP-only run are in an older format; see [Adding re-inflated scores to an earlier run](#adding-re-inflated-scores-to-an-earlier-run).) |
| `output_eap/simulation<N>.Rds` | The earlier EAP-only results, converted to the current format by `convertOldOutput.R`: `EAP` and `PV` rows |
| `output_ri/simulation<N>.Rds` | Re-inflated results from `doReinflated.R`: `RI` rows only |
| `logs_ri/` | Logs from `doReinflated.R`, laid out like `logs/`, plus `reinflation_failures.tsv` |
| `simdata/simdata_<N>_N=<n>_B=<β>.csv` | The simulated dataset for one condition: true scores, EAP scores (`*_FS`, `*_FS_SE`), re-inflated scores (`*_RI`, `*_RI_SE`), plausible values (`*_PV`) and item responses. Not needed by `plots-for-manuscript.R`; kept for checking. |
| `logs/run_<N>.out`, `logs/run_<N>.err` | Console output and errors for each iteration |
| `logs/runModels_log_<N>_<condition>.txt` | Printed model summaries for every fit and retry |
| `logs/mirt_failures.tsv` | Item calibration failures, with the degenerate item(s), and re-inflation (scoring) failures |
| `logs/failed_iterations.txt` | Iterations that exited with an error in the most recent run |
| `stan_cache/` | Compiled Stan executables. Keep this between runs to avoid recompiling. |

Each `output/simulation<N>.Rds` holds:

| Element | One row per | Columns |
|---|---|---|
| `conditions` | condition | `sim`, `condition`, `N`, `beta`, `calibration_failed` |
| `reliability` | condition × domain | `sim`, `condition`, `N`, `beta`, `domain`, `mean_eap`, `sd_eap`, `mean_ri`, `sd_ri`, `rel_eap`, `rel_ri`, `alpha` |
| `estimates` | condition × regression × score × method | `sim`, `condition`, `N`, `beta`, `regression`, `y`, `x`, `score` (`EAP`, `RI`, `PV`), `method`, `est`, `est_st`, `int`, `sig_y`, `sd_x`, `pp_lt0`, `pass`, `iter_used`, `attempts`, and the sampler diagnostics `n_divergent`, `prop_divergent`, `n_max_treedepth`, `min_ebfmi`, `n_low_ebfmi` (`NA` for OLS rows) |

Output written by the earlier EAP-only version of the code (a list of 8 wide tibbles) cannot be read by the current `plots-for-manuscript.R`.

## Analysis and figures (`plots-for-manuscript.R`)

The script:

1. Loads every `simulation<N>.Rds` in the folders listed in `result_dirs` and stacks the three data frames. With more than one folder, only iterations present in every folder are used.
2. Prints calibration failures by condition, mean (SD) reliability by domain, and convergence, divergence and E-BFMI rates by score type and method.
3. Sets the estimates of non-converged Bayesian fits to `NA`, then computes bias and percent bias of the standardized estimates against the true β, and the change in |bias| relative to OLS (raw) on the same scores in the same replication (plausible values are compared with OLS on EAP scores).
4. Saves figures to `Manuscript/Figures/` (created if missing) as PDF and PNG.

Each figure in the first group is drawn twice, with suffix `-EAP` (methods on EAP scores) and `-RI` (methods on re-inflated scores). Both include OLS (PV) for reference.

| File | Content |
|---|---|
| `Reject-VS-<EAP\|RI>` | Percentage of acceptable (converged) Bayesian fits in the visuospatial regressions |
| `Bias-VS-<EAP\|RI>` | Bias, regressions involving visuospatial |
| `PctBias-VS-<EAP\|RI>` | Percent bias (grey band = ±10%), regressions involving visuospatial |
| `Bias-NoVS-<EAP\|RI>` | Bias, memory / language / executive functioning regressions |
| `PctBias-NoVS-<EAP\|RI>` | Percent bias, memory / language / executive functioning regressions |
| `RelBias-VS-<EAP\|RI>`, `RelBias-NoVS-<EAP\|RI>` | Change in absolute bias relative to OLS (raw) on the same scores |
| `PctBias-Compare-<VS\|NoVS>-N<n>` | Percent bias of each method on EAP vs. re-inflated scores, side by side, one figure per sample size |

## Requirements

- **R** with these packages: `pacman` (loads the rest), `callr`, `brms`, `cmdstanr`, `mirt`, `psych`, `MASS`, `posterior`, `data.table`, `dplyr`, `tidyr`, `purrr`, `magrittr`, `readr`, `stringr`, `forcats`, `progress`, `ggplot2`, `cowplot`, `patchwork`.
- **CmdStan.** `cmdstanr` is not on CRAN; install it from the Stan R-universe and then install CmdStan:
  ```r
  install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
  cmdstanr::install_cmdstan()
  ```
- **Compute.** The full run is long, and about twice as long as the EAP-only version, because every Bayesian model is fitted to both score types (64 Bayesian fits per condition). Each Bayesian fit runs 4 chains on 4 cores, and `max_jobs` sets how many iterations run at once; the default uses all but 4 of the machine's cores.

Record `sessionInfo()` and `cmdstanr::cmdstan_version()` for any run you report. Package and CmdStan versions are not pinned in this repository.

## Notes

- **Plausible-value standardization in the earlier run.** The EAP-only run standardized the OLS (PV) estimate with the SD of the EAP scores of the predictor instead of the SD of its plausible values. EAP scores are shrunk, so this understated the standardized PV estimates, most of all for visuospatial (EAP SD ≈ 0.75 against plausible-value SD ≈ 1). In iteration 1, for example, the standardized estimate for Memory ~ Visuospatial at N = 500, β = .5 was .21 and is .28 when corrected. The current code and `convertOldOutput.R` use the plausible-value SD.

- `compileResults.R` predates the current pipeline. It does not include the Cronbach's alpha disattenuation condition, uses older method labels, and numbers iterations by their position in the file list rather than by filename, so the iteration it attaches to each row (and to each reliability lookup) may be wrong. Use `plots-for-manuscript.R` for any reported results.

## References

Lai, M. H. C., & Hsiao, Y.-Y. (2022). Two-stage path analysis with definition variables: An alternative framework to account for measurement error. *Psychological Methods, 27*(4), 568–588. https://doi.org/10.1037/met0000410
