# doReinflated.R
#
# Runs ONE iteration of the re-inflated-score models on the datasets an earlier
# run already saved in simdata/. Nothing is simulated or recalibrated: for each
# N x beta condition it
#   1. reads simdata/simdata_<iteration>_N=<n>_B=<beta>.csv,
#   2. adds re-inflated scores, EAP / (1 - SE^2) (src/simulateMirtFscores.R),
#   3. computes reliabilities (src/reliability.R),
#   4. fits every method to the re-inflated scores only (src/runModels.R),
# and saves output_ri/simulation<iteration>.Rds in the same format as
# doSimulations.R writes (conditions, reliability, estimates), but with
# score = "RI" rows only.
#
# Use it together with convertOldOutput.R, which turns the earlier run's EAP
# and plausible-value results into the same format (output_eap/). The two sets
# then come from the same simulated datasets, so the EAP vs. re-inflated
# comparison is paired. Run it through parallelizeSimulations.R with
# mode <- "ri_only".
#
# Seeds match doSimulations.R: each condition's Stan seed comes from
# "<iteration>_<condition>", with conditions numbered in the same order.

iteration_number <- 999999999 # DO NOT EDIT

# Initialize --------------------------------------------------------------

library(pacman)
p_load(dplyr, tidyr, magrittr, psych, mirt, data.table,
       readr, progress, stringr, purrr, posterior, brms)

out_dir <- "output_ri"
log_dir <- "logs_ri"
dir.create(out_dir, showWarnings = FALSE)
dir.create(log_dir, showWarnings = FALSE)

set.seed(iteration_number)

# Persist compiled Stan executables across sessions (shared with doSimulations.R)
dir.create("stan_cache", showWarnings = FALSE)
options(cmdstanr_write_stan_file_dir = "stan_cache")

source("src/simulateMirtFscores.R")   # reinflate()
source("src/reliability.R")           # computeReliability(), readItemNames(), addReinflated(), simdataFile()
source("src/runModels.R")             # buildProtos(), runModels()

# Compile only the four re-inflated model structures
protos <- buildProtos(seed = as.integer(iteration_number) %% 100000L,
                      backend = getOption("SIM_BACKEND", "cmdstanr"),
                      scores = "RI")

item_names <- readItemNames()


# Conditions (same order as doSimulations.R) ------------------------------

list_N    <- c(100, 500)
list_beta <- c(.25, .5)

conditions <- expand_grid(sim = iteration_number,
                          N = list_N,
                          beta = list_beta) %>%
  mutate(condition = row_number(),
         calibration_failed = FALSE)


# Fit the re-inflated models ----------------------------------------------

estimates     <- vector("list", nrow(conditions))
reliabilities <- vector("list", nrow(conditions))

for (i in 1:nrow(conditions)) {

  f <- simdataFile(iteration_number, conditions$N[i], conditions$beta[i])

  # No saved dataset means the original run skipped this condition
  # (item calibration failed), so it is skipped here too.
  if (!file.exists(f)) {
    message("No saved dataset for condition ", i, " (", f, "); skipping.")
    conditions$calibration_failed[i] <- TRUE
    next
  }

  tempdata <- tryCatch(addReinflated(as.data.frame(fread(f))),
                       error = function(e) {
                         cat(sprintf("%s\t%s\tN=%s\tbeta=%s\tscoring\tdegenerate_items=none\t%s\n",
                                     format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                                     paste0(iteration_number, "_", i),
                                     conditions$N[i], conditions$beta[i],
                                     gsub("[\r\n\t]+", " ", conditionMessage(e))),
                             file = file.path(log_dir, "reinflation_failures.tsv"), append = TRUE)
                         NULL
                       })
  if (is.null(tempdata)) {
    message("Re-inflation failed for condition ", i, "; skipping.")
    conditions$calibration_failed[i] <- TRUE
    next
  }

  rel <- computeReliability(tempdata, item_names)

  est <- runModels(data_in = tempdata,
                   rel = rel,
                   inum = paste0(iteration_number, "_", i),
                   .iter = 2000,
                   min_ess = 400,
                   max_rhat = 1.05,
                   increment_iter_by = 4000,
                   max_iter = 10000,
                   protos = protos,
                   scores = "RI",
                   include_pv = FALSE,
                   log_dir = log_dir)

  keys <- conditions[i, c("sim", "condition", "N", "beta")]
  estimates[[i]]     <- bind_cols(keys, est)
  reliabilities[[i]] <- bind_cols(keys, rel)

  rm(tempdata, est, rel)
  gc()
}


# Save Results ------------------------------------------------------------

saveRDS(list(conditions  = conditions,
             reliability = bind_rows(reliabilities),
             estimates   = bind_rows(estimates)),
        file.path(out_dir, paste0("simulation", iteration_number, ".Rds"))) # DO NOT EDIT
