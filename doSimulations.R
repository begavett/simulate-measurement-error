# This file runs one iteration of the simulation: linear regressions that show how
# results differ when accounting for vs. not accounting for measurement error in
# IVs and DVs. Manipulated parameters are the sample size and the true correlation
# between X and Y. Y and X are permuted into 8 regression models:
# Memory ~ Visuospatial      Visuospatial ~ Memory
# Language ~ Memory          Memory ~ Language
# Executive ~ Memory         Memory ~ Executive
# Language ~ Executive       Executive ~ Language
#
# Based on work from Paul Crane's lab, Memory is highly reliable, Visuospatial is a
# poor scale (so it appears only in the Memory pairings), and Language and
# Executive are decent scales, but not as good as Memory.
#
# Every EAP-based method is run on two versions of the factor scores:
#   EAP : traditional EAP factor scores, with person-specific standard errors
#   RI  : "re-inflated" EAP scores, score / (1 - SE^2) (see src/simulateMirtFscores.R)
# Methods (see src/runModels.R): OLS; OLS disattenuated with empirical reliability;
# OLS disattenuated with Cronbach's alpha; Bayesian regression with no correction,
# with correction on Y, on X, and on X and Y. OLS on a single plausible value is
# run once, as it does not use EAP scores.
#
# parallelizeSimulations.R runs this file once per iteration, replacing the
# placeholder iteration number below.

iteration_number <- 999999999 # DO NOT EDIT

# Initialize --------------------------------------------------------------

library(pacman)
p_load(dplyr, tidyr, magrittr, psych, mirt, data.table, 
       readr, progress, stringr, purrr, posterior, brms)

dir.create("output", showWarnings = FALSE)
dir.create("simdata", showWarnings = FALSE)
dir.create("logs", showWarnings = FALSE)

# Reproducibility: parallelizeSimulations.R rewrites iteration_number per job,
# but each job is a fresh R session, so the seed must be set here.
set.seed(iteration_number)

# Persist compiled Stan executables ACROSS sessions. Without this, cmdstanr
# writes to tempdir() and every session recompiles from scratch.
dir.create("stan_cache", showWarnings = FALSE)
options(cmdstanr_write_stan_file_dir = "stan_cache")

# Function to generate simulated item responses and use them to generate
# person-specific EAP factor scores, standard errors, re-inflated scores and
# plausible values for all four domains
source("src/simulateMirtFscores.R")

# Reliability of each domain's scores (empirical, for EAP and re-inflated scores,
# and Cronbach's alpha), used by the disattenuation corrections
source("src/reliability.R")

# Function to fit and summarize all regression models for one dataset
source("src/runModels.R")

# Compile each Stan model structure ONCE for this session. Every model fit below
# is update(..., recompile = FALSE) against these. The backend can be changed
# with options(SIM_BACKEND = "rstan") before running, e.g. for testing.
protos <- buildProtos(seed = as.integer(iteration_number) %% 100000L,
                      backend = getOption("SIM_BACKEND", "cmdstanr"))


# Import and Compute Item Parameters --------------------------------------------------

## Memory --------------------------------------------------

Thresholds_M <- read_csv("data/b_m.csv")
RecodedItemName_M <- read_csv("data/RecodedItemName_m.csv")
Loadings_M <- read_csv("data/a_m.csv")

item_pars_M <- traditional2mirt(bind_cols(Loadings_M, Thresholds_M), 
                                "graded", 
                                ncat = ncol(Thresholds_M) + 1) %>%
  bind_cols(RecodedItemName_M) %>%
  filter(!str_detect(RecodedItemName, "^rav.+b$"))

RecodedItemName_M <- data.frame(RecodedItemName = item_pars_M$RecodedItemName)

item_pars_M <- item_pars_M %>%
  select(-RecodedItemName)

itemtypes_M <- item_pars_M %>%
  select(starts_with("d")) %>%
  rowwise() %>%
  mutate(nThresh = sum(!is.na(c_across(everything())))) %>%
  ungroup() %>%
  mutate(itemtype = ifelse(nThresh == 1, "dich", "graded")) %>%
  pull(itemtype)

## Visuospatial --------------------------------------------------

Thresholds_V <- read_csv("data/b_v.csv") %>% 
  select(where(\(x) any(!is.na(x))))
RecodedItemName_V <- read_csv("data/ItemStudyName_v.csv")
Loadings_V <- read_csv("data/a_v.csv")

item_pars_V <- traditional2mirt(bind_cols(Loadings_V, Thresholds_V), 
                                "graded", 
                                ncat = ncol(Thresholds_V) + 1)

itemtypes_V <- Thresholds_V %>%
  rowwise() %>%
  mutate(nThresh = sum(!is.na(c_across(everything())))) %>%
  ungroup() %>%
  mutate(itemtype = ifelse(nThresh == 1, "dich", "graded")) %>%
  pull(itemtype)

## Language --------------------------------------------------

Thresholds_L <- read_csv("data/b_l.csv") %>% 
  select(where(\(x) any(!is.na(x))))
RecodedItemName_L <- read_csv("data/ItemStudyName_l.csv")
Loadings_L <- read_csv("data/a_l.csv")

item_pars_L <- traditional2mirt(bind_cols(Loadings_L, Thresholds_L), 
                                "graded", 
                                ncat = ncol(Thresholds_L) + 1)

itemtypes_L <- Thresholds_L %>%
  rowwise() %>%
  mutate(nThresh = sum(!is.na(c_across(everything())))) %>%
  ungroup() %>%
  mutate(itemtype = ifelse(nThresh == 1, "dich", "graded")) %>%
  pull(itemtype)

## Executive --------------------------------------------------

Thresholds_E <- read_csv("data/b_e.csv") %>% 
  select(where(\(x) any(!is.na(x))))
RecodedItemName_E <- read_csv("data/ItemStudyName_e.csv")
Loadings_E <- read_csv("data/a_e.csv")

item_pars_E <- traditional2mirt(bind_cols(Loadings_E, Thresholds_E), 
                                "graded", 
                                ncat = ncol(Thresholds_E) + 1)

itemtypes_E <- Thresholds_E %>%
  rowwise() %>%
  mutate(nThresh = sum(!is.na(c_across(everything())))) %>%
  ungroup() %>%
  mutate(itemtype = ifelse(nThresh == 1, "dich", "graded")) %>%
  pull(itemtype)


# Set up Simulation Parameters --------------------------------------------

list_N <- c(100, 500) # List of sample sizes to simulate
list_beta <- c(.25, .5) # List of "true" betas (y ~ x) to simulate
num_sims <- 1 #DO NOT EDIT 

conditions <- expand_grid(sim = iteration_number,
                          N = list_N,
                          beta = list_beta) %>%
  mutate(condition = row_number(),
         calibration_failed = FALSE)

item_names <- list(Mem = as.character(RecodedItemName_M$RecodedItemName),
                   VS  = as.character(RecodedItemName_V$ItemStudyName),
                   Lan = as.character(RecodedItemName_L$ItemStudyName),
                   EF  = as.character(RecodedItemName_E$ItemStudyName))


# Run Simulated Models ----------------------------------------------------

estimates     <- vector("list", nrow(conditions))
reliabilities <- vector("list", nrow(conditions))

pb <- progress_bar$new(
  format = "  running simulation :current of :total [:bar] :percent eta: :eta",
  total = nrow(conditions), clear = FALSE, width= 60)

for (i in 1:nrow(conditions)) {
  
  tempdata <- simulateMirtFscores(.sample_size = conditions$N[i], 
                                  .true_beta = conditions$beta[i], 
                                  .item_pars = list(mem = item_pars_M, 
                                                    vs = item_pars_V,
                                                    lan = item_pars_L, 
                                                    ef = item_pars_E),
                                  .item_types = list(mem = itemtypes_M, 
                                                     vs = itemtypes_V,
                                                     lan = itemtypes_L, 
                                                     ef = itemtypes_E),
                                  .item_names = list(mem = item_names$Mem,
                                                     vs = item_names$VS,
                                                     lan = item_names$Lan,
                                                     ef = item_names$EF),
                                  .sim_id = paste0(iteration_number, "_", i))
  
  if (is.null(tempdata)) {
    message("Skipping condition ", i, " of iteration ", iteration_number,
            " -- item calibration or scoring failed.")
    conditions$calibration_failed[i] <- TRUE
    pb$tick()
    next
  }
  
  fwrite(tempdata, paste0("simdata/simdata_", iteration_number, "_N=", conditions$N[i], "_B=", conditions$beta[i], ".csv"))
  
  rel <- computeReliability(tempdata, item_names)
  
  est <- runModels(data_in = tempdata,
                   rel = rel,
                   inum = paste0(iteration_number, "_", i),
                   .iter = 2000, 
                   min_ess = 400, 
                   max_rhat = 1.05, 
                   increment_iter_by = 4000, 
                   max_iter = 10000,
                   protos = protos)
  
  keys <- conditions[i, c("sim", "condition", "N", "beta")]
  estimates[[i]]     <- bind_cols(keys, est)
  reliabilities[[i]] <- bind_cols(keys, rel)
  
  rm(tempdata, est, rel)
  gc()
  pb$tick()
  
}


# Save Results ------------------------------------------------------------
# One file per iteration, a list of three data frames:
#   conditions  : one row per N x beta condition, with calibration_failed
#   reliability : one row per condition x domain (score means/SDs, reliabilities)
#   estimates   : one row per condition x regression x score type x method

saveRDS(list(conditions  = conditions,
             reliability = bind_rows(reliabilities),
             estimates   = bind_rows(estimates)),
        paste0("output/simulation", iteration_number, ".Rds")) # DO NOT EDIT
