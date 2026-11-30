# convertOldOutput.R
#
# One-time conversion of the earlier EAP-only run into the current output
# format, so it can be analysed together with the re-inflated results from
# doReinflated.R.
#
# Reads (left untouched):
#   output/simulation<N>.Rds   earlier results: a list of 8 wide tibbles
#   simdata/                   the datasets those results were fitted to
#   logs/nuts_diagnostics.tsv  sampler diagnostics, where available
# Writes:
#   output_eap/simulation<N>.Rds  list(conditions, reliability, estimates), as
#                                 written by doSimulations.R, with score = "EAP"
#                                 and score = "PV" rows
#
# What is recomputed rather than copied:
#   * Reliabilities (EAP and re-inflated empirical reliability, Cronbach's
#     alpha) and the two disattenuated OLS estimates, from simdata/, with the
#     same code as the current pipeline (src/reliability.R).
#   * The standardized plausible-value estimate. The earlier code standardized
#     it with the SD of the EAP scores; it is recomputed with the SD of the
#     plausible values, as the current code does. The unstandardized slope and
#     residual SD are unchanged.
# Everything else (OLS and Bayesian estimates, intercepts, residual SDs, latent
# SDs, P(b < 0), convergence flags) is copied. The standardized OLS estimate is
# checked against a recomputation from simdata/ and the script stops if they
# disagree. iter_used and attempts were not saved by the earlier run and are NA.
#
# Run once from the project root:  source("convertOldOutput.R")
# Resumable: iterations already in output_eap/ are skipped.

library(pacman)
p_load(dplyr, tidyr, purrr, readr, stringr, data.table, psych, mirt)

source("src/simulateMirtFscores.R")   # reinflate()
source("src/reliability.R")           # computeReliability(), readItemNames(), addReinflated(), simdataFile()

in_dir  <- "output"
out_dir <- "output_eap"
dir.create(out_dir, showWarnings = FALSE)

item_names <- readItemNames()

regressions <- tibble::tribble(
  ~regression,  ~y,    ~x,
  "mem_on_v",   "Mem", "VS",
  "v_on_mem",   "VS",  "Mem",
  "l_on_mem",   "Lan", "Mem",
  "ef_on_mem",  "EF",  "Mem",
  "mem_on_l",   "Mem", "Lan",
  "mem_on_ef",  "Mem", "EF",
  "l_on_ef",    "Lan", "EF",
  "ef_on_l",    "EF",  "Lan"
)
old_sd_col <- c(Mem = "sd_mem_fs", VS = "sd_vs_fs", Lan = "sd_lan_fs", EF = "sd_ef_fs")

# Same condition numbering as doSimulations.R
condition_grid <- expand_grid(N = c(100, 500), beta = c(.25, .5)) %>%
  mutate(condition = row_number())


# Sampler diagnostics -----------------------------------------------------
# One row per fit; if an iteration was run more than once, the last row wins.

diag_file <- "logs/nuts_diagnostics.tsv"
if (file.exists(diag_file)) {
  diags <- fread(diag_file) %>%
    as_tibble() %>%
    mutate(method = paste0("brm_", model),
           y = sub("_FS$", "", y),
           x = sub("_FS$", "", x)) %>%
    group_by(inum, y, x, method) %>%
    slice_tail(n = 1) %>%
    ungroup() %>%
    select(inum, y, x, method, n_divergent, prop_divergent,
           n_max_treedepth, min_ebfmi, n_low_ebfmi)
} else {
  warning("No ", diag_file, "; sampler diagnostics will be NA.")
  diags <- tibble(inum = character(), y = character(), x = character(), method = character(),
                  n_divergent = numeric(), prop_divergent = numeric(),
                  n_max_treedepth = numeric(), min_ebfmi = numeric(), n_low_ebfmi = numeric())
}


# Convert one iteration ---------------------------------------------------

std <- function(b, sd_x, sig) b * sd_x / sqrt(b^2 * sd_x^2 + sig^2)

convert_one <- function(sim_id) {

  old <- readRDS(file.path(in_dir, paste0("simulation", sim_id, ".Rds")))

  conditions <- condition_grid %>%
    mutate(sim = sim_id, calibration_failed = FALSE) %>%
    select(sim, condition, N, beta, calibration_failed)

  est_out <- list()
  rel_out <- list()

  for (k in seq_len(nrow(conditions))) {
    cn <- conditions[k, ]
    f  <- simdataFile(sim_id, cn$N, cn$beta)
    if (!file.exists(f)) {
      conditions$calibration_failed[k] <- TRUE
      next
    }
    dat <- addReinflated(as.data.frame(fread(f)))
    rel <- computeReliability(dat, item_names)
    relv <- function(domain, what) rel[[what]][rel$domain == domain]
    rel_out[[k]] <- bind_cols(cn[, c("sim", "condition", "N", "beta")], rel)

    for (r in seq_len(nrow(regressions))) {
      reg <- regressions[r, ]
      w <- old[[reg$regression]] %>%
        filter(N == cn$N, abs(beta - cn$beta) < 1e-8) %>%
        mutate(across(everything(), unname))
      if (nrow(w) != 1) stop(sprintf("simulation%s %s N=%s beta=%s: expected 1 row, found %d",
                                     sim_id, reg$regression, cn$N, cn$beta, nrow(w)))

      sd_fs <- w[[old_sd_col[[reg$x]]]]
      sd_pv <- sd(dat[[paste0(reg$x, "_PV")]])

      # Check: the stored standardized OLS estimate matches the simdata file
      chk <- std(w$lm_est, sd(dat[[paste0(reg$x, "_FS")]]), w$lm_sig)
      if (abs(chk - w$lm_est_st) > 1e-6) {
        stop(sprintf("simulation%s %s N=%s beta=%s: stored lm_est_st %.6f does not match simdata (%.6f)",
                     sim_id, reg$regression, cn$N, cn$beta, w$lm_est_st, chk))
      }

      row <- function(score, method, est, int, sig_y, sd_x, pp_lt0 = NA_real_, pass = TRUE,
                      est_st = std(est, sd_x, sig_y)) {
        tibble(score = score, method = method, est = est, est_st = est_st, int = int,
               sig_y = sig_y, sd_x = sd_x, pp_lt0 = pp_lt0, pass = pass,
               iter_used = NA_real_, attempts = NA_real_)
      }

      lm_row <- row("EAP", "lm", w$lm_est, w$lm_int, w$lm_sig, sd_fs, est_st = w$lm_est_st)
      dis <- function(method, what) {
        d <- lm_row
        d$method <- method
        d$est    <- NA_real_
        d$est_st <- lm_row$est_st / sqrt(relv(reg$y, what) * relv(reg$x, what))
        d
      }

      rows <- bind_rows(
        row("PV", "pv", w$pv_est, w$pv_int, w$pv_sig, sd_pv),
        lm_row,
        dis("lm_dis_er", "rel_eap"),
        dis("lm_dis_alpha", "alpha"),
        row("EAP", "brm_nome", w$brm_nome_est, w$brm_nome_int, w$brm_nome_sig, sd_fs,
            w$brm_nome_pp_lt0, w$brm_nome_pass, w$brm_nome_est_st),
        row("EAP", "brm_wmey", w$brm_wmey_est, w$brm_wmey_int, w$brm_wmey_sig, sd_fs,
            w$brm_wmey_pp_lt0, w$brm_wmey_pass, w$brm_wmey_est_st),
        row("EAP", "brm_wmex", w$brm_wmex_est, w$brm_wmex_int_y, w$brm_wmex_sig_y, w$brm_wmex_sig_x,
            w$brm_wmex_pp_lt0, w$brm_wmex_pass, w$brm_wmex_est_st),
        row("EAP", "brm_wmexy", w$brm_wmexy_est, w$brm_wmexy_int_y, w$brm_wmexy_sig_y, w$brm_wmexy_sig_x,
            w$brm_wmexy_pp_lt0, w$brm_wmexy_pass, w$brm_wmexy_est_st)
      )

      est_out[[length(est_out) + 1]] <- bind_cols(
        cn[, c("sim", "condition", "N", "beta")],
        reg,
        rows
      )
    }
  }

  estimates <- bind_rows(est_out) %>%
    mutate(inum = paste0(sim, "_", condition)) %>%
    left_join(diags, by = c("inum", "y", "x", "method")) %>%
    select(-inum)

  list(conditions  = conditions,
       reliability = bind_rows(rel_out),
       estimates   = estimates)
}


# Run ---------------------------------------------------------------------

files   <- list.files(in_dir, pattern = "^simulation[0-9]+\\.Rds$")
sim_ids <- sort(as.integer(str_extract(files, "[0-9]+")))
todo    <- sim_ids[!file.exists(file.path(out_dir, paste0("simulation", sim_ids, ".Rds")))]

message(sprintf("%d earlier iterations found; %d to convert.", length(sim_ids), length(todo)))

t0 <- Sys.time()
for (j in seq_along(todo)) {
  s <- todo[j]
  saveRDS(convert_one(s), file.path(out_dir, paste0("simulation", s, ".Rds")))
  if (j %% 100 == 0 || j == length(todo)) {
    message(sprintf("  %d / %d converted (%.1f min)", j, length(todo),
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}
