# runModels.R
#
# Fits every regression model to one simulated dataset and returns a tidy data
# frame of estimates: one row per regression x score type x method.
#
# Score types
#   EAP : EAP factor scores and their posterior SDs, as returned by mirt.
#         EAP scores are shrunk toward the prior mean, so their error is
#         correlated with the true score rather than classical.
#   RI  : "re-inflated" EAP scores, score / (1 - SE^2) with SE / sqrt(1 - SE^2)
#         (Lai & Hsiao, 2022; suggested by J. Uanhoro in PR #1). Their error is
#         classical: true score plus independent error. See simulateMirtFscores.R.
#   PV  : one plausible value per person (OLS only; not EAP-based).
#
# Methods, fitted to both EAP and RI scores unless noted
#   lm           OLS, no correction
#   lm_dis_er    lm, disattenuated with empirical reliability   (computed, not fitted)
#   lm_dis_alpha lm, disattenuated with Cronbach's alpha        (computed, not fitted)
#   pv           OLS on plausible values                        (PV only)
#   brm_nome     Bayesian regression, no correction
#   brm_wmey     Bayesian, measurement error in Y
#   brm_wmex     Bayesian, measurement error in X
#   brm_wmexy    Bayesian, measurement error in X and Y
#
# The EAP Bayesian models are the original specifications (mi() with each
# person's SE). The RI Bayesian models are J. Uanhoro's specifications:
#   * Y-corrected: resp_se(sy_se, sigma = TRUE), so the residual SD excludes the
#     known measurement error.
#   * X-corrected: a latent x with its own normal model, linked to the observed
#     re-inflated score by a coefficient fixed at 1 and no intercept
#     (sx = 1 * x + error with SD sx_se), so x carries the scale and mean of
#     the observed score. The latent x then predicts y.
#
# Speed: model formulas use generic column names (sy, sx, sy_se, sx_se, x), so
# each model structure compiles once per session in buildProtos() and every
# later fit is update(..., recompile = FALSE).
#
# Convergence: every R-hat <= max_rhat and every bulk/tail ESS >= min_ess,
# escalating .iter -> .iter + increment_iter_by -> ... while <= max_iter.
# Parameters fixed by a constant prior (the RI models' coefficient of 1 and
# error SD of 0) have no R-hat or ESS, so missing values are ignored.


# ---- Model specifications -----------------------------------------------

model_specs <- function() {
  require(brms)
  # Re-inflated X correction: observed sx = latent x + classical error
  # (loading fixed at 1 by the constant prior below)
  ri_sx <- bf(sx | resp_se(sx_se) ~ 0 + mi(x))
  ri_x  <- bf(x | mi() ~ 1)
  list(
    EAP = list(
      brm_nome  = list(f = bf(sy ~ sx)),
      brm_wmey  = list(f = bf(sy | mi(sy_se) ~ sx)),
      brm_wmex  = list(f = bf(sy ~ mi(sx)) + bf(sx | mi(sx_se) ~ 1) +
                         set_rescor(rescor = FALSE)),
      brm_wmexy = list(f = bf(sy | mi(sy_se) ~ mi(sx)) + bf(sx | mi(sx_se) ~ 1) +
                         set_rescor(rescor = FALSE))
    ),
    RI = list(
      brm_nome  = list(f = bf(sy ~ sx)),
      brm_wmey  = list(f = bf(sy | resp_se(sy_se, sigma = TRUE) ~ sx)),
      brm_wmex  = list(f = bf(sy ~ mi(x)) + ri_sx + ri_x + set_rescor(rescor = FALSE),
                       prior = prior(constant(1), class = "b", resp = "sx")),
      brm_wmexy = list(f = bf(sy | resp_se(sy_se, sigma = TRUE) ~ mi(x)) + ri_sx + ri_x +
                         set_rescor(rescor = FALSE),
                       prior = prior(constant(1), class = "b", resp = "sx"))
    )
  )
}

# Names of the parameters needed from each fitted model. Looked up by name,
# never by position, because position depends on the model structure.
#   slope : regression of y on x
#   int   : intercept of y
#   sig_y : residual SD of y (latent y when Y is corrected)
#   sd_x  : model-estimated SD of latent x, or NA to use the sample SD of sx
param_names <- function(score, method) {
  if (method %in% c("brm_nome", "brm_wmey")) {
    return(c(slope = "b_sx", int = "b_Intercept", sig_y = "sigma", sd_x = NA))
  }
  if (score == "EAP") {
    return(c(slope = "bsp_sy_misx", int = "b_sy_Intercept", sig_y = "sigma_sy", sd_x = "sigma_sx"))
  }
  c(slope = "bsp_sy_mix", int = "b_sy_Intercept", sig_y = "sigma_sy", sd_x = "sigma_x")
}


# ---- Prototype models ---------------------------------------------------
# Compile each model structure ONCE per R session and pass the result to
# runModels() via `protos`.

buildProtos <- function(seed = 1, n_proto = 50, backend = "cmdstanr",
                        scores = c("EAP", "RI")) {
  require(brms)
  d0 <- data.frame(
    sy    = rnorm(n_proto),
    sx    = rnorm(n_proto),
    sy_se = runif(n_proto, 0.2, 0.5),
    sx_se = runif(n_proto, 0.2, 0.5),
    x     = NA_real_
  )
  specs <- model_specs()[scores]
  mk <- function(s) {
    brm(s$f, data = d0, prior = s$prior, chains = 1, iter = 200, warmup = 100,
        silent = 2, refresh = 0, backend = backend, seed = seed)
  }
  protos <- lapply(specs, function(score_specs) lapply(score_specs, mk))
  protos
}


# ---- Sampler diagnostics ------------------------------------------------

diagnose_fit <- function(fit, max_treedepth = 10L) {
  np  <- brms::nuts_params(fit)
  div <- np$Value[np$Parameter == "divergent__"]
  td  <- np$Value[np$Parameter == "treedepth__"]
  en  <- np[np$Parameter == "energy__", ]

  # E-BFMI per chain: mean squared energy step / marginal energy variance
  ebfmi <- vapply(split(en$Value, en$Chain), function(x) {
    if (length(x) < 2L || var(x) == 0) return(NA_real_)
    (sum(diff(x)^2) / (length(x) - 1L)) / var(x)
  }, numeric(1))

  data.frame(
    n_divergent     = sum(div),
    prop_divergent  = mean(div),
    n_max_treedepth = sum(td >= max_treedepth),
    min_ebfmi       = suppressWarnings(min(ebfmi, na.rm = TRUE)),
    n_low_ebfmi     = sum(ebfmi < 0.3, na.rm = TRUE)
  )
}


# ---- Fit with convergence retries ---------------------------------------

fitWithRetry <- function(proto, newdata, seed, .iter, increment_iter_by,
                         max_iter, min_ess, max_rhat, label) {

  cat(paste0("\n\n# ", label, " ---------------------------------------------------------------------\n"))

  refit <- function(f, it) {
    update(f, newdata = newdata, chains = 4, cores = 4,
           iter = it, recompile = FALSE,
           silent = 2, refresh = 0, seed = seed,
           control = list(adapt_delta = 0.95, max_treedepth = 12))
  }

  get_rhat <- function(f) brms::rhat(f)
  get_ess  <- function(f) {
    s <- summary(f)
    c(s$fixed$Bulk_ESS, s$fixed$Tail_ESS, s$spec_pars$Bulk_ESS, s$spec_pars$Tail_ESS)
  }
  not_converged <- function(r, e) {
    any(r > max_rhat, na.rm = TRUE) || any(e < min_ess, na.rm = TRUE)
  }

  it   <- .iter
  att  <- 1
  pass <- TRUE
  fit  <- refit(proto, it)
  cat(paste0("\n## Attempt ", att, " ---------------------------------------------------------------------\n"))
  print(fit)

  while (not_converged(get_rhat(fit), get_ess(fit))) {
    if (it + increment_iter_by > max_iter) {
      pass <- FALSE
      break
    }
    it  <- it + increment_iter_by
    att <- att + 1
    cat(paste0("\n\n## Attempt ", att, " ---------------------------------------------------------------------\n"))
    fit <- refit(fit, it)
    print(fit)
  }

  list(fit = fit, pass = pass, iter_used = it, attempts = att)
}


# ---- Extract one Bayesian fit -------------------------------------------

summarise_brm <- function(res, score, method, sx) {
  fit <- res$fit
  nm  <- param_names(score, method)
  ps  <- brms::posterior_summary(fit)
  need <- na.omit(nm)
  missing <- setdiff(need, rownames(ps))
  if (length(missing)) {
    stop(sprintf("%s/%s: parameter(s) not found: %s. Available: %s",
                 score, method, paste(missing, collapse = ", "),
                 paste(head(rownames(ps), 12), collapse = ", ")))
  }
  b     <- ps[nm[["slope"]], "Estimate"]
  sig_y <- ps[nm[["sig_y"]], "Estimate"]
  sd_x  <- if (is.na(nm[["sd_x"]])) sd(sx) else ps[nm[["sd_x"]], "Estimate"]
  draws <- posterior::as_draws_df(fit, variable = nm[["slope"]])[[nm[["slope"]]]]

  data.frame(
    score = score, method = method,
    est = b,
    est_st = b * sd_x / sqrt(b^2 * sd_x^2 + sig_y^2),
    int = ps[nm[["int"]], "Estimate"],
    sig_y = sig_y, sd_x = sd_x,
    pp_lt0 = mean(draws < 0),
    pass = res$pass, iter_used = res$iter_used, attempts = res$attempts,
    diagnose_fit(fit)
  )
}

summarise_lm <- function(fit, score, method, sx) {
  b     <- unname(coef(fit)[2])
  sig_y <- stats::sigma(fit)
  sd_x  <- sd(sx)
  data.frame(
    score = score, method = method,
    est = b,
    est_st = b * sd_x / sqrt(b^2 * sd_x^2 + sig_y^2),
    int = unname(coef(fit)[1]),
    sig_y = sig_y, sd_x = sd_x,
    pp_lt0 = NA_real_,
    pass = TRUE, iter_used = NA_real_, attempts = NA_real_
  )
}


# ---- Main ---------------------------------------------------------------

# data_in    : one simulated dataset from simulateMirtFscores()
# rel        : data frame with columns domain, rel_eap, rel_ri, alpha
#              (see src/reliability.R)
# scores     : which score types to fit ("EAP", "RI" or both). protos must
#              contain every score type listed.
# include_pv : fit OLS on plausible values?
# log_dir    : folder for the printed model summaries
runModels <- function(data_in, rel, inum = 1, .iter = 2000, min_ess = 400, max_rhat = 1.05,
                      increment_iter_by = 4000, max_iter = 10000,
                      log_file = "runModels_log", protos = NULL,
                      scores = c("EAP", "RI"), include_pv = TRUE,
                      log_dir = "logs") {

  inum_seed <- as.integer(sub("_", "", inum)) %% 100000L
  if (is.na(inum_seed)) stop("inum_seed is NA -- check iteration_number / inum")

  require(dplyr)
  require(brms)

  if (is.null(protos)) {
    warning("No prototypes supplied; compiling now. Build once per session and pass via `protos` for speed.")
    protos <- buildProtos(seed = inum_seed, scores = scores)
  }
  if (!all(scores %in% names(protos))) {
    stop("protos has no models for: ", paste(setdiff(scores, names(protos)), collapse = ", "))
  }

  dir.create(log_dir, showWarnings = FALSE)
  sink(file.path(log_dir, paste0(log_file, "_", inum, ".txt")))
  on.exit(sink(), add = TRUE)

  relv <- function(domain, what) rel[[what]][rel$domain == domain]

  estimate_models <- function(yd, xd) {

    out <- list()

    # Plausible values: one OLS fit, not EAP-based
    if (include_pv) {
      cat(paste0("\n\n# ", yd, " ~ ", xd, " | LM - Plausible Values ----------------------------------------\n"))
      d_pv <- data.frame(sy = data_in[[paste0(yd, "_PV")]], sx = data_in[[paste0(xd, "_PV")]])
      pv_fit <- lm(sy ~ sx, data = d_pv)
      print(summary(pv_fit))
      out[["pv"]] <- summarise_lm(pv_fit, "PV", "pv", d_pv$sx)
    }

    for (score in scores) {
      suf <- if (score == "EAP") "_FS" else "_RI"
      d <- data.frame(
        sy    = data_in[[paste0(yd, suf)]],
        sy_se = data_in[[paste0(yd, suf, "_SE")]],
        sx    = data_in[[paste0(xd, suf)]],
        sx_se = data_in[[paste0(xd, suf, "_SE")]]
      )
      if (score == "RI") d$x <- NA_real_

      # OLS and the two disattenuation corrections
      cat(paste0("\n\n# ", yd, " ~ ", xd, " | LM - ", score, " ----------------------------------------\n"))
      lm_fit <- lm(sy ~ sx, data = d)
      print(summary(lm_fit))
      lm_row <- summarise_lm(lm_fit, score, "lm", d$sx)
      out[[paste(score, "lm")]] <- lm_row

      rel_col <- if (score == "EAP") "rel_eap" else "rel_ri"
      for (dis in list(c("lm_dis_er", rel_col), c("lm_dis_alpha", "alpha"))) {
        r_xy <- sqrt(relv(yd, dis[2]) * relv(xd, dis[2]))
        row <- lm_row
        row$method <- dis[1]
        row$est    <- NA_real_
        row$est_st <- lm_row$est_st / r_xy
        out[[paste(score, dis[1])]] <- row
      }

      # Bayesian models
      for (method in names(protos[[score]])) {
        res <- fitWithRetry(protos[[score]][[method]], d, inum_seed, .iter,
                            increment_iter_by, max_iter, min_ess, max_rhat,
                            paste(yd, "~", xd, "|", score, method))
        out[[paste(score, method)]] <- summarise_brm(res, score, method, d$sx)
      }
    }

    bind_rows(out)
  }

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

  bind_rows(lapply(seq_len(nrow(regressions)), function(k) {
    r <- regressions[k, ]
    bind_cols(r, estimate_models(r$y, r$x))
  }))
}
