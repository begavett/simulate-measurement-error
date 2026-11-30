library(pacman)
p_load(dplyr, tidyr, magrittr, ggplot2, cowplot, forcats,
       data.table, patchwork, stringr, readr)

dir.create("Manuscript/Figures", recursive = TRUE, showWarnings = FALSE)


# Load results ------------------------------------------------------------
# Each simulation<N>.Rds is a list of three data frames: conditions,
# reliability and estimates.
#
# result_dirs: the folder(s) to combine.
#   c("output")                    results of a full run (doSimulations.R)
#   c("output_eap", "output_ri")   the earlier EAP-only run, converted by
#                                  convertOldOutput.R, plus the re-inflated
#                                  results from doReinflated.R
# With more than one folder, only iterations present in every folder are used,
# so the score types are always compared on the same datasets.

result_dirs <- c("output_eap", "output_ri")

list_results <- function(d) {
  f <- list.files(path = d, pattern = "^simulation[0-9]+\\.Rds$", full.names = TRUE)
  setNames(f, str_extract(basename(f), "[0-9]+"))
}
files_by_dir <- lapply(result_dirs, list_results)
sim_ids <- sort(as.integer(Reduce(intersect, lapply(files_by_dir, names))))
for (k in seq_along(result_dirs)) {
  n_extra <- length(setdiff(names(files_by_dir[[k]]), sim_ids))
  if (n_extra > 0) message(sprintf("%s: %d iteration(s) not in every folder, left out.",
                                   result_dirs[k], n_extra))
}
if (length(sim_ids) == 0) stop("No iterations found in all of: ", paste(result_dirs, collapse = ", "))

sim_results_list <- unlist(lapply(files_by_dir, function(f) lapply(f[as.character(sim_ids)], readRDS)),
                           recursive = FALSE)

# A condition counts as failed if it failed in any folder. Reliability is the
# same in every folder (computed from the same dataset), so keep one copy.
conditions  <- bind_rows(lapply(sim_results_list, `[[`, "conditions")) %>%
  group_by(sim, condition, N, beta) %>%
  summarise(calibration_failed = any(calibration_failed), .groups = "drop")
reliability <- bind_rows(lapply(sim_results_list, `[[`, "reliability")) %>%
  distinct(sim, condition, domain, .keep_all = TRUE)
estimates   <- bind_rows(lapply(sim_results_list, `[[`, "estimates")) %>%
  semi_join(conditions %>% filter(!calibration_failed), by = c("sim", "condition"))
n_iter      <- length(sim_ids)

message(sprintf("Loaded %d iterations from %s: %s ... %s",
                n_iter, paste(result_dirs, collapse = " + "), min(sim_ids), max(sim_ids)))
estimates %>% count(score, method) %>% print(n = Inf)


# Calibration failures ----------------------------------------------------

conditions %>%
  count(N, beta, calibration_failed)


# Reliability -------------------------------------------------------------
# Mean (SD) across conditions of each domain's reliability:
#   rel_eap : empirical reliability of the EAP scores
#   rel_ri  : empirical reliability of the re-inflated scores
#   alpha   : Cronbach's alpha

reliability %>%
  group_by(domain) %>%
  summarise(across(c(rel_eap, rel_ri, alpha),
                   list(M = mean, SD = sd)),
            n = n(),
            .groups = "drop") %>%
  mutate(across(where(is.double), \(x) round(x, 3)))


# Sampler diagnostics -----------------------------------------------------

estimates %>%
  filter(str_detect(method, "^brm")) %>%
  mutate(VS = regression %in% c("mem_on_v", "v_on_mem")) %>%
  group_by(score, method, VS) %>%
  summarise(converged     = mean(pass),
            any_divergent = mean(n_divergent > 0),
            low_ebfmi     = mean(n_low_ebfmi > 0),
            n             = n(),
            .groups = "drop") %>%
  mutate(across(c(converged, any_divergent, low_ebfmi), \(x) round(100 * x, 1))) %>%
  data.table()


# Plot data ---------------------------------------------------------------

method_labels <- c(lm           = "OLS (raw)",
                   lm_dis_alpha = "OLS (α-corr)",
                   lm_dis_er    = "OLS (ER-corr)",
                   pv           = "OLS (PV)",
                   brm_nome     = "Bayes (unadjusted)",
                   brm_wmex     = "Bayes (X-adjusted)",
                   brm_wmey     = "Bayes (Y-adjusted)",
                   brm_wmexy    = "Bayes (X- and Y-adjusted)")

score_labels <- c(EAP = "EAP scores",
                  RI  = "Re-inflated scores",
                  PV  = "Plausible values")

regression_labels <- c(mem_on_v  = "Mem ~ VS",
                       v_on_mem  = "VS ~ Mem",
                       mem_on_l  = "Mem ~ Lan",
                       l_on_mem  = "Lan ~ Mem",
                       mem_on_ef = "Mem ~ EF",
                       ef_on_mem = "EF ~ Mem",
                       l_on_ef   = "Lan ~ EF",
                       ef_on_l   = "EF ~ Lan")

sim_results_plotdat <- estimates %>%
  pivot_longer(c(est, est_st), names_to = "Type", values_to = "Estimate") %>%
  mutate(Standardized = Type == "est_st",
         # Non-converged Bayesian fits are excluded
         Estimate = if_else(pass, Estimate, NA_real_),
         bias = Estimate - beta,
         pct_bias = 100 * bias / beta,
         MeasurementError_fac = factor(unname(method_labels[method]), levels = method_labels),
         Score = factor(score, levels = names(score_labels)),
         true_beta_fac = factor(beta,
                                levels = sort(unique(beta)),
                                labels = paste0("β = ", sort(unique(beta)))),
         N_fac = factor(N,
                        levels = sort(unique(N)),
                        labels = paste0("N = ", sort(unique(N)))),
         Regression = factor(unname(regression_labels[regression]), levels = regression_labels),
         VS = regression %in% c("mem_on_v", "v_on_mem"))

# Change in |bias| relative to OLS (raw) on the same scores in the same
# replication. Plausible values are compared with OLS on EAP scores.
lm_ref <- sim_results_plotdat %>%
  filter(method == "lm") %>%
  select(sim, condition, regression, Standardized, score, ref_bias = bias)

sim_results_plotdat <- sim_results_plotdat %>%
  mutate(ref_score = if_else(score == "PV", "EAP", score)) %>%
  left_join(lm_ref, by = c("sim", "condition", "regression", "Standardized", "ref_score" = "score")) %>%
  mutate(relative_bias = abs(bias) - abs(ref_bias)) %>%
  select(-ref_score, -ref_bias)

# Percent of iterations with a usable estimate, by method and condition
sim_results_summary <- sim_results_plotdat %>%
  filter(Standardized) %>%
  group_by(Score, MeasurementError_fac, N_fac, true_beta_fac, Regression) %>%
  summarise(m = mean(bias, na.rm = TRUE),
            sd = sd(bias, na.rm = TRUE),
            n = sum(!is.na(bias)),
            .groups = "drop") %>%
  mutate(pct = 100 * n / n_iter)


# Plot helpers ------------------------------------------------------------

theme_sim <- function() {
  theme_cowplot() +
    theme(axis.title.y = element_text(size = 10),
          strip.text = element_text(size = 8),
          axis.text = element_text(size = 10),
          legend.position = "bottom")
}

save_fig <- function(name, plot = last_plot(), height = 7.51, width = 13.32) {
  ggsave(file.path("Manuscript/Figures", paste0(name, ".pdf")), plot,
         height = height, width = width, units = "in", bg = "white", device = cairo_pdf)
  ggsave(file.path("Manuscript/Figures", paste0(name, ".png")), plot,
         height = height, width = width, units = "in", bg = "white")
}

# Mean (95% CI) of `yvar` by effect size and sample size, one panel per
# regression x method. `band` adds the grey +/-10% reference region.
bar_plot <- function(dat, yvar, ylab, title, subtitle, band = FALSE, scales = "fixed") {
  p <- ggplot(dat, aes(x = true_beta_fac, y = .data[[yvar]], fill = N_fac))
  if (band) {
    p <- p + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -10, ymax = 10,
                      fill = "grey85", alpha = 0.6)
  }
  p +
    stat_summary(fun.data = mean_se, geom = "col", position = "dodge", colour = "black") +
    stat_summary(fun.data = mean_se, geom = "errorbar", fun.args = list(mult = 1.96),
                 position = "dodge", colour = "black") +
    facet_grid(Regression ~ MeasurementError_fac, scales = scales) +
    geom_hline(aes(yintercept = 0), lty = 2, colour = "red") +
    scale_x_discrete() +
    ylab(ylab) +
    xlab("Population Effect Size") +
    scale_fill_viridis_d(option = "rocket", name = "Sample Size", begin = .4) +
    theme_sim() +
    ggtitle(title, subtitle = subtitle)
}

relbias_plot <- function(dat, subtitle) {
  ggplot(dat, aes(x = true_beta_fac, y = relative_bias, fill = N_fac)) +
    geom_boxplot() +
    facet_grid(Regression ~ MeasurementError_fac, scales = "fixed") +
    geom_hline(aes(yintercept = 0), lty = 2, colour = "red") +
    ylab("|Bias| Relative to OLS (raw)") +
    xlab("Population Effect Size") +
    scale_fill_viridis_d(option = "rocket", name = "Sample Size", begin = .4) +
    theme_sim() +
    ggtitle("Relative Bias",
            subtitle = paste0(subtitle, ". Compared to the standardized OLS estimate on the same scores ",
                              "(left facet): below the dashed red line means less bias."))
}

pct_bias_table <- function(dat) {
  dat %>%
    group_by(Regression, N_fac, true_beta_fac, MeasurementError_fac) %>%
    summarise(M_pb = mean(pct_bias, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(id_cols = c(Regression, true_beta_fac, N_fac),
                names_from = MeasurementError_fac,
                values_from = M_pb) %>%
    mutate(across(-c(Regression, true_beta_fac, N_fac), \(x) round(x, 1))) %>%
    data.table()
}


# Figures, once per score type --------------------------------------------
# Each set shows the EAP-based methods on one score type, with OLS on plausible
# values (which does not depend on the score type) as a reference.

for (s in c("EAP", "RI")) {

  subtitle <- score_labels[[s]]
  dat <- sim_results_plotdat %>% filter(Standardized, Score %in% c(s, "PV"))
  dat_vs   <- dat %>% filter(VS)
  dat_novs <- dat %>% filter(!VS)

  ## Convergence ---------------------------------------------------------

  print(sim_results_summary %>%
          filter(Score == s, str_detect(Regression, "VS"),
                 str_detect(MeasurementError_fac, "Bayes")) %>%
          select(Regression, true_beta_fac, N_fac, MeasurementError_fac, pct) %>%
          pivot_wider(names_from = MeasurementError_fac, values_from = pct) %>%
          arrange(Regression, true_beta_fac, N_fac))

  n_success_plot <- ggplot(sim_results_summary %>%
                             filter(Score == s, str_detect(Regression, "VS"),
                                    str_detect(MeasurementError_fac, "Bayes")),
                           aes(x = true_beta_fac, y = pct, fill = N_fac)) +
    geom_col(position = "dodge", colour = "black") +
    scale_fill_viridis_d(option = "rocket", begin = .4, name = "Sample Size") +
    xlab("Population Effect Size") +
    ylab("Percent of Acceptable Simulations") +
    facet_grid(Regression ~ MeasurementError_fac, scales = "free_y") +
    theme_sim() +
    ggtitle(NULL, subtitle = subtitle)
  save_fig(paste0("Reject-VS-", s), n_success_plot, height = 7.51/2, width = 13.32/2)

  ## Bias -----------------------------------------------------------------

  save_fig(paste0("Bias-VS-", s),
           bar_plot(dat_vs, "bias", "Estimated vs. True Effect Size (Bias)", "Bias", subtitle, scales = "free"))
  save_fig(paste0("Bias-NoVS-", s),
           bar_plot(dat_novs, "bias", "Estimated vs. True Effect Size (Bias)", "Bias", subtitle))

  ## Percent bias ---------------------------------------------------------

  print(pct_bias_table(dat_vs))
  print(pct_bias_table(dat_novs))

  save_fig(paste0("PctBias-VS-", s),
           bar_plot(dat_vs, "pct_bias", "Bias (%)", "Percent Bias", subtitle, band = TRUE))
  save_fig(paste0("PctBias-NoVS-", s),
           bar_plot(dat_novs, "pct_bias", "Bias (%)", "Percent Bias", subtitle, band = TRUE))

  ## Relative bias --------------------------------------------------------

  save_fig(paste0("RelBias-VS-", s),   relbias_plot(dat_vs, subtitle))
  save_fig(paste0("RelBias-NoVS-", s), relbias_plot(dat_novs, subtitle))
}


# EAP vs. re-inflated scores ----------------------------------------------
# Percent bias of each EAP-based method on the two score types, side by side,
# one figure per domain set and sample size.

compare_dat <- sim_results_plotdat %>%
  filter(Standardized, score %in% c("EAP", "RI")) %>%
  mutate(Score = droplevels(Score),
         MeasurementError_fac = droplevels(MeasurementError_fac))

for (vs in c(TRUE, FALSE)) {
  for (n in levels(compare_dat$N_fac)) {
    p <- ggplot(compare_dat %>% filter(VS == vs, N_fac == n),
                aes(x = true_beta_fac, y = pct_bias, fill = Score)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = -10, ymax = 10,
               fill = "grey85", alpha = 0.6) +
      stat_summary(fun.data = mean_se, geom = "col", position = "dodge", colour = "black") +
      stat_summary(fun.data = mean_se, geom = "errorbar", fun.args = list(mult = 1.96),
                   position = "dodge", colour = "black") +
      facet_grid(Regression ~ MeasurementError_fac, scales = "fixed") +
      geom_hline(aes(yintercept = 0), lty = 2, colour = "red") +
      scale_x_discrete() +
      scale_fill_viridis_d(option = "mako", begin = .35, end = .8, name = "Scores",
                           labels = score_labels) +
      ylab("Bias (%)") +
      xlab("Population Effect Size") +
      theme_sim() +
      ggtitle("Percent Bias: EAP vs. Re-inflated Scores", subtitle = n)
    save_fig(paste0("PctBias-Compare-", if (vs) "VS" else "NoVS", "-N", parse_number(n)), p)
  }
}
