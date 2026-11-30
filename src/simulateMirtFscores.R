# Re-inflated EAP scores (Lai & Hsiao, 2022). With mirt's N(0, 1) prior, each
# person's EAP score is shrunk by the factor 1 - SE^2; dividing it out gives a
# score equal to the true score plus classical error with SD SE / sqrt(1 - SE^2).
# Stops if any SE >= 1, where the transformation is undefined.
reinflate <- function(fs, se, label = "") {
  rel <- 1 - se^2
  if (any(!is.finite(rel) | rel <= 0)) {
    stop("re-inflation undefined for ", label, ": some SE >= 1")
  }
  list(score = fs / rel, se = se / sqrt(rel))
}

simulateMirtFscores <- function(.sample_size = 100, 
                                .true_beta = .5, 
                                .item_pars = list(mem = NULL, vs = NULL, lan = NULL, ef = NULL),
                                .item_types = list(mem = NULL, vs = NULL, lan = NULL, ef = NULL),
                                .item_names = list(mem = NULL, vs = NULL, lan = NULL, ef = NULL),
                                .sim_id = NA) {
  
  require(mirt)
  require(magrittr)
  require(dplyr)
  
  thetas <- MASS::mvrnorm(n = .sample_size, 
                          mu = c(0, 0, 0, 0),
                          Sigma = matrix(c(1, .true_beta, .true_beta, .true_beta,
                                           .true_beta, 1, .true_beta, .true_beta,
                                           .true_beta, .true_beta, 1, .true_beta,
                                           .true_beta, .true_beta, .true_beta, 1), 
                                         ncol = 4)) %>%
    data.frame() %>%
    set_names(c("Mem_theta", "VS_theta", "Lan_theta", "EF_theta"))
  
  sim_item_resp_M <- mirt::simdata(a = data.matrix(.item_pars$mem %>% pull(a1)),
                                 d = as.vector(.item_pars$mem %>% dplyr::select(starts_with("d"))) %>%
                                   unlist() %>%
                                   as.numeric() %>%
                                   matrix(nrow = nrow(.item_pars$mem %>% dplyr::select(starts_with("d"))), byrow = FALSE),
                                 itemtype = .item_types$mem,
                                 Theta = data.matrix(thetas$Mem_theta)) %>%
    as_tibble() %>%
    setnames(.item_names$mem)
  
  sim_item_resp_V <- mirt::simdata(a = data.matrix(.item_pars$vs %>% pull(a1)),
                                   d = as.vector(.item_pars$vs %>% dplyr::select(starts_with("d"))) %>%
                                     unlist() %>%
                                     as.numeric() %>%
                                     matrix(nrow = nrow(.item_pars$vs %>% dplyr::select(starts_with("d"))), byrow = FALSE),
                                   itemtype = .item_types$vs,
                                   Theta = data.matrix(thetas$VS_theta)) %>%
    as_tibble() %>%
    setnames(.item_names$vs)
  
  sim_item_resp_L <- mirt::simdata(a = data.matrix(.item_pars$lan %>% pull(a1)),
                                   d = as.vector(.item_pars$lan %>% dplyr::select(starts_with("d"))) %>%
                                     unlist() %>%
                                     as.numeric() %>%
                                     matrix(nrow = nrow(.item_pars$lan %>% dplyr::select(starts_with("d"))), byrow = FALSE),
                                   itemtype = .item_types$lan,
                                   Theta = data.matrix(thetas$Lan_theta)) %>%
    as_tibble() %>%
    setnames(.item_names$lan)
  
  sim_item_resp_E <- mirt::simdata(a = data.matrix(.item_pars$ef %>% pull(a1)),
                                   d = as.vector(.item_pars$ef %>% dplyr::select(starts_with("d"))) %>%
                                     unlist() %>%
                                     as.numeric() %>%
                                     matrix(nrow = nrow(.item_pars$ef %>% dplyr::select(starts_with("d"))), byrow = FALSE),
                                   itemtype = .item_types$ef,
                                   Theta = data.matrix(thetas$EF_theta)) %>%
    as_tibble() %>%
    setnames(.item_names$ef)
  
  # Fit the four calibration models. Degenerate simulated datasets -- most often
  # a visuospatial item with no response variance, a consequence of the ceiling
  # effects in that scale -- make mirt() error out. Trap it, log it, and return
  # NULL so the caller can skip the replication and count it.
  fit_mirt <- function(dat, fname, domain) {
    tryCatch(
      suppressMessages(
        mirt(data = dat,
             model = paste0(fname, ' = 1-', ncol(dat)),
             itemtype = "graded", verbose = FALSE)
      ),
      error = function(e) {
        degenerate <- names(which(apply(dat, 2, function(z) length(unique(z[!is.na(z)]))) < 2))
        msg <- sprintf("%s\t%s\tN=%s\tbeta=%s\t%s\tdegenerate_items=%s\t%s",
                       format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                       .sim_id, .sample_size, .true_beta, domain,
                       if (length(degenerate)) paste(degenerate, collapse = ",") else "none",
                       gsub("[\r\n\t]+", " ", conditionMessage(e)))
        dir.create("logs", showWarnings = FALSE)
        cat(msg, "\n", sep = "", file = "logs/mirt_failures.tsv", append = TRUE)
        message("mirt() failed for ", domain, ": ", conditionMessage(e))
        NULL
      }
    )
  }
  
  mem_mirt <- fit_mirt(sim_item_resp_M, "Memory", "memory")
  vs_mirt  <- fit_mirt(sim_item_resp_V, "VS",     "visuospatial")
  lan_mirt <- fit_mirt(sim_item_resp_L, "Lan",    "language")
  ef_mirt  <- fit_mirt(sim_item_resp_E, "EF",     "executive")
  
  if (is.null(mem_mirt) || is.null(vs_mirt) || is.null(lan_mirt) || is.null(ef_mirt)) {
    return(NULL)
  }
  
  # Factor scores for each domain. Each domain gets five columns:
  #   <D>_FS, <D>_FS_SE : EAP factor scores and their posterior SDs (mirt defaults)
  #   <D>_RI, <D>_RI_SE : "re-inflated" EAP scores (see below)
  #   <D>_PV            : one plausible value
  #
  # Re-inflation (Lai & Hsiao, 2022, Psychological Methods, doi:10.1037/met0000410;
  # suggested by J. Uanhoro). EAP scores are shrunk toward the prior mean. Under
  # mirt's standard normal prior, each person's reliability is 1 - SE^2, and
  # E[EAP | theta] is approximately (1 - SE^2) * theta. Dividing by 1 - SE^2
  # undoes the shrinkage, giving a score whose error is classical (true score
  # plus independent error) with standard error SE / sqrt(1 - SE^2).
  score_domain <- function(fit, items, prefix) {
    eap <- fscores(fit, full.scores.SE = TRUE)
    fs  <- as.numeric(eap[, 1])
    se  <- as.numeric(eap[, 2])
    ri  <- reinflate(fs, se, prefix)
    out <- data.frame(fs, se, ri$score, ri$se,
                      as.numeric(fscores(fit, method = "plausible")))
    names(out) <- paste0(prefix, c("_FS", "_FS_SE", "_RI", "_RI_SE", "_PV"))
    bind_cols(out, items)
  }

  scored <- tryCatch(
    list(score_domain(mem_mirt, sim_item_resp_M, "Mem"),
         score_domain(vs_mirt,  sim_item_resp_V, "VS"),
         score_domain(lan_mirt, sim_item_resp_L, "Lan"),
         score_domain(ef_mirt,  sim_item_resp_E, "EF")),
    error = function(e) {
      dir.create("logs", showWarnings = FALSE)
      cat(sprintf("%s\t%s\tN=%s\tbeta=%s\tscoring\tdegenerate_items=none\t%s\n",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"), .sim_id, .sample_size,
                  .true_beta, gsub("[\r\n\t]+", " ", conditionMessage(e))),
          file = "logs/mirt_failures.tsv", append = TRUE)
      message("Scoring failed: ", conditionMessage(e))
      NULL
    })
  if (is.null(scored)) return(NULL)

  mem_vs_lan_ef <- bind_cols(thetas, scored[[1]], scored[[2]], scored[[3]], scored[[4]]) %>%
    relocate(VS_theta, .before = VS_FS) %>%
    relocate(Lan_theta, .before = Lan_FS) %>%
    relocate(EF_theta, .before = EF_FS) %>%
    mutate(n = .sample_size,
           true_beta = .true_beta)
  
  return(as_tibble(mem_vs_lan_ef))
}
