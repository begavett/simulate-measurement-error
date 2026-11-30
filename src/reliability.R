# reliability.R
#
# Reliability of each domain's scores in one simulated dataset, used by the
# disattenuation corrections in runModels.R.
#
#   rel_eap : empirical reliability of the EAP scores,
#             var(EAP) / (var(EAP) + mean(SE^2))
#             -- mirt::empirical_rxx() default (T_as_X = FALSE), which treats the
#             scores as shrunken estimates, so var(theta) = var(EAP) + mean(SE^2).
#   rel_ri  : empirical reliability of the re-inflated scores,
#             1 - mean(SE_RI^2) / var(RI)
#             -- mirt::empirical_rxx(T_as_X = TRUE), which treats the scores as
#             true score plus classical error, so var(RI) = var(theta) + mean(SE_RI^2).
#   alpha   : Cronbach's alpha of the domain's item responses (psych::alpha,
#             check.keys = TRUE). Identical for both score types.
#
# item_names: named list of item column names, one element per domain prefix
#             (Mem, VS, Lan, EF).

computeReliability <- function(dat, item_names) {

  rxx <- function(score, se, prefix, T_as_X) {
    m <- cbind(dat[[score]], dat[[se]])
    colnames(m) <- c(prefix, paste0("SE_", prefix))
    unname(mirt::empirical_rxx(m, T_as_X = T_as_X))
  }

  dplyr::bind_rows(lapply(names(item_names), function(p) {
    items <- as.data.frame(dat[, item_names[[p]]])
    a <- suppressWarnings(suppressMessages(
      psych::alpha(items, check.keys = TRUE)
    ))$total$raw_alpha

    data.frame(
      domain   = p,
      mean_eap = mean(dat[[paste0(p, "_FS")]]),
      sd_eap   = sd(dat[[paste0(p, "_FS")]]),
      mean_ri  = mean(dat[[paste0(p, "_RI")]]),
      sd_ri    = sd(dat[[paste0(p, "_RI")]]),
      rel_eap  = rxx(paste0(p, "_FS"), paste0(p, "_FS_SE"), p, FALSE),
      rel_ri   = rxx(paste0(p, "_RI"), paste0(p, "_RI_SE"), p, TRUE),
      alpha    = a
    )
  }))
}


# ---- Helpers for working from saved simdata files ------------------------
# Used by doReinflated.R and convertOldOutput.R, which re-use the datasets in
# simdata/ instead of simulating new ones.

# Item column names per domain, built exactly as in doSimulations.R (memory
# drops the alternate-form RAVLT items, names matching ^rav.+b$).
readItemNames <- function(data_dir = "data") {
  rd <- function(f) readr::read_csv(file.path(data_dir, f), show_col_types = FALSE)[[1]]
  mem <- as.character(rd("RecodedItemName_m.csv"))
  list(Mem = mem[!grepl("^rav.+b$", mem)],
       VS  = as.character(rd("ItemStudyName_v.csv")),
       Lan = as.character(rd("ItemStudyName_l.csv")),
       EF  = as.character(rd("ItemStudyName_e.csv")))
}

# Add <D>_RI and <D>_RI_SE to a dataset that has <D>_FS and <D>_FS_SE, using
# the same reinflate() as simulateMirtFscores(). Stops if any SE >= 1.
addReinflated <- function(dat, domains = c("Mem", "VS", "Lan", "EF")) {
  for (p in domains) {
    ri <- reinflate(dat[[paste0(p, "_FS")]], dat[[paste0(p, "_FS_SE")]], p)
    dat[[paste0(p, "_RI")]]    <- ri$score
    dat[[paste0(p, "_RI_SE")]] <- ri$se
  }
  dat
}

# Path of the saved dataset for one iteration and condition
simdataFile <- function(iteration, N, beta, dir = "simdata") {
  file.path(dir, paste0("simdata_", iteration, "_N=", N, "_B=", beta, ".csv"))
}
