# ============================================================
# Script: run_omega_topr_screen.R
# Purpose: Screen rank-restricted survival projections on PDAC training data.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: run_omega_weight_screen.R, ebnm, survival, yaml, parallel
# ============================================================

source("results/benchmark_sim/run_omega_weight_screen.R")

TOPR_PRIV <- "data/omega_topr_screen_2026-12-07"
TOPR_OUT <- "results/benchmark_sim/outputs/omega_topr_screen_2026-12-07"
TOPR_RANK <- c(10L, 25L, 50L)
TOPR_OMEGA <- c(.05, .08, .10, .15, .20, .30)

#' Run all registered full-data settings and determine eligibility.
#' @param z Prepared PDAC training input.
#' @param cores Maximum number of concurrent forked workers.
#' @return Invisibly, the full-fit summary with the registered CV eligibility flag.
#' @examples
#' # topr_full(z, 5L)
topr_full <- function(z, cores) {
  design <- expand.grid(stage = "full", form = "primary", K = 5L, fold = 0L,
    survival_rank = TOPR_RANK, omega = TOPR_OMEGA, stringsAsFactors = FALSE)
  design$arm <- paste0("top", design$survival_rank)
  reference <- readRDS(file.path(OMEGA_PRIV, "full_primary_estimated_K5_f0_omega000.rds"))
  stopifnot(reference$metrics$omega == 0, reference$metrics$converged, !is.null(reference$fit),
            identical(reference$train, seq_along(z$status)))
  fits <- omega_jobs(design, function(task) {
    record <- omega_fit(task, z, checkpoint_dir = TOPR_PRIV)
    metrics <- omega_full_metrics(record, z, reference$fit)
    metrics$programs$survival_rank <- task$survival_rank
    metrics$trace$survival_rank <- task$survival_rank
    matched <- metrics$programs$abs_r
    metrics$fits$min_abs_r <- if (any(is.finite(matched))) min(matched, na.rm = TRUE) else NA_real_
    metrics$fits$separated <- is.finite(metrics$fits$train_C) && metrics$fits$train_C == 1
    metrics
  }, cores)
  full <- do.call(rbind, lapply(fits, "[[", "fits"))
  full$cv_eligible <- with(full,
    converged & is.finite(train_C) & train_C < 1 & is.finite(min_abs_r) & min_abs_r < .95)
  omega_write(full[order(full$survival_rank, full$omega), ], "b2_fits", TOPR_OUT)
  for (name in c("programs", "trace"))
    omega_write(do.call(rbind, lapply(fits, "[[", name)), paste0("b2_", name), TOPR_OUT)
  invisible(full)
}

#' Score each eligible setting over the registered training folds and factor ranks.
#' @param z Prepared PDAC training input and saved fold assignments.
#' @param cores Maximum number of concurrent forked workers.
#' @return Invisibly, the fold-level aggregates.
#' @examples
#' # topr_cv(z, 5L)
topr_cv <- function(z, cores) {
  full <- read.csv(file.path(TOPR_OUT, "b2_fits.csv"))
  stopifnot(nrow(full) == length(TOPR_RANK) * length(TOPR_OMEGA),
            !anyDuplicated(full[c("survival_rank", "omega")]))
  eligible <- full[full$cv_eligible, c("survival_rank", "omega", "arm")]
  if (!nrow(eligible)) {
    message("No full-data setting met the registered criteria for CV.")
    return(invisible(NULL))
  }
  design <- merge(eligible, expand.grid(stage = "cv", form = "primary", K = 3:7,
    fold = 1:5, stringsAsFactors = FALSE))
  ref <- read.csv(file.path(OMEGA_OUT, "b3_folds.csv"))
  ref <- ref[ref$omega == 0 & ref$arm == "estimated", ]
  ref_keys <- paste(ref$K, ref$fold)
  stopifnot(nrow(ref) == 25L, !anyDuplicated(ref_keys), all(is.finite(ref$ref_C)),
            all(paste(design$K, design$fold) %in% ref_keys))
  folds <- omega_jobs(design, function(task) {
    record <- omega_fit(task, z, checkpoint_dir = TOPR_PRIV)
    te <- which(z$fold == task$fold)
    stopifnot(identical(record$train, which(z$fold != task$fold)))
    score <- tryCatch(omega_score(record$fit, z, record$train, te), error = identity)
    score_error <- inherits(score, "error")
    if (score_error)
      warning("Held-out scoring failed for ", task$arm, ", omega ", task$omega,
              ", K ", task$K, ", fold ", task$fold, ": ", conditionMessage(score))
    baseline <- ref[match(paste(task$K, task$fold), ref_keys), ]
    cbind(record$metrics, C = if (score_error) NA_real_ else score,
      score_error = score_error, ref_C = baseline$ref_C,
      ref_converged = baseline$ref_converged)
  }, cores)
  folds <- do.call(rbind, folds)
  summary <- omega_cv_summary(folds)
  summary$survival_rank <- eligible$survival_rank[match(summary$arm, eligible$arm)]
  summary$retained <- with(summary,
    folds_converged >= 4L & n_pairs == 5L & is.finite(se_delta) & delta_C >= -se_delta)
  omega_write(folds, "b3_folds", TOPR_OUT)
  omega_write(summary[order(summary$survival_rank, summary$omega, summary$K), ],
              "b3_summary", TOPR_OUT)
  invisible(folds)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 2L, args[1L] %in% c("full", "cv"))
  cores <- as.integer(args[2L])
  stopifnot(!is.na(cores), cores >= 1L, Sys.info()[["sysname"]] != "Windows")
  z <- readRDS(F_IN)
  stopifnot(identical(dim(z$Y$D4_Z), c(273L, 2218L)), sum(z$status) == 139L,
            all(grepl("TCGA|CPTAC", z$cohort)),
            identical(f_folds(2026L, z$cohort, z$status), as.integer(z$fold)))
  dir.create(TOPR_PRIV, recursive = TRUE, showWarnings = FALSE)
  dir.create(TOPR_OUT, recursive = TRUE, showWarnings = FALSE)
  multimodal_yfb_use_cpp()
  if (args[1L] == "full") topr_full(z, cores) else topr_cv(z, cores)
}
