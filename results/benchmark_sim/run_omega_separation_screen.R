# ============================================================
# Script: run_omega_separation_screen.R
# Purpose: Screen existing survival coefficient controls at large Cox weights.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: survival, ebnm, ashr, yaml, parallel, Rcpp (optional)
# Run: Rscript results/benchmark_sim/run_omega_separation_screen.R full|cv 5
# ============================================================
# Each worker fits one task with single-threaded BLAS. Run on macOS or Linux.
# Private checkpoints scale with the number of eligible arm-by-rank-by-fold fits.

source("results/benchmark_sim/run_omega_weight_screen.R")
SEP_PRIV <- "data/omega_separation_screen_2026-12-07"
SEP_OUT <- "results/benchmark_sim/outputs/omega_separation_screen_2026-12-07"
SEP_GRID <- c(.05, .08, .10, .15, .20, .30)
SEP_CONTROLS <- list(
  A_block = list(survival_block_weight = TRUE),
  B_slab005 = list(prior_beta = "point_normal", beta_prior_mode = "shared", beta_slab_sd = .05),
  B_slab025 = list(prior_beta = "point_normal", beta_prior_mode = "shared", beta_slab_sd = .25)
)

#' Add the registered full-fit eligibility flags and program-level summaries.
#' @param fits Full-fit aggregate rows in the registered design.
#' @param programs Aggregate program rows from omega_full_metrics().
#' @return Full-fit rows with matched correlation, active precision share, and eligibility.
#' @examples
#' # sep_eligibility(fits, programs)
sep_eligibility <- function(fits, programs) {
  fits$min_abs_r <- fits$max_active_share <- rep(NA_real_, nrow(fits))
  for (i in seq_len(nrow(fits))) {
    use <- programs$arm == fits$arm[i] & programs$omega == fits$omega[i]
    p <- programs[use, ]
    matched <- p$abs_r[is.finite(p$abs_r)]
    active <- p$directional_share[which(p$active & is.finite(p$directional_share))]
    if (length(matched)) fits$min_abs_r[i] <- min(matched)
    if (length(active)) fits$max_active_share[i] <- max(active)
  }
  fits$separated <- is.finite(fits$train_C) & fits$train_C == 1
  fits$eligible <- with(fits, converged & is.finite(train_C) & train_C < 1 &
                         is.finite(min_abs_r) & min_abs_r < .95)
  fits
}

#' Fit all registered settings on the pooled rank-five training data.
#' @param z Prepared training input with D4 expression, time, event and cohort.
#' @param cores Maximum worker count.
#' @return NULL, invisibly. Writes aggregate fit, program and trace tables.
#' @examples
#' # sep_full(z, 5L)
sep_full <- function(z, cores) {
  design <- expand.grid(stage = "full", form = "primary", arm = names(SEP_CONTROLS),
    K = 5L, fold = 0L, omega = SEP_GRID, stringsAsFactors = FALSE)
  ref <- omega_fit(data.frame(stage = "full", form = "primary", arm = "estimated",
                               K = 5L, fold = 0L, omega = 0), z)$fit
  if (is.null(ref)) stop("Expression-only loading reference failed.")
  results <- omega_jobs(design, function(task) {
    record <- omega_fit(task, z, beta_controls = SEP_CONTROLS[[task$arm]], checkpoint_dir = SEP_PRIV)
    omega_full_metrics(record, z, ref)
  }, cores)
  tables <- lapply(c("fits", "programs", "trace"),
                   function(name) do.call(rbind, lapply(results, "[[", name)))
  fits <- sep_eligibility(tables[[1L]], tables[[2L]])
  omega_write(fits, "b2_fits", SEP_OUT)
  omega_write(tables[[2L]], "b2_programs", SEP_OUT)
  omega_write(tables[[3L]], "b2_trace", SEP_OUT)
}

#' Run the registered training CV of full-fit eligible treatment cells.
#' @param z Prepared training input with the seed-2026 fold assignment.
#' @param cores Maximum worker count.
#' @return NULL, invisibly. Writes fold and rank-level summaries.
#' @examples
#' # sep_cv(z, 5L)
sep_cv <- function(z, cores) {
  full <- read.csv(file.path(SEP_OUT, "b2_fits.csv"))
  stopifnot(nrow(full) == length(SEP_CONTROLS) * length(SEP_GRID))
  eligible <- full[full$eligible, c("arm", "omega")]
  if (!nrow(eligible)) {
    omega_write(data.frame(arm = character(), K = integer(), fold = integer(),
      omega = numeric(), converged = logical(), decreases = integer(), C = numeric(),
      ref_C = numeric()), "b3_folds", SEP_OUT)
    omega_write(omega_cv_summary(data.frame()), "b3_summary", SEP_OUT)
    return(invisible(NULL))
  }
  design <- merge(eligible, expand.grid(stage = "cv", form = "primary", K = 3:7,
                                        fold = 1:5, stringsAsFactors = FALSE))
  ref <- read.csv(file.path(OMEGA_OUT, "b3_folds.csv"))
  ref <- ref[ref$omega == 0, ]
  key <- paste(ref$K, ref$fold)
  stopifnot(length(unique(key)) == 25L, nrow(ref) == 25L,
            identical(as.integer(z$fold), f_folds(2026L, z$cohort, z$status)))
  folds <- omega_jobs(design, function(task) {
    record <- omega_fit(task, z, beta_controls = SEP_CONTROLS[[task$arm]], checkpoint_dir = SEP_PRIV)
    test <- which(z$fold == task$fold)
    score <- tryCatch(omega_score(record$fit, z, record$train, test), error = identity)
    score_error <- inherits(score, "error")
    if (score_error) warning("Held-out scoring failed for ", task$arm, ", K = ", task$K,
                             ", fold ", task$fold, ", omega = ", task$omega, ".")
    i <- match(paste(task$K, task$fold), key)
    cbind(record$metrics, C = if (score_error) NA_real_ else score, score_error = score_error,
      ref_C = ref$ref_C[i], ref_converged = ref$ref_converged[i])
  }, cores)
  folds <- do.call(rbind, folds)
  stopifnot(nrow(folds) == 25L * nrow(eligible))
  omega_write(folds, "b3_folds", SEP_OUT)
  omega_write(omega_cv_summary(folds), "b3_summary", SEP_OUT)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 2L, args[1L] %in% c("full", "cv"))
  cores <- as.integer(args[2L])
  stopifnot(!is.na(cores), cores >= 1L, Sys.info()[["sysname"]] != "Windows")
  dir.create(SEP_PRIV, recursive = TRUE, showWarnings = FALSE)
  dir.create(SEP_OUT, recursive = TRUE, showWarnings = FALSE)
  z <- readRDS(F_IN)
  stopifnot(identical(dim(z$Y$D4_Z), c(273L, 2218L)), sum(z$status) == 139L,
            all(grepl("TCGA|CPTAC", z$cohort)))
  fold <- f_folds(2026L, z$cohort, z$status)
  stopifnot(identical(as.integer(z$fold), fold))
  z$fold <- fold
  multimodal_yfb_use_cpp()
  if (args[1L] == "full") sep_full(z, cores) else sep_cv(z, cores)
}
