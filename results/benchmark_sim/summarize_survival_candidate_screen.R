# ============================================================
# Script: summarize_survival_candidate_screen.R
# Purpose: Apply the registered candidate gates and report paired simulation estimates.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: base R
# Run: Rscript results/benchmark_sim/summarize_survival_candidate_screen.R
# ============================================================

#' Mean among observed values
#' @param x Numeric values, potentially undefined.
#' @return Mean of finite values or NA when there are no finite values.
#' @examples
#' ss_finite_mean(c(1,NA))
ss_finite_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

#' Descriptive paired difference and its t interval
#' @param x,y Observations paired in the same order.
#' @return Complete-pair count, mean candidate-minus-reference difference and interval.
#' @examples
#' ss_paired_interval(c(.61,.62,.64), c(.60,.60,.64))
ss_paired_interval <- function(x, y) {
  delta <- (x - y)[is.finite(x) & is.finite(y)]
  n <- length(delta)
  ave <- ss_finite_mean(delta)
  half <- if (n > 1L) qt(.975, n - 1L) * sd(delta) / sqrt(n) else NA_real_
  c(n = n, delta = ave, lower = ave - half, upper = ave + half)
}

#' Paired recovery risk difference with a conservative 95% interval
#' @param recovered,reference Logical vectors on the same datasets.
#' @return Paired difference and interval using simultaneous binomial bounds
#'   for candidate-only and reference-only recoveries.
#' @examples
#' ss_recovery_interval(c(TRUE,FALSE,FALSE), c(FALSE,FALSE,FALSE))
ss_recovery_interval <- function(recovered, reference) {
  complete <- !is.na(recovered) & !is.na(reference)
  n <- sum(complete)
  if (!n) return(c(delta = NA_real_, lower = NA_real_, upper = NA_real_))
  gain <- sum(recovered[complete] & !reference[complete])
  loss <- sum(reference[complete] & !recovered[complete])
  gain_ci <- stats::binom.test(gain, n, conf.level = .975)$conf.int
  loss_ci <- stats::binom.test(loss, n, conf.level = .975)$conf.int
  c(delta = (gain - loss) / n, lower = gain_ci[1] - loss_ci[2],
    upper = gain_ci[2] - loss_ci[1])
}

#' Summarize matched fits and apply all registered thresholds
#' @param metrics Data frame from the evaluation, including explicit failures.
#' @return Cell summaries, paired intervals and a gate table.
#' @examples
#' # ss_summarize(read.csv("evaluate.csv"))
ss_summarize <- function(metrics) {
  references <- c("two_step", "canonical")
  cells <- c("primary", "preserve", "positive", "null")
  by_cell <- split(metrics, list(metrics$arm, metrics$cell), drop = TRUE)
  summary <- do.call(rbind, lapply(by_cell, function(x) {
    valid <- x$converged & is.finite(x$c_validation) & is.finite(x$cal_slope)
    data.frame(arm = x$arm[1], value = x$value[1], cell = x$cell[1], n = nrow(x),
      converged = sum(x$converged), nonconverged = sum(!x$converged),
      valid = sum(valid), recovery = sum(x$recovered & x$converged),
      recovery_raw = sum(x$recovered),
      structural_r = ss_finite_mean(x$abs_r), effective_r = ss_finite_mean(x$effective_r),
      ebmf_similarity = ss_finite_mean(x$ebmf_similarity),
      mean_c = ss_finite_mean(x$c_validation), cal_error = ss_finite_mean(abs(x$cal_slope - 1)),
      mean_false_active = ss_finite_mean(x$false_active),
      false_active_observed = sum(is.finite(x$false_active)),
      gate_null_false_active = ss_finite_mean(x$false_active[x$converged]),
      gate_null_c = ss_finite_mean(x$c_validation[valid]),
      audit_pass = sum(x$objective_ok %in% TRUE), audit_fail = sum(x$objective_ok %in% FALSE),
      audited_converged = sum(x$converged & x$objective_ok %in% TRUE),
      median_min_tau = if (any(is.finite(x$min_tau))) median(x$min_tau, na.rm = TRUE) else NA_real_)
  }))
  paired <- do.call(rbind, lapply(by_cell, function(x) {
    do.call(rbind, lapply(references, function(reference) {
      y <- metrics[metrics$cell == x$cell[1] & metrics$arm == reference, ]
      y <- y[match(x$seed, y$seed), ]
      good <- x$converged & y$converged
      good[is.na(good)] <- FALSE
      C <- ss_paired_interval(x$c_validation[good], y$c_validation[good])
      calibration <- ss_paired_interval(abs(x$cal_slope[good] - 1), abs(y$cal_slope[good] - 1))
      recovery <- ss_recovery_interval(x$recovered & x$converged, y$recovered & y$converged)
      data.frame(arm = x$arm[1], reference = reference, cell = x$cell[1],
        c_n = C["n"], c_difference = C["delta"], c_lower = C["lower"], c_upper = C["upper"],
        cal_n = calibration["n"], cal_error_difference = calibration["delta"],
        recovery_difference = recovery["delta"],
        recovery_lower = recovery["lower"], recovery_upper = recovery["upper"], row.names = NULL)
    }))
  }))
  candidates <- setdiff(unique(summary$arm), c(references, "exp0", "exp1", "unguarded"))
  gates <- do.call(rbind, lapply(candidates, function(arm) {
    x <- summary[summary$arm == arm, ]
    x <- x[match(cells, x$cell), ]
    cmp <- paired[paired$arm == arm & paired$cell %in% cells[1:2], ]
    reference <- summary[summary$arm %in% references, ]
    passed <- data.frame(arm = arm,
      recovery_primary = x$recovery[1] - max(reference$recovery[reference$cell == "primary"]) >= 6,
      recovery_preservation = x$recovery[2] - max(reference$recovery[reference$cell == "preserve"]) >= -3,
      convergence = all(x$converged[1:3] >= 27),
      defined_performance = all(x$valid[1:3] >= 27),
      null = isTRUE(x$false_active_observed[4] >= 27 && x$valid[4] >= 27 &&
          x$gate_null_false_active[4] <= 1 && abs(x$gate_null_c[4] - .5) <= .02),
      objective = sum(x$audited_converged) > 0 &&
        all(x$audited_converged == x$converged & x$audit_fail == 0),
      c_noninferiority = all(cmp$c_n >= 27 & is.finite(cmp$c_difference) & cmp$c_difference >= -.02),
      calibration = all(cmp$cal_n >= 27 & is.finite(cmp$cal_error_difference) & cmp$cal_error_difference <= .20))
    passed$advance <- all(unlist(passed[-1L]))
    passed
  }))
  list(summary = summary, paired = paired, gates = gates)
}

#' Summarize structural changes within the nonnegative diagnostic fitter
#' @param checkpoint_dir Directory of paired evaluation checkpoints.
#' @param expected Number of paired datasets in the evaluation metrics.
#' @return One row per diagnostic arm and cell with the number and mean of aligned matches.
#' @examples
#' # ss_diagnostic_alignment("data/survival_candidate_fits/evaluate", 120)
ss_diagnostic_alignment <- function(checkpoint_dir, expected) {
  files <- list.files(checkpoint_dir, "\\.rds$", full.names = TRUE)
  if (length(files) != expected) stop("Paired diagnostic checkpoints are incomplete.")
  arms <- c("exp1", "unguarded", "guarded", "fixed_tau", "spectral", "share", "tempered")
  rows <- do.call(rbind, lapply(files, function(path) {
    saved <- readRDS(path)
    metrics <- saved$metrics
    reference <- saved$fits[[match("exp0", metrics$arm)]]
    do.call(rbind, lapply(arms, function(arm) {
      f <- saved$fits[[match(arm, metrics$arm)]]
      data.frame(arm = arm, cell = metrics$cell[1],
        similarity = if (is.list(f) && is.list(reference)) ss_aligned_loading(f$F, reference$F) else NA_real_)
    }))
  }))
  subsets <- split(rows, list(rows$arm, rows$cell), drop = TRUE)
  do.call(rbind, lapply(subsets, function(x) {
    data.frame(arm = x$arm[1], cell = x$cell[1],
      n = sum(is.finite(x$similarity)), mean_similarity = ss_finite_mean(x$similarity))
  }))
}

#' Identify which program drives recovery in the separate-program arm
#' @param checkpoint_dir Directory of paired evaluation checkpoints.
#' @return One row per dataset in the two realistic-signal cells with the matched
#'   column, fifth-loading truth correlation and a held-out score deletion diagnostic.
#' @examples
#' # ss_separate_attribution("data/survival_candidate_fits/evaluate")
ss_separate_attribution <- function(checkpoint_dir) {
  source("results/benchmark_sim/run_yfb_near_threshold.R")
  source("results/benchmark_sim/run_yfb_survival_weight_p2000.R")
  source("results/benchmark_sim/run_yfb_supervision_decision.R")
  paths <- list.files(checkpoint_dir, "^(primary|preserve)-[0-9]+-0[.]rds$", full.names = TRUE)
  do.call(rbind, lapply(paths, function(path) {
    saved <- readRDS(path)
    index <- match("separate", saved$metrics$arm)
    fit <- saved$fits[[index]]
    if (!is.list(fit)) stop("Separate-program fit unavailable: ", path)
    row <- saved$metrics[index, ]
    share <- if (row$cell == "primary") .0005 else .001
    d <- s14_data(row$seed, share, "real_like")
    valid <- ss_prepare(d$Y, sweep(d$Yv, 2, d$validation_sd / d$training_sd, "*"))$validation
    correlations <- suppressWarnings(drop(cor(fit$F, d$truth)))
    correlations[!is.finite(correlations)] <- 0
    last <- ncol(fit$F)
    keep <- seq_len(last - 1L)
    reduced <- drop(valid %*% fit$F[, keep, drop = FALSE] %*% fit$beta[keep])
    data.frame(seed = row$seed, cell = row$cell, recovered = row$recovered && row$converged,
      best_column = which.max(abs(correlations)), new_abs_r = abs(correlations[last]),
      new_active = fit$active[last], correct_direction = fit$beta[last] * correlations[last] > 0,
      full_c = row$c_validation, deleted_score_c = if (sd(reduced) > 1e-8)
        frozen_reverse_cindex(reduced, d$tv, d$ev) else NA_real_)
  }))
}

if (sys.nframe() == 0L) {
  out <- "results/benchmark_sim/outputs/survival_candidate_screen_2026-11-28"
  metrics <- read.csv(file.path(out, "evaluate.csv"))
  tables <- ss_summarize(metrics)
  source("results/benchmark_sim/run_survival_candidate_screen.R")
  tables$diagnostic_similarity <- ss_diagnostic_alignment("data/survival_candidate_fits/evaluate",
    nrow(unique(metrics[c("seed", "cell")])))
  tables$separate_attribution <- ss_separate_attribution("data/survival_candidate_fits/evaluate")
  for (name in names(tables))
    write.csv(tables[[name]], file.path(out, paste0(name, ".csv")), row.names = FALSE)
  print(tables$gates, row.names = FALSE)
}
