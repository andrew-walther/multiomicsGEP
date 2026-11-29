# ============================================================
# Script: summarize_survival_gate_sensitivity.R
# Purpose: Re-score saved synthetic fits over recovery definitions without refitting.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: R parallel and the S-14 simulation generator.
# Run: Rscript results/benchmark_sim/summarize_survival_gate_sensitivity.R [workers]
# ============================================================

#' Rebuild the truth and audit recovery for one saved paired dataset
#' @param path Saved November 28 synthetic checkpoint.
#' @return One row per arm with loading alignment, direction, activity and gene precision.
#' @examples
#' # gate_audit_dataset("data/survival_candidate_fits/evaluate/primary-11-0.rds")
gate_audit_dataset <- function(path) {
  z <- readRDS(path)
  metrics <- z$metrics
  d <- s14_data(metrics$seed[1], if (metrics$cell[1] == "preserve") .001 else .0005, "real_like")
  do.call(rbind, lapply(seq_len(nrow(metrics)), function(i) {
    fit <- z$fits[[i]]
    corr <- if (is.list(fit)) suppressWarnings(drop(cor(fit$F, d$truth))) else NA_real_
    live <- is.finite(corr)
    best <- if (any(live)) which.max(replace(abs(corr), !live, -Inf)) else NA_integer_
    signed <- is.list(fit) && is.finite(best) && fit$beta[best] * corr[best] > 0
    active <- is.list(fit) && is.finite(best) && fit$active[best]
    # Break exact loading ties by the fixed synthetic gene order.
    genes <- if (is.finite(best)) head(order(abs(fit$F[, best]), decreasing = TRUE), 50L) else integer()
    separate <- is.list(fit) && metrics$arm[i] == "separate"
    data.frame(metrics[i, c("seed", "cell", "arm", "converged", "recovered")],
      r = abs(corr[best]), signed = signed, active = active,
      precision50 = if (length(genes)) mean(d$truth[genes] != 0) else NA_real_,
      truth_prevalence = mean(d$truth != 0),
      new_r = if (separate) abs(corr[5L]) else NA_real_,
      new_signed = separate && is.finite(corr[5L]) && fit$beta[5L] * corr[5L] > 0,
      new_active = separate && fit$active[5L])
  }))
}

#' Count converged fits that meet the chosen definition of alignment or recovery
#' @param d Audit rows for one arm and cell.
#' @param threshold Minimum absolute loading correlation.
#' @param rule One of active, sign, or alignment.
#' @return One count for each threshold.
#' @examples
#' gate_count(data.frame(r=.3, converged=TRUE, signed=TRUE, active=FALSE), c(.2,.4), "sign")
gate_count <- function(d, threshold, rule) {
  eligible <- d$converged & is.finite(d$r)
  if (rule != "alignment") eligible <- eligible & d$signed
  if (rule == "active") eligible <- eligible & d$active
  vapply(threshold, function(t) sum(d$r[eligible] >= t), integer(1))
}

#' Scan observed correlation thresholds for the six-dataset margin
#' @param rows Full synthetic audit rows.
#' @return One row per candidate and rule plus a signed-YFB versus EBMF reference contrast.
#' @examples
#' # gate_breakpoints(audit_rows)
gate_breakpoints <- function(rows) {
  primary <- split(rows[rows$cell == "primary", ], rows$arm[rows$cell == "primary"])
  preserve <- split(rows[rows$cell == "preserve", ], rows$arm[rows$cell == "preserve"])
  null <- split(rows[rows$cell == "null", ], rows$arm[rows$cell == "null"])
  grid <- sort(unique(c(.7, 0, rows$r[is.finite(rows$r)])), decreasing = TRUE)
  do.call(rbind, lapply(c("active", "sign", "alignment"), function(rule) {
    do.call(rbind, lapply(names(primary), function(arm) {
      refs <- if (arm == "canonical") "two_step" else c("canonical", "two_step")
      delta <- gate_count(primary[[arm]], grid, rule) -
        Reduce(pmax, lapply(primary[refs], gate_count, threshold = grid, rule = rule))
      preserve_delta <- gate_count(preserve[[arm]], grid, rule) -
        Reduce(pmax, lapply(preserve[refs], gate_count, threshold = grid, rule = rule))
      passed <- which(delta >= 6 & preserve_delta >= -3)
      i <- if (length(passed)) passed[1L] else which.max(delta)
      data.frame(arm = arm, rule = rule, max_primary_gain = max(delta),
        max_cutoff_meeting_count_margins = if (length(passed)) grid[i] else NA_real_,
        shown_cutoff = grid[i], candidate_count = gate_count(primary[[arm]], grid[i], rule),
        canonical_count = gate_count(primary$canonical, grid[i], rule),
        two_step_count = gate_count(primary$two_step, grid[i], rule),
        preservation_delta = preserve_delta[i], permuted_count = gate_count(null[[arm]], grid[i], rule))
    }))
  }))
}

if (sys.nframe() == 0L) {
  Sys.setenv(VECLIB_MAXIMUM_THREADS=1, OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1)
  source("results/benchmark_sim/run_yfb_near_threshold.R")
  source("results/benchmark_sim/run_yfb_survival_weight_p2000.R")
  source("results/benchmark_sim/run_yfb_supervision_decision.R")
  args <- commandArgs(TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 1L
  paths <- list.files("data/survival_candidate_fits/evaluate",
    "^(primary|preserve|null)-[0-9]+-0[.]rds$", full.names = TRUE)
  if (length(paths) != 90L) stop("The primary, preservation and permutation checkpoints are incomplete.")
  m <- do.call(rbind, parallel::mclapply(paths, gate_audit_dataset, mc.cores = workers))
  signal <- m[m$cell != "null", ]
  stopifnot(nrow(m) == 1170L, all(with(signal,
    recovered == (converged & signed & active & is.finite(r) & r >= .7))))
  thresholds <- c(.7, .6, .5, .4, .35, .3, .25, .2, .15, .1, 0)
  grouped <- split(m, list(m$cell, m$arm), drop = TRUE)
  z <- do.call(rbind, lapply(grouped, function(d) {
    new <- with(d, converged & new_signed & new_active & is.finite(new_r))
    data.frame(arm = d$arm[1], cell = d$cell[1], threshold = thresholds,
      recovered = gate_count(d, thresholds, "active"),
      alignment_only = gate_count(d, thresholds, "alignment"),
      sign_without_activity = gate_count(d, thresholds, "sign"),
      new_direction = vapply(thresholds, function(t) sum(d$new_r[new] >= t), integer(1)))
  }))
  q <- aggregate(cbind(r, precision50, truth_prevalence) ~ arm + cell,
    m[m$converged & is.finite(m$precision50), ], mean)
  out <- "results/benchmark_sim/outputs/survival_gate_followup_2026-11-28"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(z, file.path(out, "recovery_thresholds.csv"), row.names = FALSE)
  write.csv(q, file.path(out, "gene_precision.csv"), row.names = FALSE)
  write.csv(gate_breakpoints(m), file.path(out, "recovery_breakpoints.csv"), row.names = FALSE)
}
