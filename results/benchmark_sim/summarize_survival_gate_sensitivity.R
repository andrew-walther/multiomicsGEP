# ============================================================
# Script: summarize_survival_gate_sensitivity.R
# Purpose: Re-score saved synthetic fits over recovery definitions without refitting.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: R parallel and the S-14 simulation generator.
# Run: Rscript results/benchmark_sim/summarize_survival_gate_sensitivity.R [workers]
#      Rscript results/benchmark_sim/summarize_survival_gate_sensitivity.R --review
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

#' Measure centered structural loading alignment with the entire fitted span
#' @param truth Planted loading or held-fixed direction, one element per gene.
#' @param loadings Gene-by-program structural loadings in the same gene order.
#' @return Fraction of centered truth variance explained by its projection.
#' @examples
#' gate_span_r2(1:4, cbind(1:4, 4:1))
gate_span_r2 <- function(truth, loadings) {
  centered <- truth - mean(truth)
  total <- sum(centered^2)
  if (!is.finite(total) || total <= 0) stop("Span alignment needs a nonconstant direction.")
  X <- scale(loadings, scale = FALSE)
  norms <- sqrt(colSums(X^2))
  live <- norms > 0
  if (!any(live)) return(0)
  X <- sweep(X[, live, drop = FALSE], 2L, norms[live], "/")
  residual <- qr.resid(qr(X), centered)
  max(0, min(1, 1 - sum(residual^2) / total))
}

#' Summarize seed-paired contrasts with a common bootstrap over seeds
#' @param rows Long data with seed, cell, arm and named numerical metrics.
#' @param measures Names of columns to summarize on their existing scale.
#' @param resamples Integer matrix of seed row indices, one draw per column.
#' @return Paired mean changes, standard deviations and percentile intervals,
#'   with each arm contrasted against the seed-matched EBMF plus Cox change.
#' @examples
#' # gate_permutation_contrasts(rows, c("fisher_z"), resamples)
gate_permutation_contrasts <- function(rows, measures, resamples) {
  real <- rows[rows$cell == "primary", ]
  perm <- rows[rows$cell == "null", ]
  ref <- real[real$arm == "two_step", ]
  seeds <- sort(unique(ref$seed))
  stopifnot(length(seeds) == nrow(resamples), all(resamples %in% seq_along(seeds)))
  do.call(rbind, lapply(measures, function(metric) {
    changes <- lapply(split(real, real$arm), function(arm) {
      p <- perm[perm$arm == arm$arm[1], ]
      stopifnot(identical(sort(arm$seed), seeds), identical(sort(p$seed), seeds))
      real_values <- arm[[metric]][match(seeds, arm$seed)]
      null_values <- p[[metric]][match(seeds, p$seed)]
      stopifnot(all(is.finite(real_values)), all(is.finite(null_values)))
      list(real = real_values, null = null_values, delta = real_values - null_values)
    })
    do.call(rbind, lapply(names(changes), function(arm) {
      x <- changes[[arm]]
      did <- x$delta - changes$two_step$delta
      paired <- cbind(x$delta, did)
      ci <- apply(paired, 2, function(d) {
        boot <- colMeans(matrix(d[resamples], nrow = nrow(resamples)))
        unname(quantile(boot, c(.025, .975)))
      })
      data.frame(arm = arm, metric, seeds = length(seeds),
                 primary_mean = mean(x$real), permuted_mean = mean(x$null),
                 difference = mean(x$delta), lower = ci[1, 1], upper = ci[2, 1],
                 paired_sd = sd(x$delta), did = mean(did),
                 did_lower = ci[1, 2], did_upper = ci[2, 2], did_sd = sd(did))
    }))
  }))
}

#' Score the four saved arms using best match, exclusive match and span
#' @param checkpoint Saved candidate screen record.
#' @param d Reconstructed generator output in the saved expression units.
#' @return One row per arm with all alignment measures.
#' @examples
#' # gate_review_alignment(checkpoint, d)
gate_review_alignment <- function(checkpoint, d) {
  arms <- c("two_step", "canonical", "separate", "cox_screen")
  rows <- match(arms, checkpoint$metrics$arm)
  stopifnot(!anyNA(rows))
  do.call(rbind, lapply(rows, function(i) {
    fit <- checkpoint$fits[[i]]
    stopifnot(isTRUE(fit$converged), nrow(fit$F) == length(d$truth))
    r <- abs(drop(suppressWarnings(cor(fit$F, d$truth))))
    r[is.na(r)] <- 0
    best <- which.max(r)
    match <- ss_aligned_loading(d$structural_truth, fit$F, return_match = TRUE)
    top <- head(order(abs(fit$F[, best]), decreasing = TRUE), 50L)
    exclusive_order <- order(abs(fit$F[, match[3L]]), decreasing = TRUE)
    span_r2 <- gate_span_r2(d$truth, fit$F)
    data.frame(checkpoint$metrics[i, c("seed", "cell", "arm")],
               abs_r = r[best], fisher_z = atanh(r[best]),
               precision50 = mean(d$truth[top] != 0),
               one_to_one_z = atanh(r[match[3L]]),
               exclusive_precision50 = mean(d$truth[head(exclusive_order, 50L)] != 0),
               exclusive_precision300 = mean(d$truth[head(exclusive_order, 300L)] != 0),
               span_r2, span_z = atanh(sqrt(span_r2)))
  }))
}

#' Evaluate oracle concordance implied by a proportional hazards predictor
#' @param eta Validation log hazards for a reconstructed cell.
#' @return Conditional expected uncensored concordance over validation pairs.
#' @examples
#' gate_oracle_concordance(c(0, log(2)))
gate_oracle_concordance <- function(eta) {
  differences <- outer(eta, eta, "-")
  # The common baseline cancels from the probability of which subject fails first.
  mean(plogis(abs(differences[upper.tri(differences)])))
}

#' Reanalyze the checkpoint pairs and audit eligibility for a precision bridge
#' @param checkpoints Folder containing saved evaluation checkpoints.
#' @param out Aggregate output folder with the frozen PDAC CV summary.
#' @return Invisibly, NULL after writing the three review tables.
#' @examples
#' # gate_saved_review(checkpoints, out)
gate_saved_review <- function(checkpoints, out) {
  seeds <- 11:40
  cells <- c("primary", "null", "preserve", "positive")
  by_seed <- lapply(seeds, function(seed) {
    generated <- lapply(setNames(cells, cells), function(cell) ss_cell_data(seed, cell))
    saved <- lapply(setNames(cells, cells), function(cell) {
      z <- readRDS(file.path(checkpoints, sprintf("%s-%d-0.rds", cell, seed)))
      stopifnot(all(z$metrics$cell == cell), all(z$metrics$seed == seed))
      z
    })
    # In ss_task the null permutation changes only time/event pairs. The
    # expression standardization receives the same training and validation matrices.
    if (!identical(generated$primary$Y, generated$null$Y) ||
        !identical(generated$primary$Yv, generated$null$Yv))
      stop("Expression differs between the primary and null replay at seed ", seed)
    ebmf <- lapply(saved[c("primary", "null")], function(z)
      z$fits[[match("two_step", z$metrics$arm)]]$F)
    if (!identical(ebmf$primary, ebmf$null)) stop("Saved EBMF loadings differ at seed ", seed)
    alignment <- rbind(gate_review_alignment(saved$primary, generated$primary),
                       gate_review_alignment(saved$null, generated$null))
    bridge <- do.call(rbind, lapply(setdiff(cells, "null"), function(cell) {
      d <- generated[[cell]]
      z <- saved[[cell]]
      fit <- z$fits[[match("canonical", z$metrics$arm)]]
      missing <- setdiff(c("EL", "EL2", "EBeta2"), names(fit))
      # The saved F, beta and tau give EF, EBeta and Tau. EL is needed
      # even for the bound in share_targeted_ws(), and EBeta2 is required.
      share <- NA_real_
      if (!length(missing)) {
        validation <- sweep(d$Yv, 2L, d$validation_sd / d$training_sd, "*")
        Y <- ss_prepare(d$Y, validation)$train
        fit$EF <- fit$F
        fit$EBeta <- fit$beta
        fit$Tau <- fit$tau
        fit$canonicalize <- TRUE
        fit$history$converged <- fit$converged
        audit <- share_targeted_ws(fit, Y, d$time, d$event, target_share = .01)
        share <- audit$diagnostics$directional_share[audit$selected_program]
      }
      data.frame(cell, share, missing = toString(missing),
                 oracle_C = gate_oracle_concordance(d$oracle),
                 observed_oracle_C = frozen_reverse_cindex(d$oracle, d$tv, d$ev))
    }))
    list(alignment = alignment, bridge = bridge)
  })
  m <- do.call(rbind, lapply(by_seed, `[[`, "alignment"))
  set.seed(241129L)
  draws <- matrix(sample.int(length(seeds), length(seeds) * 10000L, replace = TRUE),
                  nrow = length(seeds))
  a1 <- gate_permutation_contrasts(m, c("fisher_z", "precision50", "abs_r"), draws)
  a2 <- gate_permutation_contrasts(m, c("one_to_one_z", "span_r2", "span_z",
                                        "exclusive_precision50", "exclusive_precision300"), draws)
  b <- do.call(rbind, lapply(by_seed, `[[`, "bridge"))
  bridge <- do.call(rbind, lapply(split(b, b$cell), function(x) {
    available <- is.finite(x$share)
    data.frame(cell = x$cell[1], datasets = nrow(x), datasets_with_share = sum(available),
               mean_directional_share = if (any(available)) mean(x$share[available]) else NA_real_,
               missing_moments = toString(unique(x$missing)), oracle_C = mean(x$oracle_C),
               observed_oracle_C = mean(x$observed_oracle_C), pdac_CV_C = NA_real_)
  }))
  cv <- read.csv(file.path(out, "pdac_cv_summary.csv"))
  cv <- cv[cv$arm %in% c("twostep", "w1", "separate"), ]
  pdac <- data.frame(cell = paste0("PDAC_", cv$arm), datasets = cv$folds,
                     datasets_with_share = NA_integer_, mean_directional_share = NA_real_,
                     missing_moments = "", oracle_C = NA_real_, observed_oracle_C = NA_real_,
                     pdac_CV_C = cv$mean_C_within)
  write.csv(a1, file.path(out, "permutation_contrast.csv"), row.names = FALSE)
  write.csv(a2, file.path(out, "matching_robustness.csv"), row.names = FALSE)
  write.csv(rbind(bridge, pdac), file.path(out, "share_bridge.csv"), row.names = FALSE)
  message("Identical primary/permuted expression and saved EBMF loadings for all ",
          length(seeds), " seeds.")
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  Sys.setenv(VECLIB_MAXIMUM_THREADS=1, OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1)
  source("results/benchmark_sim/run_yfb_near_threshold.R")
  source("results/benchmark_sim/run_yfb_survival_weight_p2000.R")
  source("results/benchmark_sim/run_yfb_supervision_decision.R")
  args <- commandArgs(TRUE)
  if (identical(args, "--review")) {
    source("results/benchmark_sim/run_survival_candidate_screen.R")
    source("code/share_targeted_ws.R")
    gate_saved_review("data/survival_candidate_fits/evaluate",
                      "results/benchmark_sim/outputs/survival_gate_followup_2026-11-28")
    quit(save = "no")
  }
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
