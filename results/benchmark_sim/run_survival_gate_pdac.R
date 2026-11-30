# ============================================================
# Script: run_survival_gate_pdac.R
# Purpose: Evaluate three locked rank-five survival estimators on PDAC.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: survival, ebnm, yaml, parallel and repository YFB helpers
# Run: Rscript results/benchmark_sim/run_survival_gate_pdac.R train [workers]
#      Rscript results/benchmark_sim/run_survival_gate_pdac.R external
#      Rscript results/benchmark_sim/run_survival_gate_pdac.R diagnostics
# ============================================================
# Run from the repository root. Fold fits can use fork workers on macOS/Linux
# with one BLAS thread per worker. Patient-level data and trained models stay
# under ignored data/. Five-fold CV learns each cohort's scaling on its
# training rows. External series follow the frozen S-12 z-score convention.

# Setup ----

source("results/benchmark_sim/run_survival_candidate_screen.R")
source("results/benchmark_sim/run_yfb_supervised_real.R")
source("results/benchmark_sim/supervision_candidate_alternatives.R")
source("results/benchmark_sim/summarize_survival_gate_sensitivity.R")
source("code/lb_yfb_study.R")
source("results/benchmark_sim/score_lb_yfb_external.R")

# Fit and score ----

#' Fit the locked models on one D4 training complement
#' @param fold Zero for all training patients, or the held-out fold label.
#' @param d Prepared raw D4 matrix, outcomes, cohort and five fold labels.
#' @param cfg Parsed project configuration.
#' @return Fit lists and held-out performance, with the same genes for every arm.
#' @examples
#' # pdac_gate_fit_fold(1L, d, cfg)
pdac_gate_fit_fold <- function(fold, d, cfg) {
  tr <- if (fold == 0L) seq_along(d$fold) else which(d$fold != fold)
  te <- if (fold == 0L) integer() else which(d$fold == fold)
  Y <- lb_yfb_study_scale(d$X, d$cohort, tr, "zscore")
  fit_y <- Y[tr, , drop = FALSE]
  time <- d$time[tr]
  event <- d$status[tr]
  K <- cfg$benchmark$k_working_yfb
  set.seed(42L)
  two <- ss_signed(fit_y, time, event, K, cfg, 0)
  set.seed(42L)
  canonical <- ss_signed(fit_y, time, event, K, cfg, 1)
  two$split_seed <- 271803L
  separate <- ss_arm_alternative("separate", fit_y, time, event, K, 10000, cfg, two)
  fits <- list(twostep = two, w1 = canonical, separate = separate)
  status <- vapply(fits, function(fit) isTRUE(fit$converged), logical(1))
  if (!all(status)) stop("Nonconverged fold ", fold, " arms: ", toString(names(fits)[!status]))
  stopifnot(identical(unname(separate$F[, -K, drop = FALSE]), unname(two$F[, -K, drop = FALSE])),
            !length(intersect(separate$training_rows, separate$coefficient_rows)),
            setequal(c(separate$training_rows, separate$coefficient_rows), seq_along(tr)))
  risks <- pdac_gate_risk(Y, fits)
  metrics <- NULL
  if (length(te)) metrics <- do.call(rbind, lapply(names(risks), function(arm) {
    risk <- risks[[arm]]
    C <- lb_yfb_study_concordance(risk[te], d$time[te], d$status[te], d$cohort[te])
    cvpl <- calc_cox_taylor_yf(risk, d$time, d$status)$logPL -
      calc_cox_taylor_yf(risk[tr], d$time[tr], d$status[tr])$logPL
    data.frame(fold = fold, arm = arm, patients = length(te), events = sum(d$status[te]),
      C, cvpl = cvpl, converged = TRUE)
  }))
  list(fold = fold, fits = fits, metrics = metrics)
}

#' Project expression with the locked coefficients
#' @param Y Prepared matrix with fitted genes in the original order.
#' @param fits Three named fitted model states with loading matrix F and beta.
#' @return Risks for all models plus the separate fit with its fifth term removed.
#' @examples
#' # pdac_gate_risk(Y, fits)
pdac_gate_risk <- function(Y, fits) {
  risks <- lapply(fits, function(fit) drop(Y %*% fit$F %*% fit$beta))
  fifth <- ncol(fits$separate$F)
  risks$separate_drop5 <- risks$separate -
    drop(Y %*% fits$separate$F[, fifth]) * fits$separate$beta[fifth]
  risks
}

#' Describe loading agreement after sign alignment and factor matching
#' @param folds Successful fit records, with the full fit first.
#' @return One row per fit with fifth-program similarity and activity.
#' @examples
#' # pdac_gate_structure(folds)
pdac_gate_structure <- function(folds) {
  full <- folds[[1L]]$fits$separate
  k <- ncol(full$F)
  top <- function(x) head(order(abs(x), decreasing = TRUE), 50L)
  do.call(rbind, lapply(folds, function(fold) {
    fits <- fold$fits
    F <- fits$separate$F
    fifth <- F[, k]
    agreement <- suppressWarnings(drop(cor(fifth, fits$twostep$F)))
    seen <- which(is.finite(agreement))
    best <- if (length(seen)) seen[which.max(abs(agreement[seen]))] else NA_integer_
    full_correlation <- stats::cor(fifth, full$F[, k])
    direction <- sign(fits$separate$beta[k] * full$beta[k])
    data.frame(fold = fold$fold, fifth_abs_r_full = abs(full_correlation),
      fifth_risk_oriented_r_full = if (direction == 0) NA_real_ else full_correlation * direction,
      fifth_top50_overlap_full = length(intersect(top(fifth), top(full$F[, k]))),
      fifth_best_ebmf = best, fifth_abs_r_ebmf = abs(agreement[best]),
      fifth_top50_overlap_ebmf = if (is.na(best)) NA_integer_ else
        length(intersect(top(fifth), top(fits$twostep$F[, best]))),
      fifth_active = fits$separate$active[k], fifth_coefficient_positive = fits$separate$beta[k] > 0,
      fifth_training_discovery_n = length(fits$separate$training_rows),
      fifth_training_coefficient_n = length(fits$separate$coefficient_rows),
      mean_aligned_w1_ebmf_r = ss_aligned_loading(fits$w1$F, fits$twostep$F))
  }))
}

#' Summarize paired fold concordance
#' @param cv Fold-arm table.
#' @param comparisons Named list of two-arm vectors, candidate first.
#' @return Mean difference and paired fold SE for within-cohort and pooled C.
#' @examples
#' # pdac_gate_cv_pairs(cv, comparisons)
pdac_gate_cv_pairs <- function(cv, comparisons) {
  do.call(rbind, lapply(names(comparisons), function(id) {
    arm <- comparisons[[id]]
    x <- cv[cv$arm == arm[1L], ]
    y <- cv[cv$arm == arm[2L], ]
    stopifnot(identical(x$fold, y$fold))
    do.call(rbind, lapply(c("C_within", "C_pooled"), function(metric) {
      delta <- x[[metric]] - y[[metric]]
      data.frame(contrast = id, metric = metric, folds = length(delta),
        defined = sum(is.finite(delta)), estimate = mean(delta), SE = sd(delta) / sqrt(length(delta)))
    }))
  }))
}

#' Train and freeze all model definitions before external scoring
#' @param input Ignored raw D4 preparation.
#' @param frozen Ignored file for full-fit and fold states.
#' @param out Aggregate output destination.
#' @param workers Number of parallel fold workers.
#' @param cfg Project configuration.
#' @param comparisons Named vectors of arms to compare.
#' @return Invisible NULL.
#' @examples
#' # pdac_gate_train(input, frozen, out, 2L, cfg, comparisons)
pdac_gate_train <- function(input, frozen, out, workers, cfg, comparisons) {
  if (file.exists(frozen)) stop("Frozen fit already exists: ", frozen)
  d <- readRDS(input)
  stopifnot(nrow(d$X) == 273L, ncol(d$X) == 2218L, !anyDuplicated(d$genes),
            length(d$genes) == ncol(d$X), sum(d$status) == 139L,
            setequal(d$fold, 1:5), setequal(d$cohort, cfg$pdac$training_cohorts),
            cfg$benchmark$k_working_yfb == 5L)
  s11_load()
  source("code/fit_yfb_supervised.R")
  folds <- parallel::mclapply(0:5, pdac_gate_fit_fold, d = d, cfg = cfg, mc.cores = workers)
  failed <- vapply(folds, inherits, logical(1), "try-error")
  if (any(failed)) stop("Training failed: ", paste(unique(as.character(folds[failed])), collapse = " | "))
  cv <- do.call(rbind, lapply(folds, `[[`, "metrics"))
  stopifnot(nrow(cv) == 20L, all(table(cv$arm) == 5L), all(is.finite(cv$C_within)))
  cv_summary <- do.call(rbind, lapply(split(cv, cv$arm), function(x) {
    data.frame(arm = x$arm[1L], folds = nrow(x), mean_C_within = mean(x$C_within),
      SE_C_within = sd(x$C_within) / sqrt(nrow(x)), mean_C_pooled = mean(x$C_pooled),
      SE_C_pooled = sd(x$C_pooled) / sqrt(nrow(x)), mean_cvpl = mean(x$cvpl))
  }))
  structure <- pdac_gate_structure(folds)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  dir.create(dirname(frozen), showWarnings = FALSE, recursive = TRUE)
  temporary <- tempfile("frozen-", tmpdir = dirname(frozen))
  saveRDS(list(genes = d$genes, full = folds[[1L]]$fits, folds = folds,
               freeze = format(Sys.time(), tz = "UTC", usetz = TRUE)), temporary)
  if (!file.rename(temporary, frozen)) stop("Could not publish frozen model state.")
  write.csv(cv, file.path(out, "pdac_cv_folds.csv"), row.names = FALSE)
  write.csv(cv_summary, file.path(out, "pdac_cv_summary.csv"), row.names = FALSE)
  write.csv(pdac_gate_cv_pairs(cv, comparisons), file.path(out, "pdac_cv_paired.csv"), row.names = FALSE)
  write.csv(structure, file.path(out, "pdac_structure.csv"), row.names = FALSE)
  print(cv_summary, row.names = FALSE)
  invisible(NULL)
}

# Saved-fit diagnostics ----

#' Compare each pair of fold-specific ridge directions
#' @param directions Matrix with genes in rows and outer folds in columns.
#' @param k Number of genes ranked by absolute loading. Ties use the fixed gene order.
#' @return One row per fold pair with absolute Pearson correlation and top-gene overlap.
#' @examples
#' pdac_gate_direction_pairs(cbind(1:5, 5:1, c(2, 4, 1, 3, 5)), k = 2)
pdac_gate_direction_pairs <- function(directions, k = 50L) {
  stopifnot(ncol(directions) >= 2L, k > 0L, k <= nrow(directions),
            all(is.finite(directions)), all(apply(directions, 2L, stats::sd) > 0))
  pairs <- utils::combn(ncol(directions), 2L)
  top <- lapply(seq_len(ncol(directions)), function(j) {
    order(abs(directions[, j]), decreasing = TRUE)[seq_len(k)]
  })
  data.frame(fold = pairs[1L, ], other_fold = pairs[2L, ],
    abs_r = abs(stats::cor(directions))[t(pairs)],
    overlap = vapply(seq_len(ncol(pairs)), function(i) {
      length(intersect(top[[pairs[1L, i]]], top[[pairs[2L, i]]]))
    }, integer(1)))
}

#' Define exchangeability blocks closed under each saved training and discovery set
#' @param fold Original outer validation fold labels.
#' @param cohort Original cohort labels.
#' @param discovery Logical matrix of patient membership in every saved discovery subset.
#' @return Factor whose levels define the joint permutation blocks.
#' @examples
#' pdac_gate_outcome_blocks(c(1, 1, 2), c("A", "A", "A"), cbind(c(FALSE, FALSE, TRUE)))
pdac_gate_outcome_blocks <- function(fold, cohort, discovery) {
  stopifnot(length(fold) == nrow(discovery), length(cohort) == nrow(discovery),
            !anyNA(fold), !anyNA(cohort), !anyNA(discovery))
  membership <- drop(discovery %*% 2^(seq_len(ncol(discovery)) - 1L))
  interaction(fold, cohort, membership, drop = TRUE)
}

#' Draw one common permutation of outcome indices within the exchangeability blocks
#' @param block Factor defining the exchangeability blocks.
#' @return Integer indices in patient order. The same index applies to time and event.
#' @examples
#' pdac_gate_permute_outcomes(factor(c("a", "b", "a", "b", "c")))
pdac_gate_permute_outcomes <- function(block) {
  where <- seq_along(block)
  for (rows in split(where, block)) where[rows] <- rows[sample.int(length(rows))]
  where
}

#' Re-estimate the ridge gene direction on the same expression and outcomes as its offset
#' @param X Centered discovery-set expression.
#' @param scores Fixed discovery-set expression-program scores used in the Cox offset.
#' @param time,event Discovery-set outcomes, observed or permuted in pairs.
#' @param lambda Ridge penalty on the gene direction.
#' @param cfg Project configuration with optimizer limits.
#' @return Numeric gene direction. Stops when either Cox optimization fails.
#' @examples
#' # pdac_gate_ridge_direction(X, scores, time, event, 10000, cfg)
pdac_gate_ridge_direction <- function(X, scores, time, event, lambda, cfg) {
  offset <- ss_alt_cox(scores, time, event)
  if (!offset$converged) stop("Four-program discovery Cox fit failed: ", toString(offset$warnings))
  ridge <- ss_alt_ridge(X, time, event, drop(scores %*% offset$beta),
                      lambda, cfg$cavi$max_iter, cfg$cavi$tol)
  if (!ridge$converged) stop("Discovery ridge Cox fit failed: ", ridge$flag)
  ridge$direction
}

#' Recover the fixed discovery design and compare the saved five-program score with a refit
#' @param fold Saved outer-fold record.
#' @param d Prepared PDAC training input in original patient and gene order.
#' @param lambda Ridge penalty from the saved specification.
#' @param cfg Project configuration.
#' @return Saved direction, expression scores and rows needed for the null, the two
#'   span R² values, and held-out concordance for saved and refit score specifications.
#' @examples
#' # pdac_gate_diagnostic_fold(folds[[2L]], d, 10000, cfg)
pdac_gate_diagnostic_fold <- function(fold, d, lambda, cfg) {
  tr <- which(d$fold != fold$fold)
  te <- which(d$fold == fold$fold)
  saved <- fold$fits$separate
  design <- saved[c("training_rows", "coefficient_rows")]
  stopifnot(isTRUE(saved$converged), length(te) > 0L,
            identical(sort(as.integer(unlist(design, use.names = FALSE))), seq_along(tr)))
  Y <- lb_yfb_study_scale(d$X, d$cohort, tr, "zscore")
  discovery <- tr[saved$training_rows]
  coefficient <- tr[saved$coefficient_rows]
  X <- scale(Y[discovery, , drop = FALSE], center = TRUE, scale = FALSE)
  K <- ncol(saved$F)
  fifth <- saved$F[, K]
  four <- saved$F[, -K, drop = FALSE]
  full <- fold$fits$twostep$F
  stopifnot(identical(unname(four), unname(full[, -K, drop = FALSE])))
  scores <- X %*% four
  observed <- pdac_gate_ridge_direction(X, scores, d$time[discovery], d$status[discovery],
                                       lambda, cfg)
  if (!isTRUE(all.equal(unname(fifth), unname(observed), tolerance = 1e-8)))
    stop("Saved ridge direction was not reproduced in outer fold ", fold$fold)

  # Both score models estimate their coefficients on the saved disjoint subset.
  Z <- Y %*% four
  refit <- ss_alt_cox(Z[coefficient, , drop = FALSE], d$time[coefficient], d$status[coefficient])
  if (!refit$converged) stop("Four-program coefficient refit failed in fold ", fold$fold)
  risk <- pdac_gate_risk(Y, list(separate = saved))
  risk$refit_four <- drop(Z %*% refit$beta)
  cv <- vapply(risk, function(eta) {
    lb_yfb_study_concordance(eta[te], d$time[te], d$status[te], d$cohort[te])$C_within
  }, numeric(1))
  saved_cv <- fold$metrics$C_within[match(c("separate", "separate_drop5"), fold$metrics$arm)]
  stopifnot(all(is.finite(cv)), isTRUE(all.equal(unname(cv[1:2]), saved_cv, tolerance = 1e-12)))
  list(discovery = discovery, X = X, scores = scores, fifth = fifth,
       span = c(four_expression = gate_span_r2(fifth, four), full_ebmf = gate_span_r2(fifth, full)),
       cv = c(cv, five_minus_refit = cv[["separate"]] - cv[["refit_four"]],
                   five_minus_deletion = cv[["separate"]] - cv[["separate_drop5"]]))
}

#' Audit PDAC direction stability, novelty and training-only concordance
#' @param input Ignored prepared PDAC data with raw genes and outer fold labels.
#' @param frozen Ignored saved fit state from the original PDAC follow-up.
#' @param out Aggregate output directory.
#' @param cfg Project configuration.
#' @return The aggregate diagnostic table, invisibly. The CSV includes only fold-level
#'   and across-fold summaries, without patient outcomes or patient-level scores.
#' @examples
#' # pdac_gate_direction_stability(input, frozen, out, cfg)
pdac_gate_direction_stability <- function(input, frozen, out, cfg) {
  d <- readRDS(input)
  saved <- readRDS(frozen)
  folds <- Filter(function(fold) fold$fold > 0L, saved$folds)
  stopifnot(identical(saved$genes, d$genes), ncol(d$X) == length(d$genes),
            identical(vapply(folds, function(fold) as.integer(fold$fold), integer(1)), 1:5))
  lambda <- 10000
  replicates <- 20L
  set.seed(291128L)
  source("code/fit_yfb_supervised.R")
  review <- lapply(folds, pdac_gate_diagnostic_fold, d = d, lambda = lambda, cfg = cfg)

  directions <- vapply(review, `[[`, numeric(ncol(d$X)), "fifth")
  observed <- pdac_gate_direction_pairs(directions)
  metrics <- c("abs_r", "overlap")
  observed_mean <- colMeans(observed[, metrics])
  discovery <- vapply(review, function(item) seq_along(d$fold) %in% item$discovery,
                      logical(length(d$fold)))
  block <- pdac_gate_outcome_blocks(d$fold, d$cohort, discovery)
  null_mean <- vapply(seq_len(replicates), function(draw) {
    index <- pdac_gate_permute_outcomes(block)
    null <- vapply(review, function(item) {
      permuted <- index[item$discovery]
      pdac_gate_ridge_direction(item$X, item$scores, d$time[permuted], d$status[permuted],
                               lambda, cfg)
    }, numeric(ncol(d$X)))
    colMeans(pdac_gate_direction_pairs(null)[, metrics])
  }, numeric(length(metrics)))

  # Tidy output keeps raw fold and permutation summaries alongside their means.
  span <- vapply(review, `[[`, numeric(2L), "span")
  cv <- vapply(review, `[[`, numeric(5L), "cv")
  rows <- data.frame(
    section = c(rep("fold_pair", nrow(observed) * length(metrics)),
                rep("span", length(span)), rep("cv", length(cv)),
                rep("null_mean", length(null_mean))),
    metric = c(rep(metrics, each = nrow(observed)), rep(rownames(span), ncol(span)),
               rep(rownames(cv), ncol(cv)), rep(metrics, replicates)),
    fold = c(rep(observed$fold, length(metrics)), rep(1:5, each = nrow(span)),
             rep(1:5, each = nrow(cv)), rep(NA_integer_, length(null_mean))),
    other_fold = c(rep(observed$other_fold, length(metrics)),
                   rep(NA_integer_, length(span) + length(cv) + length(null_mean))),
    draw = c(rep(NA_integer_, nrow(observed) * length(metrics) + length(span) + length(cv)),
             rep(seq_len(replicates), each = length(metrics))),
    estimate = c(unlist(observed[, metrics], use.names = FALSE), c(span), c(cv), c(null_mean)))
  n_upper <- rowSums(null_mean >= observed_mean)
  summary_values <- list(
    observed_mean = observed_mean, null_median = apply(null_mean, 1L, stats::median),
    null_q025 = apply(null_mean, 1L, stats::quantile, probs = 0.025),
    null_q975 = apply(null_mean, 1L, stats::quantile, probs = 0.975),
    null_at_or_above = n_upper, null_upper_tail = (n_upper + 1L) / (replicates + 1L),
    span_mean = rowMeans(span), cv_mean = rowMeans(cv),
    cv_paired_se = apply(cv[c("five_minus_refit", "five_minus_deletion"), ], 1L, stats::sd) / sqrt(ncol(cv)),
    analytical_baseline = c(overlap = 50^2 / ncol(d$X)),
    exchangeable_patients = c(permutation = sum(duplicated(block) | duplicated(block, fromLast = TRUE))))
  summaries <- do.call(rbind, lapply(names(summary_values), function(section) {
    values <- summary_values[[section]]
    data.frame(section, metric = names(values), fold = NA_integer_, other_fold = NA_integer_,
               draw = NA_integer_, estimate = unname(values))
  }))
  result <- rbind(rows, summaries)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  write.csv(result, file.path(out, "pdac_direction_stability.csv"), row.names = FALSE)
  print(summaries[, c("section", "metric", "estimate")], row.names = FALSE)
  invisible(result)
}

# External validation ----

#' Score frozen fits in the five historical S-12 external series
#' @param frozen Ignored model file produced by training phase.
#' @param out Aggregate output destination.
#' @param cfg Project configuration.
#' @param comparisons Named vectors of arms to compare.
#' @return Invisible NULL.
#' @examples
#' # pdac_gate_external(frozen, out, cfg, comparisons)
pdac_gate_external <- function(frozen, out, cfg, comparisons) {
  stopifnot(file.exists(frozen), file.exists(file.path(out, "pdac_cv_summary.csv")),
            !file.exists(file.path(out, "pdac_external_cohorts.csv")))
  suppressPackageStartupMessages(library(survival))
  source("results/benchmark_sim/benchmark_helpers.R", local = TRUE)
  source("code/preprocess_desurv.R", local = TRUE)
  source("code/concordance_ci.R", local = TRUE)
  spec <- readRDS(frozen)
  rows <- list()
  keep <- list()
  B <- 2000L
  for (co in cfg$pdac$external_cohorts) {
    raw <- load_pdac_raw(co, PDAC_DATA_ROOT)
    pre <- preprocess_desurv_cohort(raw$Y, raw$gene_names, top_n = NULL,
      log_transform = PLATFORM_LOG_TRANSFORM[[co]], cohort_name = co,
      rank_transform = FALSE, per_platform_standardize = TRUE)
    aligned <- lb_yfb_external_align(pre$Y, pre$gene_names, spec$genes)
    risks <- pdac_gate_risk(aligned$Y, spec$full)
    ids <- as.character(raw$sampID)
    if (length(ids) != raw$n || anyNA(ids) || any(!nzchar(ids))) stop("Invalid identifiers in ", co)
    if (co %in% c("PACA_AU_array", "PACA_AU_seq")) {
      meta <- readRDS(file.path(PDAC_DATA_ROOT, "original", paste0(co, ".rds")))$sampInfo
      stopifnot(all(c("icgc_sample_id", "icgc_donor_id") %in% names(meta)),
                !anyDuplicated(meta$icgc_sample_id))
      donor <- as.character(meta$icgc_donor_id[match(sub("_seq$", "", ids), meta$icgc_sample_id)])
      stopifnot(!anyNA(donor), all(nzchar(donor)))
      donor <- paste0("PACA_AU:", donor)
    } else donor <- paste0(co, ":", ids)
    keep[[co]] <- c(risks, list(time = raw$time, status = raw$status, donor = donor))
    rows[[co]] <- do.call(rbind, lapply(names(risks), function(arm) {
      risk <- risks[[arm]]
      ci <- bootstrap_concordance_ci(risk, raw$time, raw$status, B = B, seed = 1, flip = FALSE)
      slope <- coxph(Surv(raw$time, raw$status) ~ risk, ties = "breslow")
      data.frame(cohort = co, arm = arm, patients = raw$n, events = sum(raw$status),
        missing_genes = aligned$missing, C = frozen_reverse_cindex(risk, raw$time, raw$status),
        C_lower = ci$lower, C_upper = ci$upper, cal_slope = unname(coef(slope)),
        cal_slope_se = sqrt(vcov(slope)[1L, 1L]))
    }))
  }
  donors <- lapply(keep, `[[`, "donor")
  shared <- lb_yfb_external_overlap(donors)
  pooled <- do.call(rbind, lapply(names(comparisons), function(id) {
    arm <- comparisons[[id]]
    pair <- lapply(keep, function(x) list(LB = x[[arm[2L]]], YFB = x[[arm[1L]]],
      time = x$time, status = x$status, donor = x$donor))
    ans <- lb_yfb_external_pooled_ci(pair, B = B, seed = 1L)
    ans$metric <- sub("YFB", arm[1L], sub("LB", arm[2L], ans$metric, fixed = TRUE), fixed = TRUE)
    data.frame(contrast = id, ans)
  }))
  stopifnot(length(rows) == 5L, nrow(do.call(rbind, rows)) == 20L,
            all(is.finite(pooled$estimate)), shared == 47L)
  write.csv(do.call(rbind, rows), file.path(out, "pdac_external_cohorts.csv"), row.names = FALSE)
  write.csv(pooled, file.path(out, "pdac_external_pooled.csv"), row.names = FALSE)
  writeLines(c(paste("Frozen UTC:", spec$freeze), paste("Scored UTC:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste("Source revision:", system2("git", c("rev-parse", "HEAD"), stdout = TRUE)),
    "Rank 5, ridge lambda 10000, no external tuning", paste("External bootstrap replicates:", B),
    paste("Unique donors:", length(unique(unlist(donors, use.names = FALSE)))),
    paste("Shared PACA-AU donors:", shared)), file.path(out, "pdac_provenance.txt"))
  print(pooled[grepl("_diff$", pooled$metric), ], row.names = FALSE)
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
  args <- commandArgs(TRUE)
  stopifnot(length(args) %in% 1:2)
  phase <- match.arg(args[1L], c("train", "external", "diagnostics"))
  workers <- if (length(args) == 2L) as.integer(args[2L]) else 1L
  stopifnot(!is.na(workers), workers >= 1L)
  cfg <- yaml::read_yaml("config/globals.yml")
  input <- "data/lf_prior_real_2026-11-12.rds"
  frozen <- "data/survival_gate_followup_2026-11-28/pdac_frozen.rds"
  out <- "results/benchmark_sim/outputs/survival_gate_followup_2026-11-28"
  comparisons <- list(w1_minus_twostep = c("w1", "twostep"),
    separate_minus_w1 = c("separate", "w1"), separate_minus_twostep = c("separate", "twostep"),
    fifth_deletion = c("separate", "separate_drop5"))
  if (phase == "train") pdac_gate_train(input, frozen, out, workers, cfg, comparisons)
  else if (phase == "external") pdac_gate_external(frozen, out, cfg, comparisons)
  else pdac_gate_direction_stability(input, frozen, out, cfg)
}
