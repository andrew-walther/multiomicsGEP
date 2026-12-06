# ============================================================
# Script: run_omega_weight_screen.R
# Purpose: Run the registered training-only YFB survival-weight screen.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: ebnm, Rcpp (optional), survival, yaml, parallel
# Run: Rscript results/benchmark_sim/run_omega_weight_screen.R full|cv|refine|refine_cv 5
# ============================================================
# Parallel jobs use independent fits and single-threaded BLAS. Forking runs on
# macOS and Linux. Memory scales with the number of concurrent posterior fits.

Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
suppressPackageStartupMessages(source("code/fit_ssbmf_yfb.R"))
source("code/concordance_ci.R")
source("code/simulate_multimodal_yfb.R")
source("results/benchmark_sim/run_training_cv_redo.R")

OMEGA_PRIV <- "data/omega_weight_screen_2026-12-06"
OMEGA_OUT <- "results/benchmark_sim/outputs/omega_weight_screen_2026-12-06"
OMEGA_GRID <- c(0, .005, .01, .02, .03, .05, .1, .2, .3, .5, .7, .9)
OMEGA_REFINEMENT <- c(.06, .07, .08, .09)
OMEGA_CFG <- yaml::read_yaml("config/globals.yml")$cavi

#' Fit and checkpoint one registered training split.
#' @param task One-row design specifying stage, form, arm, rank, fold, and omega.
#' @param z Cached training expression, survival outcomes, cohorts, and folds.
#' @param tau Optional vector from the matching expression-only reference.
#' @param beta_controls Named overrides for the fitter's coefficient-prior arguments.
#' @param checkpoint_dir Private directory for fit checkpoints.
#' @return List with the fit, settings, private diagnostics, and trace assessment.
#' @examples
#' # omega_fit(task, z)
omega_fit <- function(task, z, tau = NULL, beta_controls = list(), checkpoint_dir = OMEGA_PRIV) {
  path <- file.path(checkpoint_dir, sprintf("%s_%s_%s_K%d_f%d_omega%03d.rds",
    task$stage, task$form, task$arm, task$K, task$fold, round(1000 * task$omega)))
  if (file.exists(path)) return(readRDS(path))

  train <- if (task$fold == 0L) seq_along(z$status) else which(z$fold != task$fold)
  Y <- z$Y$D4_Z[train, , drop = FALSE]
  event <- z$status[train]
  weight <- task$omega * length(Y) / sum(event)
  expression <- 1 - task$omega
  if (task$form == "survival_only") {
    weight <- weight / expression
    expression <- 1
  }
  warnings <- character()
  set.seed(42L)
  args <- list(Y = Y, time = z$time[train], status = event, K = task$K,
    canonicalize = TRUE, expr_weight = expression, w_S = weight, prior_LF = "point_laplace",
    prior_beta = "normal", survival_block_weight = FALSE, prune = FALSE,
    tau_fixed = task$arm == "fixed", tau_init = tau,
    max_iter = OMEGA_CFG$max_iter, tol = OMEGA_CFG$tol, verbose = FALSE)
  fit <- tryCatch(withCallingHandlers(
    do.call(fit_ssbmf_yfb, modifyList(args, beta_controls, keep.null = TRUE)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  error <- if (inherits(fit, "error")) conditionMessage(fit) else NULL
  if (!is.null(error)) fit <- NULL

  objective <- fit$history$elbo_full
  drops <- if (!is.null(fit) && all(is.finite(objective)))
    which(diff(objective) < -OMEGA_CFG$tol * abs(head(objective, -1L))) + 1L else NA_integer_
  native <- isTRUE(fit$history$converged)
  complete_trace <- length(objective) > 0L && !anyNA(drops)
  record <- list(fit = fit, train = train, error = error, warnings = warnings,
    decreases = drops, metrics = cbind(task,
      expr_weight = expression, w_S = weight, native = native,
      converged = native && complete_trace && length(drops) == 0L,
      iterations = length(objective), decreases = if (complete_trace) length(drops) else NA_integer_,
      warnings = length(warnings), error = !is.null(error)))
  temp <- tempfile(tmpdir = checkpoint_dir)
  saveRDS(record, temp)
  if (!file.rename(temp, path)) stop("Could not finalize checkpoint ", path)
  message(basename(path), " | ", if (is.null(error)) "fit saved" else "fit error; see checkpoint")
  record
}

#' Evaluate registered fit jobs with forked single-thread workers.
#' @param tasks Data frame with one row per job.
#' @param run Function taking a single task row.
#' @param cores Maximum number of parallel workers.
#' @return A list in the same order as the task rows.
#' @examples
#' # omega_jobs(tasks, run, 5L)
omega_jobs <- function(tasks, run, cores) {
  out <- parallel::mclapply(split(tasks, seq_len(nrow(tasks))), run,
                            mc.cores = cores, mc.preschedule = FALSE)
  if (any(!vapply(out, is.list, logical(1)))) stop("Worker failed before returning its result.")
  out
}

#' Write an aggregate table without row labels.
#' @param x Aggregate data frame.
#' @param name Output name without the CSV extension.
#' @param output_dir Directory for aggregate CSVs.
#' @return NULL, invisibly.
#' @examples
#' # omega_write(data.frame(value = 1), "example")
omega_write <- function(x, name, output_dir = OMEGA_OUT) {
  write.csv(x, file.path(output_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
}

#' Summarize an end-of-fit posterior using only aggregates.
#' @param record Output of omega_fit().
#' @param z Prepared training input.
#' @param reference Fit at omega = 0 in this precision arm.
#' @return Fit, program, and objective-trace data frames.
#' @examples
#' # omega_full_metrics(record, z, reference)
omega_full_metrics <- function(record, z, reference) {
  fit <- record$fit
  row <- cbind(record$metrics, train_C = NA_real_, train_C_pooled = NA_real_,
               expr_loglik = NA_real_, rmse = NA_real_, min_tau = NA_real_,
               objective_first = NA_real_, objective_last = NA_real_)
  program <- cbind(record$metrics[c("form", "arm", "omega")],
    program = seq_len(row$K), match = NA_integer_, abs_r = NA_real_, active = NA,
    beta = NA_real_, beta_sd = NA_real_, loading_norm = NA_real_,
    median_share = NA_real_, p90_share = NA_real_, directional_share = NA_real_)
  trace <- cbind(record$metrics[c("form", "arm", "omega")],
                 iteration = NA_integer_, objective = NA_real_, decreased = NA)
  if (is.null(fit)) return(list(fits = row, programs = program, trace = trace))

  Y <- z$Y$D4_Z
  score <- Y %*% fit$EF
  risk <- drop(score %*% fit$EBeta)
  c_train <- lfp_concordance(risk, z$time, z$status, z$cohort)
  norm <- sqrt(colSums(fit$EF^2))
  beta_sd <- sqrt(pmax(fit$EBeta2 - fit$EBeta^2, 0))
  cox_w <- calc_cox_taylor_yf(risk, z$time, z$status)$w
  a_gen <- row$expr_weight * outer(fit$Tau, colSums(fit$EL2))
  a_cox <- row$w_S * outer(colSums(cox_w * Y^2), fit$EBeta2)
  share <- a_cox / (a_gen + a_cox)
  direction <- sweep(fit$EF, 2, ifelse(norm > 0, norm, 1), "/")
  d_gen <- colSums(a_gen * direction^2)
  d_cox <- row$w_S * fit$EBeta2 * colSums(cox_w * (Y %*% direction)^2)
  expect_r2 <- compute_expected_residual_sq(Y, fit$EL, fit$EL2, fit$EF, fit$EF2)
  objective <- fit$history$elbo_full

  row$train_C <- c_train$C_within
  row$train_C_pooled <- c_train$C_pooled
  row$expr_loglik <- sum(nrow(Y) * log(fit$Tau / (2 * pi)) -
                          fit$Tau * colSums(expect_r2)) / 2
  row$rmse <- sqrt(mean((Y - fit$EL %*% t(fit$EF))^2))
  row$min_tau <- min(fit$Tau)
  row$objective_first <- objective[1L]
  row$objective_last <- tail(objective, 1L)
  program$beta <- fit$EBeta
  program$beta_sd <- beta_sd
  program$loading_norm <- norm
  program$active <- norm > 0 & beta_sd > 0 & abs(fit$EBeta) >= 1.96 * beta_sd
  program$median_share <- apply(share, 2, median, na.rm = TRUE)
  program$p90_share <- apply(share, 2, quantile, probs = .9, names = FALSE, na.rm = TRUE)
  program$directional_share <- d_cox / (d_gen + d_cox)
  if (!is.null(reference)) {
    ref <- which(apply(reference$EF, 2, sd) > 0)
    est <- which(apply(fit$EF, 2, sd) > 0)
    if (length(ref) && length(est)) {
      matches <- multimodal_yfb_match_factors(reference$EF[, ref, drop = FALSE],
                                               fit$EF[, est, drop = FALSE])
      program$match[est[matches$estimated_factor]] <- ref[matches$true_factor]
      program$abs_r[est[matches$estimated_factor]] <- matches$abs_correlation
    }
  }
  trace <- cbind(record$metrics[c("form", "arm", "omega")], iteration = seq_along(objective),
                 objective = objective, decreased = seq_along(objective) %in% record$decreases)
  list(fits = row, programs = program, trace = trace)
}

#' Run the full-data sweep and write its aggregate tables.
#' @param z Prepared pooled training input.
#' @param cores Maximum number of concurrent jobs.
#' @param refinement Run the estimated-precision add-on between omega 0.05 and 0.10.
#' @return NULL, invisibly.
#' @examples
#' # omega_full(z, 5L)
omega_full <- function(z, cores, refinement = FALSE) {
  task <- expand.grid(stage = "full", form = "primary", arm = c("estimated", "fixed"),
    K = 5L, fold = 0L, omega = OMEGA_GRID, stringsAsFactors = FALSE)
  ref_est <- omega_fit(task[1L, ], z)
  prefix <- "b2_"
  ref_fixed <- NULL
  if (refinement) {
    task <- task[rep(1L, length(OMEGA_REFINEMENT)), ]
    task$omega <- OMEGA_REFINEMENT
    prefix <- "b2_refinement_"
  } else {
    check <- task[task$arm == "estimated" & task$omega %in% c(.1, .3), ]
    check$form <- "survival_only"
    task <- rbind(task, check)
    ref_fixed <- omega_fit(task[2L, ], z, ref_est$fit$Tau)
  }
  fits <- omega_jobs(task, function(t) {
    ref <- if (t$arm == "fixed") ref_fixed$fit else ref_est$fit
    record <- omega_fit(t, z, if (t$arm == "fixed") ref_est$fit$Tau else NULL)
    omega_full_metrics(record, z, ref)
  }, cores)
  for (name in c("fits", "programs", "trace"))
    omega_write(do.call(rbind, lapply(fits, "[[", name)), paste0(prefix, name))
}

#' Score a split with the frozen loading and coefficient estimates.
#' @param fit Fit on training rows, or NULL on failure.
#' @param z Prepared training input.
#' @param tr,te Training and test row indices.
#' @param two_step Refit the Cox coefficients for the expression-only comparator.
#' @return Held-out within-cohort concordance, or NA when undefined.
#' @examples
#' # omega_score(fit, z, tr, te)
omega_score <- function(fit, z, tr, te, two_step = FALSE) {
  if (is.null(fit)) return(NA_real_)
  Y <- z$Y$D4_Z
  beta <- fit$EBeta
  if (two_step) {
    Z <- Y[tr, , drop = FALSE] %*% fit$EF
    train_surv <- survival::Surv(z$time[tr], z$status[tr])
    base <- survival::coxph(train_surv ~ Z, ties = "breslow")
    beta <- coef(base)
    beta[is.na(beta)] <- 0
  }
  risk <- drop(Y[te, , drop = FALSE] %*% fit$EF %*% beta)
  lfp_concordance(risk, z$time[te], z$status[te], z$cohort[te])$C_within
}

#' Select the precision arm and run its five-fold rank grid.
#' @param z Prepared training input with seed-2026 folds.
#' @param cores Maximum number of concurrent jobs.
#' @param refinement Use only eligible post-registration weights with training C below 1.
#' @return NULL, invisibly.
#' @examples
#' # omega_cv(z, 5L)
omega_cv <- function(z, cores, refinement = FALSE) {
  prefix <- "b3_"
  if (refinement) {
    registered <- read.csv(file.path(OMEGA_OUT, "b3_arm.csv"))
    arm <- registered$arm[registered$selected]
    stopifnot(identical(arm, "estimated"))
    refined <- read.csv(file.path(OMEGA_OUT, "b2_refinement_fits.csv"))
    stopifnot(nrow(refined) == length(OMEGA_REFINEMENT),
              identical(sort(refined$omega), OMEGA_REFINEMENT))
    eligible <- with(refined, converged & is.finite(train_C) & train_C < 1)
    weights <- refined$omega[eligible]
    prefix <- "b3_refinement_"
  } else {
    full <- read.csv(file.path(OMEGA_OUT, "b2_fits.csv"))
    pg <- read.csv(file.path(OMEGA_OUT, "b2_programs.csv"))
    primary <- full[full$form == "primary", ]
    stopifnot(nrow(primary) == 2L * length(OMEGA_GRID))
    arms <- c("estimated", "fixed")
    admissible <- primary[primary$converged & primary$omega > 0, ]
    n_ok <- vapply(arms, function(a) sum(admissible$arm == a), integer(1))
    best_share <- vapply(arms, function(a) {
      p <- pg[which(pg$form == "primary" & pg$arm == a & pg$active &
                     pg$omega %in% admissible$omega[admissible$arm == a]), ]
      max(c(0, p$directional_share), na.rm = TRUE)
    }, numeric(1))
    arm <- arms[order(-n_ok, -best_share)[1L]]
    weights <- primary$omega[primary$converged & primary$arm == arm]
    omega_write(data.frame(arm = arms, positive_omega_converged = n_ok,
      best_active_directional_share = best_share, selected = arms == arm), "b3_arm")
  }
  if (!length(weights)) {
    omega_write(data.frame(arm = character(), K = integer(), omega = numeric(),
      folds_converged = integer(), folds_submitted = integer(), n_C = integer(),
      mean_C = numeric(), se_C = numeric(), mean_reference_C = numeric(),
      n_pairs = integer(), delta_C = numeric(), se_delta = numeric()), paste0(prefix, "summary"))
    omega_write(data.frame(arm = character(), K = integer(), fold = integer(),
      omega = numeric(), converged = logical(), decreases = integer(), C = numeric(),
      ref_C = numeric()), paste0(prefix, "folds"))
    return(invisible(NULL))
  }

  design <- expand.grid(stage = "cv", form = "primary", arm = arm,
    K = 3:7, fold = 1:5, omega = weights, stringsAsFactors = FALSE)
  input <- unique(design[c("stage", "form", "arm", "K", "fold")])
  stopifnot(nrow(input) == 25L)
  reference <- omega_jobs(input, function(t) {
    t$omega <- 0
    if (arm == "fixed") {
      estimated <- t
      estimated$arm <- "estimated"
      tau <- omega_fit(estimated, z)$fit$Tau
    } else tau <- NULL
    record <- omega_fit(t, z, tau)
    te <- which(z$fold == t$fold)
    ref_C <- tryCatch(omega_score(record$fit, z, record$train, te, two_step = TRUE),
      error = function(e) {
        warning("Two-step reference failed (K = ", t$K, ", fold ", t$fold, ").")
        NA_real_
      })
    list(tau = tau, ref_C = ref_C, converged = record$metrics$converged)
  }, cores)
  names(reference) <- paste(input$K, input$fold)
  folds <- omega_jobs(design, function(t) {
    ref <- reference[[paste(t$K, t$fold)]]
    record <- omega_fit(t, z, ref$tau)
    te <- which(z$fold == t$fold)
    score <- tryCatch(omega_score(record$fit, z, record$train, te), error = identity)
    score_error <- inherits(score, "error")
    if (score_error) warning("Held-out scoring failed (K = ", t$K, ", fold ", t$fold,
                             ", omega = ", t$omega, ").")
    cbind(record$metrics, C = if (score_error) NA_real_ else score,
      score_error = score_error, ref_C = ref$ref_C, ref_converged = ref$converged)
  }, cores)
  folds <- do.call(rbind, folds)
  omega_write(folds, paste0(prefix, "folds"))
  omega_write(omega_cv_summary(folds), paste0(prefix, "summary"))
}

#' Summarize paired held-out concordance and convergence over the five folds.
#' @param folds Fold-level data with arm, rank, weight, convergence and both C values.
#' @return One row per arm, rank and weight, with fold counts and paired summaries.
#' @examples
#' # omega_cv_summary(folds)
omega_cv_summary <- function(folds) {
  if (!nrow(folds)) return(data.frame(arm = character(), K = integer(), omega = numeric(),
    folds_converged = integer(), folds_submitted = integer(), n_C = integer(),
    mean_C = numeric(), se_C = numeric(), mean_reference_C = numeric(),
    n_pairs = integer(), delta_C = numeric(), se_delta = numeric()))
  summary <- lapply(split(folds, list(folds$arm, folds$omega, folds$K), drop = TRUE), function(f) {
    stopifnot(identical(sort(f$fold), 1:5))
    score <- f$C
    delta <- score - f$ref_C
    n_C <- sum(is.finite(score))
    n_ref <- sum(is.finite(f$ref_C))
    n_pairs <- sum(is.finite(delta))
    data.frame(arm = f$arm[1L], K = f$K[1L], omega = f$omega[1L],
      folds_converged = sum(f$converged), folds_submitted = nrow(f),
      n_C = n_C, mean_C = if (n_C) mean(score, na.rm = TRUE) else NA_real_,
      se_C = if (n_C > 1L) sd(score, na.rm = TRUE) / sqrt(n_C) else NA_real_,
      mean_reference_C = if (n_ref) mean(f$ref_C, na.rm = TRUE) else NA_real_,
      n_pairs = n_pairs, delta_C = if (n_pairs) mean(delta, na.rm = TRUE) else NA_real_,
      se_delta = if (n_pairs > 1L) sd(delta, na.rm = TRUE) / sqrt(n_pairs) else NA_real_)
  })
  summary <- do.call(rbind, summary)
  summary[order(summary$arm, summary$K, summary$omega), ]
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 2L, args[1L] %in% c("full", "cv", "refine", "refine_cv"))
  cores <- as.integer(args[2L])
  stopifnot(!is.na(cores), cores >= 1L, Sys.info()[["sysname"]] != "Windows")
  dir.create(OMEGA_PRIV, recursive = TRUE, showWarnings = FALSE)
  dir.create(OMEGA_OUT, recursive = TRUE, showWarnings = FALSE)
  z <- readRDS(F_IN)
  stopifnot(identical(dim(z$Y$D4_Z), c(273L, 2218L)), sum(z$status) == 139L,
            all(grepl("TCGA|CPTAC", z$cohort)))
  z$fold <- f_folds(2026L, z$cohort, z$status)
  multimodal_yfb_use_cpp()
  if (args[1L] %in% c("full", "refine")) omega_full(z, cores, args[1L] == "refine") else
    omega_cv(z, cores, args[1L] == "refine_cv")
}
