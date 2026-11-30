# ============================================================
# Script: run_survival_candidate_screen.R
# Purpose: Compare eight ways to increase survival influence on single-modality loadings.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: survival, ebnm, Rcpp, yaml, parallel and the S-14 runner.
# Run: Rscript results/benchmark_sim/run_survival_candidate_screen.R [workers] [smoke|tune|evaluate]
# ============================================================
# Each worker handles one paired dataset. One BLAS thread per worker to avoid
# oversubscription. The spectral basis uses O(np) storage, not a p-by-p matrix.

# Data and projections ----

#' Standardize expression using training column means and SDs
#' @param train,validation Numeric matrices with identical feature order.
#' @return List of standardized matrices. Constant training columns use scale one.
#' @examples
#' ss_prepare(matrix(1:6, 3), matrix(7:12, 3))
ss_prepare <- function(train, validation) {
  train <- scale(train)
  center <- attr(train, "scaled:center")
  scales <- attr(train, "scaled:scale")
  constant <- scales == 0
  scales[constant] <- 1
  train[, constant] <- 0
  list(train = unname(train), validation = unname(scale(validation, center, scales)))
}

#' Decompose the centered training expression for spectral filtering
#' @param Y Centered numeric training matrix.
#' @return Training scores, right singular vectors and positive squared singular values.
#' @examples
#' # ss_spectral(scale(matrix(1:20, 5)))
ss_spectral <- function(Y) {
  decomposition <- svd(Y, nu = 0)
  keep <- decomposition$d > max(decomposition$d) * sqrt(.Machine$double.eps)
  if (!any(keep)) stop("Training expression has zero numerical rank")
  V <- decomposition$v[, keep, drop = FALSE]
  list(V = V, scores = Y %*% V, d2 = decomposition$d[keep]^2)
}

#' Apply the training spectral shrinker to the survival design
#' @param op Output of ss_spectral.
#' @param strength Positive multiple of the median squared singular value.
#' @return Filtered patient-by-feature survival matrix.
#' @examples
#' # ss_spectral_columns(ss_spectral(Y), 1)
ss_spectral_columns <- function(op, strength) {
  weights <- op$d2 / (op$d2 + strength * median(op$d2))
  tcrossprod(sweep(op$scores, 2, weights, "*"), op$V)
}

#' Express the filtered Cox projection in the original feature coordinates
#' @param op Output of ss_spectral.
#' @param strength The shrinkage value used in training.
#' @param F Structural loadings, p by K.
#' @return Effective Cox loadings to multiply by unfiltered standardized validation data.
#' @examples
#' # ss_effective_loadings(ss_spectral(Y), 1, F)
ss_effective_loadings <- function(op, strength, F) {
  weights <- op$d2 / (op$d2 + strength * median(op$d2))
  op$V %*% sweep(crossprod(op$V, F), 1, weights, "*")
}

#' Match columns by maximum summed absolute Pearson loading correlation
#' @param F,reference Loading matrices on the same features. The reference has
#'   at least as many columns as there are live columns of F.
#' @param return_match Return the reference column index for each live column of
#'   F instead of the mean absolute correlation.
#' @return Mean one-to-one similarity, or integer reference indices.
#' @examples
#' # ss_aligned_loading(F, reference)
ss_aligned_loading <- function(F, reference, return_match = FALSE) {
  live <- which(colSums(F^2) > 1e-8)
  if (!length(live)) return(NA_real_)
  r <- abs(suppressWarnings(cor(F[, live, drop = FALSE], reference)))
  r[!is.finite(r)] <- 0
  K <- ncol(reference)
  if (length(live) > K) stop("Not enough reference columns for a one-to-one match.")
  # At K = 5, enumerate unique assignments, including dead reference slots.
  index <- as.matrix(expand.grid(rep(list(seq_len(K)), length(live))))
  index <- index[apply(index, 1, anyDuplicated) == 0L, , drop = FALSE]
  scores <- rowSums(matrix(r[cbind(rep(seq_along(live), each = nrow(index)), c(index))],
                          nrow = nrow(index)))
  if (return_match) return(as.integer(index[which.max(scores), ]))
  max(scores) / length(live)
}

#' Reconstruct the expression and survival for a cell of the candidate screen
#' @param seed Saved dataset seed.
#' @param cell One of primary, preserve, positive, or null.
#' @return Standardized expression, outcomes and planted structural loadings
#'   from the original generator. The caller applies the null survival permutation.
#' @examples
#' # ss_cell_data(11L, "primary")
ss_cell_data <- function(seed, cell) {
  s14_data(seed, if (cell == "preserve") .001 else .0005,
           if (cell == "positive") "strong" else "real_like")
}

# Fit adapters ----

#' Fit an S-14 signed reference
#' @param Y,time,event Standardized training expression and survival outcomes.
#' @param K,cfg Rank and repository configuration.
#' @param weight Canonical Cox-block weight, zero for the expression-only fit.
#' @return Loadings and coefficients in raw score units with fit diagnostics.
#' @examples
#' # ss_signed(Y, time, event, 5L, cfg, 1)
ss_signed <- function(Y, time, event, K, cfg, weight) {
  fit <- fit_ssbmf_yfb(Y, time, event, K = K, max_iter = cfg$cavi$max_iter,
    tol = cfg$cavi$tol, prior_LF = "point_laplace", prior_beta = "normal",
    canonicalize = TRUE, w_S = weight, survival_block_weight = TRUE,
    beta_posterior = "meanfield", alpha = cfg$benchmark$alpha, verbose = FALSE)
  F <- fit$EF
  beta <- fit$EBeta
  sd_beta <- sqrt(pmax(fit$EBeta2 - beta^2, 0))
  active <- sd_beta > 0 & abs(beta) >= 1.96 * sd_beta
  if (weight == 0) {
    live <- which(colSums(F^2) > 1e-8)
    beta[] <- 0
    active[] <- FALSE
    if (length(live)) {
      Z <- Y %*% F[, live, drop = FALSE]
      cox <- survival::coxph(survival::Surv(time, event) ~ Z, ties = "breslow",
                             control = survival::coxph.control(timefix = FALSE))
      est <- coef(cox)
      beta[live] <- ifelse(is.finite(est), est, 0)
      se <- sqrt(diag(vcov(cox)))
      active[live] <- is.finite(est) & se > 0 & abs(est) >= 1.96 * se
    }
  }
  list(F = F, beta = beta, active = active, tau = fit$Tau,
       converged = isTRUE(fit$history$converged), objective_ok = NA,
       flags = if (isTRUE(fit$history$converged)) "" else "reference_nonconvergence")
}

#' Set a fixed Cox multiplier from observed directional loading precision
#' @param pilot Unit-weight nonnegative diagnostic fit.
#' @param Y,time,event Centered training design and outcomes.
#' @param target Target survival share in (0,1).
#' @return List with bounded multiplier and pilot-estimated share, or explicit failure.
#' @examples
#' # ss_target_weight(pilot, Y, time, event, .01)
ss_target_weight <- function(pilot, Y, time, event, target) {
  F <- pilot$EF[[1]]
  w <- yfb_cox(time, event, pilot$eta)$w
  # Scale cancels for the loading direction. E[β²] must be in raw projection units.
  numerator <- pilot$EBeta2 * pilot$s^2 * colSums((Y %*% F)^2 * w)
  denominator <- colSums(pilot$EL2) * colSums(F^2 * pilot$Tau)
  eligible <- which(denominator > 0 & numerator > 0 &
                    abs(pilot$EBeta) >= 1.96 * sqrt(pilot$VBeta) & pilot$VBeta > 0)
  if (!pilot$converged || !length(eligible))
    stop("No converged unit-weight pilot with a survival-active program")
  unit_ratio <- max(numerator[eligible] / denominator[eligible])
  uncapped <- target / ((1 - target) * unit_ratio)
  gamma <- min(max(1, uncapped), 1e4)
  ratio <- gamma * unit_ratio
  list(gamma = gamma, share = ratio / (1 + ratio), capped = gamma != uncapped)
}

#' Run a diagnostic fitter arm with the optional guard and likelihood changes
#' @param arm,value Arm name and tuning value.
#' @param d Standardized training inputs with unshifted and nonnegative expression.
#' @param base,g1 Outcome-free and guarded unit-weight diagnostic fits.
#' @param op Spectral decomposition computed from unshifted training data.
#' @param K,cfg Rank and repository configuration.
#' @return Structural and effective loadings, raw coefficients and diagnostic data.
#' @examples
#' # ss_diagnostic("fixed_tau", 10, d, base, g1, op, 5L, cfg)
ss_diagnostic <- function(arm, value, d, base, g1, op, K, cfg) {
  spectral <- arm == "spectral"
  target <- if (arm == "share") ss_target_weight(g1, d$Y, d$time, d$event, value) else NULL
  gamma <- switch(arm, exp0 = 0, exp1 = 1, tempered = 1, share = target$gamma, 10)
  guard <- !arm %in% c("exp0", "unguarded")
  fit <- fit_yfb_supervised(list(expression = d$positive), d$time, d$event, K = K,
    gamma = gamma, rho = 1, hybrid = FALSE, scaled = TRUE,
    tau_init = if (arm %in% c("exp0", "exp1")) NULL else base$Tau,
    tau_fixed = arm == "fixed_tau", guard = guard, max_iter = cfg$cavi$max_iter,
    tol = cfg$cavi$tol, genomics_power = if (arm == "tempered") value else 1,
    survival_Y = if (spectral) ss_spectral_columns(op, value) else NULL,
    monitor_bound = arm == "unguarded")
  F <- fit$EF[[1]]
  if (guard) {
    trace <- fit$trials
    objective <- trace$objective[trace$accepted]
  } else if (arm == "unguarded") objective <- fit$history$normalized_bound
  else objective <- fit$history$objective
  ok <- if (length(objective) < 2L) NA else all(is.finite(objective)) &&
    all(diff(objective) >= -1e-8 * pmax(1, abs(head(objective, -1))))
  list(F = F, effective = if (spectral) ss_effective_loadings(op, value, F) else F,
       beta = fit$EBeta * fit$s,
       active = fit$VBeta > 0 & abs(fit$EBeta) >= 1.96 * sqrt(fit$VBeta),
       converged = isTRUE(fit$converged), objective_ok = ok, min_tau = min(fit$Tau),
       gamma = gamma, target_share = if (length(target)) target$share else NA_real_,
       flags = paste(c(fit$flags, if (isTRUE(target$capped)) "bounded_target"), collapse = "|"),
       fit = fit)
}

# Evaluation ----

#' Score one fitted arm with independent survival outcomes
#' @param fit Fit adapter output.
#' @param valid,time,event Held-out expression and outcomes.
#' @param truth Planted structural direction, or NULL under permutation.
#' @param reference Signed two-step loadings for matching.
#' @return Single data frame row with structural, risk and convergence measures.
#' @examples
#' # ss_score(fit, Y_val, time_val, event_val, truth, reference)
ss_score <- function(fit, valid, time, event, truth, reference) {
  F <- fit$F
  effective <- if (is.null(fit$effective)) F else fit$effective
  risk <- drop(valid %*% effective %*% fit$beta)
  corr <- if (is.null(truth)) rep(0, ncol(F)) else suppressWarnings(drop(cor(F, truth)))
  corr[!is.finite(corr)] <- 0
  k <- which.max(abs(corr))
  live_risk <- length(risk) > 1L && all(is.finite(risk)) && sd(risk) > 1e-8
  calibration <- if (live_risk) tryCatch(unname(coef(survival::coxph(
    survival::Surv(time, event) ~ risk, ties = "breslow",
    control = survival::coxph.control(timefix = FALSE)))), error = function(e) NA_real_) else NA_real_
  eff_corr <- if (!is.null(truth)) suppressWarnings(drop(cor(effective, truth))) else NA_real_
  data.frame(abs_r = if (is.null(truth)) NA_real_ else abs(corr[k]),
    effective_r = if (all(is.na(eff_corr))) NA_real_ else max(abs(eff_corr), na.rm = TRUE),
    recovered = !is.null(truth) && abs(corr[k]) >= .7 && fit$active[k] && fit$beta[k] * corr[k] > 0,
    false_active = sum(if (is.null(truth)) fit$active else fit$active[-k]),
    c_validation = if (live_risk) frozen_reverse_cindex(risk, time, event) else NA_real_,
    cal_slope = calibration, logpl_per_event = if (all(is.finite(risk)) && sum(event) > 0)
      yfb_cox(time, event, risk)$log_partial_likelihood / sum(event) else NA_real_,
    ebmf_similarity = ss_aligned_loading(F, reference),
    converged = fit$converged, objective_ok = fit$objective_ok,
    min_tau = if (length(fit$min_tau)) fit$min_tau else NA_real_,
    gamma = if (length(fit$gamma)) fit$gamma else NA_real_,
    pilot_share = if (length(fit$target_share)) fit$target_share else NA_real_,
    flags = if (length(fit$flags)) paste(fit$flags, collapse = "|") else "")
}

#' Evaluate matched arms on one independently generated dataset or tuning fold
#' @param item Design row containing seed, cell and fold.
#' @param grid Candidate arm names and tuning values.
#' @param cfg Repository settings.
#' @param out Checkpoint folder.
#' @return One metrics row per requested arm, including failures.
#' @examples
#' # ss_task(item, grid, cfg, out)
ss_task <- function(item, grid, cfg, out) {
  key <- with(item, sprintf("%s-%d-%d.rds", cell, seed, fold))
  path <- file.path(out, key)
  if (file.exists(path)) {
    cached <- readRDS(path)$metrics
    if (!identical(as.character(cached$arm), as.character(grid$arm)) ||
        !isTRUE(all.equal(cached$value, grid$value, check.attributes = FALSE)))
      stop("Checkpoint arm grid changed: ", path)
    return(cached)
  }
  K <- 5L
  data <- ss_cell_data(item$seed, item$cell)
  train <- data$Y
  # Undo the generator's validation-specific units before applying training
  # standardization. Multiplying by this ratio gives both cohorts raw / SD_train.
  valid <- sweep(data$Yv, 2, data$validation_sd / data$training_sd, "*")
  time <- data$time; event <- data$event; tv <- data$tv; ev <- data$ev
  if (item$fold > 0) {
    set.seed(10000L + item$seed)
    folds <- integer(length(event))
    for (status in 0:1) {
      ids <- which(event == status)
      folds[sample(ids)] <- rep(1:2, length.out = length(ids))
    }
    hold <- folds == item$fold
    valid <- train[hold, , drop = FALSE]; train <- train[!hold, , drop = FALSE]
    tv <- time[hold]; ev <- event[hold]; time <- time[!hold]; event <- event[!hold]
  }
  truth <- data$truth
  if (item$cell == "null") {
    set.seed(20000L + item$seed)
    a <- sample(seq_along(event)); b <- sample(seq_along(ev))
    time <- time[a]; event <- event[a]; tv <- tv[b]; ev <- ev[b]; truth <- NULL
  }
  matrices <- ss_prepare(train, valid)
  Y <- matrices$train
  d <- list(Y = Y, positive = sweep(Y, 2, apply(Y, 2, min), "-"), time = time, event = event)
  warnings <- character()
  capture <- function(expr) withCallingHandlers(tryCatch(expr, error = identity),
    warning = function(w) {
      warnings <<- unique(c(warnings, conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
  two <- capture(ss_signed(Y, time, event, K, cfg, 0))
  if (inherits(two, "error")) stop(sprintf("%s: signed reference failed: %s", key, conditionMessage(two)))
  two$split_seed <- 271803L + 2L * item$seed + item$fold
  need_diagnostic <- any(grid$arm %in% c("exp0", "exp1", "unguarded", "guarded",
                                       "fixed_tau", "spectral", "share", "tempered"))
  base <- if (need_diagnostic) capture(ss_diagnostic("exp0", 0, d, NULL, NULL, NULL, K, cfg)) else NULL
  g1 <- if (any(grid$arm %in% c("exp1", "share")))
    capture(ss_diagnostic("exp1", 1, d, NULL, NULL, NULL, K, cfg)) else NULL
  op <- if ("spectral" %in% grid$arm) capture(ss_spectral(Y)) else NULL
  shared_warnings <- warnings
  fits <- vector("list", nrow(grid))
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    arm <- grid$arm[i]; value <- grid$value[i]
    warnings <- character()
    start <- proc.time()[["elapsed"]]
    fit <- capture(switch(arm, two_step = two,
      canonical = ss_signed(Y, time, event, K, cfg, 1),
      exp0 = base, exp1 = g1,
      if (arm %in% c("separate", "response_row", "cox_screen")) {
        ss_arm_alternative(arm, Y, time, event, K, value, cfg, two)
      } else {
        if (inherits(base, "error")) stop("Diagnostic expression-only reference: ", conditionMessage(base))
        if (arm == "share" && inherits(g1, "error"))
          stop("Diagnostic unit-weight pilot: ", conditionMessage(g1))
        if (arm == "spectral" && inherits(op, "error"))
          stop("Spectral decomposition: ", conditionMessage(op))
        ss_diagnostic(arm, value, d, base$fit, if (length(g1)) g1$fit else NULL, op, K, cfg)
      }))
    fits[[i]] <<- if (inherits(fit, "error")) conditionMessage(fit) else fit
    scored <- if (inherits(fit, "error")) fit else capture(ss_score(fit, matrices$validation, tv, ev, truth, two$F))
    if (inherits(scored, "error"))
      scored <- data.frame(abs_r = NA, effective_r = NA, recovered = FALSE,
        false_active = NA, c_validation = NA, cal_slope = NA, logpl_per_event = NA,
        ebmf_similarity = NA, converged = FALSE, objective_ok = NA,
        min_tau = NA, gamma = NA, pilot_share = NA, flags = conditionMessage(scored))
    data.frame(item, arm = arm, value = value, scored,
               elapsed = proc.time()[["elapsed"]] - start,
               warnings = paste(unique(c(shared_warnings, warnings)), collapse = " | "))
  })
  metrics <- do.call(rbind, rows)
  temporary <- tempfile("fit-", tmpdir = out)
  saveRDS(list(metrics = metrics, fits = fits), temporary, compress = "gzip")
  if (!file.rename(temporary, path)) stop("Could not publish checkpoint ", path)
  message(key, " finished (", nrow(metrics), " arms)")
  metrics
}

#' Run the registered calibration or paired simulation
#' @param phase One of smoke, tune or evaluate.
#' @param workers Number of parallel dataset workers.
#' @return Aggregate metrics written to the study output folder.
#' @examples
#' # ss_run("smoke", 1L)
ss_run <- function(phase, workers) {
  Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
  source("results/benchmark_sim/run_yfb_near_threshold.R")
  source("results/benchmark_sim/run_yfb_survival_weight_p2000.R")
  s9_load()
  source("results/benchmark_sim/supervision_candidate_alternatives.R")
  yfb_stable_compile()
  cfg <- yaml::read_yaml("config/globals.yml")
  out <- "results/benchmark_sim/outputs/survival_candidate_screen_2026-11-28"
  checkpoints <- file.path("data/survival_candidate_fits", phase)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  dir.create(checkpoints, showWarnings = FALSE, recursive = TRUE)
  grid <- data.frame(arm = c("two_step", "canonical", "exp0", "exp1", "unguarded",
      "guarded", "fixed_tau", rep(c("spectral", "share", "tempered", "separate", "response_row", "cox_screen"), each = 2)),
    value = c(0, 1, 0, 1, 10, 10, 10, .1, 1, .01, .05, .1, .5, 1000, 10000, 10, 50, 400, 1000))
  design <- switch(phase,
    smoke = data.frame(seed = 1L, cell = "primary", fold = 0L),
    tune = expand.grid(seed = 101:102, cell = "primary", fold = 1:2, stringsAsFactors = FALSE),
    evaluate = expand.grid(seed = 11:40, cell = c("primary", "preserve", "positive", "null"),
                           fold = 0L, stringsAsFactors = FALSE))
  if (phase == "evaluate") {
    selected <- read.csv(file.path(out, "selected.csv"))
    grid <- selected[, c("arm", "value")]
  }
  result <- parallel::mclapply(split(design, seq_len(nrow(design))),
    ss_task, grid = grid, cfg = cfg, out = checkpoints, mc.cores = workers,
    mc.preschedule = FALSE)
  failures <- vapply(result, inherits, logical(1), "try-error")
  if (any(failures)) stop("Dataset failures: ", paste(result[failures], collapse = " | "))
  metrics <- do.call(rbind, result)
  if (nrow(metrics) != nrow(design) * nrow(grid) || anyDuplicated(metrics[c("seed", "cell", "fold", "arm", "value")]))
    stop("Unexpected row count or duplicate arm. Check checkpoints for a changed run design.")
  write.csv(metrics, file.path(out, paste0(phase, ".csv")), row.names = FALSE)
  if (phase == "tune") {
    selected <- do.call(rbind, lapply(split(metrics, metrics$arm), function(x) {
      do.call(rbind, lapply(split(x, x$value), function(y) {
        valid <- with(y, converged & is.finite(logpl_per_event))
        data.frame(arm = y$arm[1], value = y$value[1], n = sum(valid),
          logpl = if (any(valid)) mean(y$logpl_per_event[valid]) else NA_real_)
      }))
    }))
    selected <- selected[order(selected$arm, -selected$n, -selected$logpl, selected$value), ]
    write.csv(selected, file.path(out, "tuning_summary.csv"), row.names = FALSE)
    write.csv(selected[!duplicated(selected$arm), ], file.path(out, "selected.csv"), row.names = FALSE)
  }
  invisible(metrics)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 1L
  phase <- if (length(args) >= 2L) match.arg(args[2], c("smoke", "tune", "evaluate")) else "smoke"
  ss_run(phase, workers)
}
