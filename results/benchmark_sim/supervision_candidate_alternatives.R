# ============================================================
# Script: supervision_candidate_alternatives.R
# Purpose: Fit separate-program, Gaussian response-row and Cox-screen candidates.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: survival, fit_ssbmf_yfb.R, fit_yfb_supervised.R, train_test_split.R
# ============================================================
source("code/train_test_split.R")

# Conditional Cox coefficients ----

#' Fit Breslow Cox coefficients on a supplied set of program scores
#' @param Z Patient-by-program score matrix.
#' @param time,event Follow-up and indicator vectors for the same patients.
#' @return Coefficients in the input score units, Wald activity, optimizer
#'   status and warnings. Absent or aliased programs have zero coefficients.
#' @examples
#' # ss_alt_cox(Z, time, event)
ss_alt_cox <- function(Z, time, event) {
  sd_z <- apply(Z, 2L, stats::sd)
  live <- which(sd_z > sqrt(.Machine$double.eps))
  ans <- list(beta = numeric(ncol(Z)), active = rep(FALSE, ncol(Z)),
              converged = TRUE, warnings = character())
  if (!length(live)) return(ans)

  z <- sweep(Z[, live, drop = FALSE], 2L, sd_z[live], "/")
  fit <- withCallingHandlers(
    survival::coxph(survival::Surv(time, event) ~ z, ties = "breslow",
                    control = survival::coxph.control(timefix = FALSE)),
    warning = function(w) {
      ans$warnings <<- c(ans$warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  b <- stats::coef(fit)
  se <- sqrt(diag(stats::vcov(fit)))
  valid <- is.finite(b) & is.finite(se) & se > 0
  ans$converged <- !length(ans$warnings) && all(is.finite(fit$loglik)) &&
    fit$loglik[2L] >= fit$loglik[1L] - 1e-8
  ans$beta[live[valid]] <- b[valid] / sd_z[live[valid]]
  if (ans$converged) ans$active[live[valid]] <- abs(b[valid] / se[valid]) >= 1.96
  ans
}

# Exact univariate Cox screen ----

#' Rank genes by the null univariate Breslow Cox score statistic
#' @param Y Patient-by-gene training matrix.
#' @param time,event Training follow-up and failure indicators.
#' @return Length-p vector `|U_j| / sqrt(I_j)`, with `-Inf` for zero information.
#' @examples
#' ss_alt_cox_scores(matrix(c(1, 2, 3, 2, 2, 2), ncol = 2), 1:3, c(1, 1, 1))
ss_alt_cox_scores <- function(Y, time, event) {
  ord <- order(time, decreasing = TRUE)
  groups <- rle(time[ord])$lengths
  ends <- cumsum(groups)
  d <- drop(rowsum(event[ord], rep(seq_along(groups), groups), reorder = FALSE))
  # Descending cumulative sums include all patients with tied event/censor times.
  X <- scale(Y[ord, , drop = FALSE], scale = FALSE)
  totals <- matrix(apply(X, 2L, cumsum), nrow(X), ncol(X))
  totals_sq <- matrix(apply(X^2, 2L, cumsum), nrow(X), ncol(X))
  m <- totals[ends, , drop = FALSE] / ends
  v <- pmax(totals_sq[ends, , drop = FALSE] / ends - m^2, 0)
  u <- drop(crossprod(X, event[ord]) - crossprod(m, d))
  info <- drop(crossprod(v, d))
  score <- rep(-Inf, ncol(X))
  informative <- info > 0
  score[informative] <- abs(u[informative]) / sqrt(info[informative])
  score
}

# Separate regularized survival direction ----

#' Estimate a ridge Cox direction at an offset from the fixed expression programs
#' @param Y Patient-by-gene discovery matrix.
#' @param time,event Discovery survival vectors.
#' @param offset Fixed Cox predictor from discovery expression programs.
#' @param lambda Positive ridge penalty on the p gene coefficients.
#' @param max_iter,tol Sweep limit and scaled gradient tolerance.
#' @return Gene direction, optimizer status, and accepted objective values.
#' @examples
#' # ss_alt_ridge(Y, time, event, rep(0, nrow(Y)), 1000, 300, 1e-5)
ss_alt_ridge <- function(Y, time, event, offset, lambda, max_iter, tol) {
  coef <- numeric(ncol(Y))
  cox <- yfb_cox(time, event, offset)
  trace <- cox$log_partial_likelihood
  step <- 1 / lambda
  flag <- "max_iter"
  for (iter in seq_len(max_iter)) {
    gradient <- drop(crossprod(Y, cox$u)) - lambda * coef
    if (max(abs(gradient)) <= tol * max(1, sum(event))) {
      flag <- "converged"
      break
    }

    # Armijo ascent for ell_Cox(offset + Y g) - λ||g||²/2.
    grad_sq <- sum(gradient^2)
    accepted <- FALSE
    for (attempt in seq_len(30L)) {
      proposed <- coef + step * gradient
      trial <- yfb_cox(time, event, offset + drop(Y %*% proposed))
      value <- trial$log_partial_likelihood - lambda * sum(proposed^2) / 2
      if (is.finite(value) && value >= tail(trace, 1L) + 1e-4 * step * grad_sq) {
        accepted <- TRUE
        break
      }
      step <- step / 2
    }
    if (!accepted) {
      flag <- "backtrack_stalled"
      break
    }
    coef <- proposed
    cox <- trial
    trace <- c(trace, value)
    step <- min(step * 2, 1 / lambda)
  }
  list(direction = coef, converged = identical(flag, "converged"), flag = flag,
       objective = trace)
}

# Candidate assembly and scoring contract ----

#' Fit a structural, Gaussian response-row, or Cox-screen candidate
#' @param arm One of `"separate"`, `"response_row"`, `"cox_screen"`.
#' @param Y Column-centered training-only patient-by-gene matrix.
#' @param time,event Training outcome vectors.
#' @param K Target number of loading columns, including any separate program.
#' @param tuning Ridge λ, relative Gaussian response precision, or retained gene count.
#' @param cfg Repository configuration with CAVI and benchmark settings.
#' @param base Training-only unsupervised reference with `F` and `tau`, and
#'   optional integer `split_seed` supplied by the caller.
#' @return Gene-by-K loadings, raw projection Cox coefficients, conditional
#'   Wald activity, convergence and objective diagnostics, and split indices.
#'   Cox coefficients use a disjoint subset from survival-assisted discovery.
#' @examples
#' # ss_arm_alternative("response_row", Y, time, event, 5, 10, cfg, unsupervised)
ss_arm_alternative <- function(arm, Y, time, event, K, tuning, cfg, base) {
  arm <- match.arg(arm, c("separate", "response_row", "cox_screen"))
  if (length(tuning) != 1L || !is.finite(tuning) || tuning < 0 ||
      (arm == "separate" && tuning == 0) ||
      (arm == "cox_screen" && (tuning < K || tuning != floor(tuning)))) {
    stop("Invalid tuning for ", arm)
  }

  # The repository splitter sets the global RNG. Restore the fitter's RNG so
  # discovery/calibration partitions cannot change later simulation draws.
  rng <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(rng)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", rng, envir = .GlobalEnv)
    }
  }, add = TRUE)
  split_seed <- if (is.null(base$split_seed)) 271803L else base$split_seed
  fold <- create_stratified_folds(event, n_folds = 2L, seed = split_seed)$folds
  train <- fold[[1L]]
  coef_rows <- fold[[2L]]
  X <- scale(Y[train, , drop = FALSE], scale = FALSE)
  t_train <- time[train]
  e_train <- event[train]
  selected <- seq_len(ncol(Y))
  flags <- character()

  if (arm == "separate") {
    # Keep K−1 expression-only programs and reserve the last slot for the
    # ridge-regularized prognostic direction. The offset also adjusts for them.
    F_expr <- base$F[, seq_len(K - 1L), drop = FALSE]
    scores <- X %*% F_expr
    baseline <- ss_alt_cox(scores, t_train, e_train)
    ridge <- ss_alt_ridge(X, t_train, e_train, drop(scores %*% baseline$beta),
                          tuning, cfg$cavi$max_iter, cfg$cavi$tol)
    F <- cbind(F_expr, ridge$direction)
    converged <- baseline$converged && ridge$converged
    objective <- ridge$objective
    audit <- "Armijo ascent of the penalized Cox objective at fixed offset"
    flags <- c(baseline$warnings, if (!ridge$converged) ridge$flag)
  } else if (arm == "response_row") {
    # Fixed residual at the Cox null. Equal gene precision and response
    # precision tuning give a weighted Gaussian least-squares approximation.
    r <- yfb_cox(t_train, e_train, numeric(length(train)))$u
    residual_sd <- stats::sd(r)
    response <- if (residual_sd > 0) {
      sqrt(tuning) * (r - mean(r)) / residual_sd
    } else {
      flags <- "no_working_response_variation"
      numeric(length(r))
    }
    A <- cbind(X, response)
    fit <- svd(A, nu = 0L, nv = K)
    F <- fit$v[seq_len(ncol(X)), , drop = FALSE]

    reference <- qr(base$F[, seq_len(K), drop = FALSE])
    Q <- qr.Q(reference)[, seq_len(reference$rank), drop = FALSE]
    base_error <- sum((X - (X %*% Q) %*% t(Q))^2) + sum(response^2)
    residual_error <- sum(fit$d[-seq_len(K)]^2)
    objective <- -c(base_error, residual_error) / 2
    converged <- all(is.finite(objective)) && !length(flags)
    audit <- "Exact SVD solution of the weighted Gaussian reconstruction objective"
  } else {
    score <- ss_alt_cox_scores(X, t_train, e_train)
    selected <- head(order(score, decreasing = TRUE), min(tuning, sum(is.finite(score))))
    if (length(selected) < K) stop("Fewer than K genes with positive Cox information")
    fit <- fit_ssbmf_yfb(X[, selected, drop = FALSE], t_train, e_train, K = K,
                        max_iter = cfg$cavi$max_iter, tol = cfg$cavi$tol,
                        prior_LF = "point_laplace", prior_beta = "normal",
                        canonicalize = TRUE, w_S = 1, survival_block_weight = TRUE,
                        alpha = cfg$benchmark$alpha, verbose = FALSE)
    F <- matrix(0, ncol(Y), K)
    F[selected, ] <- fit$EF
    converged <- fit$history$converged
    objective <- fit$history$elbo_full[seq_len(fit$history$n_iter)]
    audit <- "Canonical YFB monitored criterion at sweep boundaries after Cox screening"
    if (!converged) flags <- "screened_yfb_max_iter"
  }

  cox <- ss_alt_cox(Y[coef_rows, , drop = FALSE] %*% F, time[coef_rows], event[coef_rows])
  objective_ok <- if (length(objective) < 2L) NA else
    all(is.finite(objective)) && all(diff(objective) >= -1e-8 * pmax(1, abs(head(objective, -1L))))
  list(F = F, beta = cox$beta, active = cox$active, converged = converged && cox$converged,
       objective_ok = objective_ok, objective = objective, objective_audit = audit,
       flags = c(flags, cox$warnings), selected = selected, training_rows = train,
       coefficient_rows = coef_rows)
}
