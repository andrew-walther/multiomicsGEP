# ============================================================
# Script: test_supervision_candidate_weights.R
# Purpose: Verify likelihood powers and a separate Cox design in guarded YFB.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: tests/test_helpers.R, code/fit_yfb_supervised.R
# ============================================================

if (sys.nframe() == 0L) source("tests/test_helpers.R")
source("code/fit_yfb_supervised.R")

run_test("YFB candidates: likelihood power leaves Cox and KL terms unchanged", local({
  Y <- matrix(c(1, 3), 2, 1)
  L <- matrix(c(1, 2), 2, 1)
  F <- matrix(.5, 1, 1)
  VL <- matrix(c(.1, .2), 2, 1)
  VF <- matrix(.2, 1, 1)
  st <- list(L = L, F = F, L2 = L^2 + VL, F2 = F^2 + VF, VL = VL, VF = VF,
             b = .4, VBeta = .3, tau = 2, klL = .2, klF = .3, klB = .4)

  # Hand-calculated reconstruction energy is 4.25 + 1.135 = 5.385.
  gaussian <- log(2 / (2 * pi)) - 5.385
  expected <- .25 * gaussian - .5 + 2 * (-log1p(exp(.8)) - .334) - .4
  got <- yfb_bound_objective(Y, c(1, 2), c(1, 0), st, 2, genomics_power = .25)
  assert_near(got, expected, 1e-12)

  # Reversing the centered Cox design reverses means but preserves Var(η).
  reverse <- yfb_bound_objective(Y, c(1, 2), c(1, 0), st, 2,
                                 genomics_power = .25, survival_Y = matrix(c(1, -1), 2, 1))
  assert_near(reverse - got, 1.6, 1e-12)
}))

run_test("YFB candidates: effective loading precision is power times physical tau", local({
  d <- readRDS("tests/fixtures/yfb-screen-default.rds")
  tau <- seq(.8, 1.2, length.out = ncol(d$Y))
  args <- list(X = list(expression = d$Y), time = d$time, event = d$event,
               K = 3, gamma = 2, max_iter = 1, tau_fixed = TRUE, guard = TRUE)
  a <- do.call(fit_yfb_supervised, c(args, list(tau_init = tau, genomics_power = .5)))
  b <- do.call(fit_yfb_supervised, c(args, list(tau_init = .5 * tau)))
  assert_equal(a$flags, "max_iter")
  assert_equal(b$flags, "max_iter")
  assert_near(a$Tau, tau, 0)
  assert_near(a$EL, b$EL, 1e-12)
  assert_near(a$EF[[1]], b$EF[[1]], 1e-12)
  assert_near(a$eta, b$eta, 1e-12)
}))

run_test("YFB candidates: changed Cox design reaches the fit and prediction", local({
  d <- readRDS("tests/fixtures/yfb-screen-default.rds")
  Yc <- scale(d$Y, scale = FALSE)
  projected <- -Yc
  projected[, 1L] <- .25 * projected[, 1L]
  args <- list(X = list(expression = d$Y), time = d$time, event = d$event,
               K = 3, max_iter = 4, hybrid = FALSE, guard = TRUE, scaled = TRUE,
               genomics_power = .65)
  a <- do.call(fit_yfb_supervised, c(args, list(gamma = 2, survival_Y = projected)))
  b <- do.call(fit_yfb_supervised, c(args, list(gamma = 2)))
  assert_false("numerical_failure" %in% a$flags)
  assert_true(nrow(a$history) > 0L)
  assert_true(max(abs(a$EF[[1]] - b$EF[[1]])) > 1e-6)
  assert_near(a$eta, drop(projected %*% a$EF[[1]] %*% (a$s * a$EBeta)), 1e-10)

  # The physical-precision maximizer is n / E[RSS], including factor variance.
  E_RSS <- colSums((d$Y - a$EL %*% t(a$EF[[1]]))^2) +
    colSums(a$VL %*% t(a$EF2[[1]]) + a$EL^2 %*% t(a$VF[[1]]))
  assert_near(a$Tau, nrow(d$Y) / pmax(E_RSS, nrow(d$Y) * 1e-8), 1e-12)

  # Posterior snapshots and the acceptance trace use the same powered criterion.
  state <- list(L = a$EL, F = a$EF[[1]], L2 = a$EL2, F2 = a$EF2[[1]],
                VL = a$VL, VF = a$VF[[1]], b = a$EBeta, VBeta = a$VBeta,
                tau = a$Tau, klL = a$kl$L, klF = a$kl$F, klB = a$kl$beta)
  final <- yfb_bound_objective(d$Y, d$time, d$event, state, 2,
                               genomics_power = .65, survival_Y = scale(projected, scale = FALSE))
  assert_near(tail(a$history$objective, 1L), final, 1e-10)
  accepted <- a$trials$objective[a$trials$accepted]
  assert_true(all(diff(accepted) >= -1e-8 * pmax(1, abs(head(accepted, -1L)))))
}))

run_test("YFB candidates: invalid powers and survival matrices fail early", local({
  d <- readRDS("tests/fixtures/yfb-screen-default.rds")
  args <- list(X = list(expression = d$Y), time = d$time, event = d$event, K = 3)
  for (power in list(0, Inf, c(.5, 1), "0.5")) {
    err <- try(do.call(fit_yfb_supervised, c(args, list(genomics_power = power))), silent = TRUE)
    assert_true(inherits(err, "try-error") && grepl("Invalid genomics_power", as.character(err)))
  }
  err <- try(do.call(fit_yfb_supervised, c(args, list(survival_Y = d$Y[-1, ]))), silent = TRUE)
  assert_true(inherits(err, "try-error") && grepl("same dimensions as X", as.character(err)))
}))

run_test("YFB candidates: auditing the bound leaves unguarded sweeps unchanged", local({
  d <- readRDS("tests/fixtures/yfb-screen-default.rds")
  args <- list(X = list(expression = d$Y), time = d$time, event = d$event,
               K = 3, gamma = 2, max_iter = 4, scaled = TRUE)
  a <- do.call(fit_yfb_supervised, args)
  b <- do.call(fit_yfb_supervised, c(args, list(monitor_bound = TRUE)))
  assert_near(a$eta, b$eta, 0)
  assert_near(a$history$objective, b$history$objective, 0)
  assert_equal(a$converged, b$converged)
  assert_true(max(abs(b$history$objective - b$history$normalized_bound)) > 1e-6)

  state <- list(L = b$EL, F = b$EF[[1]], L2 = b$EL2, F2 = b$EF2[[1]],
                VL = b$VL, VF = b$VF[[1]], b = b$EBeta, VBeta = b$VBeta,
                tau = b$Tau, klL = b$kl$L, klF = b$kl$F, klB = b$kl$beta)
  expected <- yfb_bound_objective(d$Y, d$time, d$event, state, gamma = 2)
  assert_near(tail(b$history$normalized_bound, 1L), expected, 1e-10)
}))

if (sys.nframe() == 0L) {
  results <- report_results("YFB candidate weights")
  quit(status = as.integer(results$failed > 0L))
}
