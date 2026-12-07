# ============================================================
# Script: score_omega_external.R
# Purpose: Score five external PDAC cohorts once with the frozen survival projection.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: survival, yaml, ebnm, run_omega_topr_screen.R, benchmark_helpers.R
# Run from the repository root: Rscript results/benchmark_sim/score_omega_external.R
# ============================================================

suppressPackageStartupMessages(library(survival))
source("results/benchmark_sim/run_omega_topr_screen.R")
cfg <- yaml::read_yaml("config/globals.yml")
source("results/benchmark_sim/benchmark_helpers.R")
source("code/preprocess_desurv.R")

EXHIBIT_OUT <- "results/benchmark_sim/outputs/omega_exhibits_2026-12-07"
EXHIBIT_PRIVATE <- "data/omega_exhibits_2026-12-07"
EXHIBIT_CONFIG <- file.path(EXHIBIT_OUT, "config.yml")
EXHIBIT_WORKING <- "results/benchmark_sim/outputs/k5_working_2026-11-12"

#' Read the committed scoring configuration and verify the B2 settings.
#' @return The fixed settings and the commit that froze them.
#' @examples
#' # omega_external_configuration()
omega_external_configuration <- function() {
  frozen <- system2("git", c("show", paste0("HEAD:", EXHIBIT_CONFIG)), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(frozen, "status")) || !identical(frozen, readLines(EXHIBIT_CONFIG)))
    stop("Commit the frozen scoring configuration before loading external data.")
  x <- yaml::read_yaml(EXHIBIT_CONFIG)
  expected <- list(K = 5L, survival_rank = 50L, omega = .15, tau_fixed = FALSE,
    objective = "c = NP", expr_weight = .85, survival_weight_rule = "omega * N * P / d",
    training_n = 273L, training_p = 2218L, training_events = 139L, seed = 42L,
    max_iter = OMEGA_CFG$max_iter, tol = OMEGA_CFG$tol, canonicalize = TRUE,
    prior_LF = "point_laplace", prior_beta = "normal", prune = FALSE,
    survival_block_weight = FALSE,
    checkpoint = file.path(TOPR_PRIV, "full_primary_top50_K5_f0_omega150.rds"))
  for (key in names(expected)) {
    if (!isTRUE(all.equal(x[[key]], expected[[key]], tolerance = 0)))
      stop("Frozen setting differs from Brief F or its B2 source: ", key)
  }
  if (!is.character(x$checkpoint_sha256) || length(x$checkpoint_sha256) != 1L ||
      !grepl("^[[:xdigit:]]{64}$", x$checkpoint_sha256))
    stop("Record the B2 checkpoint SHA-256 in the freeze.")
  x$freeze_commit <- system2("git", c("log", "-1", "--format=%H", "--", EXHIBIT_CONFIG),
                             stdout = TRUE)
  stopifnot(length(x$freeze_commit) == 1L, nchar(x$freeze_commit) == 40L)
  x
}

#' Verify dimensions, objective settings and the provenance of a B2 checkpoint.
#' @param record Full training checkpoint from omega_fit().
#' @param x Frozen settings.
#' @param z Prepared training input.
#' @param basis Right singular vectors computed from the original training matrix.
#' @return TRUE when the checkpoint satisfies the frozen settings and passed B2.
#' @examples
#' # omega_external_checkpoint_ok(record, config, training, V)
omega_external_checkpoint_ok <- function(record, x, z, basis) {
  Y <- z$Y$D4_Z
  f <- record$fit
  m <- record$metrics
  if (is.null(f) || is.null(m)) return(FALSE)
  w_S <- x$omega * length(Y) / sum(z$status)
  isTRUE(m$stage == "full" && m$form == "primary" && m$fold == 0L &&
    m$arm == paste0("top", x$survival_rank) && m$K == x$K &&
    m$survival_rank == x$survival_rank && m$omega == x$omega &&
    m$expr_weight == x$expr_weight && m$w_S == w_S &&
    m$converged && m$native && m$decreases == 0L && !m$error &&
    identical(record$train, seq_along(z$status)) &&
    isTRUE(f$canonicalize) && !isTRUE(f$tau_fixed) && !isTRUE(f$survival_block_weight) &&
    f$expr_weight == x$expr_weight && f$w_S == w_S && f$genomics_divisor == 1 &&
    f$beta_divisor == 1 && f$survival_divisor == 1 / ncol(Y) &&
    identical(dim(f$EF), c(x$training_p, x$K)) &&
    identical(dim(f$EL), c(x$training_n, x$K)) &&
    all(f$EF_norms == 1) && all(is.finite(f$EBeta)) &&
    length(f$EBeta) == x$K && length(f$Tau) == x$training_p &&
    all(is.finite(f$Tau) & f$Tau > 0) &&
    identical(dim(f$survival_basis), dim(basis)) &&
    max(abs(abs(crossprod(f$survival_basis, basis)) - diag(x$survival_rank))) < 1e-7 &&
    m$iterations == length(f$history$elbo_full) && m$iterations <= x$max_iter &&
    all(is.finite(f$history$elbo_full)) &&
    tail(f$history$delta_elbo_rel, 1L) < x$tol)
}

#' Match loadings to working program labels and prepare training projections.
#' @param x Frozen settings.
#' @return Training states, labeled loadings, coefficients, and the Cox basis.
#' @examples
#' # omega_external_training(omega_external_configuration())
omega_external_training <- function(x) {
  z <- readRDS(F_IN)
  Y <- z$Y$D4_Z
  stopifnot(identical(dim(Y), c(x$training_n, x$training_p)),
            sum(z$status) == x$training_events, all(z$status %in% 0:1),
            setequal(z$cohort, cfg$pdac$training_cohorts), all(is.finite(Y)))
  basis <- svd(Y, nu = 0L, nv = x$survival_rank)$v
  checksum <- if (file.exists(x$checkpoint))
    sub(" .*", "", system2("shasum", c("-a", "256", shQuote(x$checkpoint)), stdout = TRUE))
  record <- if (identical(tolower(checksum), tolower(x$checkpoint_sha256)))
    readRDS(x$checkpoint)
  fit_source <- "verified B2 checkpoint"
  if (!omega_external_checkpoint_ok(record, x, z, basis)) {
    fit_source <- "training-only refit with B2 settings"
    # Use a separate path so omega_fit() cannot select a mismatched B2 cache.
    private_refit <- file.path(EXHIBIT_PRIVATE, x$freeze_commit, "refit")
    dir.create(private_refit, recursive = TRUE, showWarnings = FALSE)
    task <- data.frame(stage = "full", form = "primary", arm = paste0("top", x$survival_rank),
                       K = x$K, fold = 0L, survival_rank = x$survival_rank, omega = x$omega)
    multimodal_yfb_use_cpp()
    record <- omega_fit(task, z, checkpoint_dir = private_refit)
    stopifnot(omega_external_checkpoint_ok(record, x, z, basis))
  }

  fit <- record$fit
  working <- file.path(EXHIBIT_WORKING, "s11", "fits")
  w1 <- readRDS(file.path(working, "size_D4_N2218_w1_f0.rds"))
  w0 <- readRDS(file.path(working, "size_D4_N2218_w0_f0.rds"))
  genes <- z$genes$D4
  stopifnot(length(genes) == ncol(Y), !anyNA(genes), !anyDuplicated(genes),
            identical(w1$genes, w0$genes), setequal(genes, w1$genes),
            ncol(w1$state$EF) == x$K, ncol(w0$state$EF) == x$K)
  # Keep the B2 gene order in Y and V, and align historical loadings by gene name.
  unit <- w1$state$EF[match(genes, w1$genes), , drop = FALSE]
  ebmf <- w0$state$EF[match(genes, w0$genes), , drop = FALSE]
  label <- seq_len(x$K)
  matched <- multimodal_yfb_match_factors(unit, fit$EF)
  matched <- matched[match(label, matched$true_factor), ]
  matched0 <- multimodal_yfb_match_factors(unit, ebmf)
  matched0 <- matched0[match(label, matched0$true_factor), ]
  stopifnot(identical(matched$true_factor, label), identical(matched0$true_factor, label),
            all(matched$correlation != 0), all(matched0$abs_correlation > .99999))
  orientation <- sign(matched$correlation)
  ef <- sweep(fit$EF[, matched$estimated_factor, drop = FALSE], 2L, orientation, "*")
  beta <- fit$EBeta[matched$estimated_factor] * orientation
  map <- data.frame(program = label, b2_program = matched$estimated_factor,
                    loading_r = matched$correlation, sign = orientation,
                    ebmf_program = matched0$estimated_factor, ebmf_loading_r = matched0$correlation,
                    beta = beta, beta_unit = w1$state$EBeta)

  # Reconstruct the historical two-step Cox coefficients using the same S-12
  # matrix column order and Cox defaults. The external cohorts enter neither fit.
  training_s11 <- readRDS("data/yfb_supervised_real_2026-11-04.rds")
  EF0 <- w0$state$EF
  live <- which(colSums(EF0^2) > 1e-8)
  Y_s11 <- training_s11$Y[, match(w0$genes, training_s11$genes), drop = FALSE]
  sf <- coxph(Surv(training_s11$time, training_s11$status) ~
                I(Y_s11 %*% EF0[, live, drop = FALSE]))
  b0 <- numeric(ncol(EF0))
  b0[live] <- ifelse(is.finite(coef(sf)), coef(sf), 0)
  aligned0 <- sweep(ebmf[, matched0$estimated_factor, drop = FALSE], 2L,
                    sign(matched0$correlation), "*")

  Z <- predict_ssbmf_yfb(Y, ef, beta, survival_basis = fit$survival_basis)$ZF_test
  list(fit_source = fit_source, genes = genes, EF = ef, EF_unit = unit,
       EF_unit_legacy = w1$state$EF, EF0 = EF0, EF0_matched = aligned0, beta = beta, beta0 = b0,
       legacy_order = match(w1$genes, genes),
       beta_unit = w1$state$EBeta, norms_unit = w1$state$EF_norms,
       basis = fit$survival_basis, mapping = map, Y_train = Y, Z_train = Z)
}

#' Resolve sample names to the S-12 donor clusters.
#' @param co External cohort key.
#' @param ids Kept sample identifiers in data row order.
#' @return Donor cluster identifier for each patient record.
#' @examples
#' # omega_external_donors("Dijk", "sample")
omega_external_donors <- function(co, ids) {
  stopifnot(!anyNA(ids), all(nzchar(ids)))
  if (!co %in% c("PACA_AU_array", "PACA_AU_seq")) return(paste0(co, ":", ids))
  meta <- readRDS(file.path(PDAC_DATA_ROOT, "original", paste0(co, ".rds")))$sampInfo
  stopifnot(all(c("icgc_sample_id", "icgc_donor_id") %in% names(meta)),
            !anyDuplicated(meta$icgc_sample_id))
  donor <- as.character(meta$icgc_donor_id[match(sub("_seq$", "", ids), meta$icgc_sample_id)])
  if (anyNA(donor) || any(!nzchar(donor))) stop("Could not match all donors in ", co)
  paste0("PACA_AU:", donor)
}

#' Load, preprocess and score one external cohort with the frozen models.
#' @param co External cohort key.
#' @param training Labeled frozen training states.
#' @param expected Historical S-12 aggregate rows to verify.
#' @return A private patient-level data frame and the count of missing genes.
#' @examples
#' # omega_external_score_one("Dijk", training, historical)
omega_external_score_one <- function(co, training, expected) {
  message("Scoring ", co)
  raw <- load_pdac_raw(co, PDAC_DATA_ROOT)
  pre <- preprocess_desurv_cohort(raw$Y, raw$gene_names, top_n = NULL,
    log_transform = PLATFORM_LOG_TRANSFORM[[co]], cohort_name = co,
    rank_transform = FALSE, per_platform_standardize = TRUE)
  g <- match(training$genes, pre$gene_names)
  Y <- matrix(0, raw$n, length(g))
  Y[, !is.na(g)] <- pre$Y[, g[!is.na(g)], drop = FALSE]
  ids <- as.character(raw$sampID)
  stopifnot(length(ids) == raw$n, all(is.finite(Y)))
  donor <- omega_external_donors(co, ids)
  omega <- predict_ssbmf_yfb(Y, training$EF, training$beta, survival_basis = training$basis)
  Y_legacy <- Y[, training$legacy_order, drop = FALSE]
  unit <- predict_ssbmf_yfb(Y_legacy, training$EF_unit_legacy, training$beta_unit, training$norms_unit)
  Z0 <- Y %*% training$EF0_matched
  risk0 <- drop(Y_legacy %*% training$EF0 %*% training$beta0)
  label <- seq_along(training$beta)
  colnames(omega$ZF_test) <- paste0("Z", label)
  colnames(unit$ZF_test) <- paste0("Zunit_", label)
  colnames(Z0) <- paste0("Z0_", label)
  scores <- data.frame(cohort = co, time = raw$time, event = raw$status, donor_id = donor,
    risk = omega$risk_scores, risk0 = risk0, risk_unit = unit$risk_scores,
    omega$ZF_test, Z0, unit$ZF_test)
  stopifnot(!anyNA(scores), all(scores$event %in% 0:1), all(scores$time >= 0))
  for (model in c("w1", "twostep")) {
    row <- expected[expected$cohort == co & expected$model == model, ]
    risk <- if (model == "w1") scores$risk_unit else scores$risk0
    stopifnot(nrow(row) == 1L, nrow(scores) == row$n, sum(scores$event) == row$events,
      sum(is.na(g)) == row$missing_genes,
      abs(frozen_reverse_cindex(risk, scores$time, scores$event) - row$C) < 1e-10)
  }
  list(scores = scores, missing_genes = sum(is.na(g)))
}

#' Write the new per-cohort concordance and paired difference summaries.
#' @param bundle Ignored cache of frozen external predictions and cohort metadata.
#' @param expected Historical K = 5 S-12 aggregates.
#' @return The primary concordance table, invisibly.
#' @examples
#' # omega_external_aggregates(bundle, historical)
omega_external_aggregates <- function(bundle, expected) {
  groups <- split(bundle$scores, bundle$scores$cohort)
  res <- do.call(rbind, lapply(names(groups), function(co) {
    d <- groups[[co]]
    current_c <- bootstrap_concordance_ci(d$risk, d$time, d$event, B = 2000, seed = 1, flip = FALSE)
    cal <- coxph(Surv(time, event) ~ risk, data = d)
    old <- expected[expected$cohort == co, ]
    old <- old[match(c("w1", "twostep"), old$model), ]
    data.frame(cohort = co, model = c("ssbmf", "ebmf"), n = nrow(d),
      events = sum(d$event), missing_genes = bundle$missing_genes[[co]],
      C = c(frozen_reverse_cindex(d$risk, d$time, d$event), old$C[2L]),
      lo = c(current_c$lower, old$lo[2L]), hi = c(current_c$upper, old$hi[2L]),
      cal_slope = c(unname(coef(cal)), old$cal_slope[2L]),
      cal_se = c(sqrt(vcov(cal)[1L, 1L]), old$cal_se[2L]),
      risk_sd = c(sd(d$risk), old$risk_sd[2L]), unit_C = old$C,
      unit_lo = old$lo, unit_hi = old$hi, unit_cal_slope = old$cal_slope,
      unit_cal_se = old$cal_se)
  }))
  old_diff <- read.csv(file.path(EXHIBIT_WORKING, "s12", "external_paired_diff.csv"))
  dif <- do.call(rbind, lapply(names(groups), function(co) {
    d <- groups[[co]]
    v <- bootstrap_concordance_diff_ci(d$risk, d$risk0, d$time, d$event, B = 2000, seed = 1,
                                        flip_a = FALSE, flip_b = FALSE)
    data.frame(cohort = co, diff = v$estimate, lo = v$lower, hi = v$upper, se = v$se)
  }))
  pooled_sets <- list("pooled (stratified, 5 cohorts)" = groups,
                      "pooled without PACA_AU_seq" = groups[setdiff(names(groups), "PACA_AU_seq")],
                      "pooled (donors, 5 cohorts)" = groups)
  pooled <- do.call(rbind, lapply(names(pooled_sets), function(label) {
    g <- pooled_sets[[label]]
    donors <- if (label == "pooled (donors, 5 cohorts)") lapply(g, `[[`, "donor_id")
    v <- bootstrap_concordance_diff_ci_stratified(lapply(g, `[[`, "risk"),
      lapply(g, `[[`, "risk0"), lapply(g, `[[`, "time"), lapply(g, `[[`, "event"),
      B = 2000, seed = 1, donor_list = donors)
    data.frame(cohort = label, diff = v$estimate, lo = v$lower, hi = v$upper, se = v$se)
  }))
  donor <- pooled[pooled$cohort == "pooled (donors, 5 cohorts)", ]
  old_donor <- read.csv(file.path(EXHIBIT_WORKING, "s12", "external_paired_diff_donor.csv"))
  stopifnot(donor$cohort == old_donor$cohort,
            length(unique(bundle$scores$donor_id)) == old_donor$n_donors)
  donor$n_donors <- old_donor$n_donors
  donor$n_shared_paca_au <- bundle$shared_donors
  donor$unit_diff <- old_donor$diff
  donor$unit_lo <- old_donor$lo
  donor$unit_hi <- old_donor$hi

  dif <- rbind(dif, pooled[pooled$cohort != donor$cohort, ])
  prior <- old_diff[match(dif$cohort, old_diff$cohort), ]
  stopifnot(identical(dif$cohort, prior$cohort))
  dif$unit_diff <- prior$diff
  dif$unit_lo <- prior$lo
  dif$unit_hi <- prior$hi

  omega_write(res, "external_cindex_omega", EXHIBIT_OUT)
  omega_write(dif, "external_paired_diff_omega", EXHIBIT_OUT)
  omega_write(donor, "external_paired_diff_donor_omega", EXHIBIT_OUT)
  omega_write(bundle$mapping, "program_mapping_omega", EXHIBIT_OUT)
  writeLines(c(paste("frozen configuration commit", bundle$freeze_commit),
               paste("training fit source", bundle$fit_source),
               paste("cohorts", paste(names(groups), collapse = ", ")),
               "Frozen risk direction. S-12 preprocessing and donor clusters.",
               "Preliminary: training cohorts only, simulation gate pending"),
             file.path(EXHIBIT_OUT, "external_provenance_omega.txt"))
  invisible(res)
}

#' Score each cohort once, then derive aggregates from its private score cache.
#' @param x Frozen settings and the commit that froze them.
#' @return Invisibly, the aggregate concordance table.
#' @examples
#' # omega_external_run(omega_external_configuration())
omega_external_run <- function(x) {
  path <- file.path(EXHIBIT_PRIVATE, "external_scores_omega.rds")
  dir.create(EXHIBIT_PRIVATE, recursive = TRUE, showWarnings = FALSE)
  expected <- read.csv(file.path(EXHIBIT_WORKING, "s12", "external_cindex.csv"))
  if (file.exists(path)) {
    bundle <- readRDS(path)
    if (!identical(bundle$freeze_commit, x$freeze_commit))
      stop("The external score cache was created under a different freeze.")
    return(omega_external_aggregates(bundle, expected))
  }

  lock <- file.path(EXHIBIT_PRIVATE, "external_scoring.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("An external scoring run is already in progress.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if (file.exists(path)) stop("The external score cache appeared while acquiring the lock.")
  training <- omega_external_training(x)
  message("Using ", training$fit_source, ".")
  print(training$mapping, row.names = FALSE)
  cohort_names <- c("Dijk", "Moffitt_GEO_array", "PACA_AU_array", "PACA_AU_seq", "Puleo_array")
  stopifnot(setequal(cfg$pdac$external_cohorts, cohort_names),
            setequal(expected$cohort, cohort_names))
  pending <- file.path(EXHIBIT_PRIVATE, x$freeze_commit)
  dir.create(pending, recursive = TRUE, showWarnings = FALSE)
  results <- lapply(setNames(cohort_names, cohort_names), function(co) {
    cohort_cache <- file.path(pending, paste0(co, "_scores.rds"))
    if (file.exists(cohort_cache)) return(readRDS(cohort_cache))
    result <- omega_external_score_one(co, training, expected)
    temp <- tempfile(tmpdir = pending)
    saveRDS(result, temp)
    if (!file.rename(temp, cohort_cache)) stop("Could not finalize the ignored cache for ", co)
    result
  })
  shared <- length(intersect(results$PACA_AU_array$scores$donor_id,
                             results$PACA_AU_seq$scores$donor_id))
  stopifnot(shared == 47L)
  bundle <- c(training, list(freeze_commit = x$freeze_commit, shared_donors = shared,
    scores = do.call(rbind, unname(lapply(results, `[[`, "scores"))),
    missing_genes = vapply(results, `[[`, integer(1L), "missing_genes")))
  temp <- tempfile(tmpdir = EXHIBIT_PRIVATE)
  saveRDS(bundle, temp)
  if (!file.rename(temp, path)) stop("Could not finalize the ignored external score cache.")
  omega_external_aggregates(bundle, expected)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 0L || identical(args, "--training-only"))
  x <- omega_external_configuration()
  if (identical(args, "--training-only")) {
    training <- omega_external_training(x)
    message("Using ", training$fit_source, ".")
    print(training$mapping, row.names = FALSE)
  } else {
    print(omega_external_run(x), row.names = FALSE)
  }
}
