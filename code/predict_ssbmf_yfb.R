# ============================================================
# Script: predict_ssbmf_yfb.R
# Purpose: Cluster B prediction — direct Y·EF projection (same formula as training)
# Author: Andrew Walther
# Created: 2026-05-04
# Dependencies: none (base R only)
# ============================================================

#' Cluster B prediction: project test patients via Y_test · EF_norm · beta_tilde
#'
#' Under the Cox-on-YF reformulation (eta = ZF · beta_tilde where ZF = Y·EF_norm),
#' prediction on new data uses the SAME formula as training. EF columns are
#' normalized to unit L2 norm before projection, matching the normalization
#' applied during training in fit_ssbmf_yfb(). EF_norms is stored in the
#' fitted model object ($EF_norms) and must be passed here to ensure consistency.
#'
#' @param Y_test   n_test × p numeric matrix: test patients' genomics data.
#'                 Must have the same column ordering as training data (or a
#'                 subset matched by gene index before calling).
#' @param EF       p × K numeric matrix: posterior mean factor weights from
#'                 fit_ssbmf_yfb()$EF. May be a row-subset for external validation.
#' @param EBeta    K-vector: posterior mean survival coefficients (fit_ssbmf_yfb()$EBeta).
#' @param EF_norms K-vector of column norms from training (fit_ssbmf_yfb()$EF_norms).
#'                 Required for correct normalization; if NULL, EF is used as-is
#'                 (not recommended — predictions will be on a different scale).
#' @param cohort_id_test NULL (default), or an n_test-vector of cohort labels
#'                 for scoring under COHORT-SPECIFIC survival coefficients
#'                 (fit_ssbmf_yfb(..., beta_cohort_id = ...); `EBeta` is then
#'                 the fit's K x C `$EBeta` matrix, not a K-vector). A new
#'                 external cohort has no beta^(c) of its own, so:
#'                   - `NULL` (the default, and the only valid choice when
#'                     `EBeta` is an ordinary K-vector): scores with `EBeta`
#'                     directly (unchanged behavior), OR with the fit's
#'                     `$EBeta_pooled` if that is what is passed as `EBeta` --
#'                     this is what "is the shared part what generalizes?"
#'                     means operationally (code/update_beta_cohort.R).
#'                   - supplied: `EBeta` must be the K x C cohort matrix;
#'                     each test patient is scored with THEIR OWN cohort's
#'                     column, matched by name against
#'                     `colnames(EBeta)`/the fit's `$beta_cohort_levels`. An
#'                     unseen level errors loudly (matching the
#'                     `anyNA(strata)` house style in fit_ssbmf_yfb.R) rather
#'                     than silently falling back to something else -- call
#'                     again with `cohort_id_test = NULL` and
#'                     `EBeta = fit$EBeta_pooled` for that case instead.
#'                 Appended after `EF_norms` (not inserted earlier) so every
#'                 existing positional caller (`select_K.R`, `select_alpha_cv.R`)
#'                 is unaffected.
#' @param projection_center NULL (default) or the p-vector of training column
#'                 means returned by fit_ssbmf_yfb(center_projection = TRUE)
#'                 as `$projection_center`. When supplied, the projection is
#'                 (Y_test - 1 projection_center') EF, as in training. This
#'                 shifts every risk score by the same constant, so rankings
#'                 and concordance are the same with or without it. For a
#'                 row-subset of EF (genes), subset projection_center to the
#'                 same genes (the columns of a matrix projection_center).
#'                 A stratified fit returns a strata x p matrix (one row of
#'                 training means per stratum); pass it with projection_strata.
#' @param projection_strata NULL (default), or with a matrix projection_center
#'                 an n_test-vector of training stratum labels: each patient is
#'                 centered with their own stratum's row. Scores are comparable
#'                 within a stratum only (stratified baselines). A cohort not
#'                 seen in training can be scored with any fixed center vector,
#'                 e.g. its own column means, without changing its ranking.
#'
#' @param survival_basis NULL for a full-design fit, or the training fit's
#'                 p x r right singular vector matrix. Supply all training
#'                 genes in their original order when using this basis.
#'
#' @return Named list:
#'   $ZF_test      n_test × K matrix of normalized projection scores
#'   $risk_scores  n_test-vector of Cox linear predictor values
#'
#' @examples
#' # res <- fit_ssbmf_yfb(Y_train, time_train, status_train, K=5)
#' # pred <- predict_ssbmf_yfb(Y_test, res$EF, res$EBeta, res$EF_norms)
#' # concordance(Surv(time_test, status_test) ~ pred$risk_scores)
#' #
#' # Cohort-specific beta, external cohort with no beta^(c) of its own:
#' # pred <- predict_ssbmf_yfb(Y_ext, res$EF, res$EBeta_pooled, res$EF_norms)
#' #
#' # Cohort-specific beta, scoring an in-sample/matched cohort by name:
#' # pred <- predict_ssbmf_yfb(Y_test, res$EF, res$EBeta, res$EF_norms,
#' #                            cohort_id_test = my_cohort_labels)
#' #
#' # New stratum scored on its own with a fixed zero center:
#' # pred <- predict_ssbmf_yfb(Y_ext, res$EF, res$EBeta, res$EF_norms,
#' #                            projection_center = rep(0, ncol(Y_ext)))
predict_ssbmf_yfb <- function(Y_test, EF, EBeta, EF_norms = NULL, cohort_id_test = NULL,
                              projection_center = NULL, projection_strata = NULL,
                              survival_basis = NULL) {

  if (!is.matrix(Y_test) || !is.numeric(Y_test))
    stop("Y_test must be a numeric matrix.")
  if (!is.matrix(EF) || !is.numeric(EF))
    stop("EF must be a numeric matrix.")
  if (!is.numeric(EBeta))
    stop("EBeta must be numeric.")
  if (ncol(Y_test) != nrow(EF))
    stop(sprintf("Dimension mismatch: Y_test has %d columns but EF has %d rows.",
                 ncol(Y_test), nrow(EF)))

  use_cohort <- !is.null(cohort_id_test)
  if (use_cohort) {
    if (!is.matrix(EBeta))
      stop("cohort_id_test was supplied, so EBeta must be a K x C cohort-beta matrix ",
           "(fit_ssbmf_yfb(..., beta_cohort_id = ...)$EBeta), not a K-vector.")
    if (nrow(EBeta) != ncol(EF))
      stop(sprintf("Dimension mismatch: EF has %d columns but EBeta has %d rows.",
                   ncol(EF), nrow(EBeta)))
    if (length(cohort_id_test) != nrow(Y_test))
      stop(sprintf("cohort_id_test must have length nrow(Y_test) (%d), got %d.",
                   nrow(Y_test), length(cohort_id_test)))
    if (is.null(colnames(EBeta)))
      stop("EBeta must have column names (cohort levels) to match against cohort_id_test.")
    unseen <- setdiff(as.character(cohort_id_test), colnames(EBeta))
    if (length(unseen) > 0)
      stop("cohort_id_test contains level(s) not seen in training: ",
           paste(unseen, collapse = ", "), ". Score with cohort_id_test = NULL and ",
           "EBeta = fit$EBeta_pooled for an unseen cohort instead.")
  } else {
    if (is.matrix(EBeta) && ncol(EBeta) > 1)
      stop("EBeta is a multi-column matrix but cohort_id_test is NULL: pass ",
           "fit$EBeta_pooled (a K-vector) instead, or supply cohort_id_test.")
    if (length(EBeta) != ncol(EF))
      stop(sprintf("Dimension mismatch: EF has %d columns but EBeta has length %d.",
                   ncol(EF), length(EBeta)))
  }

  # Apply the same EF column normalization used during training.
  # EF_norms is a K-vector (one norm per factor column); it applies uniformly
  # across all rows, so row-subsetting EF for external validation is safe.
  if (!is.null(EF_norms)) {
    if (length(EF_norms) != ncol(EF))
      stop(sprintf("EF_norms length (%d) must match ncol(EF) (%d).",
                   length(EF_norms), ncol(EF)))
    EF <- sweep(EF, 2, EF_norms, "/")
  }

  if (!is.null(projection_strata) && !is.matrix(projection_center))
    stop("projection_strata requires a strata x p projection_center matrix.")
  if (is.matrix(projection_center)) {
    if (!is.numeric(projection_center) || ncol(projection_center) != ncol(Y_test) ||
        any(!is.finite(projection_center)) || is.null(rownames(projection_center)))
      stop(sprintf("projection_center must be a finite numeric matrix with %d columns and stratum row names.",
                   ncol(Y_test)))
    if (is.null(projection_strata) || length(projection_strata) != nrow(Y_test) ||
        anyNA(projection_strata))
      stop("A matrix projection_center needs projection_strata: one training stratum label per test row.")
    row_idx <- match(as.character(projection_strata), rownames(projection_center))
    if (anyNA(row_idx))
      stop("projection_strata contains level(s) not seen in training: ",
           paste(unique(as.character(projection_strata)[is.na(row_idx)]), collapse = ", "),
           ". Score that cohort with a center vector (e.g. its own column means) instead.")
    Y_test <- Y_test - projection_center[row_idx, , drop = FALSE]
  } else if (!is.null(projection_center)) {
    if (!is.numeric(projection_center) || length(projection_center) != ncol(Y_test) ||
        any(!is.finite(projection_center)))
      stop(sprintf("projection_center must be a finite numeric vector of length ncol(Y_test) (%d).",
                   ncol(Y_test)))
    Y_test <- sweep(Y_test, 2, projection_center)
  }

  if (!is.null(survival_basis)) {
    if (!is.matrix(survival_basis) || !is.numeric(survival_basis) ||
        nrow(survival_basis) != ncol(Y_test) || ncol(survival_basis) < 1L ||
        ncol(survival_basis) > nrow(survival_basis) || any(!is.finite(survival_basis)))
      stop("survival_basis must be a finite p x r matrix in training gene order.")
    ZF_test <- (Y_test %*% survival_basis) %*% crossprod(survival_basis, EF)
  } else {
    ZF_test <- Y_test %*% EF
  }

  if (use_cohort) {
    cohort_idx_test <- match(as.character(cohort_id_test), colnames(EBeta))
    risk_scores <- rowSums(ZF_test * t(EBeta)[cohort_idx_test, , drop = FALSE])
  } else {
    risk_scores <- as.vector(ZF_test %*% EBeta)
  }

  list(ZF_test = ZF_test, risk_scores = risk_scores)
}
