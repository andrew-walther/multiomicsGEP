# ============================================================
# Script: run_training_cv_redo.R
# Purpose: Task F. Redo by pooled five-fold training CV the three choices that external
#          cohorts once informed: gene screen (D2 vs D4), input scaling, and rank K.
# Author: Andrew Walther
# Created: 2026-11-12
# Dependencies: survival, ebnm, yaml, parallel; results/benchmark_sim/run_lf_prior_comparison.R
#               (helpers and task A's point-Laplace checkpoints), code/preprocess_desurv.R,
#               results/benchmark_sim/benchmark_helpers.R
# Run: Rscript results/benchmark_sim/run_training_cv_redo.R prepare
#      Rscript results/benchmark_sim/run_training_cv_redo.R smoke|grid [cores]
#      Rscript results/benchmark_sim/run_training_cv_redo.R brerun 3 5
#      Rscript results/benchmark_sim/run_training_cv_redo.R summary
#      Rscript results/benchmark_sim/run_training_cv_redo.R ebmf_run <cores> [seeds]   (rank_ebmf part, 2026-12-04)
#      Rscript results/benchmark_sim/run_training_cv_redo.R ebmf_greedy | ebmf_summary
# Registration: 2026-11-12 entry "F" in docs/plans/2026-10-16-round2-attempts-log.md;
#   rank_ebmf part: 2026-12-04 entry "EBMF rank under the training CV" in the same log.
# ============================================================
# Settled model: fit_ssbmf_yfb(canonicalize = TRUE, w_S = 1), point-Laplace L and F,
# per-program Normal beta, no pruning, pooled TCGA + CPTAC, no strata. Every arm uses the
# S-11 folds (cohort x event, seed 2026), so it is paired with task A's point-Laplace fits,
# which are the reference (D4 screen, per-cohort z-score, K = 7) and are not refitted.
# Primary metric: within-cohort concordance (pairs only within TCGA or within CPTAC).
#
# Parallelization: PSOCK workers, one BLAS/OpenMP thread each, one checkpoint per fit.
# Patient-level inputs and fits go to data/ (git-ignored); OUT holds aggregate CSVs only.

Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
source("results/benchmark_sim/run_lf_prior_comparison.R")   # main block does not run
F_OUT   <- "results/benchmark_sim/outputs/training_cv_redo_2026-11-12"
F_PRIV  <- "data/training_cv_redo_2026-11-12"
F_IN    <- "data/training_cv_redo_inputs_2026-11-12.rds"
K_GRID  <- 2:12

# Inputs ----

#' Prepare the screen and scaling inputs in the S-11 patient order
#'
#' D4_Z is task A's PL input (per-cohort z-score of the 2,218 D4 genes). D2_Z is the
#' 2026-05-27 D2 preprocessing: per-cohort z-score, quantile normalization of the merged
#' matrix, top 2,000 genes by variance after normalization. D4_XSD is task A's X/sd input.
#' D4_RANKZ ranks the D4 genes within each patient and then z-scores each gene within
#' cohort. All are outcome-free and computed once on the 273 training patients.
#' @return NULL; writes F_IN (patient-level, git-ignored) and an aggregate audit CSV.
#' @examples
#' # f_prepare()
f_prepare <- function() {
  if (file.exists(F_IN)) stop("Prepared input exists; do not overwrite a registered design.")
  z <- readRDS(REAL_IN)
  cfg <<- yaml::read_yaml("config/globals.yml")
  source("results/benchmark_sim/benchmark_helpers.R"); source("code/preprocess_desurv.R")
  train <- cfg$pdac$training_cohorts
  raw <- lapply(setNames(train, train), load_pdac_raw, pdac_root = PDAC_DATA_ROOT)
  stopifnot(identical(as.numeric(unlist(lapply(train, function(ds) raw[[ds]]$time))), as.numeric(z$time)))
  d2 <- preprocess_merged_cohorts(raw, PLATFORM_LOG_TRANSFORM[train], top_n = cfg$preprocessing$top_n_genes,
    rank_transform = FALSE, per_platform_standardize = TRUE, normalize_method = "quantile",
    selection_per_cohort = FALSE, selection_method = "variance")
  by_cohort_z <- function(M) { for (co in unique(z$cohort)) { i <- z$cohort == co
    M[i, ] <- scale(M[i, , drop = FALSE]) }; M[!is.finite(M)] <- 0; M }
  Y <- list(D4_Z = z$Y$PL, D2_Z = unname(d2$Y), D4_XSD = z$Y$PE,
            D4_RANKZ = by_cohort_z(rank_transform_subjects(z$X)))
  colnames(Y$D2_Z) <- d2$gene_names
  saveRDS(list(Y = Y, genes = list(D4 = z$genes, D2 = d2$gene_names), X = z$X, time = z$time,
               status = z$status, cohort = z$cohort, fold = z$fold), F_IN)
  dir.create(F_OUT, recursive = TRUE, showWarnings = FALSE)
  audit <- data.frame(input = names(Y), n_genes = vapply(Y, ncol, 1L),
    min = vapply(Y, min, 1), max = vapply(Y, max, 1),
    overlap_with_D4 = vapply(names(Y), function(n) length(intersect(colnames(Y[[n]]), z$genes)), 1L))
  write.csv(audit, file.path(F_OUT, "input_audit.csv"), row.names = FALSE)
  writeLines(c(system("git rev-parse HEAD", intern = TRUE), format(Sys.time())),
             file.path(F_OUT, "provenance_prepare.txt"))
  print(audit)
  invisible(NULL)
}

# Fitting ----

#' Fit the settled model at rank K on one input
#' @param Y Training matrix. @param time,status Outcomes. @param K Rank.
#' @param center TRUE for uncentered input (X/sd), which needs center_projection.
#' @param cfg Parsed config.
#' @param prior_LF L/F prior; "point_exponential" only for the task A rerun at a new K.
#' @param prior_beta Coefficient prior, default Normal.
#' @param beta_prior_mode Per-program by default; shared for the task B rerun.
#' @return fit_ssbmf_yfb() result.
#' @examples
#' # f_fit(Y, time, status, 7, FALSE, cfg)
f_fit <- function(Y, time, status, K, center, cfg, prior_LF = "point_laplace",
                  prior_beta = "normal", beta_prior_mode = "per_program", w_S = 1) {
  fit_ssbmf_yfb(Y, time, status, K = K, max_iter = cfg$cavi$max_iter, tol = cfg$cavi$tol,
                prior_LF = prior_LF, prior_beta = prior_beta, beta_prior_mode = beta_prior_mode,
                canonicalize = TRUE, w_S = w_S,
                alpha = cfg$benchmark$alpha, verbose = FALSE, trace_supervision = TRUE,
                center_projection = center)
}

#' Five folds balanced by cohort and event, built exactly as the S-11 folds
#'
#' For each cohort x event cell, in order of first appearance, assign folds 1..5 round-robin
#' to a random permutation. Seed 2026 reproduces the S-11 folds.
#' @param seed RNG seed. @param cohort,status Cohort labels and event indicators.
#' @return Integer fold vector.
#' @examples
#' # f_folds(2027, z$cohort, z$status)
f_folds <- function(seed, cohort, status) {
  set.seed(seed)
  fold <- integer(length(status))
  for (co in unique(cohort)) for (st in unique(status)) {
    idx <- which(cohort == co & status == st)
    if (length(idx)) fold[idx] <- sample(rep(seq_len(5L), length.out = length(idx)))
  }
  fold
}

#' Fit and score one (part, input, K, fold) task; fold 0 is the full-data fit
#'
#' Same metrics as task A: convergence, programs with nonzero loadings, survival-active
#' programs (|E beta| >= 1.96 SD), held-out within-cohort, pooled and per-cohort
#' concordance, held-out partial log-likelihood, and program correlations with the TCGA
#' indicator and with each patient's mean log expression.
#' Task B parts b_rerun_PLAP, b_rerun_PN and b_rerun_NSH use shared beta priors.
#' Point-normal inclusion probabilities are saved with each checkpoint.
#' @param task Row with part, input, K, fold. @param z Prepared inputs. @param cfg Config.
#' @return Status string.
#' @examples
#' # f_task(task, z, cfg)
f_task <- function(task, z, cfg) {
  seeded <- !is.null(task$seed) && !is.na(task$seed)
  key <- sprintf("%s_%s_K%02d_f%d", task$part, task$input, task$K, task$fold)
  if (seeded) key <- sprintf("%s_s%d", key, task$seed)
  path <- file.path(if (seeded) file.path(F_PRIV, "seeds") else F_PRIV, paste0(key, ".rds"))
  if (file.exists(path)) return(paste(key, "done earlier"))
  Y <- z$Y[[task$input]]
  # Repeat splits replace the S-11 folds with a new cohort x event assignment.
  if (seeded) z$fold <- f_folds(task$seed, z$cohort, z$status)
  te <- which(z$fold == task$fold)
  tr <- if (task$fold == 0L) seq_along(z$time) else which(z$fold != task$fold)
  set.seed(42L)
  beta <- switch(task$part, b_rerun_PLAP = "point_laplace",
                 b_rerun_PN = "point_normal", b_rerun_NSH = "normal", "normal")
  shared <- startsWith(task$part, "b_rerun_")
  run <- lfp_try(f_fit(Y[tr, , drop = FALSE], z$time[tr], z$status[tr], task$K,
                       task$input == "D4_XSD", cfg,
                       if (task$part == "a_rerun") "point_exponential" else "point_laplace",
                       prior_beta = beta, beta_prior_mode = if (shared) "shared" else "per_program"))
  row <- data.frame(part = task$part, input = task$input, K = task$K, fold = task$fold,
                    n_genes = ncol(Y), fit_sec = run$seconds, warnings = run$warnings,
                    error = NA_character_)
  if (inherits(run$value, "error")) {
    row$error <- conditionMessage(run$value); row$converged <- FALSE
    saveRDS(list(metrics = row), path); return(paste(key, "ERROR", row$error))
  }
  fit <- run$value
  pip <- if (task$part == "b_rerun_PN") lfp_pip(fit) else NULL
  sdb <- sqrt(pmax(fit$EBeta2 - fit$EBeta^2, 0))
  alive <- colSums(fit$EF^2) > 1e-8
  active <- abs(fit$EBeta) >= 1.96 * sdb & sdb > 0 & alive
  Ztr <- Y[tr, , drop = FALSE] %*% fit$EF
  tcga <- as.numeric(grepl("TCGA", z$cohort[tr])); meanexpr <- rowMeans(z$X[tr, , drop = FALSE])
  sc <- function(a, b) if (sd(a) < 1e-12) NA_real_ else cor(a, b)
  cc <- apply(Ztr, 2, sc, b = tcga); cm <- apply(Ztr, 2, sc, b = meanexpr)
  row <- cbind(row, data.frame(converged = isTRUE(fit$history$converged), n_iter = fit$history$n_iter,
    n_alive = sum(alive), n_active = sum(active), max_abs_beta = max(abs(fit$EBeta)),
    max_abs_cor_cohort = suppressWarnings(max(abs(cc[alive]), na.rm = TRUE)),
    max_abs_cor_mean_expr = suppressWarnings(max(abs(cm[alive]), na.rm = TRUE))))
  risk <- NULL
  if (task$fold > 0L) {
    risk <- drop(Y[te, , drop = FALSE] %*% fit$EF %*% fit$EBeta)
    row <- cbind(row, lfp_concordance(risk, z$time[te], z$status[te], z$cohort[te]))
    eta <- drop(Y %*% fit$EF %*% fit$EBeta)
    row$cvpl_pooled <- calc_cox_taylor_yf(eta, z$time, z$status)$logPL -
                       calc_cox_taylor_yf(eta[tr], z$time[tr], z$status[tr])$logPL
  }
  saveRDS(list(metrics = row, te = te, risk = risk,
               state = list(EF = fit$EF, EBeta = fit$EBeta, EBeta2 = fit$EBeta2), pip = pip), path)
  sprintf("%s ok %.0fs", key, run$seconds)
}

#' Task list for the three parts (task A's PL fits are the D4_Z, K = 7 reference)
#' @param smoke If TRUE, fold 1 only of D2_Z, D4_RANKZ and K = 3.
#' @return Data frame of tasks, larger fits first.
#' @examples
#' f_design(TRUE)
f_design <- function(smoke = FALSE) {
  if (smoke) return(data.frame(part = c("screen", "scaling", "rank"),
    input = c("D2_Z", "D4_RANKZ", "D4_Z"), K = c(7L, 7L, 3L), fold = 1L, stringsAsFactors = FALSE))
  d <- rbind(
    expand.grid(part = "screen", input = "D2_Z", K = 7L, fold = 0:5, stringsAsFactors = FALSE),
    expand.grid(part = "scaling", input = c("D4_XSD", "D4_RANKZ"), K = 7L, fold = 0:5, stringsAsFactors = FALSE),
    expand.grid(part = "rank", input = "D4_Z", K = setdiff(K_GRID, 7L), fold = 0:5, stringsAsFactors = FALSE))
  d[order(-d$K), ]
}

#' Run tasks on a PSOCK cluster, keeping failures as status lines
#' @param design f_design() output. @param cores Worker count.
#' @return Character status vector.
#' @examples
#' # f_run(f_design(TRUE), 5)
f_run <- function(design, cores) {
  dir.create(F_PRIV, recursive = TRUE, showWarnings = FALSE)
  dir.create(F_OUT, recursive = TRUE, showWarnings = FALSE)
  cl <- parallel::makePSOCKcluster(cores, outfile = file.path(F_PRIV, "workers.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("F_PRIV", "F_IN", "f_fit", "f_task", "f_folds"))
  parallel::clusterEvalQ(cl, { Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1,
    VECLIB_MAXIMUM_THREADS = 1); source("results/benchmark_sim/run_lf_prior_comparison.R")
    lfp_load(); cfg <- yaml::read_yaml("config/globals.yml"); z <- readRDS(F_IN); NULL })
  unlist(parallel::parLapplyLB(cl, split(design, seq_len(nrow(design))), function(t)
    tryCatch(f_task(t, z, cfg), error = function(e) paste("TASK ERROR", conditionMessage(e))),
    chunk.size = 1L))
}

# Summary ----

#' Aggregate F fits with task A's PL reference and apply the registered rules
#'
#' Screen and scaling: the current choice is kept unless an alternative's mean
#' within-cohort C exceeds it by more than one SE of the paired fold difference.
#' K: one-SE rule, smallest K with mean within-cohort C >= best mean - SE(fold C at best K).
#' @return NULL; writes fits.csv, curves.csv, paired.csv, k_curve.csv and choices.csv.
#' @examples
#' # f_summary()
f_summary <- function() {
  rd <- function(files) lapply(files, function(f) readRDS(f)$metrics)
  fr <- lfp_bind(rd(list.files(F_PRIV, full.names = TRUE, pattern = "rds$")))
  fr <- fr[!startsWith(fr$part, "b_rerun_"), , drop = FALSE]
  ref <- lfp_bind(rd(file.path(PRIV, "real", sprintf("real_PL_f%d.rds", 0:5))))
  ref <- data.frame(part = "reference", input = "D4_Z", K = 7L, fold = ref$fold, n_genes = 2218L,
                    ref[setdiff(names(ref), c("arm", "fold", "n_train", "n_test"))])
  all <- lfp_bind(list(fr, ref))
  all$converged[is.na(all$converged)] <- FALSE
  keep <- c("part", "input", "K", "fold", "n_genes", "converged", "n_iter", "n_alive", "n_active",
            "max_abs_beta", "max_abs_cor_cohort", "max_abs_cor_mean_expr", "C_within", "C_pooled",
            "C_TCGA", "C_CPTAC", "cvpl_pooled", "fit_sec", "error")
  write.csv(all[intersect(keep, names(all))], file.path(F_OUT, "fits.csv"), row.names = FALSE)
  cv <- all[all$fold > 0, ]; full <- all[all$fold == 0, ]
  # Every registered (input, K) must have folds 1 to 5 exactly once with finite concordance,
  # and its full-data fit; otherwise a choice could be made from fewer folds. Fail loudly.
  need <- unique(rbind(f_design()[c("input", "K")], data.frame(input = "D4_Z", K = 7L)))
  for (i in seq_len(nrow(need))) {
    s <- cv[cv$input == need$input[i] & cv$K == need$K[i], ]
    if (!identical(sort(as.integer(s$fold)), 1:5) || any(!is.finite(s$C_within)) ||
        sum(full$input == need$input[i] & full$K == need$K[i]) != 1L)
      stop(sprintf("Incomplete fits for input %s, K = %d: need folds 0 to 5 once with finite C",
                   need$input[i], need$K[i]))
  }
  curve <- do.call(rbind, lapply(split(cv, list(cv$input, cv$K), drop = TRUE), function(s)
    data.frame(input = s$input[1], K = s$K[1], n_folds = sum(is.finite(s$C_within)),
      mean_C_within = mean(s$C_within), se_C_within = sd(s$C_within) / sqrt(nrow(s)),
      mean_C_pooled = mean(s$C_pooled), mean_cvpl = mean(s$cvpl_pooled),
      folds_converged = sum(s$converged), mean_alive_cv = mean(s$n_alive),
      mean_active_cv = mean(s$n_active))))
  curve <- merge(curve, data.frame(input = full$input, K = full$K, full_alive = full$n_alive,
                                   full_active = full$n_active, full_converged = full$converged), all.x = TRUE)
  write.csv(curve[order(curve$input, curve$K), ], file.path(F_OUT, "curves.csv"), row.names = FALSE)
  base <- cv[cv$input == "D4_Z" & cv$K == 7L, c("fold", "C_within", "C_pooled")]
  paired <- do.call(rbind, lapply(c("D2_Z", "D4_XSD", "D4_RANKZ"), function(a) {
    x <- merge(cv[cv$input == a & cv$K == 7L, c("fold", "C_within", "C_pooled")], base,
               by = "fold", suffixes = c("", "_ref"))
    d <- x$C_within - x$C_within_ref; dp <- x$C_pooled - x$C_pooled_ref
    data.frame(input = a, part = if (a == "D2_Z") "screen" else "scaling", n_folds = nrow(x),
      diff_within = mean(d), se_within = sd(d) / sqrt(nrow(x)), diff_pooled = mean(dp),
      se_pooled = sd(dp) / sqrt(nrow(x)), replaces_current = mean(d) > sd(d) / sqrt(nrow(x)))
  }))
  write.csv(paired, file.path(F_OUT, "paired.csv"), row.names = FALSE)
  kc <- curve[curve$input == "D4_Z", ]; kc <- kc[order(kc$K), ]
  best <- which.max(kc$mean_C_within)
  thr <- kc$mean_C_within[best] - kc$se_C_within[best]
  k1se <- min(kc$K[kc$mean_C_within >= thr])
  # Paired differences of each K against K = 7 (same folds)
  kp <- do.call(rbind, lapply(kc$K, function(k) {
    x <- merge(cv[cv$input == "D4_Z" & cv$K == k, c("fold", "C_within")], base[c("fold", "C_within")],
               by = "fold", suffixes = c("", "_7"))
    data.frame(K = k, diff_vs_K7 = mean(x$C_within - x$C_within_7),
               se_diff_vs_K7 = sd(x$C_within - x$C_within_7) / sqrt(nrow(x)))
  }))
  kc <- merge(kc, kp); kc$threshold_1se <- thr; kc$selected <- kc$K == k1se; kc$best <- kc$K == kc$K[best]
  write.csv(kc, file.path(F_OUT, "k_curve.csv"), row.names = FALSE)
  choices <- data.frame(choice = c("gene screen", "input scaling", "rank K"),
    current = c("D4", "per-cohort z-score", "7"),
    selected = c(if (paired$replaces_current[paired$input == "D2_Z"]) "D2" else "D4",
                 { s <- paired[paired$part == "scaling" & paired$replaces_current, ]
                   if (nrow(s)) s$input[which.max(s$diff_within)] else "per-cohort z-score" },
                 as.character(k1se)),
    rule = c("alternative replaces current only if better by > 1 SE (paired)",
             "alternative replaces current only if better by > 1 SE (paired)",
             sprintf("one-SE: best K = %d (mean %.4f, SE %.4f), threshold %.4f",
                     kc$K[kc$best], max(kc$mean_C_within), kc$se_C_within[kc$best], thr)))
  write.csv(choices, file.path(F_OUT, "choices.csv"), row.names = FALSE)
  # Task A rerun at the selected K: point-exponential (X/sd) vs point-Laplace (z-score)
  ar <- cv[cv$part == "a_rerun", ]
  if (nrow(ar)) {
    k <- ar$K[1]
    x <- merge(ar[c("fold", "C_within", "converged", "n_active", "max_abs_cor_cohort")],
               cv[cv$input == "D4_Z" & cv$K == k, c("fold", "C_within", "converged", "n_active")],
               by = "fold", suffixes = c("_PE", "_PL"))
    d <- x$C_within_PE - x$C_within_PL
    write.csv(data.frame(K = k, mean_C_within_PE = mean(x$C_within_PE),
      mean_C_within_PL = mean(x$C_within_PL), diff = mean(d), se = sd(d) / sqrt(nrow(x)),
      folds_converged_PE = sum(x$converged_PE), folds_converged_PL = sum(x$converged_PL),
      mean_active_PE = mean(x$n_active_PE), mean_active_PL = mean(x$n_active_PL),
      max_abs_cor_cohort_PE = max(x$max_abs_cor_cohort), criterion4_pass = mean(d) >= -sd(d) / sqrt(nrow(x)) &&
      all(x$converged_PE)), file.path(F_OUT, "a_rerun_paired.csv"), row.names = FALSE)
  }
  print(curve[order(curve$input, curve$K), ]); print(paired); print(kc); print(choices)
  invisible(NULL)
}

#' Summarize the real-data beta-prior rerun against saved rank-sweep Normal fits
#'
#' Pairs folds explicitly. Rule (c) passes if mean(C_arm - C_Normal) >= -SE of
#' that paired difference. Simulation rules (a) and (b) are not evaluated here.
#' Missing, failed or nonfinite fold results stop the summary rather than dropping folds.
#' @param K Rerun rank.
#' @return Data frame, also written to b_rerun_paired.csv. PIPs are full-fit values.
#' @examples
#' # f_b_summary(5)
f_b_summary <- function(K) {
  parts <- c("rank", "b_rerun_PLAP", "b_rerun_PN", "b_rerun_NSH")
  runs <- lapply(parts, function(part) lapply(0:5, function(fold) {
    path <- file.path(F_PRIV, sprintf("%s_D4_Z_K%02d_f%d.rds", part, K, fold))
    x <- readRDS(path)
    if (!is.na(x$metrics$error) || is.null(x$state)) stop("Failed fit: ", path)
    stopifnot(x$metrics$fold == fold, x$metrics$K == K)
    if (fold > 0L && !all(is.finite(unlist(x$metrics[c("C_within", "C_pooled")]))))
      stop("Nonfinite concordance: ", path)
    x
  }))
  ref <- do.call(rbind, lapply(runs[[1]][-1], function(x) x$metrics))
  out <- do.call(rbind, lapply(seq_along(parts), function(i) {
    cv <- do.call(rbind, lapply(runs[[i]][-1], function(x) x$metrics))
    stopifnot(identical(cv$fold, ref$fold))
    d <- cv$C_within - ref$C_within; dp <- cv$C_pooled - ref$C_pooled
    se <- sd(d) / sqrt(5)
    pip <- runs[[i]][[1]]$pip
    if (parts[i] == "b_rerun_PN" && (length(pip) != K || any(!is.finite(pip))))
      stop("Missing full-fit point-normal inclusion probabilities")
    row <- data.frame(arm = parts[i], K = K, n_folds = nrow(cv),
      mean_C_within = mean(cv$C_within), mean_C_pooled = mean(cv$C_pooled),
      diff_within = mean(d), se_within = se, diff_pooled = mean(dp),
      se_pooled = sd(dp) / sqrt(5), folds_converged = sum(cv$converged),
      mean_active_cv = mean(cv$n_active), folds_all_beta_zero = sum(vapply(
        runs[[i]][-1], function(x) all(x$state$EBeta == 0), TRUE)),
      full_converged = runs[[i]][[1]]$metrics$converged,
      full_active = runs[[i]][[1]]$metrics$n_active,
      fit_warnings = sum(vapply(runs[[i]], function(x)
        !is.na(x$metrics$warnings) && nzchar(x$metrics$warnings), TRUE)),
      criterion_c_pass = mean(d) >= -se)
    for (k in seq_len(K)) row[[paste0("full_pip_", k)]] <- if (is.null(pip)) NA_real_ else pip[k]
    row
  }))
  write.csv(out, file.path(F_OUT, "b_rerun_paired.csv"), row.names = FALSE)
  print(out)
  invisible(out)
}

#' Summarize the repeat splits with the seed-2026 fits under the registered rules
#'
#' Screen: mean paired D2 - D4 over the five splits, SE = SD of split-level means / sqrt(5).
#' Rank: (i) one-SE choice within each split; (ii) one-SE rule on the split-averaged curve,
#' SE = mean over splits of the fold SE at the best K. Stops if any split lacks a fold.
#' @return NULL; writes seeds_curves.csv, seeds_k_choice.csv, seeds_k_average.csv and seeds_screen.csv.
#' @examples
#' # f_summary_seeds()
f_summary_seeds <- function() {
  files <- list.files(file.path(F_PRIV, "seeds"), pattern = "rds$")
  sd_ <- lfp_bind(lapply(files, function(f) { m <- readRDS(file.path(F_PRIV, "seeds", f))$metrics
    m$seed <- as.integer(sub(".*_s([0-9]+)\\.rds$", "\\1", f)); m }))
  base <- read.csv(file.path(F_OUT, "fits.csv"))
  base <- base[base$fold > 0 & ((base$input == "D4_Z") | (base$input == "D2_Z" & base$K == 7)), ]
  base$seed <- 2026L
  cols <- c("seed", "input", "K", "fold", "C_within", "converged", "n_active")
  all <- rbind(base[cols], sd_[cols])
  for (sdv in unique(all$seed)) for (k in c(2:12)) for (inp in c("D4_Z", if (k == 7) "D2_Z")) {
    f <- all$fold[all$seed == sdv & all$K == k & all$input == inp]
    if (!identical(sort(as.integer(f)), 1:5) ||
        any(!is.finite(all$C_within[all$seed == sdv & all$K == k & all$input == inp])))
      stop(sprintf("Incomplete repeat split: seed %d, %s, K = %d", sdv, inp, k))
  }
  cur <- do.call(rbind, lapply(split(all, list(all$seed, all$input, all$K), drop = TRUE), function(s)
    data.frame(seed = s$seed[1], input = s$input[1], K = s$K[1], mean_C = mean(s$C_within),
               se_C = sd(s$C_within) / sqrt(nrow(s)), folds_converged = sum(s$converged),
               mean_active = mean(s$n_active))))
  write.csv(cur[order(cur$input, cur$seed, cur$K), ], file.path(F_OUT, "seeds_curves.csv"), row.names = FALSE)
  k4 <- cur[cur$input == "D4_Z", ]
  choice <- do.call(rbind, lapply(split(k4, k4$seed), function(s) { s <- s[order(s$K), ]
    b <- which.max(s$mean_C); thr <- s$mean_C[b] - s$se_C[b]
    data.frame(seed = s$seed[1], best_K = s$K[b], threshold = thr, one_se_K = min(s$K[s$mean_C >= thr])) }))
  write.csv(choice, file.path(F_OUT, "seeds_k_choice.csv"), row.names = FALSE)
  avg <- do.call(rbind, lapply(split(k4, k4$K), function(s) data.frame(K = s$K[1],
    mean_C = mean(s$mean_C), mean_fold_se = mean(s$se_C), sd_split_means = sd(s$mean_C),
    folds_converged = sum(s$folds_converged))))
  avg <- avg[order(avg$K), ]; b <- which.max(avg$mean_C); thr <- avg$mean_C[b] - avg$mean_fold_se[b]
  avg$selected <- avg$K == min(avg$K[avg$mean_C >= thr]); avg$threshold <- thr
  scr <- merge(cur[cur$input == "D2_Z", c("seed", "mean_C")], k4[k4$K == 7, c("seed", "mean_C")],
               by = "seed", suffixes = c("_D2", "_D4"))
  dd <- scr$mean_C_D2 - scr$mean_C_D4
  out <- list(avg = avg, screen = data.frame(n_splits = nrow(scr), mean_diff_D2_minus_D4 = mean(dd),
    se = sd(dd) / sqrt(nrow(scr)), D2_better_in_splits = sum(dd > 0), D4_stays = !(mean(dd) > sd(dd) / sqrt(nrow(scr)))))
  write.csv(avg, file.path(F_OUT, "seeds_k_average.csv"), row.names = FALSE)
  write.csv(out$screen, file.path(F_OUT, "seeds_screen.csv"), row.names = FALSE)
  print(choice); print(avg); print(out$screen)
  invisible(NULL)
}

# EBMF rank under the same CV (registered 2026-12-04) ----
# Registration: docs/plans/2026-12-04-ebmf-rank-cv-plan.md. Training data only.
E_OUT  <- "results/benchmark_sim/outputs/ebmf_rank_cv_2026-12-04"
E_PRIV <- "data/ebmf_rank_cv_2026-12-04"
E_SEEDS <- 2026:2030

#' Fit unsupervised EBMF on one training fold and score the held-out fold
#'
#' arm "A_repo": fit_ssbmf_yfb(w_S = 0) with the SSBMF grid settings. arm "B_flashier":
#' flashier::flash(var_type = 2, greedy_Kmax = K, backfit = TRUE). Both give a loading
#' matrix F (p x r) and training scores S = Y_tr F. Held-out risk is Y_te F b, where b comes
#' from an unpenalized training-fold coxph on S (pooled, no strata, as the SSBMF grid).
#' For arm A the fit's own beta is also recorded, to document whether it is updated at w_S = 0.
#' Undefined Cox coefficients are set to 0 and counted (n_na_coef); the fit is not dropped.
#' @param task Row with arm, K, fold, seed. @param z Prepared inputs. @param cfg Config.
#' @return Status string; writes one checkpoint (metrics only plus the held-out risk).
#' @examples
#' # e_task(data.frame(arm = "B_flashier", K = 3L, fold = 1L, seed = 2026L), z, cfg)
e_task <- function(task, z, cfg) {
  key <- sprintf("%s_K%02d_f%d_s%d", task$arm, task$K, task$fold, task$seed)
  path <- file.path(E_PRIV, paste0(key, ".rds"))
  if (file.exists(path)) return(paste(key, "done earlier"))
  Y <- z$Y$D4_Z; fold <- f_folds(task$seed, z$cohort, z$status)
  te <- which(fold == task$fold); tr <- which(fold != task$fold)
  set.seed(42L)
  run <- lfp_try({
    if (task$arm == "A_repo") {
      f <- f_fit(Y[tr, , drop = FALSE], z$time[tr], z$status[tr], task$K, FALSE, cfg, w_S = 0)
      list(F = f$EF, conv = isTRUE(f$history$converged), n_iter = f$history$n_iter,
           beta_max = max(abs(f$EBeta)))
    } else {
      f <- flashier::flash(Y[tr, , drop = FALSE], var_type = 2, greedy_Kmax = task$K,
                           backfit = TRUE, verbose = 0)
      list(F = if (f$n_factors > 0) flashier::ldf(f, type = "2")$F else matrix(0, ncol(Y), 0),
           conv = isTRUE(all(f$converged)), n_iter = NA_integer_, beta_max = NA_real_)
    }
  })
  row <- data.frame(arm = task$arm, K = task$K, fold = task$fold, seed = task$seed,
                    fit_sec = run$seconds, warnings = run$warnings, error = NA_character_,
                    rank_achieved = NA_integer_, converged = FALSE, n_iter = NA_integer_,
                    beta_max_fit = NA_real_, n_na_coef = NA_integer_, C_within = NA_real_,
                    C_pooled = NA_real_)
  if (inherits(run$value, "error") || ncol(run$value$F) == 0) {
    row$error <- if (inherits(run$value, "error")) conditionMessage(run$value) else "no factors returned"
    saveRDS(list(metrics = row), path); return(paste(key, "ERROR", row$error))
  }
  F <- run$value$F; S <- Y[tr, , drop = FALSE] %*% F
  cox <- survival::coxph(survival::Surv(z$time[tr], z$status[tr]) ~ S)
  b <- coef(cox); nb <- sum(!is.finite(b)); b[!is.finite(b)] <- 0
  risk <- drop(Y[te, , drop = FALSE] %*% F %*% b)
  row[c("rank_achieved", "converged", "n_iter", "beta_max_fit", "n_na_coef")] <-
    list(ncol(F), run$value$conv, run$value$n_iter, run$value$beta_max, nb)
  cc <- lfp_concordance(risk, z$time[te], z$status[te], z$cohort[te])
  row$C_within <- cc$C_within; row$C_pooled <- cc$C_pooled
  saveRDS(list(metrics = row, te = te, risk = risk), path)
  sprintf("%s ok %.0fs rank %d", key, run$seconds, ncol(F))
}

#' Run EBMF rank tasks on a PSOCK cluster (failures stay as status lines)
#' @param design Data frame of arm, K, fold, seed. @param cores Worker count.
#' @return Character status vector.
#' @examples
#' # e_run(e_design(2026L), 8)
e_run <- function(design, cores) {
  dir.create(E_PRIV, recursive = TRUE, showWarnings = FALSE)
  cl <- parallel::makePSOCKcluster(cores, outfile = file.path(E_PRIV, "workers.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("E_PRIV", "F_IN", "f_fit", "f_folds", "e_task"))
  parallel::clusterEvalQ(cl, { Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1,
    VECLIB_MAXIMUM_THREADS = 1); source("results/benchmark_sim/run_lf_prior_comparison.R")
    lfp_load(); suppressPackageStartupMessages(library(flashier))
    cfg <- yaml::read_yaml("config/globals.yml"); z <- readRDS(F_IN); NULL })
  unlist(parallel::parLapplyLB(cl, split(design, seq_len(nrow(design))), function(t)
    tryCatch(e_task(t, z, cfg), error = function(e) paste("TASK ERROR", conditionMessage(e))),
    chunk.size = 1L))
}

#' Task list for the EBMF rank study, larger K first
#' @param seeds Fold seeds. @param K Rank grid. @param arms Arms.
#' @return Data frame of tasks.
#' @examples
#' e_design(2026L)
e_design <- function(seeds = E_SEEDS, K = K_GRID, arms = c("A_repo", "B_flashier")) {
  d <- expand.grid(arm = arms, K = K, fold = 1:5, seed = seeds, stringsAsFactors = FALSE)
  d[order(-d$K, d$seed), ]
}

#' Summarize the EBMF rank study next to SSBMF's selected ranks
#'
#' One-SE rule per arm and partition, and on the partition-averaged curve. SSBMF rows come
#' from the saved fits (fits.csv for seed 2026, seeds_curves.csv for 2027-2030) and the
#' seed-2026 SSBMF choice must be K = 5. Stops if any registered fit lacks a finite C.
#' Errors, non-convergence and short ranks are counted, never dropped.
#' @return NULL; writes e_fits.csv, e_curves.csv, e_choices.csv, e_average.csv, e_ssbmf_curve.csv.
#' @examples
#' # e_summary()
e_summary <- function() {
  if (file.exists(file.path(E_OUT, "e_fits.csv"))) stop("Summary outputs exist; refusing to overwrite: ", E_OUT)
  dir.create(E_OUT, recursive = TRUE, showWarnings = FALSE)
  fits <- lfp_bind(lapply(list.files(E_PRIV, full.names = TRUE, pattern = "rds$"),
                          function(f) readRDS(f)$metrics))
  d <- e_design(); key <- function(x) paste(x$arm, x$K, x$fold, x$seed)
  if (!setequal(key(fits), key(d)) || anyDuplicated(key(fits)) || any(!is.finite(fits$C_within)))
    stop("Incomplete EBMF fits: need every arm x K x fold x seed once with finite C_within")
  write.csv(fits[order(fits$arm, fits$seed, fits$K, fits$fold), ], file.path(E_OUT, "e_fits.csv"), row.names = FALSE)
  cur <- do.call(rbind, lapply(split(fits, list(fits$arm, fits$seed, fits$K), drop = TRUE), function(s)
    data.frame(arm = s$arm[1], seed = s$seed[1], K = s$K[1], mean_C = mean(s$C_within),
      se_C = sd(s$C_within) / sqrt(nrow(s)), folds_converged = sum(s$converged),
      mean_rank_achieved = mean(s$rank_achieved), folds_short_rank = sum(s$rank_achieved < s$K),
      folds_na_coef = sum(s$n_na_coef > 0), max_beta_fit = suppressWarnings(max(s$beta_max_fit)))))
  # SSBMF reference curves (same folds and metric), D4_Z, K = 2..12
  b <- read.csv(file.path(F_OUT, "fits.csv")); b <- b[b$fold > 0 & b$input == "D4_Z" & b$K %in% K_GRID, ]   # includes the task A reference fits at K = 7
  sb <- do.call(rbind, lapply(split(b, b$K), function(s) data.frame(arm = "SSBMF_YFB", seed = 2026L,
    K = s$K[1], mean_C = mean(s$C_within), se_C = sd(s$C_within) / sqrt(nrow(s)),
    folds_converged = sum(s$converged), mean_rank_achieved = s$K[1], folds_short_rank = 0L,
    folds_na_coef = 0L, max_beta_fit = NA_real_)))
  sd2 <- read.csv(file.path(F_OUT, "seeds_curves.csv")); sd2 <- sd2[sd2$input == "D4_Z", ]
  sb2 <- data.frame(arm = "SSBMF_YFB", seed = sd2$seed, K = sd2$K, mean_C = sd2$mean_C, se_C = sd2$se_C,
    folds_converged = sd2$folds_converged, mean_rank_achieved = sd2$K, folds_short_rank = 0L,
    folds_na_coef = 0L, max_beta_fit = NA_real_)
  sb2 <- sb2[sb2$seed != 2026L, ]
  cur <- rbind(cur, sb, sb2)
  write.csv(cur[order(cur$arm, cur$seed, cur$K), ], file.path(E_OUT, "e_curves.csv"), row.names = FALSE)
  one_se <- function(s) { s <- s[order(s$K), ]; i <- which.max(s$mean_C); thr <- s$mean_C[i] - s$se_C[i]
    data.frame(arm = s$arm[1], seed = s$seed[1], best_K = s$K[i], best_C = s$mean_C[i],
               threshold = thr, one_se_K = min(s$K[s$mean_C >= thr])) }
  ch <- do.call(rbind, lapply(split(cur, list(cur$arm, cur$seed), drop = TRUE), one_se))
  stopifnot(ch$one_se_K[ch$arm == "SSBMF_YFB" & ch$seed == 2026] == 5L)   # reproduces the registered K = 5
  write.csv(ch[order(ch$arm, ch$seed), ], file.path(E_OUT, "e_choices.csv"), row.names = FALSE)
  avg <- do.call(rbind, lapply(split(cur, list(cur$arm, cur$K), drop = TRUE), function(s) data.frame(
    arm = s$arm[1], K = s$K[1], mean_C = mean(s$mean_C), mean_fold_se = mean(s$se_C),
    sd_split_means = sd(s$mean_C), folds_converged = sum(s$folds_converged), n_splits = nrow(s))))
  avg <- do.call(rbind, lapply(split(avg, avg$arm), function(s) { s <- s[order(s$K), ]
    i <- which.max(s$mean_C); thr <- s$mean_C[i] - s$mean_fold_se[i]
    s$threshold <- thr; s$selected <- s$K == min(s$K[s$mean_C >= thr]); s }))
  write.csv(avg, file.path(E_OUT, "e_average.csv"), row.names = FALSE)
  print(ch[order(ch$arm, ch$seed), ]); print(avg[avg$selected, ])
  invisible(NULL)
}

#' Flashier's own greedy rank on all training patients
#'
#' One flash() fit on all 273 patients, greedy_Kmax = 50, backfit = FALSE, to report where
#' greedy factor addition stops. Reaching 50 means "at least 50".
#' @return NULL; writes e_greedy.csv.
#' @examples
#' # e_greedy()
e_greedy <- function() {
  z <- readRDS(F_IN); dir.create(E_OUT, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(E_OUT, "e_greedy.csv"); if (file.exists(out)) stop("Refusing to overwrite ", out)
  set.seed(42L)
  r <- lfp_try(flashier::flash(z$Y$D4_Z, var_type = 2, greedy_Kmax = 50L, backfit = FALSE, verbose = 0))
  if (inherits(r$value, "error")) stop("Greedy fit failed: ", conditionMessage(r$value))
  n <- r$value$n_factors
  write.csv(data.frame(n_patients = nrow(z$Y$D4_Z), greedy_Kmax = 50L, backfit = FALSE, n_factors = n,
    reached_ceiling = n >= 50L, flashier_converged = isTRUE(all(r$value$converged)),
    seconds = r$seconds, warnings = r$warnings), out, row.names = FALSE)
  print(read.csv(out)); invisible(NULL)
}

# Main ----
if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE); mode <- args[1]
  cores <- if (length(args) > 1) as.integer(args[2]) else 5L
  if (mode == "prepare") { f_prepare(); quit(save = "no") }
  if (mode %in% c("smoke", "grid")) {
    dir.create(F_OUT, recursive = TRUE, showWarnings = FALSE)
    writeLines(c(system("git rev-parse HEAD", intern = TRUE), format(Sys.time()), mode),
               file.path(F_OUT, sprintf("provenance_%s.txt", mode)))
    st <- f_run(f_design(mode == "smoke"), cores)
    writeLines(st, file.path(F_OUT, sprintf("task_status_%s.txt", mode))); print(st)
  }
  if (mode == "arerun") {
    # Task A's real-data CV at the newly selected K (registered: rerun once if K changes).
    # PE (X/sd, point-exponential, centered projection) at K; PL at K is the rank-sweep fit.
    k <- as.integer(args[3])
    st <- f_run(data.frame(part = "a_rerun", input = "D4_XSD", K = k, fold = 0:5,
                           stringsAsFactors = FALSE), cores)
    writeLines(st, file.path(F_OUT, sprintf("task_status_arerun_K%d.txt", k))); print(st)
  }
  if (mode == "brerun") {
    k <- if (length(args) > 2) as.integer(args[3]) else
      yaml::read_yaml("config/globals.yml")$benchmark$k_working_yfb
    stopifnot(length(k) == 1L, is.finite(k), k > 0L, cores >= 1L, cores <= 3L)
    st <- f_run(expand.grid(part = c("b_rerun_PLAP", "b_rerun_PN", "b_rerun_NSH"),
      input = "D4_Z", K = k, fold = 0:5, stringsAsFactors = FALSE), cores)
    writeLines(st, file.path(F_OUT, sprintf("task_status_brerun_K%d.txt", k))); print(st)
    if (any(grepl("ERROR", st, fixed = TRUE))) stop("Task B rerun contains failed fits")
    f_b_summary(k)
  }
  if (mode == "seeds") {
    # Registered repeat splits (attempts log, "F repeat splits"): D2 and D4 at K = 7 and D4 at
    # K = 2..12, folds 1..5, seeds 2027-2030.
    z0 <- readRDS(F_IN)
    stopifnot(identical(f_folds(2026L, z0$cohort, z0$status), as.integer(z0$fold)))
    dir.create(file.path(F_PRIV, "seeds"), recursive = TRUE, showWarnings = FALSE)
    d <- rbind(expand.grid(part = "seeds", input = "D2_Z", K = 7L, fold = 1:5, seed = 2027:2030,
                           stringsAsFactors = FALSE),
               expand.grid(part = "seeds", input = "D4_Z", K = K_GRID, fold = 1:5, seed = 2027:2030,
                           stringsAsFactors = FALSE))
    st <- f_run(d[order(-d$K), ], cores)
    writeLines(st, file.path(F_OUT, "task_status_seeds.txt")); print(table(grepl(" ok | done earlier", st)))
  }
  if (mode %in% c("ebmf_smoke", "ebmf_run")) {
    # Registered 2026-12-04. ebmf_run <cores> [seed ...]: fits for the given seeds (default all five).
    sds <- if (length(args) > 2) as.integer(args[3:length(args)]) else E_SEEDS
    z0 <- readRDS(F_IN); stopifnot(identical(f_folds(2026L, z0$cohort, z0$status), as.integer(z0$fold)))
    d <- if (mode == "ebmf_smoke") e_design(2026L, 3L)[c(1, 2), ] else e_design(sds)
    if (mode == "ebmf_smoke") d$fold <- 1L
    st <- e_run(d, cores); print(st)
    if (mode == "ebmf_run") writeLines(st, file.path(E_PRIV, sprintf("task_status_%s.txt", paste(sds, collapse = "_"))))
  }
  if (mode == "ebmf_summary") { lfp_load(); e_summary() }
  if (mode == "ebmf_greedy") { lfp_load(); e_greedy() }
  if (mode == "seeds_summary") { lfp_load(); f_summary_seeds() }
  if (mode == "summary") { lfp_load(); f_summary() }
}
