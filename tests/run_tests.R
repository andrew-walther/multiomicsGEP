# =============================================================================
# tests/run_tests.R
# Master test runner for multiomicsGEP
#
# Usage (from project root):
#   Rscript tests/run_tests.R
#
# Add new test files to the `test_files` vector below.
# =============================================================================

cat("============================================================\n")
cat(" multiomicsGEP Test Suite\n")
cat("============================================================\n\n")

# Source shared test infrastructure
source("tests/test_helpers.R")

# Source modules under test
source("code/update_beta.R")
source("code/update_beta_cohort.R")  # update_beta_cohort_k/_all, compute_pooled_beta -- beta_cohort_id
source("code/update_L.R")
source("code/update_F.R")
source("code/update_tau.R")
source("code/compute_elbo.R")   # compute_ebnm_kl, compute_survival_elbo, compute_normal_kl
source("code/update_F_cohort.R")
source("code/train_test_split.R")
source("code/predict_ssbmf_lb.R")
# fit_ssbmf_lb.R resets DATA_MODE <- "real" and has a runner block at the bottom
# that errors when real_Y is NULL.  Wrap in tryCatch: the function definition
# (lines 1-395) completes before the runner block fires, so the error is
# harmless — fit_ssbmf_lb() is available after this call.
suppressMessages(tryCatch(
  source("code/fit_ssbmf_lb.R"),
  error = function(e) invisible(NULL)
))
# fit_ssbmf_yfb.R has the same runner-block pattern as fit_ssbmf_lb.R
suppressMessages(tryCatch(
  source("code/fit_ssbmf_yfb.R"),
  error = function(e) invisible(NULL)
))
source("code/compute_bic.R")    # compute_joint_ll_bic -- needs calc_cox_taylor_yf, sourced after fit_ssbmf_yfb.R
source("code/compute_cv_loglik.R")  # cv_survival_loglik, bicv_genomics_loglik -- needs fit_ssbmf_yfb.R's helpers, sourced above
source("code/predict_ssbmf_yfb.R")
source("code/select_alpha_cv.R")
source("code/preprocess_desurv.R")
source("results/multi_cohort_sim/fit_pca_cox.R")
source("code/pathway_enrichment.R")
source("code/concordance_ci.R")
source("code/multimodal_yfb_helpers.R")
source("code/preprocess_multimodal_yfb.R")
source("code/multimodal_yfb_updates.R")
source("code/fit_multimodal_yfb.R")
source("code/predict_multimodal_yfb.R")
source("code/simulate_multimodal_yfb.R")
source("code/load_multiomics_data.R")

# List all test files to run
test_files <- c(
  "tests/test_update_beta.R",
  "tests/test_empty_program_kl.R",
  "tests/test_share_targeted_ws.R",
  "tests/test_share_targeted_diagnostics.R",
  "tests/test_share_targeted_runner.R",
  "tests/test_share_targeted_structure.R",
  "tests/test_bounded_risk_trace.R",
  "tests/test_bounded_risk_controls.R",
  "tests/test_bounded_risk_screen.R",
  "tests/test_risk_variance_audit.R",
  "tests/test_fit_yfb_supervised.R",
  "tests/test_yfb_decision_calibration.R",
  "tests/test_yfb_stable_exponential.R",
  "tests/test_yfb_canonicalization.R",
  "tests/test_yfb_variance_storage.R",
  "tests/test_yfb_simulation_units.R",
  "tests/test_yfb_diagnostic_controls.R",
  "tests/test_yfb_joint_beta.R",
  "tests/test_survival_gate_permutation_review.R",
  "tests/test_survival_gate_pdac_diagnostics.R",
  "tests/test_survival_block_weight.R",
  "tests/test_yfb_expression_weight.R",
  "tests/test_yfb_fixed_tau.R",
  "tests/test_yfb_survival_rank.R",
  "tests/test_projection_centering.R",
  "tests/test_feature_groups_yfb.R",
  "tests/test_modality_weights_yfb.R",
  "tests/test_modality_exclusive_generator.R",
  "tests/test_modality_weight_simulation.R",
  "tests/test_modality_weight_path.R",
  "tests/test_modality_weight_path_real.R",
  "tests/test_modality_weight_external.R",
  "tests/test_feature_group_simulation.R",
  "tests/test_feature_group_informative.R",
  "tests/test_multimodal_tcga_comparison.R",
  "tests/test_update_beta_cohort.R",
  "tests/test_update_L.R",
  "tests/test_update_F.R",
  "tests/test_update_tau.R",
  "tests/test_predict.R",
  "tests/test_cohort_folds.R",
  "tests/test_results_pilot.R",
  "tests/test_elbo.R",
  "tests/test_select_alpha_cv.R",
  "tests/test_preprocess_desurv.R",
  "tests/test_multistart.R",
  "tests/test_lb_orientation.R",
  "tests/test_lb_foldin.R",
  "tests/test_lb_yfb_study.R",
  "tests/test_lb_yfb_study_runner.R",
  "tests/test_yfb_multistart.R",
  "tests/test_warmstart_from_fit.R",
  "tests/test_deflation_init.R",
  "tests/test_select_K_cv.R",
  "tests/test_select_k_alpha_bo.R",
  "tests/test_update_F_cohort.R",
  "tests/test_fit_ssbmf_lb_cohort.R",
  "tests/test_fit_yf_cohort.R",
  "tests/test_fit_yf_frozen_f.R",
  "tests/test_fit_yf_supervision.R",
  "tests/test_yf_posterior_start.R",
  "tests/test_supervision_comparators.R",
  "tests/test_comparator_small_rank.R",
  "tests/test_supervised_robustness.R",
  "tests/test_k_selection_panel.R",
  "tests/test_single_pruning_trace.R",
  "tests/test_normalization.R",
  "tests/test_fit_pca_cox.R",
  "tests/test_pathway_enrichment.R",
  "tests/test_stratified_cox.R",
  "tests/test_concordance_ci.R",
  "tests/test_compute_bic.R",
  "tests/test_compute_cv_loglik.R",
  "tests/test_multimodal_yfb_helpers.R",
  "tests/test_multimodal_yfb_preprocess_predict.R",
  "tests/test_multimodal_yfb_updates.R",
  "tests/test_multimodal_yfb_fit.R",
  "tests/test_simulate_multimodal_yfb.R",
  "tests/test_load_multiomics_data.R",
  "tests/test_multimodal_yfb_priors.R",
  "tests/test_multimodal_yfb_pruning.R",
  "tests/test_multimodal_yfb_supervision.R",
  "tests/test_multimodal_yfb_trace.R",
  "tests/test_collapse_diagnosis.R",
  "tests/test_fixed_prior_panel.R",
  "tests/test_framework_fold_trace.R",
  "tests/test_profiled_curvature.R",
  "tests/test_profiled_protocol.R",
  "tests/test_prior_consistency.R",
  "tests/test_working_cycle_audit.R",
  "tests/test_working_cycle_paths.R",
  "tests/test_loading_prior_fixed_q.R",
  "tests/test_fixed_q_loading_case.R",
  "tests/test_cpg_variability.R",
  "tests/test_feature_sensitivity.R",
  "tests/test_cpg_feature_manifest.R",
  "tests/test_multimodal_feature_metrics.R",
  "tests/test_multimodal_program_agreement.R",
  "tests/test_multimodal_moment_audit.R",
  "tests/test_loading_balance_audit.R",
  "tests/test_cox_logspace.R",
  "tests/test_multimodal_comparator_rank.R",
  "tests/test_desurv_author_adapter.R",
  "tests/test_desurv_h2h.R"
)

# Run each test file
total_passed <- 0L
total_failed <- 0L
all_errors <- character(0)

for (tf in test_files) {
  cat(sprintf("--- Running: %s ---\n", tf))
  reset_counts()
  source(tf, local = FALSE)
  file_results <- report_results(tf)
  total_passed <- total_passed + file_results$passed
  total_failed <- total_failed + file_results$failed
  all_errors   <- c(all_errors, file_results$errors)
}

# Final summary across all files
cat("============================================================\n")
cat(sprintf(" FINAL: %d passed, %d failed\n",
            total_passed, total_failed))
if (total_failed > 0) {
  cat("\nFailed tests:\n")
  for (e in all_errors) cat(" *", e, "\n")
  quit(status = 1)
} else {
  cat(" All tests PASSED.\n")
}
cat("============================================================\n")
