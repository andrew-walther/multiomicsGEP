# ============================================================
# Script: make_omega_exhibits.R
# Purpose: Draw prelim training exhibits from saved aggregate results.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: ggplot2, patchwork, ragg, scales, Git
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
base <- "results/benchmark_sim/outputs"
out <- file.path(base, "omega_exhibits_2026-12-07")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
weight <- file.path(base, "omega_weight_screen_2026-12-06")
restricted <- file.path(base, "omega_topr_screen_2026-12-07")
working <- file.path(base, "k5_working_2026-11-12")
notice <- "Preliminary: training cohorts only, simulation gate pending"
design_note <- "Survival restricted to the leading expression directions"
navy <- "#13294B"
blue <- "#0072B2"
gold <- "#9D5500"
purple <- "#74498E"
theme_set(theme_minimal(base_size = 19) +
  theme(text = element_text(colour = navy), panel.grid.minor = element_blank(),
        legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 12)))

#' Save a wide exhibit at slide resolution.
#' @param stem PNG name before the omega suffix.
#' @param plot ggplot or patchwork object.
#' @param height Height in pixels.
#' @return PNG path, invisibly.
#' @examples
#' \dontrun{save_slide("rashid_omega_rank", rank_plot, 870)}
save_slide <- function(stem, plot, height = 875) {
  ggsave(file.path(out, paste0(stem, "_omega.png")), plot,
         width = 1920, height = height, units = "px", dpi = 150,
         device = ragg::agg_png, bg = "white")
}

# Training cross-validation ----
folds <- read.csv(file.path(restricted, "b3_folds.csv"))
cv <- read.csv(file.path(restricted, "b3_summary.csv"))
fixed_cv <- subset(cv, survival_rank == 50 & omega == 0.15)
fixed_folds <- subset(folds, survival_rank == 50 & omega == 0.15)
stopifnot(nrow(fixed_cv) == 5L, setequal(fixed_cv$K, 3:7),
          nrow(fixed_folds) == 25L, all(fixed_cv$n_C == 5),
          !anyDuplicated(fixed_folds[c("K", "fold")]))
reference_cv <- data.frame(K = fixed_cv$K,
  mean_C = as.numeric(tapply(fixed_folds$ref_C, fixed_folds$K, mean)[as.character(fixed_cv$K)]),
  se_C = as.numeric(tapply(fixed_folds$ref_C, fixed_folds$K, sd)[as.character(fixed_cv$K)]) / sqrt(5))
stopifnot(isTRUE(all.equal(reference_cv$mean_C, fixed_cv$mean_reference_C)),
          isTRUE(all.equal(as.numeric(tapply(fixed_folds$C, fixed_folds$K, mean)[as.character(fixed_cv$K)]),
                           fixed_cv$mean_C)),
          isTRUE(all.equal(as.numeric(tapply(fixed_folds$C, fixed_folds$K, sd)[as.character(fixed_cv$K)]) /
                             sqrt(5), fixed_cv$se_C)))

unit_label <- "SSBMF (w = 1)"
omega_label <- "SSBMF (ω = 0.15, 50 directions)"
fit_colours <- setNames(c(gold, blue, gold), c(unit_label, omega_label, "Two-step EBMF"))
rank_data <- rbind(transform(fixed_cv[c("K", "mean_C", "se_C")], fit = omega_label),
                   transform(reference_cv, fit = "Two-step EBMF"))
rank_plot <- ggplot(rank_data, aes(K, mean_C, colour = fit, shape = fit)) +
  geom_errorbar(aes(ymin = mean_C - se_C, ymax = mean_C + se_C), width = 0.13,
                position = position_dodge(width = 0.18), linewidth = 0.75) +
  geom_line(position = position_dodge(width = 0.18), linewidth = 0.85) +
  geom_point(position = position_dodge(width = 0.18), size = 3.7) +
  geom_vline(xintercept = 5, linetype = "dashed", colour = "grey55") +
  annotate("text", x = 5.10, y = 0.594, label = "Working rank", hjust = 0, size = 5, colour = navy) +
  scale_x_continuous(breaks = 3:7) +
  scale_colour_manual(values = fit_colours) +
  labs(x = "Rank K", y = "Mean held-out within-cohort C", colour = NULL, shape = NULL,
       subtitle = paste0(design_note, ". Bars show ±1 fold SE."),
       caption = notice)
save_slide("rashid_omega_rank", rank_plot)

# Loading precision and correspondence ----
restricted_programs <- read.csv(file.path(restricted, "b2_programs.csv"))
fixed_programs <- subset(restricted_programs, survival_rank == 50 & omega == 0.15)
pilot <- read.csv(file.path(base, "share_targeted_ws_2026-11-13", "real_pilot_w1_trace.csv"))
unit_programs <- subset(pilot, iteration == max(iteration))
unit_beta <- read.csv(file.path(working, "s15", "programs_full_fit.csv"))
stopifnot(nrow(unit_programs) == 5L, all(unit_programs$weight == 1),
          identical(unit_programs$program, unit_beta$k),
          isTRUE(all.equal(unique(unit_programs$beta_max), max(abs(unit_beta$beta)))),
          nrow(fixed_programs) == 5L, all(fixed_programs$match == fixed_programs$program))
shares <- rbind(
  transform(unit_programs[c("program", "directional_share")], fit = unit_label),
  transform(fixed_programs[c("program", "directional_share")], fit = omega_label))
precision_plot <- ggplot(shares, aes(100 * directional_share, factor(program), colour = fit, shape = fit)) +
  geom_point(size = 4.5) +
  scale_x_log10(breaks = 10^c(-10, -7, -4, -1, 2), labels = scales::label_log()) +
  scale_colour_manual(values = fit_colours) +
  labs(x = "Survival share of loading precision along each program (%)",
       y = "SSBMF program", colour = NULL, shape = NULL, subtitle = design_note, caption = notice)
save_slide("rashid_pdac_precision", precision_plot)

unit_corr <- read.csv(file.path(working, "prelim_ch4", "programs_correspondence.csv"))
unit_corr <- subset(unit_corr, comparison == "w_S=1 vs w_S=0")
stopifnot(nrow(unit_corr) == 25L, all(unit_corr$n_genes == 2218),
          all(vapply(split(unit_corr, unit_corr$new_program), function(rows) {
            rows$new_program[1] == rows$other_program[which.max(rows$abs_r)]
          }, logical(1))))
unit_corr <- subset(unit_corr, new_program == other_program)
stopifnot(identical(unit_corr$new_program, 1:5),
          isTRUE(all.equal(unit_corr$abs_r, unit_beta$best_r_unsupervised)))
corr <- rbind(
  data.frame(program = unit_corr$new_program, abs_r = unit_corr$abs_r, fit = unit_label),
  data.frame(program = fixed_programs$match, abs_r = fixed_programs$abs_r, fit = omega_label))
corr$fit <- factor(corr$fit, levels = c(unit_label, omega_label))
corr_plot <- ggplot(corr, aes(fit, factor(program, levels = 5:1), fill = abs_r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.3f", abs_r), colour = abs_r > 0.7), size = 7) +
  scale_colour_manual(values = c("FALSE" = navy, "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = "#F3F6FA", high = "#2166AC", limits = c(0, 1),
                      name = "Matched |r|") +
  labs(x = NULL, y = "SSBMF program matched to EBMF", subtitle = design_note, caption = notice) +
  theme(panel.grid = element_blank(), legend.position = "right")
save_slide("rashid_program_correspondence", corr_plot)

# Weight paths ----
weight_programs <- rbind(read.csv(file.path(weight, "b2_programs.csv")),
                         read.csv(file.path(weight, "b2_refinement_programs.csv")))
weight_programs <- subset(weight_programs, form == "primary" & arm == "estimated" &
                            match == 5 & omega <= 0.30)
weight_full <- subset(read.csv(file.path(weight, "b2_fits.csv")),
                      form == "primary" & arm == "estimated")
cliff <- min(weight_full$omega[!is.na(weight_full$train_C) & weight_full$train_C == 1])
stopifnot(cliff == 0.10, all(!weight_full$converged[weight_full$omega >= cliff]),
          !anyDuplicated(weight_programs$omega), nrow(weight_programs) == 13L)
path_cols <- c("omega", "abs_r", "directional_share")
path <- rbind(transform(weight_programs[path_cols], fit = "Full expression scores"),
              transform(subset(restricted_programs, match == 5)[c(path_cols, "survival_rank")],
                        fit = paste(survival_rank, "directions"))[c(path_cols, "fit")])
path$separated <- path$fit == "Full expression scores" & path$omega >= cliff
path_colours <- c("Full expression scores" = "#555555", "10 directions" = purple,
                  "25 directions" = "#007D78", "50 directions" = blue)
path$fit <- factor(path$fit, levels = names(path_colours))
metrics <- rbind(data.frame(path, metric = "Matched |r|", value = path$abs_r),
                 data.frame(path, metric = "Directional share (%)", value = 100 * path$directional_share))
metrics$metric <- factor(metrics$metric, levels = c("Matched |r|", "Directional share (%)"))
path_x <- scale_x_continuous(breaks = seq(0, 0.30, 0.05))
movement_plot <- ggplot(metrics, aes(omega, value, colour = fit, shape = fit,
                                    group = interaction(fit, separated))) +
  annotate("rect", xmin = cliff, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#F7E7DF") +
  geom_line(linewidth = 0.8) + geom_point(size = 3) +
  facet_wrap(vars(metric), ncol = 1, scales = "free_y") + path_x +
  scale_colour_manual(values = path_colours) +
  labs(x = "Survival weight ω", y = NULL, colour = NULL, shape = NULL,
       subtitle = "Program 5. Shading marks separation with full scores.") +
  theme(strip.text = element_text(face = "bold"), plot.subtitle = element_text(size = 12))

weight_cv <- rbind(read.csv(file.path(weight, "b3_summary.csv")),
                   read.csv(file.path(weight, "b3_refinement_summary.csv")))
weight_cv <- subset(weight_cv, arm == "estimated" & K == 5 & is.finite(mean_C))
cv_cols <- c("omega", "mean_C", "se_C")
cv_path <- rbind(transform(weight_cv[cv_cols], fit = "Full expression scores"),
                 transform(subset(cv, K == 5)[c(cv_cols, "survival_rank")],
                           fit = paste(survival_rank, "directions"))[c(cv_cols, "fit")])
cv_path$fit <- factor(cv_path$fit, levels = names(path_colours))
ref <- subset(reference_cv, K == 5)
c_plot <- ggplot(cv_path, aes(omega, mean_C, colour = fit, shape = fit)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = ref$mean_C - ref$se_C,
           ymax = ref$mean_C + ref$se_C, fill = "#F2EADC") +
  geom_hline(yintercept = ref$mean_C, colour = gold, linetype = "dashed") +
  geom_errorbar(aes(ymin = mean_C - se_C, ymax = mean_C + se_C), width = 0.004) +
  geom_line(linewidth = 0.8) + geom_point(size = 3) + path_x +
  scale_colour_manual(values = path_colours) +
  labs(x = "Survival weight ω", y = "Mean held-out within-cohort C",
       colour = NULL, shape = NULL, subtitle = "K = 5. Two-step EBMF band shows ±1 fold SE.") +
  theme(plot.subtitle = element_text(size = 12), legend.position = "none")
path_plot <- (movement_plot | c_plot) +
  plot_layout(guides = "collect") +
  plot_annotation(title = design_note, caption = notice,
                  theme = theme(plot.margin = margin(10, 12, 14, 12)))
save_slide("rashid_omega_path", path_plot, 975)

# Backup table ----
# Read separation aggregates from their original commit without merging branches.
separation_ref <- "55f280b2"
separation_dir <- file.path(base, "omega_separation_screen_2026-12-07")
sep_b2 <- read.csv(text = system2("git", c("show", paste0(separation_ref, ":",
                                         file.path(separation_dir, "b2_fits.csv"))), stdout = TRUE))
sep_b3 <- read.csv(text = system2("git", c("show", paste0(separation_ref, ":",
                                         file.path(separation_dir, "b3_summary.csv"))), stdout = TRUE))
high_weights <- subset(sep_b2, omega >= cliff)
stopifnot(nrow(high_weights) == 12, all(high_weights$separated),
          all(high_weights$train_C == 1), nrow(subset(sep_b3, K == 5)) == 3)
b2 <- read.csv(file.path(restricted, "b2_fits.csv"))
fixed_full <- subset(b2, survival_rank == 50 & omega == 0.15)
fixed_5 <- subset(fixed_cv, K == 5)
focus <- subset(fixed_programs, match == 5)
stopifnot(nrow(b2) == 18, all(b2$converged), !any(b2$separated), nrow(focus) == 1)
rmse_0 <- subset(weight_full, omega == 0)$rmse
writeLines(c(
  "# What we tried",
  "",
  notice,
  "",
  "| Change | Reason | What we observed |",
  "|---|---|---|",
  sprintf(paste("| Raise the survival weight | Give survival more influence on the gene loadings.",
    "| All tested weights from ω = %.2f reached training C = %.3f and stopped at %d sweeps. |"),
    cliff, subset(weight_full, omega == cliff)$train_C, subset(weight_full, omega == cliff)$iterations),
  sprintf(paste("| Restrain the survival coefficients | Test whether large coefficients caused separation.",
    "| All %d fits at the tested weights from ω = %.2f still reached training C = %.3f.",
    "At K = 5 the highest held-out C was %.3f versus %.3f for two-step EBMF. |"),
    nrow(high_weights), cliff, min(high_weights$train_C), max(subset(sep_b3, K == 5)$mean_C),
    fixed_5$mean_reference_C),
  sprintf(paste("| Restrict survival to the leading expression directions | Limit the expression",
    "directions available to the Cox model. | All %d fits converged without separation.",
    "With 50 directions and ω = 0.15, program 5 had matched absolute r of %.3f and a directional share of %.0f%%. |"),
    nrow(b2), focus$abs_r, 100 * focus$directional_share),
  sprintf(paste("| Measure the cost to reconstruction and concordance | Check whether the change",
    "comes with worse expression reconstruction or held-out prediction. | RMSE rose from %.4f to %.4f",
    "(%.1f%%). At K = 5 held-out C was %.3f versus %.3f for two-step EBMF. |"),
    rmse_0, fixed_full$rmse, 100 * (fixed_full$rmse / rmse_0 - 1), fixed_5$mean_C,
    fixed_5$mean_reference_C),
  "",
  "See [NUMBER-SOURCES.md](NUMBER-SOURCES.md) for the aggregate rows behind this table."),
  file.path(out, "omega_steps_table.md"))
