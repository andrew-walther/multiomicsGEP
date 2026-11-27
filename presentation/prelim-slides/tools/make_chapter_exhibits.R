# ============================================================
# Script: make_chapter_exhibits.R
# Purpose: Export Part III exhibits from Chapter 4 and saved aggregate results.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: ggplot2, scales, grid, Poppler (pdftoppm)
# ============================================================
#
# From the repository root:
# Rscript presentation/prelim-slides/tools/make_chapter_exhibits.R

suppressPackageStartupMessages(library(ggplot2))
fig_dir <- "presentation/prelim-slides/figures"
chapter_fig_dir <- "paper/prelim/figures"
benchmark_dir <- "results/benchmark_sim/outputs"
rank5_dir <- file.path(benchmark_dir, "k5_working_2026-11-12")
navy <- "#13294B"
blue <- "#0072B2"
gold <- "#E69F00"
theme_set(theme_minimal(base_size = 13) +
            theme(text = element_text(colour = navy), axis.title = element_text(colour = navy),
                  panel.grid.minor = element_blank(), legend.position = "bottom"))
stopifnot(dir.exists(fig_dir), dir.exists(chapter_fig_dir), nzchar(Sys.which("pdftoppm")))

# Export devices ----
# Use Quartz if the macOS R installation has no XQuartz libraries. Check the
# PDF itself, since an unavailable Cairo device can return without an error.
cairo_probe <- tempfile(fileext = ".pdf")
cairo_ok <- tryCatch({
  suppressWarnings(grDevices::cairo_pdf(cairo_probe))
  if (grDevices::dev.cur() > 1L) {
    grid::grid.newpage()
    invisible(grDevices::dev.off())
  }
  file.exists(cairo_probe) && file.info(cairo_probe)$size > 0
}, error = function(e) FALSE)
unlink(cairo_probe)
if (!cairo_ok && !capabilities("aqua")) stop("No Cairo or Quartz PDF device is available.")
if (!cairo_ok) message("Cairo unavailable. Using the macOS Quartz PDF device.")

#' Rasterize an exhibit PDF as a single slide image.
#' @param stem Output filename without extension.
#' @return The PNG path, invisibly.
#' @examples
#' \dontrun{rasterize("chapter_external")}
rasterize <- function(stem) {
  path <- file.path(fig_dir, stem)
  pdf <- paste0(path, ".pdf")
  png <- paste0(path, ".png")
  stopifnot(file.exists(pdf), file.info(pdf)$size > 0)
  if (system2("pdftoppm", c("-r", "240", "-png", "-singlefile", shQuote(pdf), shQuote(path))) != 0L ||
      !file.exists(png) || file.info(png)$size <= 0) {
    stop("Could not rasterize ", pdf)
  }
  invisible(png)
}

#' Save a plot or table at its printed size and export the slide image.
#' @param stem Output filename without extension.
#' @param draw Function that draws the figure on the active device.
#' @param width,height Size in inches.
#' @return The PNG path, invisibly.
#' @examples
#' \dontrun{save_exhibit("chapter_rank", function() print(rank_plot), 8, 4)}
save_exhibit <- function(stem, draw, width, height) {
  path <- file.path(fig_dir, paste0(stem, ".pdf"))
  if (cairo_ok) {
    grDevices::cairo_pdf(path, width = width, height = height)
  } else {
    grDevices::quartz(type = "pdf", file = path, width = width, height = height)
  }
  tryCatch(draw(), finally = grDevices::dev.off())
  rasterize(stem)
}

#' Draw a compact results table with space apportioned to its columns.
#' @param stem Output filename without extension.
#' @param headers Column labels.
#' @param rows Character matrix of table cells.
#' @param widths Relative column widths.
#' @return The PNG path, invisibly.
#' @examples
#' \dontrun{save_table("example", c("Fit", "Mean C"), matrix(c("Fit A", "0.60"), 1), c(2, 1))}
save_table <- function(stem, headers, rows, widths) {
  stopifnot(ncol(rows) == length(headers), length(headers) == length(widths))
  left <- 0.035 + 0.93 * c(0, head(cumsum(widths / sum(widths)), -1))
  save_exhibit(stem, function() {
    grid::grid.newpage()
    y <- seq(0.88, 0.14, length.out = nrow(rows) + 1L)
    grid::grid.text(headers, x = left, y = y[1L], just = "left",
                    gp = grid::gpar(col = navy, fontsize = 13, fontface = "bold"))
    for (i in seq_len(nrow(rows))) {
      grid::grid.segments(0.035, mean(y[c(i, i + 1L)]), 0.965, mean(y[c(i, i + 1L)]),
                          gp = grid::gpar(col = "#AABCCD", lwd = if (i == 1L) 1.4 else 0.6))
      grid::grid.text(rows[i, ], x = left, y = y[i + 1L], just = "left",
                      gp = grid::gpar(col = navy, fontsize = 13))
    }
  }, width = 9.6, height = max(2.8, 0.46 * (nrow(rows) + 1L)))
}

# Chapter graphics ----
# These PDFs already have figure scripts. Copy the chapter versions and
# rasterize them for Reveal without changing the estimates or annotations.
chapter_files <- c(
  chapter_external = "sup_external_c_k5.pdf",
  chapter_near_threshold_k7 = "sup_sim_near_threshold.pdf",
  chapter_fixed_km = "sup_external_km_fixed_k5.pdf"
)
copied <- file.copy(file.path(chapter_fig_dir, chapter_files),
                    file.path(fig_dir, paste0(names(chapter_files), ".pdf")),
                    overwrite = TRUE)
stopifnot(all(copied))
invisible(lapply(names(chapter_files), rasterize))

# Genes with the largest loadings at each pole (Chapter 4, Table tab:programs) ----
programs <- read.csv(file.path(rank5_dir, "prelim_ch4/programs_table.csv"))
program2 <- subset(programs, program == 2)
program4 <- subset(programs, program == 4)
stopifnot(nrow(program2) == 1, nrow(program4) == 1,
          program2$beta < 0, program4$beta > 0)
save_table("chapter_program2", c("Positive pole · Classical-like", "Negative pole · Basal-like"),
           cbind(strsplit(program2$top_pos, ", ")[[1L]],
                 strsplit(program2$top_neg, ", ")[[1L]]), c(1, 1))
save_table("chapter_program4", c("Positive pole · Acinar", "Negative pole · Immune"),
           cbind(strsplit(program4$top_pos, ", ")[[1L]],
                 strsplit(program4$top_neg, ", ")[[1L]]), c(1, 1))

# Supervision-weight simulation (Chapter 4, Figure fig:sim-s9) ----
s9_dir <- file.path(benchmark_dir, "yfb_survival_weight_2026-11-04", "grid")
s9 <- subset(read.csv(file.path(s9_dir, "metrics.csv")), p == 2000 & arm != "share0.2")
stopifnot(nrow(s9) == 210L, all(table(s9$variance, s9$w_S) == 10L),
          !anyNA(s9$share_match), !anyNA(s9$converged))
s9_summary <- aggregate(cbind(share_match, converged) ~ variance + w_S, s9, median)
s9_summary$converged <- aggregate(converged ~ variance + w_S, s9, sum)$converged
stopifnot(all(s9_summary$converged[s9_summary$w_S >= 40] == 0L))
s9_summary$variance_label <- factor(s9_summary$variance, labels = c("0.25%", "1%", "5%"))
s9_summary$weight_axis <- ifelse(s9_summary$w_S == 0, 0.3, s9_summary$w_S)
weights <- sort(unique(s9_summary$weight_axis))
weight_plot <- ggplot(s9_summary, aes(weight_axis, colour = variance_label, shape = variance_label)) +
  geom_line(data = subset(s9_summary, w_S > 0), linewidth = 0.8) +
  geom_point(size = 3.2, position = position_dodge(width = 0.045)) +
  scale_colour_manual(values = c("#9E9AC8", "#6A51A3", "#3F007D")) +
  scale_x_log10(breaks = weights, labels = sort(unique(s9_summary$w_S))) +
  labs(x = "Supervision weight", colour = "Planted variance share", shape = "Planted variance share")
save_exhibit("chapter_sim_precision", function() {
  print(weight_plot + aes(y = share_match) + labs(y = "Median survival precision share"))
}, 8, 4.2)
save_exhibit("chapter_convergence", function() {
  print(weight_plot + aes(y = converged) + labs(y = "Fits converged (of 10)") +
          scale_y_continuous(breaks = seq(0, 10, 2)))
}, 8, 4.2)

# Working interval coverage in the fixed-weight simulation ----
# For the loading most correlated with the planted program, β* is the
# training-data projection of the true risk onto the fitted score. The
# interval spans the posterior mean plus or minus 1.96 posterior SDs.
# Source: run_yfb_survival_weight_p2000.R and the November 4 findings.
coverage <- subset(read.csv(file.path(s9_dir, "metrics.csv")), arm == "w1")
coverage_sizes <- with(coverage, table(p, variance))
stopifnot(nrow(coverage) == 60L, identical(dim(coverage_sizes), c(2L, 3L)),
          all(coverage_sizes == 10L), !anyDuplicated(coverage[c("p", "variance", "seed")]),
          !anyNA(coverage$beta_covered),
          all(with(coverage, beta_covered == (abs(beta_match - beta_star) <= 1.96 * beta_sd_match))))
coverage_counts <- with(coverage, xtabs(as.integer(beta_covered) ~ p + variance))
stopifnot(all(coverage_counts["50", ] == c(1L, 2L, 3L)),
          all(coverage_counts["2000", ] == 0L))
coverage_cells <- matrix(sprintf("%d/%d", coverage_counts, coverage_sizes),
                         nrow = nrow(coverage_counts))
coverage_total <- sprintf("%d/%d", rowSums(coverage_counts), rowSums(coverage_sizes))
save_table("chapter_beta_coverage", c("Genes", "0.25% share", "1% share", "5% share", "Overall"),
           cbind(c("50", "2,000"), coverage_cells, coverage_total), rep(1, 5))

# Calibration in two studies with the same simulation generator ----
# Unit weight uses the fixed-weight study. Two-step values are from the
# separate cross-validated-weight study (Chapter 4, Table tab:strength).
cal <- subset(read.csv(file.path(s9_dir, "cal_slope_exact.csv")), p == 2000 & arm == "w1")
stopifnot(nrow(cal) == 30L, !anyNA(cal$cal_slope_exact))
cal_summary <- aggregate(cal_slope_exact ~ variance, cal, median)
stopifnot(identical(round(cal_summary$cal_slope_exact, 2), c(1.45, 2.16, 3.23)))
save_table("chapter_calibration",
           c("Planted share", "Joint fit at unit weight", "Two-step fit"),
           cbind(c("0.25%", "1%", "5%"), sprintf("%.2f", cal_summary$cal_slope_exact),
                 c("1.16", "1.10", "0.96")), c(1, 1.35, 1))

# Training validation (Chapter 4, Tables tab:training-cv and tab:inputs-rank) ----
save_table("chapter_training_cv", c("Fit", "Mean fold C (SE)", "Folds converged"),
           rbind(c("Joint fit", "0.660 (0.027)", "5/5"),
                 c("Two-step fit", "0.656 (0.029)", "5/5"),
                 c("Paired difference", "+0.004 (0.004)", "")), c(1.1, 1, 1))
rank <- data.frame(
  k = 2:12,
  mean_c = c(0.611, 0.617, 0.620, 0.655, 0.659, 0.658, 0.656, 0.649, 0.666, 0.661, 0.654),
  se = c(0.022, 0.019, 0.024, 0.029, 0.022, 0.026, 0.027, 0.022, 0.027, 0.021, 0.020)
)
best <- rank[which.max(rank$mean_c), ]
threshold <- best$mean_c - best$se
chosen <- min(rank$k[rank$mean_c >= threshold])
stopifnot(chosen == 5L)
rank_plot <- ggplot(rank, aes(k, mean_c)) +
  geom_hline(yintercept = threshold, linetype = "dashed", colour = "grey45") +
  geom_line(colour = navy, linewidth = 0.65) +
  geom_point(colour = navy, size = 2.6) +
  geom_point(data = subset(rank, k == chosen), colour = blue, size = 4.2) +
  annotate("text", x = chosen + 0.2, y = rank$mean_c[rank$k == chosen] + 0.012,
           label = "Selected rank", hjust = 0, size = 4.1, colour = blue) +
  scale_x_continuous(breaks = rank$k) +
  labs(x = "Starting rank", y = "Mean training cross-validated C")
save_exhibit("chapter_rank", function() print(rank_plot), 8, 4.2)

# External comparisons (Chapter 4, Tables tab:external and tab:comparators) ----
external_dir <- file.path(rank5_dir, "s12")
external <- read.csv(file.path(external_dir, "external_cindex.csv"))
paired <- read.csv(file.path(external_dir, "external_paired_diff.csv"))
donors <- read.csv(file.path(external_dir, "external_paired_diff_donor.csv"))
cohort_names <- c(Dijk = "Dijk", Moffitt_GEO_array = "Moffitt array", PACA_AU_array = "PACA-AU array",
                  PACA_AU_seq = "PACA-AU RNA-seq", Puleo_array = "Puleo array")
joint <- subset(external, model == "w1")
two_step <- subset(external, model == "twostep")
stopifnot(setequal(joint$cohort, names(cohort_names)), identical(joint$cohort, two_step$cohort))
paired <- paired[match(joint$cohort, paired$cohort), ]
stopifnot(!anyNA(paired$diff), nrow(donors) == 1L)
save_table("chapter_external_table", c("Cohort", "Joint C", "Two-step C", "Difference (95% CI)"),
           rbind(cbind(unname(cohort_names[joint$cohort]), sprintf("%.3f", joint$C),
                       sprintf("%.3f", two_step$C), sprintf("%.3f (%.3f, %.3f)", abs(round(paired$diff, 3)) * sign(round(paired$diff, 3)),
                               paired$lo, paired$hi)),
                 c("Pooled by donor", "", "", sprintf("%.3f (%.3f, %.3f)", donors$diff, donors$lo, donors$hi))),
           c(1.15, 0.58, 0.72, 1.8))

comparators <- read.csv(file.path(rank5_dir, "prompt6_comparators/paired.csv"))
idx <- match(c("DeSurv", "elastic_net", "PurIST"), comparators$model)
stopifnot(!anyNA(idx))
comparators <- comparators[idx, ]
comparison_scores <- read.csv(file.path(rank5_dir, "prompt6_comparators/external.csv"))
comparison_means <- aggregate(C ~ model, comparison_scores, mean)
comparison_means <- comparison_means$C[match(comparators$model, comparison_means$model)]
stopifnot(identical(round(comparison_means, 3), c(0.614, 0.619, 0.599)))
save_table("chapter_comparators", c("Comparator", "Mean external C", "Joint minus comparator (95% CI)"),
           cbind(c("DeSurv", "Elastic-net Cox", "PurIST"), sprintf("%.3f", comparison_means),
                 sprintf("%+.3f (%+.3f, %+.3f)", comparators$diff, comparators$lo, comparators$hi)),
           c(1, 1, 1.95))

# Alternative loading priors (Chapter 4, Table tab:lf-prior-real) ----
save_table("chapter_priors", c("Prior and input", "Mean C", "Folds converged"),
           rbind(c("Point-Laplace, z-scores", "0.658", "3/5"),
                 c("Point-exponential, divided by SD", "0.573", "0/5"),
                 c("Point-exponential, divided by SD with strata", "0.628", "0/5"),
                 c("Point-exponential, shifted z-scores", "0.635", "1/5"),
                 c("Point-exponential, within-patient ranks", "0.615", "1/5")),
           c(3.3, 0.8, 1.15))

# Precision contributions in the fitted models ----
pdac <- read.csv(file.path(rank5_dir, "s15/programs_full_fit.csv"))
stopifnot(nrow(pdac) == 5L, all(pdac$survival_precision_share > 0))
pdac_plot <- ggplot(pdac, aes(survival_precision_share, factor(k))) +
  geom_point(size = 3.5, colour = blue) +
  scale_x_log10(breaks = 10^seq(-15, -5, 2), labels = scales::label_log()) +
  labs(x = "Median survival share of loading precision (log scale)", y = "Program")
save_exhibit("chapter_pdac_precision", function() print(pdac_plot), 8, 4.1)

prec_file <- "results/multimodal_real/outputs/multimodal_tcga_comparison_2026-11-12/precision.csv"
prec <- subset(read.csv(prec_file), arm == "joint_grouped" & fold == 0)
stopifnot(nrow(prec) == 10L, all(abs(tapply(prec$share, prec$program, sum) - 1) < 1e-10))
methyl <- prec$share[prec$modality == "methylation"]
stopifnot(identical(round(range(methyl) * 100), c(29, 97)), sum(methyl > 0.8) == 3L)
prec_plot <- ggplot(prec, aes(factor(program), share, fill = modality)) +
  geom_col(width = 0.64) +
  scale_fill_manual(values = c(expression = blue, methylation = gold), name = NULL,
                    labels = c("Expression", "Methylation")) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "Program", y = "Share of reconstruction precision")
save_exhibit("chapter_methylation_precision", function() print(prec_plot), 8, 4.2)

# Chapter 4, Table tab:joint-tcga. Convergence includes the full fit and all folds.
save_table("chapter_methylation_comparison", c("Fit", "Mean C", "Difference (SE)", "Converged"),
           rbind(c("Expression alone", "0.591", "", "3/6"),
                 c("Methylation alone", "0.545", "", "6/6"),
                 c("Joint, separate loading priors", "0.531", "−0.060 (0.024)", "6/6"),
                 c("Joint, pooled loading priors", "0.536", "−0.055 (0.030)", "6/6")),
           c(2.15, 0.75, 1.2, 0.8))
