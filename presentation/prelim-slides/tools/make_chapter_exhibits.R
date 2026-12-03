# ============================================================
# Script: make_chapter_exhibits.R
# Purpose: Export Part III exhibits from Chapter 4 and saved aggregate results.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: ggplot2, scales, grid, patchwork, Poppler (pdftoppm)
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
  chapter_fixed_km = "sup_external_km_fixed_k5.pdf",
  chapter_programs_heatmap = "sup_programs_heatmap_k5.pdf"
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

# Expanded Program 2 display (Chapter 4, Appendix tab:gene-lists).
# The appendix lists genes in rank order. Read the two Program 2 rows and
# verify their first four genes against the saved main results table.
chapter <- readLines("paper/prelim/project3-ssbmf.qmd", encoding = "UTF-8")
gene_table <- grep("\\\\label\\{tab:gene-lists\\}", chapter)
positive_row <- grep("^2 & Positive &", chapter)
stopifnot(length(gene_table) == 1L, length(positive_row) == 1L,
          gene_table < positive_row, grepl("^ +& Negative &", chapter[positive_row + 1L]))
gene_rows <- strsplit(chapter[positive_row + 0:1], " & ", fixed = TRUE)
gene_lists <- strsplit(sub(" \\\\\\\\\\$", "", vapply(gene_rows, `[[`, character(1), 3L)),
                       ", ", fixed = TRUE)
stopifnot(all(lengths(gene_lists) == 50L),
          identical(head(gene_lists[[1L]], 4L), strsplit(program2$top_pos, ", ")[[1L]]),
          identical(head(gene_lists[[2L]], 4L), strsplit(program2$top_neg, ", ")[[1L]]))
save_exhibit("chapter_program2_expanded", function() {
  grid::grid.newpage()
  columns <- c(0.265, 0.735)
  accents <- c("#B22254", blue)
  grid::grid.rect(x = columns, y = 0.54, width = 0.43, height = 0.88,
                  gp = grid::gpar(fill = c("#FCF5F7", "#EFF7FC"), col = NA))
  grid::grid.rect(x = columns, y = 0.98, width = 0.43, height = 0.014,
                  gp = grid::gpar(fill = accents, col = NA))
  grid::grid.text(c("Classical-like", "Basal-like"), x = columns, y = 0.90,
                  gp = grid::gpar(col = navy, fontsize = 26, fontface = "bold"))
  grid::grid.text(c("Largest positive loadings", "Largest negative loadings"),
                  x = columns, y = 0.815, gp = grid::gpar(col = accents, fontsize = 15))
  for (pole in seq_along(columns)) {
    grid::grid.text(head(gene_lists[[pole]], 8L), x = columns[pole],
                    y = seq(0.716, 0.173, length.out = 8L),
                    gp = grid::gpar(col = navy, fontsize = 19))
  }
}, 12, 6)

# Chapter 4 rank-7 simulation (fig:sim-s14) on a slide-sized canvas.
# Preserve the chapter panels and pair the two fits within each dataset.
rank7_arms <- c(twostep = "EBMF", A1_w1 = "SSBMF, weight 1", A1_w5 = "SSBMF, weight 5")
rank7 <- subset(read.csv(file.path(benchmark_dir, "yfb_near_threshold_2026-11-05/metrics.csv")),
                arm %in% names(rank7_arms))
strength <- c("strong", "realistic")
rank7_oracle <- lapply(strength, function(setting) range(rank7$oracle_c[rank7$strength == setting]))
stopifnot(all(is.finite(unlist(rank7_oracle))))
rank7_labels <- vapply(rank7_oracle, function(x) sprintf("True-risk C %.2f–%.2f", x[1], x[2]), "")
rank7$strength_label <- factor(rank7$strength, levels = strength, labels = rank7_labels)
rank7$share_label <- factor(rank7$share, levels = c(0.0005, 0.001, 0.002),
                             labels = c("0.05%", "0.1%", "0.2%"))
rank7$fit <- factor(rank7$arm, levels = names(rank7_arms), labels = rank7_arms)
rank7_keys <- c("seed", "share_label", "strength_label")
rank7_pair <- merge(subset(rank7, arm == "A1_w1")[c(rank7_keys, "c_validation")],
                    subset(rank7, arm == "twostep")[c(rank7_keys, "c_validation")],
                    by = rank7_keys, suffixes = c("_joint", "_two_step"))
rank7_pair$gain <- rank7_pair$c_validation_joint - rank7_pair$c_validation_two_step
stopifnot(nrow(rank7) == 180L, nrow(rank7_pair) == 60L, !anyDuplicated(rank7_pair[rank7_keys]),
          all(table(rank7$fit, rank7$strength_label, rank7$share_label) == 10L),
          all(is.finite(rank7_pair$gain)))
rank7_recovery <- aggregate(recovered ~ share_label + strength_label + fit, rank7, sum)
faint_strong <- subset(rank7_recovery, share_label == "0.05%" & strength_label == rank7_labels[1])
stopifnot(identical(faint_strong$recovered, c(0L, 5L, 9L)),
          round(mean(subset(rank7_pair, share_label == "0.05%" &
                              strength_label == rank7_labels[1])$gain), 3) == 0.156)
rank7_theme <- theme_minimal(base_size = 16) +
  theme(text = element_text(colour = navy), panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", colour = navy),
        panel.spacing = grid::unit(1.2, "lines"), legend.position = "bottom")
rank7_bars <- ggplot(rank7_recovery, aes(share_label, recovered, fill = fit)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  geom_text(aes(label = recovered), position = position_dodge(width = 0.8),
            vjust = -0.3, colour = navy, size = 4.2) +
  facet_wrap(~strength_label) +
  scale_fill_manual(values = c("#9D5500", blue, "#718096"), name = NULL) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 11.7)) +
  labs(x = NULL, y = "Recovered (of 10)") +
  rank7_theme
rank7_gains <- ggplot(rank7_pair, aes(share_label, gain)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#758497") +
  geom_point(position = position_jitter(width = 0.14, height = 0, seed = 1),
             size = 2.5, colour = blue, alpha = 0.67) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.5, colour = navy) +
  facet_wrap(~strength_label) +
  labs(x = "Expression variance share of the planted program", y = "SSBMF (weight 1) − EBMF C") +
  rank7_theme + theme(strip.text = element_blank())
rank7_plot <- patchwork::wrap_plots(rank7_bars, rank7_gains, ncol = 1, guides = "collect")
rank7_plot <- rank7_plot & theme(legend.position = "bottom")
save_exhibit("rashid_near_threshold_k7", function() print(rank7_plot), 12, 6.4)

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
save_table("rashid_training_cv", c("Fit", "Mean fold C (SE)", "Folds converged"),
           rbind(c("SSBMF", "0.660 (0.027)", "5/5"),
                 c("EBMF", "0.656 (0.029)", "5/5"),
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
  geom_errorbar(aes(ymin = mean_c - se, ymax = mean_c + se), width = 0.15, colour = navy) +
  geom_line(colour = navy, linewidth = 0.65) +
  geom_point(colour = navy, size = 2.6) +
  geom_point(data = best, colour = gold, size = 4.2) +
  geom_point(data = subset(rank, k == chosen), colour = blue, size = 4.2) +
  annotate("label", x = chosen - 0.3, y = rank$mean_c[rank$k == chosen] + 0.002,
           label = "Selected rank", hjust = 1, size = 4.3, colour = blue,
           fill = "white", linewidth = 0) +
  annotate("text", x = best$k, y = best$mean_c + best$se + 0.006,
           label = "Highest mean C", vjust = 0, size = 4.3, colour = "#8A5A00") +
  annotate("text", x = 1.7, y = threshold + 0.002, label = "One-standard-error\nthreshold",
           hjust = 0, vjust = 0, size = 4.3, colour = navy, lineheight = 0.95) +
  scale_x_continuous(breaks = rank$k, limits = c(1.5, 12.4)) +
  scale_y_continuous(limits = c(0.585, 0.71)) +
  labs(x = "Rank", y = "Mean training cross-validated C") +
  theme_minimal(base_size = 17)
save_exhibit("rashid_rank", function() print(rank_plot), 11, 5.2)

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

# Cohort counts and assay platforms (Chapter 4, Table tab:cohorts).
# Validate external profile counts against the saved held-out score summaries.
training <- data.frame(series = c("TCGA-PAAD", "CPTAC"), platform = "RNA-seq",
                       records = c(144L, 129L))
validation <- data.frame(series = c("Dijk", "Moffitt", "PACA-AU", "PACA-AU", "Puleo"),
                         platform = c("RNA-seq", "Microarray", "Microarray", "RNA-seq", "Microarray"),
                         records = c(90L, 123L, 63L, 52L, 288L))
validation_n <- joint$n[match(names(cohort_names), joint$cohort)]
stopifnot(identical(validation_n, validation$records), sum(training$records) == 273L,
          sum(validation$records) == 616L)
# Simulation design values (Chapter 4 simulation design; saved near-threshold run).
sim_dir <- file.path(rank5_dir, "../yfb_near_threshold_k5_2026-11-19")
sim_cells <- read.csv(file.path(sim_dir, "cell_summary.csv"))
stopifnot("Expected 12 settings with 10 datasets each" =
            nrow(sim_cells) == 12L && all(sim_cells$n == 10L))
# How the simulated datasets are generated (code/simulate_multimodal_yfb.R and
# results/benchmark_sim/run_yfb_supervision_decision.R): each program activates
# ceiling(0.15 * 2000) = 300 genes with exponential loadings, patient scores are
# exponential, and Gaussian noise is added.
stopifnot(ceiling(0.15 * 2000) == 300)
sim_lines <- data.frame(
  face = c("bold", "plain", "plain", "plain", "plain",
           "bold", "plain", "plain",
           "bold", "plain", "plain", "plain"),
  text = c("Expression",
           "\u2022 3 programs, each active in 300 of 2,000 genes",
           "\u2022 Exponential gene loadings and patient weights",
           "\u2022 Expression = weights \u00d7 loadings + noise",
           "\u2022 Program 3 variance share: 0.05%, 0.1%, 0.2%",
           "Survival",
           "\u2022 Only program 3 is prognostic",
           "\u2022 Weibull survival times, about 30% censored",
           "Design",
           "\u2022 4 survival strengths \u00d7 3 variance shares",
           "\u2022 10 datasets per setting, 120 in all",
           "\u2022 400 training and 120 validation patients"),
  stringsAsFactors = FALSE)
save_exhibit("rashid_cohorts", function() {
  grid::grid.newpage()
  lefts <- c(0.03, 0.445, 0.73)
  widths <- c(0.40, 0.27, 0.26)
  centers <- lefts + widths / 2
  grid::grid.rect(x = centers, y = 0.50, width = widths, height = 0.92,
                  gp = grid::gpar(fill = c("#F2F5F8", "#EDF5FB", "#F2F5F8"), col = NA))
  grid::grid.rect(x = centers, y = 0.955, width = widths, height = 0.03,
                  gp = grid::gpar(fill = c(navy, blue, navy), col = NA))
  grid::grid.text(c("SIMULATION", "PDAC TRAINING", "EXTERNAL VALIDATION"), x = lefts + 0.015, y = 0.86,
                  just = "left", gp = grid::gpar(col = navy, fontsize = 17, fontface = "bold"))
  # Simulation box: bulleted generation steps, grouped under three headings.
  # Extra space before each section heading.
  sim_y <- 0.77 - 0.0555 * (seq_len(nrow(sim_lines)) - 1) - 0.025 * cumsum(sim_lines$face == "bold" & seq_len(nrow(sim_lines)) > 1)
  grid::grid.text(sim_lines$text, x = lefts[1] + 0.015, y = sim_y, just = "left",
                  gp = grid::gpar(col = navy, fontsize = 14.5, fontface = sim_lines$face))
  # PDAC boxes: headline count, then one row per series.
  grid::grid.text(c("273 patients", "616 records, 568 donors"), x = lefts[2:3] + 0.015, y = 0.74,
                  just = "left", gp = grid::gpar(col = navy, fontsize = c(19, 16.5), fontface = "bold"))
  rows <- 0.60 - 0.095 * (0:4)
  groups <- list(training, validation)
  for (i in 1:2) {
    cohort <- groups[[i]]
    left <- lefts[i + 1] + 0.015
    r <- rows[seq_len(nrow(cohort))]
    grid::grid.text(cohort$series, x = left, y = r, just = "left",
                    gp = grid::gpar(col = navy, fontsize = 15))
    grid::grid.text(cohort$platform, x = left + c(0.125, 0.105)[i], y = r, just = "left",
                    gp = grid::gpar(col = navy, fontsize = 14.5))
    grid::grid.text(cohort$records, x = left + 0.24, y = r, just = "right",
                    gp = grid::gpar(col = navy, fontsize = 15, fontface = "bold"))
  }
  # Training box: how the fits were selected and frozen.
  grid::grid.segments(x0 = lefts[2] + 0.015, x1 = lefts[2] + 0.255, y0 = 0.385, y1 = 0.385,
                      gp = grid::gpar(col = "#AABCCD"))
  grid::grid.text(c("Select rank and weight by", "5-fold cross-validation",
                    "Freeze the fits before", "external scoring"),
                  x = lefts[2] + 0.015, y = c(0.325, 0.265, 0.19, 0.13), just = "left",
                  gp = grid::gpar(col = navy, fontsize = 15))
}, 12, 5.3)

# Main-slide plots use the same estimates as the chapter, at slide scale.
stopifnot(all(external$lo < external$C & external$C < external$hi),
          all(external$cal_se > 0),
          identical(round(c(mean(joint$C), mean(two_step$C), donors$diff), 3), c(0.630, 0.631, -0.001)))
external_labels <- data.frame(
  series = factor(cohort_names[external$cohort], levels = rev(cohort_names)),
  fit = factor(external$model, levels = c("w1", "twostep"), labels = c("SSBMF", "EBMF"))
)
external_plot_data <- rbind(
  data.frame(external_labels, panel = "Concordance", estimate = external$C,
             lower = external$lo, upper = external$hi),
  data.frame(external_labels, panel = "Calibration slope", estimate = external$cal_slope,
             lower = external$cal_slope - 1.96 * external$cal_se,
             upper = external$cal_slope + 1.96 * external$cal_se)
)
external_panels <- c("Concordance", "Calibration slope")
external_plot_data$panel <- factor(external_plot_data$panel, levels = external_panels)
external_refs <- data.frame(panel = factor(external_panels, levels = external_panels),
                            reference = c(0.5, 1))
external_plot <- ggplot(external_plot_data, aes(estimate, series, colour = fit, shape = fit)) +
  geom_vline(data = external_refs, aes(xintercept = reference), colour = "#758497",
             linetype = "dashed") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.11, linewidth = 0.8,
                position = position_dodge(width = 0.48), orientation = "y") +
  geom_point(size = 3.8, position = position_dodge(width = 0.48)) +
  facet_wrap(~panel, scales = "free_x") +
  scale_colour_manual(values = c(blue, "#9D5500")) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = NULL, y = NULL, colour = NULL, shape = NULL) +
  theme_minimal(base_size = 28) +
  theme(text = element_text(colour = navy), axis.text = element_text(size = 28),
        panel.spacing = grid::unit(1.1, "lines"),
        legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", colour = navy))
# Size the forest plot for its 610 px slide region.
save_exhibit("rashid_external_performance", function() print(external_plot), 17, 6.4)

# Each row comes from a separate unadjusted external Cox regression.
program_hr <- read.csv(file.path(rank5_dir, "prelim_ch4/external_program_direction.csv"))
stopifnot(nrow(program_hr) == 15L, all(table(program_hr$cohort, program_hr$program) == 1L),
          setequal(program_hr$cohort, names(cohort_names)), setequal(program_hr$program, c(2L, 4L, 5L)),
          all(program_hr$lo > 0 & program_hr$lo < program_hr$hr & program_hr$hr < program_hr$hi),
          all(program_hr$hr[program_hr$program == 2L] < 1),
          sum(program_hr$hi[program_hr$program == 2L] < 1) == 3L)
program_hr$series <- factor(cohort_names[program_hr$cohort], levels = rev(cohort_names))
program_hr$program <- factor(program_hr$program, levels = c(2, 4, 5),
                             labels = c("Program 2", "Program 4", "Program 5"))
hr_plot <- ggplot(program_hr, aes(hr, series, colour = program)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#758497") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.16, linewidth = 0.9, orientation = "y") +
  geom_point(size = 4.2) +
  facet_wrap(~program) +
  scale_colour_manual(values = c(blue, navy, navy), guide = "none") +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2.5),
                labels = c("0.5", "0.75", "1", "1.5", "2.5")) +
  labs(x = "Unadjusted hazard ratio per cohort-specific SD (95% CI)", y = NULL) +
  theme_minimal(base_size = 20) +
  theme(text = element_text(colour = navy), panel.grid.minor = element_blank(),
        panel.spacing = grid::unit(1, "lines"),
        strip.text = element_text(face = "bold", colour = navy))
save_exhibit("chapter_external_program_hr", function() print(hr_plot), 12, 6)

save_table("rashid_external_table", c("Cohort", "SSBMF C", "EBMF C", "Difference (95% CI)"),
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
comparison_intervals <- sub("-", "−", sprintf("%+.3f (%+.3f, %+.3f)",
                                                comparators$diff, comparators$lo, comparators$hi), fixed = TRUE)
comparison_intervals <- gsub("-", "−", comparison_intervals, fixed = TRUE)
save_table("rashid_comparators", c("Fit", "Mean external C", "SSBMF minus comparator (95% CI)"),
           rbind(c("SSBMF", sprintf("%.3f", mean(joint$C)), "—"),
                 cbind(c("DeSurv", "Elastic-net Cox", "PurIST"), sprintf("%.3f", comparison_means),
                       comparison_intervals)), c(1, 1, 1.95))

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
  geom_point(size = 4.4, colour = blue) +
  scale_y_discrete(labels = c("1 (zero coefficient)", "2 (protective)", "3 (inactive)", "4 (adverse)", "5 (adverse)")) +
  scale_x_log10(breaks = 10^seq(-15, -5, 2), labels = scales::label_log()) +
  labs(x = "Median survival share of loading precision (log scale)", y = "SSBMF programs") +
  theme_minimal(base_size = 20) +
  theme(text = element_text(colour = navy), panel.grid.minor = element_blank())
save_exhibit("rashid_pdac_precision", function() print(pdac_plot), 11, 5.5)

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
