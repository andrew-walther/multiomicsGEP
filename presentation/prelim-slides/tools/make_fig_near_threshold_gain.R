# ============================================================
# Script: make_fig_near_threshold_gain.R
# Purpose: Draw validation concordance comparisons for the five-program simulation.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: ggplot2
# Run: Rscript presentation/prelim-slides/tools/make_fig_near_threshold_gain.R
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

# Read and check the saved pairs ----

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
tools_dir <- dirname(normalizePath(script, mustWork = TRUE))
run_dir <- file.path(tools_dir, "../../../results/benchmark_sim/outputs/yfb_near_threshold_k5_2026-11-19")
out_dir <- file.path(tools_dir, "../figures")

metrics <- read.csv(file.path(run_dir, "metrics.csv"))
similarity <- read.csv(file.path(run_dir, "loading_similarity.csv"))
saved_cells <- read.csv(file.path(run_dir, "cell_summary.csv"))

pair_key <- c("seed", "share", "strength")
value_cols <- c("c_validation", "oracle_c", "recovered", "abs_r")
arms <- metrics$arm %in% c("A1_w1", "twostep")
metrics <- metrics[arms, c(pair_key, "arm", value_cols)]

stopifnot(
  "Expected 240 complete observations, one per arm per dataset" =
    nrow(metrics) == 240L && !anyNA(metrics) &&
    !anyDuplicated(metrics[c(pair_key, "arm")]) &&
    all(is.finite(metrics$c_validation)),
  "Expected 120 complete loading comparisons, one per dataset" =
    nrow(similarity) == 120L && !anyDuplicated(similarity[pair_key]) &&
    all(is.finite(similarity$sim_mean)) && all(is.finite(similarity$sim_min))
)

# Match by the simulation identifiers, independently of the order in either file.
supervised <- metrics[metrics$arm == "A1_w1", c(pair_key, value_cols)]
two_step <- metrics[metrics$arm == "twostep", c(pair_key, value_cols)]
paired <- merge(supervised, two_step, by = pair_key, suffixes = c(".sup", ".two"))
paired <- merge(paired, similarity, by = pair_key)
stopifnot(
  "Expected 120 paired datasets" = nrow(paired) == 120L,
  "Expected one true-risk concordance per dataset" =
    identical(paired$oracle_c.sup, paired$oracle_c.two)
)

share_colors <- c("0.05%" = "#2a78d6", "0.1%" = "#eb6834", "0.2%" = "#1baf7a")
share_shapes <- c("0.05%" = 16, "0.1%" = 17, "0.2%" = 15)
strength_levels <- c("real_like", "realistic", "middle", "strong")
paired$share_lab <- factor(paste0(100 * paired$share, "%"), levels = names(share_colors))
paired$setting <- match(paired$strength, strength_levels)
paired$gain <- paired$c_validation.sup - paired$c_validation.two
stopifnot(
  "Unexpected survival setting or expression variance share" =
    !anyNA(paired$share_lab) && !anyNA(paired$setting),
  "Expected 10 paired datasets per simulation cell" =
    all(table(paired$share_lab, factor(paired$setting, levels = 1:4)) == 10L)
)

# Recompute the printed means, recovery counts, and loading correlation medians.
# Gain is E[C_supervised - C_two-step] over the ten saved datasets in a cell.
by_cell <- list(strength = paired$strength, share_lab = paired$share_lab)
cell <- aggregate(cbind(gain, oracle_c.sup, setting) ~ strength + share_lab,
                  data = paired, FUN = mean)
recovered <- aggregate(paired[c("recovered.sup", "recovered.two")], by_cell, sum)
names(recovered)[3:4] <- c("rec_sup", "rec_two")
similar <- aggregate(paired["sim_mean"], by_cell, median)
cell <- merge(merge(cell, recovered, by = names(by_cell)), similar, by = names(by_cell))
checked <- merge(cell, saved_cells, by = names(by_cell), suffixes = c(".plot", ".saved"))
stopifnot(
  "Saved cell summaries must have one row for each simulation cell" =
    nrow(saved_cells) == 12L && nrow(checked) == 12L &&
    !anyDuplicated(saved_cells[names(by_cell)]) && all(checked$n == 10L),
  "Paired mean gains disagree with cell_summary.csv" =
    isTRUE(all.equal(checked$gain.plot, checked$gain.saved, tolerance = 1e-12)) &&
    identical(sprintf("%.3f", checked$gain.plot), sprintf("%.3f", checked$gain.saved)),
  "Recovery counts disagree with cell_summary.csv" =
    all(checked$rec_sup.plot == checked$rec_sup.saved) &&
    all(checked$rec_two.plot == checked$rec_two.saved),
  "Median loading correlations disagree with cell_summary.csv" =
    isTRUE(all.equal(checked$sim_mean, checked$sim, tolerance = 1e-12))
)

oracle <- tapply(paired$oracle_c.sup, paired$setting, mean)
cat("Mean true-risk C in order of survival strength:", sprintf("%.3f", oracle), "\n")
print(cell[order(cell$setting, cell$share_lab),
           c("strength", "share_lab", "gain", "rec_sup", "rec_two", "sim_mean")],
      row.names = FALSE, digits = 3)
strong <- paired[paired$strength == "strong", ]
cat("Positive paired gains in the strongest setting:", sum(strong$gain > 0),
    "of", nrow(strong), "\n")

# Paired concordance gains (backup) ----

faintest <- cell[cell$share_lab == "0.05%", ]
faintest$recovery_label <- sprintf("%d vs %d", faintest$rec_sup, faintest$rec_two)
strongest <- cell[cell$strength == "strong", ]
largest_gain_cell <- strongest[strongest$share_lab == "0.05%", ]
plot_theme <- theme_minimal(base_size = 17) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#e6e5e1"),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(14, 19, 14, 16)
  )

gain_plot <- ggplot(paired, aes(setting, gain, colour = share_lab, shape = share_lab)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#52514e") +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 1),
    size = 2.2, alpha = 0.25
  ) +
  geom_line(data = cell, aes(group = share_lab), linewidth = 1.05) +
  geom_point(data = cell, size = 3.8) +
  geom_text(
    data = faintest, aes(label = recovery_label),
    nudge_y = 0.018, size = 4.7, fontface = "bold", show.legend = FALSE
  ) +
  geom_text(
    data = strongest, aes(label = share_lab),
    nudge_x = 0.17, hjust = 0, size = 4.7, colour = "#252525",
    fontface = "bold", show.legend = FALSE
  ) +
  scale_x_continuous(breaks = 1:4, labels = sprintf("%.2f", oracle),
                     expand = expansion(add = c(0.23, 0.53))) +
  scale_colour_manual(values = share_colors) +
  scale_shape_manual(values = share_shapes) +
  labs(
    x = "Survival strength (true-risk C)",
    y = expression("Gain in validation C from supervision, " * italic(w)[S] == 1),
    caption = sprintf(
      "Recovery counts show supervised vs two-step at the 0.05%% share. At the strongest setting, the supervised fit recovered %d of %d.",
      largest_gain_cell$rec_sup, sum(strong$share_lab == "0.05%")
    )
  ) +
  plot_theme +
  theme(legend.position = "none", plot.caption = element_text(hjust = 0, size = 12))

# Paired concordance by dataset ----

panel_labels <- c("Realistic survival", "Moderate", "Strong", "Very strong")
panel_levels <- sprintf("%s (true-risk C %.2f)", panel_labels, oracle)
paired$panel <- factor(panel_levels[paired$setting], levels = panel_levels)

# The diagonal compares the two fits on the same simulated dataset.
limits <- c(0.46, 0.97)
plot_range <- range(c(paired$c_validation.sup, paired$c_validation.two))
stopifnot("Saved validation C falls outside scatter plot limits" =
            all(plot_range >= limits[1], plot_range <= limits[2]))
# Outline the two panels the slide discusses: the whole cloud at realistic
# survival and the 0.05% share at very strong survival. Each outline is the
# normal-theory ellipse of the plotted points (90% for realistic survival, 80% for very strong).
paired$panel_short <- factor(
  sprintf("%s\ntrue-risk C %.2f", panel_labels[paired$setting], oracle[paired$setting]),
  levels = sprintf("%s\ntrue-risk C %.2f", panel_labels, oracle)
)
outline_realistic <- paired[paired$setting == 1L, ]
outline_very_strong <- paired[paired$setting == 4L & paired$share_lab == "0.05%", ]
stopifnot(nrow(outline_realistic) == 30L, nrow(outline_very_strong) == 10L)

scatter <- ggplot(
  paired,
  aes(c_validation.two, c_validation.sup, colour = share_lab, shape = share_lab)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#52514e") +
  geom_point(size = 3.4, alpha = 0.85) +
  stat_ellipse(data = outline_realistic, aes(c_validation.two, c_validation.sup), type = "norm", level = 0.9,
               inherit.aes = FALSE, colour = "#13294B", linewidth = 1.1) +
  stat_ellipse(data = outline_very_strong, aes(c_validation.two, c_validation.sup), type = "norm", level = 0.8,
               inherit.aes = FALSE, colour = "#13294B", linewidth = 1.1) +
  facet_wrap(~ panel_short, nrow = 1) +
  scale_colour_manual(values = share_colors, name = "Planted variance share") +
  scale_shape_manual(values = share_shapes, name = "Planted variance share") +
  scale_x_continuous(breaks = seq(0.5, 0.9, 0.2)) +
  scale_y_continuous(breaks = seq(0.5, 0.9, 0.2)) +
  coord_cartesian(xlim = limits, ylim = limits, expand = FALSE) +
  labs(x = "Validation C, EBMF", y = "Validation C, SSBMF") +
  plot_theme +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 15),
    strip.text = element_text(face = "bold", size = 16),
    axis.title = element_text(size = 17),
    aspect.ratio = 1,
    panel.spacing = grid::unit(14, "pt")
  )


# Planted-loading recovery by arm and expression share ----
loading <- metrics
loading$share_lab <- factor(paste0(100 * loading$share, "%"), levels = names(share_colors))
loading$setting_name <- factor(panel_labels[match(loading$strength, strength_levels)], levels = panel_labels)
loading$method <- factor(loading$arm, levels = c("A1_w1", "twostep"), labels = c("SSBMF", "EBMF"))
stopifnot(!anyNA(loading$abs_r), all(table(loading$share_lab, loading$setting_name, loading$method) == 10L))
med <- aggregate(abs_r ~ share_lab + setting_name + method, loading, median)
faint <- subset(med, share_lab == "0.05%")
stopifnot(all(sprintf("%.3f", faint$abs_r[faint$method == "EBMF"]) == "0.102"),
          identical(sprintf("%.3f", faint$abs_r[faint$method == "SSBMF"]), c("0.228", "0.299", "0.433", "0.540")))
print(faint)
loading_plot <- ggplot(loading, aes(setting_name, abs_r, colour = method, group = method)) +
  geom_hline(yintercept = 0.7, linetype = "dashed", colour = "#777777") +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1), alpha = 0.25, size = 1.8) +
  geom_line(data = med, linewidth = 1) + geom_point(data = med, size = 3) +
  facet_wrap(~ share_lab, nrow = 1, axes = "all_x", labeller = labeller(share_lab = function(x) paste("Variance share", x))) +
  scale_colour_manual(values = c("SSBMF" = "#34688D", "EBMF" = "#B45C32")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = "Survival strength", y = "Absolute correlation\nwith planted loadings", colour = NULL) +
  plot_theme + theme(legend.position = "bottom", axis.text.x = element_text(angle = 35, hjust = 1, size = 16),
                     panel.spacing.x = grid::unit(28, "pt"),
                     strip.text = element_text(face = "bold"))

# Faintest program: loading correlation with recovery counts (main slide) ----
# Each dataset is one point. Recovered counts come from cell_summary.csv via
# the checked cell table above, so the labels and points use the same datasets.
faint_loading <- subset(loading, share_lab == "0.05%")
faint_loading$x <- as.integer(faint_loading$setting_name) +
  ifelse(faint_loading$method == "SSBMF", -0.17, 0.17)
faint_cells <- cell[cell$share_lab == "0.05%", ]
faint_cells$x <- faint_cells$setting
faint_cells$counts <- sprintf("Recovered (of 10)\nSSBMF %d \u00b7 EBMF %d",
                              faint_cells$rec_sup, faint_cells$rec_two)
stopifnot(nrow(faint_cells) == 4L, nrow(faint_loading) == 80L)
faint_med <- aggregate(abs_r ~ x + method, faint_loading, median)
faint_plot <- ggplot(faint_loading, aes(x, abs_r, colour = method)) +
  annotate("rect", xmin = 2.5, xmax = 4.5, ymin = 0, ymax = 1.1,
           fill = "#E4F1FA", colour = NA) +
  geom_hline(yintercept = 0.7, linetype = "dashed", colour = "#777777") +
  annotate("text", x = 0.55, y = 0.735, label = "Recovery requires |r| \u2265 0.7",
           hjust = 0, vjust = 0, size = 5, colour = "#555555") +
  geom_point(position = position_jitter(width = 0.06, height = 0, seed = 1),
             alpha = 0.55, size = 2.6) +
  geom_point(data = faint_med, size = 5.5, shape = 18) +
  geom_text(data = faint_cells, aes(x, 1.04, label = counts), inherit.aes = FALSE,
            size = 5.2, lineheight = 0.95, colour = "#13294B", fontface = "bold") +
  scale_x_continuous(breaks = 1:4, labels = sprintf("%s\ntrue-risk C %.2f", panel_labels, oracle),
                     limits = c(0.5, 4.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2)) +
  scale_colour_manual(values = c("SSBMF" = "#34688D", "EBMF" = "#B45C32")) +
  labs(x = NULL, y = "Absolute correlation with\nplanted loadings", colour = NULL) +
  plot_theme +
  guides(colour = guide_legend(override.aes = list(shape = 16, size = 4, alpha = 1))) +
  theme(legend.position = "bottom", legend.text = element_text(size = 16),
        axis.text.x = element_text(size = 15),
        axis.title.y = element_text(size = 16),
        panel.grid.major.x = element_blank())

# Faintest program: distribution variants (violin and box) ----
## Same data, checks, 0.7 line, median marks and recovery counts as faint_plot.
## Each method's distribution of the 10 datasets sits at the same x offsets as
## its jittered points, so only the summary layer differs between the three figures.
faint_group <- interaction(faint_loading$x, faint_loading$method)
faint_variant_base <- function() {
  ggplot(faint_loading, aes(x, abs_r, colour = method, fill = method)) +
    annotate("rect", xmin = 2.5, xmax = 4.5, ymin = 0, ymax = 1.1,
             fill = "#E4F1FA", colour = NA) +
    geom_hline(yintercept = 0.7, linetype = "dashed", colour = "#777777") +
    annotate("text", x = 0.55, y = 0.735, label = "Recovery requires |r| \u2265 0.7",
             hjust = 0, vjust = 0, size = 5, colour = "#555555")
}
faint_variant_top <- function(p) {
  p +
    geom_point(position = position_jitter(width = 0.05, height = 0, seed = 1),
               alpha = 0.7, size = 2.2, show.legend = FALSE) +
    # median mark: a short horizontal bar across each distribution
    geom_errorbar(data = faint_med,
                  aes(x = x, ymin = abs_r, ymax = abs_r, colour = method),
                  width = 0.26, linewidth = 1.4, inherit.aes = FALSE,
                  show.legend = FALSE) +
    geom_text(data = faint_cells, aes(x, 1.04, label = counts), inherit.aes = FALSE,
              size = 5.2, lineheight = 0.95, colour = "#13294B", fontface = "bold") +
    scale_x_continuous(breaks = 1:4, labels = sprintf("%s\ntrue-risk C %.2f", panel_labels, oracle),
                       limits = c(0.5, 4.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2)) +
    scale_colour_manual(values = c("SSBMF" = "#34688D", "EBMF" = "#B45C32")) +
    scale_fill_manual(values = c("SSBMF" = "#34688D", "EBMF" = "#B45C32")) +
    labs(x = NULL, y = "Absolute correlation with\nplanted loadings", colour = NULL, fill = NULL) +
    plot_theme +
    guides(colour = guide_legend(override.aes = list(alpha = 1)), fill = "none") +
    theme(legend.position = "bottom", legend.text = element_text(size = 16),
          axis.text.x = element_text(size = 15),
          axis.title.y = element_text(size = 16),
          panel.grid.major.x = element_blank())
}
faint_violin <- faint_variant_top(
  faint_variant_base() +
    geom_violin(aes(group = faint_group), width = 0.32, alpha = 0.25,
                linewidth = 0.7, scale = "width", trim = TRUE)
)
faint_box <- faint_variant_top(
  faint_variant_base() +
    geom_boxplot(aes(group = faint_group), width = 0.28, alpha = 0.25,
                 outlier.shape = NA, linewidth = 0.7)
)

# Recovery in the same paired datasets ----
# The printed counts are joint and two-step recoveries among the same ten runs.
cell$setting_name <- factor(panel_labels[cell$setting], levels = panel_labels)
cell$variance_share <- factor(cell$share_lab, levels = rev(levels(cell$share_lab)))
cell$count_label <- sprintf("%d vs %d", cell$rec_sup, cell$rec_two)
recovery <- ggplot(cell, aes(setting_name, variance_share)) +
  geom_tile(aes(fill = rec_sup > rec_two), colour = "white", linewidth = 1.5) +
  geom_text(aes(label = count_label), size = 7.2, colour = "#13294B", fontface = "bold") +
  scale_fill_manual(values = c("FALSE" = "#F1F4F7", "TRUE" = "#D2E8F6"), guide = "none") +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = "Planted expression variance share",
       subtitle = "SSBMF vs EBMF, recoveries out of 10 datasets") +
  plot_theme +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(),
        axis.text = element_text(size = 17, colour = "#13294B"),
        axis.title.y = element_text(size = 17, margin = margin(r = 16)),
        plot.title = element_text(size = 20, margin = margin(b = 18)),
        plot.margin = margin(22, 15, 18, 15))

# Export for print and slides ----

cairo_available <- nzchar(suppressWarnings(grDevices::grSoftVersion()[["cairo"]]))
pdf_device <- grDevices::cairo_pdf
if (!cairo_available && capabilities("aqua")) {
  message("Cairo could not load. Exporting vector PDFs with Quartz.")
  #' Save a PDF through the macOS graphics device.
  #' @param filename Path to the PDF.
  #' @param ... Figure dimensions passed through from ggsave().
  #' @return Opens a Quartz graphics device.
  #' @examples
  #' if (interactive()) {
  #'   pdf_device(tempfile(fileext = ".pdf"), width = 11, height = 6)
  #'   plot(1)
  #'   dev.off()
  #' }
  pdf_device <- function(filename, ...) {
    grDevices::quartz(file = filename, type = "pdf", ...)
  }
}
options(warn = 2)
for (extension in c("pdf", "png")) {
  device <- if (extension == "pdf") pdf_device else "png"
  gain_file <- file.path(out_dir, paste0("rashid_near_threshold_gain.", extension))
  scatter_file <- file.path(out_dir, paste0("rashid_near_threshold_paired_c.", extension))
  ggsave(gain_file, gain_plot, device = device, width = 11, height = 6, dpi = 190)
  recovery_file <- file.path(out_dir, paste0("rashid_threshold_recovery.", extension))
  ggsave(scatter_file, scatter, device = device, width = 15, height = 5.6, dpi = 190)
  ggsave(recovery_file, recovery, device = device, width = 12.5, height = 5.6, dpi = 190)
  ggsave(file.path(out_dir, paste0("rashid_near_threshold_loading_r.", extension)), loading_plot, device = device, width = 14, height = 6, dpi = 190)
  faint_file <- file.path(out_dir, paste0("rashid_faint_recovery_loading.", extension))
  ggsave(faint_file, faint_plot, device = device, width = 12.5, height = 5.4, dpi = 190)
  if (extension == "png") {
    # Variants for choosing a presentation; the main slide still uses faint_file.
    violin_file <- file.path(out_dir, "rashid_faint_recovery_loading_violin.png")
    box_file <- file.path(out_dir, "rashid_faint_recovery_loading_box.png")
    ggsave(violin_file, faint_violin, device = device, width = 12.5, height = 5.4, dpi = 190)
    ggsave(box_file, faint_box, device = device, width = 12.5, height = 5.4, dpi = 190)
    stopifnot("Variant export failed" = all(file.size(c(violin_file, box_file)) > 0))
    cat("Wrote", basename(violin_file), basename(box_file), "\n")
  }
  files <- c(gain_file, scatter_file, recovery_file, faint_file)
  stopifnot("Figure export failed" = all(file.size(files) > 0))
  cat("Wrote", basename(files), "\n")
}
