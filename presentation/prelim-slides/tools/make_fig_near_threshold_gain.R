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
value_cols <- c("c_validation", "oracle_c", "recovered")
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

# Main exhibit ----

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

panel_labels <- c("Weakest", "Moderate", "Strong", "Strongest")
panel_levels <- sprintf("%s (true-risk C %.2f)", panel_labels, oracle)
paired$panel <- factor(panel_levels[paired$setting], levels = panel_levels)
cell$panel <- factor(panel_levels[cell$setting], levels = panel_levels)
cell <- cell[order(cell$setting, cell$share_lab), ]
table_labels <- sprintf("%-5s  %+6.3f   %d vs %-2d   %.3f",
                        cell$share_lab, cell$gain, cell$rec_sup, cell$rec_two, cell$sim_mean)
summary_labels <- vapply(
  split(table_labels, cell$panel),
  paste,
  collapse = "\n",
  FUN.VALUE = character(1)
)
scatter_tables <- data.frame(
  panel = factor(names(summary_labels), levels = panel_levels),
  label = paste0("Share   C gain   Recovered  Loading r\n", summary_labels)
)
# The diagonal compares the two fits on the same dataset. The corner summaries
# report the median across datasets of the saved mean best loading correlations.
limits <- c(0.46, 0.97)
plot_range <- range(c(paired$c_validation.sup, paired$c_validation.two))
stopifnot("Saved validation C falls outside scatter plot limits" =
            all(plot_range >= limits[1], plot_range <= limits[2]))
scatter <- ggplot(
  paired,
  aes(c_validation.two, c_validation.sup, colour = share_lab, shape = share_lab)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#52514e") +
  annotate("rect", xmin = 0.65, xmax = 0.97, ymin = 0.467, ymax = 0.627,
           fill = "#f8f8f7", colour = NA) +
  geom_point(size = 3.1, alpha = 0.85) +
  geom_text(
    data = scatter_tables, aes(x = 0.958, y = 0.475, label = label),
    inherit.aes = FALSE, hjust = 1, vjust = 0, size = 4.0, family = "mono",
    lineheight = 1.08, colour = "#141414", fontface = "bold"
  ) +
  facet_wrap(~ panel, ncol = 2) +
  scale_colour_manual(values = share_colors, name = "Planted variance share") +
  scale_shape_manual(values = share_shapes, name = "Planted variance share") +
  coord_cartesian(xlim = limits, ylim = limits, expand = FALSE) +
  labs(x = "Validation C, two-step fit", y = "Validation C, supervised fit") +
  plot_theme +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    strip.text = element_text(face = "bold"),
    panel.spacing = grid::unit(18, "pt")
  )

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
  gain_file <- file.path(out_dir, paste0("near_threshold_gain.", extension))
  scatter_file <- file.path(out_dir, paste0("near_threshold_paired_c.", extension))
  ggsave(gain_file, gain_plot, device = device, width = 11, height = 6, dpi = 190)
  ggsave(scatter_file, scatter, device = device, width = 13.5, height = 7.5, dpi = 190)
  stopifnot("Figure export failed" = all(file.size(c(gain_file, scatter_file)) > 0))
  cat("Wrote", basename(gain_file), "and", basename(scatter_file), "\n")
}
