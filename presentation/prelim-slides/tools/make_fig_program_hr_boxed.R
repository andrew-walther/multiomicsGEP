# ============================================================
# Script: make_fig_program_hr_boxed.R
# Purpose: Redraw the external program hazard-ratio figure with protective/adverse panel labels and a box around the Program 2 and Program 4 panels.
# Author: Andrew Walther
# Created: 2026-12-02
# Dependencies: ggplot2
# Run: Rscript presentation/prelim-slides/tools/make_fig_program_hr_boxed.R   (from the repository root)
# ============================================================
# Input: rashid_program_hr_comparison.csv, written by make_rashid_survival_exhibits.R from the saved
# external scores (unadjusted Cox hazard ratio per cohort SD for each SSBMF program and its matched EBMF program).
# That script keeps the plain version, rashid_external_program_hr.png. This one reads its saved CSV and
# does not recompute any estimate.

suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 0L || identical(args, "--omega"))
omega <- identical(args, "--omega")
out <- if (omega) "results/benchmark_sim/outputs/omega_exhibits_2026-12-07" else
  "presentation/prelim-slides/figures"
cohorts <- c(Dijk = "Dijk", Moffitt_GEO_array = "Moffitt", PACA_AU_array = "PACA-AU array",
             PACA_AU_seq = "PACA-AU RNA-seq", Puleo_array = "Puleo")
if (omega) {
  d <- read.csv(file.path(out, "external_program_hr_omega.csv"))
  plot_data <- transform(subset(d, model %in% c("SSBMF", "EBMF")), fit = model)
} else {
  d <- read.csv(file.path(out, "rashid_program_hr_comparison.csv"))
  plot_data <- rbind(transform(d, fit = "SSBMF"),
                     transform(d, fit = "EBMF", hr = ebmf_hr, lo = ebmf_lo, hi = ebmf_hi))
}
stopifnot(setequal(plot_data$cohort, names(cohorts)), setequal(plot_data$program, c(2, 4, 5)),
          setequal(plot_data$fit, c("SSBMF", "EBMF")), nrow(plot_data) == 30L,
          !anyDuplicated(plot_data[c("cohort", "program", "fit")]),
          all(plot_data$lo < plot_data$hr & plot_data$hr < plot_data$hi))
# The boxes describe point estimates for both methods, not their interval bounds.
stopifnot(all(plot_data$hr[plot_data$program == 2] < 1),
          all(plot_data$hr[plot_data$program == 4] > 1))

plot_data$series <- factor(cohorts[plot_data$cohort], levels = rev(cohorts))
# Numeric rows (with a small offset per fit) let the highlight boxes share the y scale.
plot_data$y <- as.numeric(plot_data$series) + ifelse(plot_data$fit == "SSBMF", 0.13, -0.13)
panel_labels <- c(`2` = "Program 2 (protective)", `4` = "Program 4 (adverse)", `5` = "Program 5 (adverse)")
if (omega) panel_labels["5"] <- "Program 5"
plot_data$program_label <- factor(panel_labels[as.character(plot_data$program)], levels = panel_labels)

# One box per highlighted panel, covering the side of 1 that its program is claimed to fall on; teal marks lower hazard and red higher hazard, as in the survival curves.
boxes <- data.frame(program_label = factor(panel_labels[c("2", "4")], levels = panel_labels),
                    colour = c("#006878", "#B34226"),
                    xmin = c(0.4, 1), xmax = c(1, 2.75))  # Program 2: hazard ratio 1 or below; Program 4: 1 or above
legend_keys <- c("SSBMF", "EBMF")
legend_labels <- if (omega) c("SSBMF (ω = 0.15, 50 directions)", "Two-step EBMF") else legend_keys
hr_plot <- ggplot(plot_data, aes(hr, y, colour = fit, shape = fit)) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = 0.45, ymax = 5.55, fill = colour),
            inherit.aes = FALSE, alpha = 0.06, colour = NA) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = 0.45, ymax = 5.55, colour = colour),
            inherit.aes = FALSE, fill = NA, linewidth = 1.6) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.28, linewidth = 0.8, orientation = "y") +
  geom_point(size = 4.2) +
  facet_wrap(vars(program_label)) +
  scale_colour_manual(values = c(SSBMF = "#17365B", EBMF = "#9D5500", `#006878` = "#006878", `#B34226` = "#B34226"),
                      breaks = legend_keys, labels = legend_labels) +
  scale_fill_identity() +
  scale_shape_manual(values = c(SSBMF = 16, EBMF = 17), breaks = legend_keys, labels = legend_labels) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2.5)) +
  scale_y_continuous(breaks = 1:5, labels = levels(plot_data$series)) +
  coord_cartesian(xlim = c(0.4, 2.75), ylim = c(0.45, 5.55), expand = FALSE) +
  labs(x = "Unadjusted hazard ratio per cohort SD (95% CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_minimal(base_size = 19) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold"), panel.spacing.x = grid::unit(14, "pt"))
if (omega) {
  hr_plot <- hr_plot + labs(caption = paste("Preliminary. Model selection used training cohorts only.",
                                         "Results shown are external. Simulation gate pending.", sep = "\n"))
}
filename <- if (omega) "rashid_external_program_hr_boxed_omega.png" else "rashid_external_program_hr_boxed.png"
ggsave(file.path(out, filename), hr_plot, width = 13, height = 5.8, dpi = 150)
cat("Wrote", normalizePath(file.path(out, filename)), "\n")
