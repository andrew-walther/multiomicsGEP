# ============================================================
# Script: make_fig_backup_k7_sims.R
# Purpose: Save the backup-slide figures for the cross-validated-weight and mixed-signal simulations (both fit from rank 7).
# Author: Andrew Walther
# Created: 2026-12-02
# Dependencies: ggplot2, pdftoppm (poppler, for the PDF-to-PNG step)
# Run: Rscript presentation/prelim-slides/tools/make_fig_backup_k7_sims.R
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
tools_dir <- dirname(normalizePath(script, mustWork = TRUE))
root <- file.path(tools_dir, "../../..")
out_dir <- file.path(tools_dir, "../figures")

# Cross-validated-weight simulation ----
# The Chapter 4 figure (paper/prelim/make_figures_supervised_sim.R) is rasterized
# unchanged for the slide, so the slide and the chapter show the same exhibit.
cv_pdf <- file.path(root, "paper/prelim/figures/sup_sim_weight_s13.pdf")
stopifnot("Missing Chapter 4 weight figure" = file.exists(cv_pdf))
cv_png <- file.path(out_dir, "rashid_cv_weight_sim")
status <- system2("pdftoppm", c("-png", "-singlefile", "-r", "220", shQuote(cv_pdf), shQuote(cv_png)))
stopifnot("pdftoppm failed" = identical(status, 0L), file.exists(paste0(cv_png, ".png")))

# Mixed-signal simulation ----
mixed <- read.csv(file.path(root, "results/benchmark_sim/outputs/prompt7_desurv_style/mixed_simulation.csv"))
arm_labels <- c(twostep = "Two-step", A1_w1 = "Joint\nweight 1", A1_w5 = "Joint\nweight 5")
mixed <- mixed[mixed$arm %in% names(arm_labels), ]
mixed$arm_lab <- factor(arm_labels[mixed$arm], levels = arm_labels)
mixed$direction <- factor(mixed$direction, levels = c("strong", "near_threshold"),
                          labels = c("Strong program (5% of variance)", "Near-threshold program (0.1%)"))
stopifnot(
  "Expected 10 datasets per arm and program" = all(table(mixed$arm_lab, mixed$direction) == 10L),
  "Missing or non-finite values" = all(is.finite(mixed$correlation)) && all(is.finite(mixed$C)),
  "Expected one oracle C per dataset" = length(unique(round(mixed$oracle_C, 8))) == 10L
)

arm_colors <- c("#52514e", "#34688D", "#B45C32")
names(arm_colors) <- levels(mixed$arm_lab)
plot_theme <- theme_minimal(base_size = 17) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major = element_line(colour = "#e6e5e1"),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(14, 19, 14, 16),
        legend.position = "none", axis.text.x = element_text(size = 15, colour = "#13294B"))

recovery <- aggregate(recovered ~ arm_lab + direction, mixed, sum)
recovery$label <- sprintf("%d/10", recovery$recovered)

corr_plot <- ggplot(mixed, aes(arm_lab, correlation, colour = arm_lab)) +
  geom_hline(yintercept = 0.7, linetype = "dashed", colour = "#777777") +
  geom_point(position = position_jitter(width = 0.1, height = 0, seed = 1), size = 3, alpha = 0.6) +
  stat_summary(fun = median, geom = "point", shape = 18, size = 6) +
  geom_text(data = recovery, aes(x = arm_lab, y = 1.06, label = label), inherit.aes = FALSE,
            size = 5.2, fontface = "bold", colour = "#13294B") +
  facet_wrap(~direction) +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2)) +
  scale_colour_manual(values = arm_colors) +
  labs(x = NULL, y = "Absolute correlation with\nplanted loadings",
       subtitle = "Recovered datasets are printed above each arm") +
  plot_theme + theme(strip.text = element_text(size = 17, face = "bold", colour = "#13294B"))

c_data <- unique(mixed[mixed$direction == levels(mixed$direction)[1], c("seed", "arm_lab", "C", "oracle_C")])
c_plot <- ggplot(c_data, aes(arm_lab, C, colour = arm_lab)) +
  geom_point(position = position_jitter(width = 0.1, height = 0, seed = 1), size = 3, alpha = 0.6) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 6) +
  geom_hline(yintercept = mean(unique(c_data[c("seed", "oracle_C")])$oracle_C),
             linetype = "dashed", colour = "#777777") +
  annotate("text", x = 3.45, y = mean(unique(c_data[c("seed", "oracle_C")])$oracle_C) + 0.004,
           label = "True-risk C (mean)", hjust = 1, vjust = 0, size = 5, colour = "#555555") +
  scale_colour_manual(values = arm_colors) +
  labs(x = NULL, y = "Validation C", subtitle = "Diamonds mark means") +
  plot_theme

# Combine the two panels with base grid so no extra package is needed.
mixed_file <- file.path(out_dir, "rashid_mixed_signal_sim.png")
png(mixed_file, width = 15, height = 5.6, units = "in", res = 200)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = grid::unit(c(1.55, 1), "null"))))
print(corr_plot, vp = grid::viewport(layout.pos.col = 1))
print(c_plot, vp = grid::viewport(layout.pos.col = 2))
invisible(dev.off())

for (f in c(paste0(cv_png, ".png"), mixed_file)) cat("Wrote", normalizePath(f), "\n")
