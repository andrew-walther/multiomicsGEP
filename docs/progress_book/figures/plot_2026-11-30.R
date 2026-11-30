# ============================================================
# Script: plot_2026-11-30.R
# Purpose: Plot saved survival-supervision and PDAC results for the progress book.
# Author: Andrew Walther
# Created: 2026-11-29
# Dependencies: ggplot2
# ============================================================

# Run from the repository root. The CSVs contain only aggregate results.
library(ggplot2)

results <- "results/benchmark_sim/outputs"
simulation <- file.path(results, "survival_candidate_screen_2026-11-28")
followup <- file.path(results, "survival_gate_followup_2026-11-28")
figures <- "docs/progress_book/figures/2026-11-30"
dir.create(figures, showWarnings = FALSE, recursive = TRUE)

book_theme <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", color = "#19374C"),
        axis.title.y = element_text(margin = margin(r = 9)),
        axis.title.x = element_text(margin = margin(t = 9)),
        legend.position = "bottom",
        plot.margin = margin(10, 16, 10, 12))

# Candidate screening ----

cell_summary <- read.csv(file.path(simulation, "summary.csv"))
primary <- subset(cell_summary, cell == "primary")
candidate_arms <- c("spectral", "guarded", "fixed_tau", "separate", "share",
                    "tempered", "response_row", "cox_screen")
references <- c("two_step", "canonical")
plotted <- primary[match(c(candidate_arms, references), primary$arm), ]
stopifnot(!anyDuplicated(primary$arm), !anyNA(plotted$arm), all(plotted$n == 30),
          all(plotted$recovery == 0),
          all(is.na(plotted[plotted$arm == "share", c("structural_r", "mean_c")])))
plotted <- subset(plotted, arm != "share")
stopifnot(all(is.finite(plotted$structural_r)), all(is.finite(plotted$mean_c)))
plotted$type <- ifelse(plotted$arm %in% references, "Signed reference", "Candidate")

# Place labels away from nearby points. Three variants cluster at plotting resolution.
annotations <- data.frame(
  arm = c("spectral", "guarded", "response_row", "separate", "cox_screen",
          "two_step", "canonical"),
  label = c("Spectral shrinkage", "Retry smaller updates, fixed noise,\nand tempered expression",
            "Gaussian response", "Separate ridge-Cox program", "Cox gene screen",
            "EBMF plus Cox", "Unit-weight YFB"),
  label_x = c(0.044, 0.044, 0.177, 0.229, 0.262, 0.139, 0.223),
  label_y = c(0.560, 0.580, 0.575, 0.592, 0.583, 0.552, 0.570),
  hjust = c(0, 0, 1, 0.5, 0, 0.5, 0.5)
)
annotations <- merge(annotations, plotted, by = "arm", sort = FALSE)
candidate_plot <- ggplot(plotted, aes(structural_r, mean_c)) +
  geom_point(aes(color = type, shape = type), size = 3.5) +
  geom_text(data = annotations, aes(label_x, label_y, label = label, hjust = hjust),
            size = 3.25, color = "#253642", lineheight = 0.97) +
  scale_color_manual(values = c("Candidate" = "#067D76", "Signed reference" = "#354A66")) +
  scale_shape_manual(values = c("Candidate" = 16, "Signed reference" = 18)) +
  scale_x_continuous(breaks = seq(0, 0.30, 0.05), limits = c(0, 0.335)) +
  scale_y_continuous(breaks = seq(0.55, 0.59, 0.01), limits = c(0.549, 0.595)) +
  labs(title = "Loading alignment and prediction in the simulation screen",
       x = "Mean absolute loading correlation with the planted program",
       y = "Mean held-out concordance (C)", color = NULL, shape = NULL) +
  book_theme
ggsave(file.path(figures, "candidate-results.png"), candidate_plot,
       width = 8.5, height = 4.7, dpi = 180, bg = "white")

# Recovery sensitivity ----

thresholds <- read.csv(file.path(followup, "recovery_thresholds.csv"))
method_labels <- c(two_step = "EBMF plus Cox", canonical = "Unit-weight YFB",
                   separate = "Separate ridge-Cox program",
                   cox_screen = "Cox gene screen", response_row = "Gaussian response")
cutoffs <- subset(thresholds, cell == "primary" & arm %in% names(method_labels))
stopifnot(!anyDuplicated(cutoffs[c("arm", "threshold")]),
          setequal(cutoffs$arm, names(method_labels)),
          all(table(cutoffs$threshold) == length(method_labels)),
          all(cutoffs$recovered >= 0 & cutoffs$recovered <= 30),
          nrow(subset(cutoffs, threshold == 0.7 & recovered == 0)) == length(method_labels))
cutoffs$method <- factor(method_labels[cutoffs$arm], levels = method_labels)

cutoff_plot <- ggplot(cutoffs, aes(threshold, recovered, color = method, shape = method)) +
  geom_vline(xintercept = 0.7, linewidth = 0.5, linetype = "dashed", color = "#536672") +
  annotate("text", x = 0.69, y = 28, hjust = 1, label = "Screen cutoff: 0.70",
           size = 3.6, color = "#536672") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.1) +
  scale_color_manual(values = c("#596976", "#0A5979", "#A64B0A", "#087A63", "#76468A")) +
  scale_shape_manual(values = c(15, 16, 17, 18, 8)) +
  scale_x_continuous(breaks = c(0, .1, .2, .3, .4, .5, .6, .7)) +
  scale_y_continuous(breaks = seq(0, 30, 5), limits = c(0, 30)) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(title = "Recoveries increase as the loading cutoff falls",
       x = "Minimum absolute loading correlation", y = "Programs recovered (of 30)",
       color = NULL, shape = NULL) +
  book_theme
ggsave(file.path(figures, "recovery-cutoffs.png"), cutoff_plot,
       width = 8.5, height = 4.7, dpi = 180, bg = "white")

# Exploratory PDAC follow-up ----

cv <- read.csv(file.path(followup, "pdac_cv_summary.csv"))
external <- read.csv(file.path(followup, "pdac_external_pooled.csv"))
cv_arms <- c("twostep", "w1", "separate")
metrics <- c("pair_twostep", "pair_w1", "pair_separate")
cv <- cv[match(cv_arms, cv$arm), ]
# The separate headline contrasts use the same frozen YFB and EBMF scores.
external <- subset(external,
                   (contrast == "w1_minus_twostep" & metric %in% metrics[1:2]) |
                   (contrast == "separate_minus_twostep" & metric == metrics[3]))
external <- external[match(metrics, external$metric), ]
stopifnot(!anyNA(cv$arm), all(cv$folds == 5), !anyNA(external$metric),
          all(is.finite(cv$mean_C_within)), all(is.finite(external$estimate)))

pdac_labels <- c("EBMF plus Cox", "Unit-weight YFB", "Separate ridge-Cox\nprogram")
comparison <- data.frame(
  method = factor(rep(pdac_labels, 2), levels = rev(pdac_labels)),
  panel = factor(rep(c("Training cross-validation", "External scoring"), each = 3),
                 levels = c("Training cross-validation", "External scoring")),
  concordance = c(cv$mean_C_within, external$estimate)
)
pdac_plot <- ggplot(comparison, aes(concordance, method)) +
  geom_point(size = 3.7, color = "#136E75") +
  geom_text(aes(label = sprintf("%.3f", concordance)), nudge_y = 0.23,
            size = 3.6, color = "#233D4A") +
  facet_wrap(vars(panel), nrow = 1) +
  scale_x_continuous(breaks = seq(0.60, 0.66, 0.02), limits = c(0.60, 0.67)) +
  labs(title = "Concordance of three fixed PDAC models", x = "Concordance (C)", y = NULL) +
  book_theme +
  theme(strip.text = element_text(face = "bold", size = 11),
        panel.grid.major.y = element_blank(), panel.spacing = grid::unit(1.15, "lines"))
ggsave(file.path(figures, "pdac-concordance.png"), pdac_plot,
       width = 8.5, height = 3.6, dpi = 180, bg = "white")
