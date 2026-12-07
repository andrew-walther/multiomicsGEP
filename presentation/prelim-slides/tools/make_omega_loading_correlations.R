# ============================================================
# Script: make_omega_loading_correlations.R
# Purpose: Draw the full signed SSBMF and EBMF loading correlations at rank five.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: yaml, ggplot2, ragg
# ============================================================
# Run from the repository root. Reads saved training fits and writes only aggregates.

suppressPackageStartupMessages(library(ggplot2))
base <- "results/benchmark_sim/outputs"
out <- file.path(base, "omega_exhibits_2026-12-07")
working <- file.path(base, "k5_working_2026-11-12", "s11", "fits")
config <- yaml::read_yaml(file.path(out, "config.yml"))
b2 <- readRDS(config$checkpoint)
unit <- readRDS(file.path(working, "size_D4_N2218_w1_f0.rds"))
ebmf <- readRDS(file.path(working, "size_D4_N2218_w0_f0.rds"))
genes <- readRDS("data/training_cv_redo_inputs_2026-11-12.rds")$genes$D4
map <- read.csv(file.path(out, "program_mapping_omega.csv"))
stopifnot(config$K == 5L, b2$metrics$survival_rank == config$survival_rank,
          b2$metrics$omega == config$omega, isTRUE(b2$metrics$converged),
          identical(map$program, seq_len(config$K)),
          identical(sort(map$b2_program), map$program),
          identical(sort(map$ebmf_program), map$program),
          identical(unit$genes, ebmf$genes), !anyDuplicated(genes),
          setequal(genes, unit$genes), all(map$sign %in% c(-1, 1)))
unit_F <- unit$state$EF
restricted_F <- sweep(b2$fit$EF[match(unit$genes, genes), map$b2_program, drop = FALSE],
                      2L, map$sign, "*")
ebmf_F <- ebmf$state$EF[, map$ebmf_program, drop = FALSE]
unit_r <- cor(unit_F, ebmf_F)
restricted_r <- cor(restricted_F, ebmf_F)
stopifnot(isTRUE(all.equal(unname(diag(unit_r)), map$ebmf_loading_r, tolerance = 1e-12)),
          isTRUE(all.equal(unname(diag(cor(unit_F, restricted_F))),
                           abs(map$loading_r), tolerance = 1e-12)))

#' Flatten a signed loading correlation matrix for the source table and figure.
#' @param values Matrix with supervised programs as rows and EBMF programs as columns.
#' @param fit Display name of the supervised fit.
#' @return One row per program pair.
#' @examples
#' loading_pairs(diag(2), "Unit weight")
loading_pairs <- function(values, fit) {
  grid <- expand.grid(program = seq_len(nrow(values)), ebmf_program = seq_len(ncol(values)))
  data.frame(fit, grid, r = as.vector(values))
}

fit_names <- c("Unit weight", "Restricted survival")
pairs <- rbind(loading_pairs(unit_r, fit_names[1]), loading_pairs(restricted_r, fit_names[2]))
write.csv(pairs, file.path(out, "loading_correlations_omega.csv"), row.names = FALSE)

# Match the original slide 52 panel: signed values, two decimals, same color scale.
plot_data <- subset(pairs, fit == "Restricted survival")
plot_data$program <- factor(plot_data$program, levels = 5:1)
plot_data$ebmf_program <- factor(plot_data$ebmf_program, levels = 1:5)
fit_label <- sprintf("SSBMF (ω = %.2f, %d directions)", config$omega, config$survival_rank)
loading_plot <- ggplot(plot_data, aes(ebmf_program, program, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 7) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D",
                       limits = c(-1, 1), name = "Loading correlation") +
  labs(x = "EBMF program", y = "SSBMF program",
       caption = paste(fit_label, "Preliminary: training cohorts only, simulation gate pending",
                       sep = "\n")) +
  theme_minimal(base_size = 20) +
  theme(panel.grid = element_blank(), plot.caption = element_text(size = 12, hjust = 0))
ggsave(file.path(out, "rashid_loading_correlations_omega.png"), loading_plot,
       device = ragg::agg_png, width = 12, height = 5.8, dpi = 150, bg = "white")
