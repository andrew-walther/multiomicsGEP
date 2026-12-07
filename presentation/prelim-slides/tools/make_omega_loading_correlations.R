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

navy <- "#13294B"
plot_data <- subset(pairs, fit == "Restricted survival")
loading_plot <- ggplot(plot_data, aes(ebmf_program, program, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_tile(data = subset(plot_data, program == ebmf_program), fill = NA,
            colour = navy, linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.3f", r), colour = abs(r) > 0.65), size = 5.9) +
  scale_x_continuous(breaks = 1:5, expand = c(0, 0)) +
  scale_y_reverse(breaks = 1:5, expand = c(0, 0)) +
  scale_colour_manual(values = c("FALSE" = navy, "TRUE" = "white"), guide = "none") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B34226",
                       limits = c(-1, 1), breaks = c(-1, 0, 1), name = "Pearson r") +
  labs(x = "EBMF program", y = "SSBMF program",
       subtitle = "Survival restricted to the leading expression directions",
       caption = "Preliminary: training cohorts only, simulation gate pending") +
  theme_minimal(base_size = 20) +
  theme(text = element_text(colour = navy), panel.grid = element_blank(),
        plot.subtitle = element_text(size = 17), plot.caption = element_text(size = 12, hjust = 0))
ggsave(file.path(out, "rashid_loading_correlations_omega.png"), loading_plot,
       device = ragg::agg_png, width = 1600, height = 780, units = "px", dpi = 150, bg = "white")
