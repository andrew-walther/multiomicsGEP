# ============================================================
# Script: make_fig_program_loadings.R
# Purpose: Save the top-10 genes at each pole of Programs 2 and 4 as signed loadings divided by the program's largest absolute loading.
# Author: Andrew Walther
# Created: 2026-12-02
# Dependencies: ggplot2
# Run: Rscript presentation/prelim-slides/tools/make_fig_program_loadings.R   (from the repository root)
# ============================================================
# Input: the rank-5 SSBMF fit (loadings E[F]) and the saved gene lists (gene_lists_k5.csv, Chapter 4 Table of top genes).
# Program signs are arbitrary. Program 2 has a negative coefficient, so its positive-loading pole is protective;
# Program 4 has a positive coefficient, so its positive-loading pole is adverse. Teal marks the protective pole
# and red the adverse pole, as in the survival figures.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
base <- "results/benchmark_sim/outputs/k5_working_2026-11-12"
out <- "presentation/prelim-slides/figures"
fit <- readRDS(file.path(base, "s11/fits/size_D4_N2218_w1_f0.rds"))
beta <- fit$state$EBeta
genes <- read.csv(file.path(base, "prelim_ch4/gene_lists_k5.csv"))
stopifnot(beta[2] < 0, beta[4] > 0)

top <- do.call(rbind, lapply(c(2, 4), function(k) {
  d <- subset(genes, program == k & rank <= 10)
  stopifnot(nrow(d) == 20L, all(d$gene %in% fit$genes))
  loading <- fit$state$EF[, k]
  d$scaled <- loading[match(d$gene, fit$genes)] / max(abs(loading))  # loading / max(|loading|)
  stopifnot(all(sign(d$scaled) == ifelse(d$pole == "positive", 1, -1)))
  # The pole is protective when its sign opposes the coefficient sign (higher score = lower hazard).
  d$effect <- ifelse(sign(d$scaled) == sign(beta[k]), "Adverse", "Protective")
  d
}))
top$panel <- factor(paste(top$pole, "loadings"), levels = c("positive loadings", "negative loadings"))
top$panel <- factor(sub("^(.)", "\\U\\1", as.character(top$panel), perl = TRUE),
                    levels = c("Positive loadings", "Negative loadings"))
top$gene_id <- factor(paste(top$program, top$pole, top$gene), levels = rev(paste(top$program, top$pole, top$gene)))
cat("Largest absolute loading per program:\n")
print(sapply(c(2, 4), function(k) max(abs(fit$state$EF[, k]))))

#' Draw one boxed program panel pair (positive and negative poles) under a centered title.
#' @param k Program index (2 or 4).
#' @param heading Title centered over the two panels.
#' @return A ggplot object.
program_panel <- function(k, heading) {
  d <- subset(top, program == k)
  # Blank rows give both panels the full 0 to +-1 range so bar lengths compare across panels.
  limits <- data.frame(panel = factor(levels(d$panel), levels = levels(d$panel)), scaled = c(1, -1), gene_id = d$gene_id[match(levels(d$panel), d$panel)], effect = "Adverse")
  ggplot(d, aes(scaled, gene_id, fill = effect)) +
    geom_col(width = 0.7, show.legend = FALSE) +
    geom_blank(data = limits) + geom_blank(data = transform(limits, scaled = 0)) +
    facet_wrap(vars(panel), scales = "free", nrow = 1) +
    scale_y_discrete(labels = function(x) sub("^[0-9] [a-z]+ ", "", x)) +
    scale_fill_manual(values = c(Adverse = "#B34226", Protective = "#006878")) +
    scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("-1", "-0.5", "0", "0.5", "1")) +
    labs(title = heading, x = "Loading / max(|loading|)", y = NULL) +
    theme_minimal(base_size = 24) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", size = 22),
          plot.title = element_text(face = "bold", size = 28, hjust = 0.5), plot.title.position = "plot",
          panel.spacing.x = grid::unit(18, "pt"),
          plot.background = element_rect(colour = "grey35", fill = NA, linewidth = 1.4),  # box around the pair
          plot.margin = margin(8, 12, 6, 6))
}
p <- program_panel(2, "Program 2 - protective") + plot_spacer() + program_panel(4, "Program 4 - adverse") +
  plot_layout(widths = c(1, 0.04, 1))  # the spacer leaves a gap between the two boxes
ggsave(file.path(out, "rashid_program_loadings_p2_p4.png"), p, width = 18.4, height = 7.4, dpi = 150)
cat("Wrote", normalizePath(file.path(out, "rashid_program_loadings_p2_p4.png")), "\n")
