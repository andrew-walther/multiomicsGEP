# ============================================================
# Script: make_fig_programs_heatmap.R
# Purpose: Save the signed-loading heatmap for the lab-talk slide, with rows labeled protective or adverse and no program labels across the top.
# Author: Andrew Walther
# Created: 2026-12-02
# Dependencies: ggplot2
# Run: Rscript presentation/prelim-slides/tools/make_fig_programs_heatmap.R   (from the repository root)
# ============================================================
# Same construction as the heatmap block of make_part3_saved_exhibits.R (which regenerates other files too);
# this script rewrites only rashid_programs_heatmap.png. Input: the rank-5 SSBMF fit and the saved pole lists.

suppressPackageStartupMessages(library(ggplot2))
out <- "presentation/prelim-slides/figures"
base <- "results/benchmark_sim/outputs/k5_working_2026-11-12"
fit <- readRDS(file.path(base, "s11/fits/size_D4_N2218_w1_f0.rds"))
EF <- fit$state$EF
rownames(EF) <- fit$genes
beta <- fit$state$EBeta
bsd <- sqrt(pmax(fit$state$EBeta2 - beta^2, 0))
active <- abs(beta / bsd) >= 1.96
order_program <- c(which(active), which(!active))
stopifnot(nrow(EF) == 2218L, ncol(EF) == 5L, !anyDuplicated(fit$genes),
          identical(which(active), c(2L, 4L, 5L)))

n_pole <- 5  # genes per pole: 10 per program, 50 columns in all

#' Select the n_pole largest and smallest signed loadings for each program.
#' @param w Named numeric vector of fitted gene loadings.
#' @return Character vector containing the positive then negative gene names.
#' @examples
#' select_poles(c(a = 3, b = 2, c = 1, d = -1, e = -2, f = -3))
select_poles <- function(w) {
  o <- order(w, decreasing = TRUE)
  c(names(w)[head(o, n_pole)], names(w)[head(rev(o), n_pole)])
}
rows <- do.call(rbind, lapply(order_program, function(k) {
  g <- select_poles(EF[, k])
  data.frame(block = k, gene = g, key = paste0(k, ":", g))
}))
# Cross-check the same genes against the saved ranked pole lists.
lists <- read.csv(file.path(base, "prelim_ch4/gene_lists_k5.csv"))
for (k in order_program) {
  expected <- c(subset(lists, program == k & pole == "positive" & rank <= n_pole)$gene,
                subset(lists, program == k & pole == "negative" & rank <= n_pole)$gene)
  stopifnot(identical(rows$gene[rows$block == k], expected))
}
stopifnot(nrow(rows) == 50L, !anyDuplicated(rows$key))
long <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
  data.frame(key = rows$key[i], gene = rows$gene[i], block = rows$block[i],
             program = order_program,
             w = vapply(order_program, function(k) EF[rows$gene[i], k] / max(abs(EF[, k])), 0))
}))
long$key <- factor(long$key, levels = rows$key)
# Row labels name the direction of each survival-active program: Program 2 has a negative coefficient (its positive
# pole is protective); Programs 4 and 5 have positive coefficients (their positive poles are adverse).
direction <- ifelse(!active, " (non-survival)", ifelse(beta < 0, " (protective)", " (adverse)"))  # P1 and P3 had no clear survival association
stopifnot(identical(direction[c(2, 4, 5)], c(" (protective)", " (adverse)", " (adverse)")))
long$program <- factor(long$program, levels = rev(order_program),
                       labels = paste0("P", rev(order_program), direction[rev(order_program)]))
long$block <- factor(long$block, levels = order_program, labels = paste0("P", order_program))
labels <- setNames(rows$gene, rows$key)
p <- ggplot(long, aes(key, program, fill = w)) + geom_tile(colour = "white", linewidth = 0.3) +
  facet_grid(. ~ block, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = labels) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       limits = c(-1, 1), name = "Scaled loading") +
  labs(x = NULL, y = "Loadings in program") +
  theme_minimal(base_size = 21) + theme(panel.grid = element_blank(), strip.text = element_blank(),
    axis.text.x = element_text(angle = 60, hjust = 1, size = 21, colour = "black"),
    axis.text.y = element_text(size = 21, colour = "black"),
    legend.position = "bottom", legend.key.width = grid::unit(2.0, "in"), plot.caption = element_text(hjust = 0))
ggsave(file.path(out, "rashid_programs_heatmap.png"), p, width = 24, height = 8.2, dpi = 150)
cat("Wrote", normalizePath(file.path(out, "rashid_programs_heatmap.png")), "\n")
