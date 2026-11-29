# ============================================================
# Script: make_part3_saved_exhibits.R
# Purpose: Reformat saved program results and PDFs for Part III slides.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: ggplot2, pdftoppm
# Run: Rscript presentation/prelim-slides/tools/make_part3_saved_exhibits.R
# ============================================================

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

#' Select the three largest and smallest signed loadings for each program.
#' @param w Named numeric vector of fitted gene loadings.
#' @return Character vector containing the positive then negative gene names.
#' @examples
#' select_poles(c(a = 3, b = 2, c = 1, d = -1, e = -2, f = -3))
select_poles <- function(w) {
  o <- order(w, decreasing = TRUE)
  c(names(w)[head(o, 3)], names(w)[head(rev(o), 3)])
}
rows <- do.call(rbind, lapply(order_program, function(k) {
  g <- select_poles(EF[, k])
  data.frame(block = k, gene = g, key = paste0(k, ":", g))
}))
# Cross-check the same genes against the saved ranked pole lists.
lists <- read.csv(file.path(base, "prelim_ch4/gene_lists_k5.csv"))
for (k in order_program) {
  expected <- c(subset(lists, program == k & pole == "positive" & rank <= 3)$gene,
                subset(lists, program == k & pole == "negative" & rank <= 3)$gene)
  stopifnot(identical(rows$gene[rows$block == k], expected))
}
long <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
  data.frame(key = rows$key[i], gene = rows$gene[i], block = rows$block[i],
             program = order_program,
             w = vapply(order_program, function(k) EF[rows$gene[i], k] / max(abs(EF[, k])), 0))
}))
long$key <- factor(long$key, levels = rows$key)
long$program <- factor(long$program, levels = rev(order_program),
                       labels = paste0("P", rev(order_program), ifelse(active[rev(order_program)], "*", "")))
long$block <- factor(long$block, levels = order_program, labels = paste0("P", order_program))
labels <- setNames(rows$gene, rows$key)
p <- ggplot(long, aes(key, program, fill = w)) + geom_tile(colour = "white", linewidth = 0.3) +
  facet_grid(. ~ block, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = labels) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       limits = c(-1, 1), name = "Scaled loading") +
  labs(x = NULL, y = "Loadings in program",
       title = "Genes chosen from program (3 largest positive, 3 largest negative loadings)",
       caption = "* Survival-active program") +
  theme_minimal(base_size = 16) + theme(panel.grid = element_blank(),
    axis.text.x = element_text(angle = 60, hjust = 1, size = 16, colour = "black"),
    axis.text.y = element_text(size = 15, colour = "black"), strip.text = element_text(face = "bold"),
    legend.position = "bottom", legend.key.width = grid::unit(2.0, "in"), plot.caption = element_text(hjust = 0))
ggsave(file.path(out, "rashid_programs_heatmap.png"), p, width = 15, height = 6.7, dpi = 190)

# Saved fgsea estimates: selected signatures from the three active programs. ----
enr <- read.csv(file.path(base, "prelim_ch4/programs_enrichment.csv"))
sets <- c("Bailey_ADEX", "DeSurv_D1_ClassicalTumor", "DeSurv_D3_BasalLikeTumor",
          "DeSurv_D2_StromalImmune", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
          "HALLMARK_ALLOGRAFT_REJECTION", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
          "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_G2M_CHECKPOINT")
set_labels <- c("Bailey ADEX", "DeSurv D1 classical", "DeSurv D3 basal-like", "DeSurv D2 stromal/immune",
                "Hallmark EMT", "Hallmark allograft rejection", "Hallmark interferon-γ response",
                "Hallmark mitotic spindle", "Hallmark G2/M checkpoint")
e <- subset(enr, program %in% c(2, 4, 5) & set %in% sets)
stopifnot(nrow(e) == length(sets) * 3L, !anyDuplicated(e[c("program", "set")]),
          all(is.finite(e$NES)), all(is.finite(e$padj)))
e$signature <- factor(e$set, levels = rev(sets), labels = rev(set_labels))
e$program <- factor(e$program, levels = c(2, 4, 5), labels = c("Program 2", "Program 4", "Program 5"))
e$label <- sprintf("%.2f%s", e$NES, ifelse(e$padj < 0.05, "*", ""))
stopifnot(abs(subset(e, program == "Program 2" & set == "Bailey_ADEX")$NES - 3.56156773743191) < 1e-10)
q <- ggplot(e, aes(program, signature, fill = NES)) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = label, colour = abs(NES) >= 2.85), size = 9.8, fontface = "bold") +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "NES") +
  labs(x = NULL, y = NULL, caption = "* Adjusted p < 0.05 within program") +
  theme_minimal(base_size = 27) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 27, colour = "black"),
        legend.position = "bottom", legend.key.width = grid::unit(2.5, "in"),
        legend.text = element_text(size = 27), plot.caption = element_text(size = 27, hjust = 0))
ggsave(file.path(out, "chapter_enrichment_nes.png"), q, width = 17, height = 7.3, dpi = 160)
print(e[, c("program", "set", "NES", "padj")], row.names = FALSE)

# Convert fixed aggregate PDF exhibits without recomputing scores or outcomes. ----
pdfs <- c(paste0("sup_external_km_program_", c(2, 4, 5), "_median_k5"),
          "sup_external_km_program_2_k5", "sup_programs_correspondence_k5")
for (stem in pdfs) {
  input <- file.path("paper/prelim/figures", paste0(stem, ".pdf"))
  target <- file.path(out, stem)
  stopifnot(file.exists(input))
  status <- system2("pdftoppm", c("-f", "1", "-l", "1", "-singlefile", "-png", "-r", "200", shQuote(input), shQuote(target)))
  stopifnot(status == 0, file.exists(paste0(target, ".png")), file.size(paste0(target, ".png")) > 0)
  cat("Converted", input, "to", paste0(target, ".png"), "\n")
}
