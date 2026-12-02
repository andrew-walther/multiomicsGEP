# ============================================================
# Script: make_fig_enrichment.R
# Purpose: Save the gene-set enrichment heatmap for the lab-talk slide, with a gap between gene-set collections and columns labeled protective or adverse.
# Author: Andrew Walther
# Created: 2026-12-02
# Dependencies: ggplot2
# Run: Rscript presentation/prelim-slides/tools/make_fig_enrichment.R   (from the repository root)
# ============================================================
# Input: saved preranked-GSEA results (programs_enrichment.csv, Chapter 4 Table enrichment).
# NES > 0 places a gene set at a program's positive-loading pole and NES < 0 at its negative pole.
# The program signs are arbitrary. Programs 4 and 5 have positive coefficients, so their positive pole
# is the adverse pole. Program 2 has a negative coefficient, so its positive pole is the protective pole.

suppressPackageStartupMessages(library(ggplot2))
base <- "results/benchmark_sim/outputs/k5_working_2026-11-12"
out <- "presentation/prelim-slides/figures"
enr <- read.csv(file.path(base, "prelim_ch4/programs_enrichment.csv"))

sets <- data.frame(
  set = c("Bailey_ADEX", "DeSurv_D1_ClassicalTumor", "DeSurv_D3_BasalLikeTumor", "DeSurv_D2_StromalImmune",
          "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_ALLOGRAFT_REJECTION",
          "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_G2M_CHECKPOINT"),
  label = c("Bailey ADEX", "DeSurv D1 classical", "DeSurv D3 basal-like", "DeSurv D2 stromal/immune", "Hallmark EMT",
            "Hallmark allograft rejection", "Hallmark interferon-γ response", "Hallmark mitotic spindle",
            "Hallmark G2/M checkpoint"),
  source = c("Bailey", rep("DeSurv", 3), rep("Hallmark", 5)))
sets$source <- factor(sets$source, levels = c("Bailey", "DeSurv", "Hallmark"))

e <- subset(enr, program %in% c(2, 4, 5) & set %in% sets$set)
stopifnot(nrow(e) == nrow(sets) * 3L, !anyDuplicated(e[c("program", "set")]),
          all(is.finite(e$NES)), all(is.finite(e$padj)),
          abs(subset(e, program == 2 & set == "Bailey_ADEX")$NES - 3.56156773743191) < 1e-10)
e$signature <- factor(sets$label[match(e$set, sets$set)], levels = rev(sets$label))
e$source <- sets$source[match(e$set, sets$set)]
e$program <- factor(e$program, levels = c(2, 4, 5),
                    labels = c("Program 2\n(protective)", "Program 4\n(adverse)", "Program 5\n(adverse)"))
e$label <- sprintf("%.2f%s", e$NES, ifelse(e$padj < 0.05, "*", ""))

q <- ggplot(e, aes(program, signature, fill = NES)) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = label, colour = abs(NES) >= 2.85), size = 9.8, fontface = "bold") +
  facet_grid(source ~ ., scales = "free_y", space = "free_y") +  # gaps separate the collections
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       name = "NES (red: positive-loading pole, blue: negative-loading pole)",
                       guide = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, caption = "* Adjusted p < 0.05 within program") +
  theme_minimal(base_size = 27) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 27, colour = "black"),
        axis.text.x = element_text(face = "bold", lineheight = 1.0),
        strip.text = element_blank(),
        panel.spacing.y = grid::unit(10, "pt"),
        legend.position = "bottom", legend.key.width = grid::unit(2.5, "in"),
        legend.title = element_text(size = 25), legend.text = element_text(size = 25),
        plot.caption = element_text(size = 25, hjust = 0))
ggsave(file.path(out, "rashid_enrichment_nes.png"), q, width = 17, height = 8.4, dpi = 150)
cat("Wrote", normalizePath(file.path(out, "rashid_enrichment_nes.png")), "\n")
