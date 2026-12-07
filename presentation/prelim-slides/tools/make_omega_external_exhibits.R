# ============================================================
# Script: make_omega_external_exhibits.R
# Purpose: Draw backup exhibits from the frozen expression-restricted survival scores.
# Author: Andrew Walther
# Created: 2026-12-06
# Dependencies: survival, ggplot2, patchwork, fgsea, msigdbr, BiocParallel
# ============================================================
# Run from the repository root after score_omega_external.R.
# Fits and patient-level scores are read only from the ignored data/ bundle.

source("presentation/prelim-slides/tools/make_fig_pooled_program_km.R")
source("code/pathway_enrichment.R")

# Paths and plotting style ----
out <- "results/benchmark_sim/outputs/omega_exhibits_2026-12-07"
base <- "results/benchmark_sim/outputs/k5_working_2026-11-12"
bundle <- readRDS("data/omega_exhibits_2026-12-07/external_scores_omega.rds")
scores <- bundle$scores
external <- read.csv(file.path(out, "external_cindex_omega.csv"))
cohorts <- c(Dijk = "Dijk", Moffitt_GEO_array = "Moffitt",
             PACA_AU_array = "PACA-AU array", PACA_AU_seq = "PACA-AU RNA-seq",
             Puleo_array = "Puleo")
programs <- c(2L, 4L, 5L)
scope <- "Preliminary: training cohorts only, simulation gate pending"
external_scope <- paste("Preliminary. Model selection used training cohorts only.",
                        "Results shown are external. Simulation gate pending.", sep = "\n")
model_labels <- c(SSBMF = "SSBMF (ω = 0.15, 50 directions)", EBMF = "Two-step EBMF")
model_colors <- c(SSBMF = "#17365B", EBMF = "#9D5500")
model_shapes <- c(SSBMF = 16, EBMF = 17)
direction_colors <- c(Protective = "#006878", Adverse = "#B34226")
EF <- bundle$EF
unit_EF <- bundle$EF_unit
rownames(EF) <- rownames(unit_EF) <- bundle$genes
beta <- bundle$beta
unit_beta <- bundle$beta_unit

stopifnot(nrow(scores) == 616L, sum(scores$event) == 414L,
          setequal(scores$cohort, names(cohorts)),
          length(unique(scores$donor_id)) == 568L,
          length(beta) == 5L, length(unit_beta) == 5L,
          length(bundle$genes) == 2218L, !anyDuplicated(bundle$genes),
          all(is.finite(EF)), all(is.finite(unit_EF)),
          isTRUE(all.equal(drop(as.matrix(scores[paste0("Z", 1:5)]) %*% beta),
                           scores$risk, tolerance = 1e-10)),
          isTRUE(all.equal(drop(as.matrix(scores[paste0("Zunit_", 1:5)]) %*% unit_beta),
                           scores$risk_unit, tolerance = 1e-10)))

#' Save a slide PNG using the same fonts and figure regions as the working exhibits.
#' @param stem File basename before the _omega suffix.
#' @param plot ggplot or patchwork object.
#' @param width,height Device dimensions in inches.
#' @return Invisibly returns the path written.
#' @examples
#' \dontrun{save_omega("rashid_external_performance", external_plot, 17, 6.4)}
save_omega <- function(stem, plot, width, height) {
  path <- file.path(out, paste0(stem, "_omega.png"))
  ggsave(path, plot, width = width, height = height, dpi = 150, bg = "white")
  message(path)
  invisible(path)
}

# External performance ----
# Layout follows make_chapter_exhibits.R. Slopes are the S-12 calibration diagnostic.
stopifnot(nrow(external) == 10L, all(table(external$cohort, external$model) == 1L),
          setequal(external$model, c("ssbmf", "ebmf")),
          all(is.finite(external$C)), all(external$lo <= external$C & external$hi >= external$C),
          all(is.finite(external$cal_slope)), all(external$cal_se > 0))
labels <- data.frame(
  series = factor(cohorts[external$cohort], levels = rev(cohorts)),
  fit = factor(external$model, levels = c("ssbmf", "ebmf"), labels = c("SSBMF", "EBMF"))
)
panels <- c("Concordance", "Calibration slope")
external_display <- rbind(
  data.frame(labels, panel = panels[1], estimate = external$C, lower = external$lo, upper = external$hi),
  data.frame(labels, panel = panels[2], estimate = external$cal_slope,
             lower = external$cal_slope - 1.96 * external$cal_se,
             upper = external$cal_slope + 1.96 * external$cal_se)
)
external_display$panel <- factor(external_display$panel, levels = panels)
reference <- data.frame(panel = factor(panels, levels = panels), at = c(0.5, 1))
dodge <- position_dodge(width = 0.48)
external_plot <- ggplot(external_display, aes(estimate, series, colour = fit, shape = fit)) +
  geom_vline(data = reference, aes(xintercept = at), colour = "#758497", linetype = "dashed") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.11, linewidth = 0.8,
                position = dodge, orientation = "y") +
  geom_point(size = 3.8, position = dodge) +
  facet_wrap(vars(panel), scales = "free_x") +
  scale_colour_manual(values = model_colors, breaks = names(model_labels), labels = model_labels) +
  scale_shape_manual(values = model_shapes, breaks = names(model_labels), labels = model_labels) +
  labs(x = NULL, y = NULL, colour = NULL, shape = NULL, caption = external_scope) +
  theme_minimal(base_size = 26) +
  theme(text = element_text(colour = model_colors[["SSBMF"]]), panel.grid.minor = element_blank(),
        legend.position = "bottom", strip.text = element_text(face = "bold"))
save_omega("rashid_external_performance", external_plot, 17, 6.4)

# Pooled external survival by program ----
# As in the existing backup, split within each series at its median in the
# training risk direction. All records enter the displayed KM curves.
km <- km_unit <- vector("list", length(programs))
for (i in seq_along(programs)) {
  k <- programs[i]
  heading <- paste("Program", k)
  direction <- if (beta[k] > 0) "above" else "below"
  km[[i]] <- km_panel(split_program(k, scores, beta), heading,
                       paste("Higher risk =", direction, "median"),
                       donor_cluster = TRUE, label_size = 5.7)
  km_unit[[i]] <- km_panel(split_program(k, scores, unit_beta, "Zunit_"), heading,
                            donor_cluster = TRUE, label_size = 5.7)
}
km_tests <- do.call(rbind, lapply(seq_along(programs), function(i) {
  rbind(data.frame(model = "ssbmf", program = programs[i], attr(km[[i]], "tests")),
        data.frame(model = "unit", program = programs[i], attr(km_unit[[i]], "tests")))
}))
km_monthly <- do.call(rbind, lapply(seq_along(programs), function(i) {
  rbind(data.frame(model = "ssbmf", program = programs[i], attr(km[[i]], "monthly")),
        data.frame(model = "unit", program = programs[i], attr(km_unit[[i]], "monthly")))
}))
write.csv(km_tests, file.path(out, "pooled_km_tests_omega.csv"), row.names = FALSE)
write.csv(km_monthly, file.path(out, "pooled_km_monthly_omega.csv"), row.names = FALSE)
km_plot <- wrap_plots(km, nrow = 1, guides = "collect") &
  theme(legend.position = "bottom", axis.title = element_text(size = 21),
        plot.subtitle = element_text(size = 20), plot.margin = margin(8, 10, 8, 21))
km_plot <- km_plot + plot_annotation(caption = external_scope, theme = theme(plot.caption = element_text(size = 18)))
save_omega("rashid_pooled_program_km", km_plot, 18.4, 8.4)

# External program associations ----
# Follow the chapter and backup builders: one unadjusted Cox regression per
# series and program on a score divided by its within-series SD.
#' Estimate the per-SD hazard ratio for one program in one cohort.
#' @param d Data frame with time, event and the score column.
#' @param column Score column name.
#' @return A one-row data frame with the HR, interval and denominator.
#' @examples
#' \dontrun{program_hr(subset(scores, cohort == "Dijk"), "Z2")}
program_hr <- function(d, column) {
  x <- d[[column]]
  stopifnot(all(is.finite(x)), sd(x) > 0)
  d$score_sd <- as.numeric(scale(x))
  cox <- summary(coxph(Surv(time, event) ~ score_sd, data = d))
  ci <- cox$conf.int[1, c("exp(coef)", "lower .95", "upper .95")]
  stopifnot(all(is.finite(ci)), cox$n == nrow(d), cox$nevent == sum(d$event))
  data.frame(n = cox$n, events = cox$nevent, hr = unname(ci[1]),
             lo = unname(ci[2]), hi = unname(ci[3]))
}
prefixes <- c(SSBMF = "Z", EBMF = "Z0_", Unit = "Zunit_")
hr <- do.call(rbind, lapply(names(cohorts), function(cohort) {
  d <- scores[scores$cohort == cohort, ]
  do.call(rbind, lapply(programs, function(k) {
    do.call(rbind, lapply(names(prefixes), function(model) {
      data.frame(cohort, program = k, model, program_hr(d, paste0(prefixes[[model]], k)))
    }))
  }))
}))
prior_hr <- read.csv(file.path(base, "prelim_ch4", "external_program_direction.csv"))
unit_hr <- merge(hr[hr$model == "Unit", ], prior_hr, by = c("cohort", "program"))
stopifnot(nrow(unit_hr) == 15L, all(unit_hr$n.x == unit_hr$n.y),
          max(abs(unit_hr$hr.x - unit_hr$hr.y), abs(unit_hr$lo.x - unit_hr$lo.y),
              abs(unit_hr$hi.x - unit_hr$hi.y)) < 1e-8)
write.csv(hr, file.path(out, "external_program_hr_omega.csv"), row.names = FALSE)
hr_display <- transform(hr[hr$model != "Unit", ],
                        series = factor(cohorts[cohort], levels = rev(cohorts)),
                        program = factor(paste("Program", program), levels = paste("Program", programs)),
                        model = factor(model, levels = names(model_colors)))
hr_plot <- ggplot(hr_display, aes(hr, series, colour = model, shape = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.14, linewidth = 0.8,
                position = dodge, orientation = "y") +
  geom_point(size = 4.2, position = dodge) +
  facet_wrap(vars(program)) +
  scale_colour_manual(values = model_colors, breaks = names(model_labels), labels = model_labels) +
  scale_shape_manual(values = model_shapes, breaks = names(model_labels), labels = model_labels) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2.5)) +
  labs(x = "Unadjusted hazard ratio per cohort SD (95% CI)", y = NULL, colour = NULL,
       shape = NULL, caption = external_scope) +
  theme_minimal(base_size = 22) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold"))
save_omega("rashid_external_program_hr", hr_plot, 17, 6.4)

# Signed enrichment of the program loadings ----
# Same collections, gene set size limits and two-sided statistic as
# paper/prelim/make_figures_supervised_programs.R.
msig <- rbind(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
              msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME"),
              msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_MEDICUS"),
              msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY"))
collection <- c(H = "Hallmark", "CP:REACTOME" = "Reactome",
                "CP:KEGG_MEDICUS" = "KEGG Medicus", "CP:KEGG_LEGACY" = "KEGG Legacy")
msig$collection <- unname(collection[ifelse(msig$gs_collection == "H", "H", msig$gs_subcollection)])
pdac <- readRDS("results/benchmark_sim/outputs/pathway_enrichment/pdac_genesets.rds")
sets <- lapply(c(split(msig$gene_symbol, msig$gs_name), pdac), unique)
msig_map <- unique(msig[c("gs_name", "collection")])
collection <- c(setNames(msig_map$collection, msig_map$gs_name),
                setNames(rep("PDAC", length(pdac)), names(pdac)))
stopifnot(!anyDuplicated(names(sets)), !anyDuplicated(names(collection)), !anyNA(collection),
          length(unique(msig$db_version)) == 1L)
enrichment <- do.call(rbind, lapply(programs, function(k) {
  message("Enrichment for Program ", k)
  g <- run_fgsea_program(EF[, k], sets, seed = 1L, minSize = 10, maxSize = 500, scoreType = "std",
                          nPermSimple = 10000L, BPPARAM = BiocParallel::SerialParam())
  g$padj <- p.adjust(g$pval, "BH", n = nrow(g))
  g$leading_edge <- vapply(strsplit(g$leading_edge, ";", fixed = TRUE),
                           function(genes) paste(head(genes, 8L), collapse = ";"), "")
  g$collection <- unname(collection[g$set])
  g$msigdb_version <- ifelse(g$collection == "PDAC", NA_character_, unique(msig$db_version))
  data.frame(program = k, g)
}))
write.csv(enrichment, file.path(out, "programs_enrichment_omega.csv"), row.names = FALSE)
prior_enrichment <- read.csv(file.path(base, "prelim_ch4", "programs_enrichment.csv"))
enrichment_poles <- do.call(rbind, lapply(c("ssbmf", "unit"), function(model) {
  d <- if (model == "ssbmf") enrichment else prior_enrichment
  do.call(rbind, lapply(programs, function(k) {
    do.call(rbind, lapply(c(-1, 1), function(direction) {
      d1 <- d[d$program == k & sign(d$NES) %in% direction & is.finite(d$padj), ]
      d1 <- head(d1[order(d1$padj, d1$pval, d1$set), ], 2L)
      data.frame(model, pole = if (direction == 1) "positive" else "negative",
                 d1[c("program", "collection", "set", "size", "NES", "pval", "padj", "leading_edge")])
    }))
  }))
}))
write.csv(enrichment_poles, file.path(out, "enrichment_poles_omega.csv"), row.names = FALSE)
show_sets <- data.frame(
  set = c("Bailey_ADEX", "DeSurv_D1_ClassicalTumor", "DeSurv_D3_BasalLikeTumor", "DeSurv_D2_StromalImmune",
          "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_ALLOGRAFT_REJECTION",
          "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_G2M_CHECKPOINT"),
  label = c("Bailey ADEX", "DeSurv D1 classical", "DeSurv D3 basal-like", "DeSurv D2 proCAF stroma",
            "Hallmark EMT", "Hallmark allograft rejection", "Hallmark interferon-γ response",
            "Hallmark mitotic spindle", "Hallmark G2/M checkpoint"),
  source = factor(c("Bailey", rep("DeSurv", 3), rep("Hallmark", 5)),
                  levels = c("Bailey", "DeSurv", "Hallmark"))
)
enrichment_display <- merge(enrichment, show_sets, by = "set")
stopifnot(nrow(enrichment_display) == length(programs) * nrow(show_sets),
          !anyDuplicated(enrichment_display[c("program", "set")]),
          all(is.finite(enrichment_display$NES)))
enrichment_display$signature <- factor(enrichment_display$label, levels = rev(show_sets$label))
enrichment_display$program <- factor(enrichment_display$program, levels = programs,
                                     labels = paste0("Program ", programs, "\n(",
                                                     ifelse(beta[programs] > 0, "adverse", "protective"),
                                                     " positive pole)"))
enrichment_display$value <- sprintf("%.2f%s", enrichment_display$NES,
                                    ifelse(!is.na(enrichment_display$padj) & enrichment_display$padj < 0.05, "*", ""))
fill_limit <- max(abs(enrichment_display$NES))
enrichment_plot <- ggplot(enrichment_display, aes(program, signature, fill = NES)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = value, colour = abs(NES) >= 0.75 * fill_limit), size = 7.8, fontface = "bold") +
  facet_grid(source ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       limits = c(-fill_limit, fill_limit), name = "NES") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, caption = paste("* Adjusted p < 0.05 within program", scope, sep = "\n")) +
  theme_minimal(base_size = 23) +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"),
        axis.text.x = element_text(face = "bold"), strip.text = element_blank(),
        panel.spacing.y = grid::unit(10, "pt"), legend.position = "bottom",
        legend.key.width = grid::unit(2, "in"), plot.caption = element_text(hjust = 0))
save_omega("rashid_enrichment_nes", enrichment_plot, 17, 7.6)

# Genes at the positive and negative poles ----
#' Rank the largest absolute gene loadings within each signed pole.
#' @param loadings Named vector of gene loadings.
#' @param coefficient Signed Cox coefficient.
#' @param n Number of genes per pole.
#' @return Data frame of ranks, genes, raw and normalized loadings, and risk direction.
#' @examples
#' gene_poles(c(A = -2, B = 1), coefficient = 0.5, n = 1)
gene_poles <- function(loadings, coefficient, n = 10L) {
  stopifnot(length(names(loadings)) == length(loadings), coefficient != 0)
  do.call(rbind, lapply(c(1, -1), function(pole_sign) {
    weights <- loadings[sign(loadings) == pole_sign]
    stopifnot(length(weights) >= n)
    weights <- head(weights[order(-abs(weights), names(weights))], n)
    data.frame(pole = if (pole_sign > 0) "positive" else "negative",
               rank = seq_along(weights), gene = names(weights), loading = unname(weights),
               scaled = unname(weights) / max(abs(loadings)),
               effect = if (pole_sign * coefficient > 0) "Adverse" else "Protective")
  }))
}
poles <- do.call(rbind, lapply(programs, function(k) {
  rbind(data.frame(model = "ssbmf", program = k, gene_poles(EF[, k], beta[k])),
        data.frame(model = "unit", program = k, gene_poles(unit_EF[, k], unit_beta[k])))
}))
write.csv(poles, file.path(out, "gene_poles_omega.csv"), row.names = FALSE)
pole_display <- poles[poles$model == "ssbmf", ]
pole_display$gene_key <- with(pole_display, paste(program, pole, gene, sep = "|"))
pole_display$gene_key <- factor(pole_display$gene_key, levels = rev(pole_display$gene_key))
pole_display$program <- factor(pole_display$program, levels = programs, labels = paste("Program", programs))
pole_display$pole <- factor(pole_display$pole, levels = c("positive", "negative"),
                            labels = c("Positive loadings", "Negative loadings"))
pole_plot <- ggplot(pole_display, aes(scaled, gene_key, fill = effect)) +
  geom_col(width = 0.67) +
  facet_wrap(vars(program, pole), ncol = 2, scales = "free_y") +
  scale_y_discrete(labels = function(keys) sub("^[^|]+[|][^|]+[|]", "", keys)) +
  scale_x_continuous(limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1)) +
  scale_fill_manual(values = direction_colors) +
  labs(x = "Loading divided by the largest absolute loading", y = NULL, fill = NULL, caption = scope) +
  theme_minimal(base_size = 20) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom")
save_omega("rashid_program_loadings_p2_p4_p5", pole_plot, 17, 11.2)

# Training expression for the Program 5 pole genes ----
# Use score decile means so only aggregate expression values leave data/.
Y <- bundle$Y_train
Z <- bundle$Z_train
stopifnot(identical(dim(Y), c(273L, 2218L)), identical(dim(Z), c(273L, 5L)),
          all(is.finite(Y)), all(is.finite(Z)))
colnames(Y) <- bundle$genes
heat <- do.call(rbind, lapply(c("ssbmf", "unit"), function(model) {
  d <- poles[poles$program == 5L & poles$model == model, ]
  z <- if (model == "ssbmf") Z[, 5L] else drop(Y %*% unit_EF[, 5L])
  bucket <- cut(z, breaks = c(-Inf, quantile(z, seq(0.1, 0.9, 0.1), names = FALSE), Inf),
                labels = seq_len(10L), include.lowest = TRUE)
  stopifnot(!anyNA(bucket), all(table(bucket) >= 25L))
  do.call(rbind, lapply(seq_len(10L), function(i) {
    data.frame(model, decile = i, n = sum(bucket == i), d[c("gene", "pole", "rank")],
               mean_z = colMeans(Y[bucket == i, d$gene, drop = FALSE]))
  }))
}))
write.csv(heat, file.path(out, "program5_expression_deciles_omega.csv"), row.names = FALSE)
heat_display <- heat[heat$model == "ssbmf", ]
heat_display$gene <- factor(heat_display$gene, levels = rev(unique(heat_display$gene)))
heat_display$pole <- factor(heat_display$pole, levels = c("positive", "negative"),
                            labels = c("Positive loadings", "Negative loadings"))
heat_limit <- max(abs(heat_display$mean_z))
heat_plot <- ggplot(heat_display, aes(factor(decile), gene, fill = mean_z)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  facet_grid(pole ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       limits = c(-heat_limit, heat_limit), name = "Mean expression z-score",
                       guide = guide_colourbar(barwidth = grid::unit(2.2, "in"))) +
  labs(x = "Training Program 5 score decile (low to high)", y = NULL, caption = scope) +
  theme_minimal(base_size = 22) +
  theme(panel.grid = element_blank(), strip.text.y = element_text(face = "bold"),
        legend.position = "bottom")
save_omega("rashid_program5_expression_heatmap", heat_plot, 12.5, 8.3)
