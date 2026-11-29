# ============================================================
# Script: make_rashid_survival_exhibits.R
# Purpose: Draw landscape survival curves and compare matched external program associations.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: survival, ggplot2, yaml, patchwork
# ============================================================
# Run from the repository root. The saved patient scores stay in data/.
# The only tabular output contains series-level hazard ratios.

suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
  library(patchwork)
})
base <- "results/benchmark_sim/outputs/k5_working_2026-11-12"
out <- "presentation/prelim-slides/figures"
cohorts <- c(Dijk = "Dijk", Moffitt_GEO_array = "Moffitt",
             PACA_AU_array = "PACA-AU array", PACA_AU_seq = "PACA-AU RNA-seq",
             Puleo_array = "Puleo")
programs <- c(2L, 4L, 5L)
months <- seq(0, 60, 12)
ranks <- c("Lower risk", "Middle risk", "Higher risk")
colours <- setNames(c("#006878", "#555555", "#B34226"), ranks)
patterns <- setNames(c("solid", "dashed", "dotdash"), ranks)
scores <- readRDS("data/k5_working_2026-11-12/external_patient_scores_ws1.rds")
ssbmf <- readRDS(file.path(base, "s11/fits/size_D4_N2218_w1_f0.rds"))
beta <- ssbmf$state$EBeta
stopifnot(length(beta) == 5L, nrow(scores) == 616L,
          setequal(scores$cohort, names(cohorts)),
          !anyNA(scores[c("time", "event", paste0("Z", 1:5))]),
          all(scores$event %in% 0:1), all(scores$time >= 0),
          isTRUE(all.equal(drop(as.matrix(scores[paste0("Z", 1:5)]) %*% beta), scores$risk)))

# Kaplan–Meier curves ----

#' Draw external survival curves and the corresponding numbers at risk.
#' @param curve Data frame with cohort, group, month and survival.
#' @param risk Data frame with cohort, group, month and n.
#' @param groups Character vector of group labels in legend order.
#' @param heading Optional character title for a program.
#' @param columns Number of series per row.
#' @return A ggplot object with one panel per external series.
#' @examples
#' \dontrun{draw_km(fixed_curve, fixed_risk, ranks[c(1, 3)])}
draw_km <- function(curve, risk, groups, heading = NULL, columns = 3) {
  stopifnot(setequal(curve$group, groups), setequal(risk$group, groups),
            all(table(risk$cohort, risk$group, risk$month) == 1L),
            all(curve$survival >= 0 & curve$survival <= 1))
  curve$series <- factor(cohorts[curve$cohort], levels = cohorts)
  risk$series <- factor(cohorts[risk$cohort], levels = cohorts)
  # Leave room for a month row and each risk row below zero survival.
  risk_spacing <- if (columns == 5L) 0.32 else 0.25
  risk$y <- -0.14 - risk_spacing * match(risk$group, groups)
  # The five-wide backup needs wider spacing between three-digit counts.
  display_months <- if (columns == 5L) months[c(1, 3, 5, 6)] else months
  risk <- risk[risk$month %in% display_months, ]
  ticks <- expand.grid(month = display_months, series = factor(cohorts, levels = cohorts))
  ggplot(curve, aes(month, survival, colour = group, linetype = group)) +
    geom_hline(yintercept = seq(0, 1, 0.25), colour = "grey89") +
    geom_step(linewidth = 0.85) +
    geom_text(data = risk, aes(month, y, label = n, colour = group),
              inherit.aes = FALSE, show.legend = FALSE, size = 8.5) +
    geom_text(data = ticks, aes(month, y = -0.14, label = month),
              inherit.aes = FALSE, size = 8.5) +
    facet_wrap(vars(series), ncol = columns) +
    scale_colour_manual(values = colours[groups], breaks = groups, name = NULL) +
    scale_linetype_manual(values = patterns[groups], breaks = groups, name = NULL) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(-6, 65), ylim = c(min(risk$y) - 0.16, 1.03), expand = FALSE) +
    labs(x = "Months (numbers at risk below each axis)", y = "Survival probability", title = heading) +
    theme_minimal(base_size = 27) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(),
          axis.text.y = element_text(size = 27),
          strip.text = element_text(face = "bold", size = 25),
          plot.title = element_text(face = "bold", size = 30),
          panel.spacing = grid::unit(14, "pt"), legend.position = "bottom",
          legend.box.spacing = grid::unit(5, "pt"))
}

#' Reconstruct quantile groups from a frozen program and its training sign.
#' @param k Integer SSBMF program index.
#' @param tertile Logical. TRUE uses thirds, FALSE uses the median.
#' @param heading Optional character title for the program.
#' @param columns Number of series per row.
#' @return A ggplot object containing external survival curves.
#' @examples
#' \dontrun{program_km(2, FALSE)}
program_km <- function(k, tertile, heading = NULL, columns = 3) {
  groups <- if (tertile) ranks else ranks[c(1, 3)]
  probs <- if (tertile) c(1/3, 2/3) else 0.5
  by_series <- split(scores, scores$cohort)
  curves <- risks <- list()
  for (cohort in names(by_series)) {
    data <- by_series[[cohort]]
    signed <- sign(beta[k]) * data[[paste0("Z", k)]]
    stopifnot(beta[k] != 0)
    data$group <- cut(signed, c(-Inf, quantile(signed, probs), Inf), labels = groups)
    stopifnot(all(table(data$group) > 0))
    for (group in groups) {
      g <- data[data$group == group, ]
      curve <- survfit(Surv(time, event) ~ 1, data = g)
      keep <- curve$time <= max(months)
      key <- paste(cohort, group)
      time <- c(0, curve$time[keep])
      surv <- c(1, curve$surv[keep])
      end <- min(max(months), max(curve$time))
      if (end > tail(time, 1L)) {
        time <- c(time, end)
        surv <- c(surv, tail(surv, 1L))
      }
      curves[[key]] <- data.frame(cohort, group, month = time, survival = surv)
      risks[[key]] <- data.frame(cohort, group, month = months,
                                 n = vapply(months, function(t) sum(g$time >= t), integer(1)))
    }
  }
  draw_km(do.call(rbind, curves), do.call(rbind, risks), groups, heading, columns)
}

fixed_dir <- file.path(base, "prompt7_desurv_style")
fixed_curve <- subset(read.csv(file.path(fixed_dir, "km_monthly.csv")), model == "w1")
fixed_risk <- subset(read.csv(file.path(fixed_dir, "at_risk.csv")), model == "w1")
stopifnot(sum(fixed_risk$n[fixed_risk$month == 0 & fixed_risk$high == 1]) == 128L,
          sum(fixed_risk$n[fixed_risk$month == 0]) == nrow(scores))
fixed_curve$group <- ranks[1 + 2 * fixed_curve$high]
fixed_risk$group <- ranks[1 + 2 * fixed_risk$high]
km_plots <- list(
  rashid_fixed_km = draw_km(fixed_curve, fixed_risk, ranks[c(1, 3)]),
  rashid_program2_median_km = program_km(2, FALSE),
  rashid_program2_tertile_km = program_km(2, TRUE),
  rashid_program45_median_km = (program_km(4, FALSE, "Program 4", columns = 5) /
                                program_km(5, FALSE, "Program 5", columns = 5)) +
                                plot_layout(guides = "collect", axis_titles = "collect") &
                                theme(legend.position = "bottom")
)
# Match the 845 px slide region and leave more height for the curves.
for (stem in names(km_plots)) {
  ggsave(file.path(out, paste0(stem, ".png")), km_plots[[stem]], width = 18.4, height = 9.15, dpi = 150)
}

# Signed loadings and program correspondence ----
loadings <- ssbmf$state$EF[, 2]
genes <- read.csv(file.path(base, "prelim_ch4/gene_lists_k5.csv"))
poles <- subset(genes, program == 2 & rank <= 8)
stopifnot(nrow(poles) == 16L, all(poles$gene %in% ssbmf$genes))
poles$loading <- loadings[match(poles$gene, ssbmf$genes)] / max(abs(loadings))
stopifnot(all(sign(poles$loading) == ifelse(poles$pole == "positive", 1, -1)))
poles$gene <- factor(poles$gene, levels = rev(poles$gene))
poles$pole <- factor(poles$pole, levels = c("positive", "negative"),
                     labels = c("Positive loadings", "Negative loadings"))
pole_plot <- ggplot(poles, aes(loading, gene, fill = pole)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  facet_wrap(vars(pole), scales = "free_y") +
  scale_x_continuous(limits = c(-1, 1)) +
  scale_fill_manual(values = c("#B22254", "#0072B2")) +
  labs(x = "Loading divided by the largest absolute loading", y = NULL) +
  theme_minimal(base_size = 20)
ggsave(file.path(out, "rashid_program2_loadings.png"), pole_plot, width = 13, height = 5.8, dpi = 150)

# External program associations ----
# Match absolute loading correlations, then orient EBMF scores to the
# corresponding SSBMF loadings before estimating hazard ratios per series SD.
ebmf <- readRDS(file.path(base, "s11/fits/size_D4_N2218_w0_f0.rds"))
stopifnot(identical(ssbmf$genes, ebmf$genes))
corr <- cor(ssbmf$state$EF, ebmf$state$EF)
matched <- max.col(abs(corr))
matched_r <- corr[cbind(seq_len(nrow(corr)), matched)]
stopifnot(length(unique(matched)) == 5L, all(abs(matched_r) > 0.99999))

correspondence <- as.data.frame(as.table(corr))
names(correspondence) <- c("SSBMF", "EBMF", "r")
correspondence$SSBMF <- factor(rep(1:5, 5), levels = 5:1)
correspondence$EBMF <- factor(rep(1:5, each = 5))
corr_plot <- ggplot(correspondence, aes(EBMF, SSBMF, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 7) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D",
                       limits = c(-1, 1), name = "Loading correlation") +
  labs(x = "EBMF program", y = "SSBMF program") +
  theme_minimal(base_size = 20) + theme(panel.grid = element_blank())
ggsave(file.path(out, "rashid_program_correspondence.png"), corr_plot,
       width = 12, height = 5.8, dpi = 150)

if ("--curves-only" %in% commandArgs(trailingOnly = TRUE)) quit(save = "no")

cfg <- yaml::read_yaml("config/globals.yml")
source("results/benchmark_sim/benchmark_helpers.R")
source("code/preprocess_desurv.R")
expected <- read.csv(file.path(base, "prelim_ch4/external_program_direction.csv"))
stopifnot(nrow(expected) == length(cohorts) * length(programs),
          !anyDuplicated(expected[c("cohort", "program")]))
comparison <- lapply(names(cohorts), function(cohort) {
  message("Projecting the saved fits in ", cohort)
  raw <- load_pdac_raw(cohort, PDAC_DATA_ROOT)
  pre <- preprocess_desurv_cohort(raw$Y, raw$gene_names, top_n = NULL,
                                  log_transform = PLATFORM_LOG_TRANSFORM[[cohort]],
                                  cohort_name = cohort, rank_transform = FALSE,
                                  per_platform_standardize = TRUE)
  y <- matrix(0, raw$n, length(ssbmf$genes))
  hit <- match(ssbmf$genes, pre$gene_names)
  y[, !is.na(hit)] <- pre$Y[, hit[!is.na(hit)], drop = FALSE]
  cache <- scores[scores$cohort == cohort, ]
  stopifnot(isTRUE(all.equal(raw$time, cache$time)), all(raw$status == cache$event),
            max(abs(y %*% ssbmf$state$EF - as.matrix(cache[paste0("Z", 1:5)]))) < 1e-8)
  rows <- expected[expected$cohort == cohort, ]
  z0 <- sweep(y %*% ebmf$state$EF[, matched, drop = FALSE], 2, sign(matched_r), "*")
  hr <- vapply(rows$program, function(k) {
    d <- data.frame(time = cache$time, event = cache$event, score = as.numeric(scale(z0[, k])))
    fit <- summary(coxph(Surv(time, event) ~ score, data = d))
    stopifnot(fit$n == nrow(d), fit$nevent == sum(d$event))
    unname(fit$conf.int[1, c("exp(coef)", "lower .95", "upper .95")])
  }, numeric(3))
  cbind(rows, ebmf_hr = hr[1, ], ebmf_lo = hr[2, ], ebmf_hi = hr[3, ])
})
comparison <- do.call(rbind, comparison)
stopifnot(all(comparison$ebmf_lo < comparison$ebmf_hr & comparison$ebmf_hr < comparison$ebmf_hi))
comparison$abs_difference <- abs(comparison$hr - comparison$ebmf_hr)
write.csv(comparison, file.path(out, "rashid_program_hr_comparison.csv"), row.names = FALSE)
agreement <- all(round(comparison$hr, 2) == round(comparison$ebmf_hr, 2))
print(comparison, row.names = FALSE)
cat("Maximum absolute HR difference:", max(comparison$abs_difference),
    "\nAgreement at two decimal places:", agreement, "\n")

plot_data <- transform(comparison, fit = "SSBMF")
if (!agreement) {
  plot_data <- rbind(plot_data, transform(comparison, fit = "EBMF",
                                        hr = ebmf_hr, lo = ebmf_lo, hi = ebmf_hi))
}
plot_data$series <- factor(cohorts[plot_data$cohort], levels = rev(cohorts))
plot_data$program <- factor(paste("Program", plot_data$program), levels = paste("Program", programs))
hr_plot <- ggplot(plot_data, aes(hr, series, colour = fit, shape = fit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.14, linewidth = 0.8,
                position = position_dodge(0.5), orientation = "y") +
  geom_point(size = 4.2, position = position_dodge(0.5)) +
  facet_wrap(vars(program)) +
  scale_colour_manual(values = c(SSBMF = "#17365B", EBMF = "#9D5500")) +
  scale_shape_manual(values = c(SSBMF = 16, EBMF = 17)) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2.5)) +
  labs(x = "Unadjusted hazard ratio per cohort SD (95% CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_minimal(base_size = 19) +
  theme(panel.grid.minor = element_blank(), legend.position = if (agreement) "none" else "bottom",
        strip.text = element_text(face = "bold"))
ggsave(file.path(out, "rashid_external_program_hr.png"), hr_plot, width = 13, height = 5.8, dpi = 150)
