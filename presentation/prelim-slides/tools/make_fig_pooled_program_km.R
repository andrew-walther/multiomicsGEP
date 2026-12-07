# ============================================================
# Script: make_fig_pooled_program_km.R
# Purpose: Save pooled external Kaplan-Meier curves for Programs 2 and 4 with cohort-stratified log-rank and Schoenfeld tests.
# Author: Andrew Walther
# Created: 2026-12-02
# Dependencies: survival, ggplot2, patchwork
# Run: Rscript presentation/prelim-slides/tools/make_fig_pooled_program_km.R   (from the repository root)
# ============================================================
# Input: the saved external patient scores (git-ignored, data/) and the rank-5 SSBMF fit
# whose coefficients fix each program's adverse direction. Output: one PNG; the test results are printed.

suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
  library(patchwork)
})
months <- seq(0, 60, 12)
groups <- c("Lower risk", "Higher risk")
colours <- setNames(c("#006878", "#B34226"), groups)
patterns <- setNames(c("solid", "dotdash"), groups)

#' Split patients at each series' median of a program score signed by its training coefficient.
#' @param k Integer program index (1 to 5).
#' @param scores Data frame with cohort, survival outcome and program scores.
#' @param beta Numeric training coefficients by program.
#' @param prefix Prefix of the program score columns.
#' @return Data frame of the scores with a factor `group`; "Higher risk" is the adverse direction.
#' @examples
#' d <- data.frame(cohort = c("A", "A"), Z1 = c(-1, 2))
#' split_program(1, d, -1)
split_program <- function(k, scores, beta, prefix = "Z") {
  d <- scores
  signed <- sign(beta[k]) * d[[paste0(prefix, k)]]
  stopifnot(beta[k] != 0)
  d$group <- factor(groups[1 + as.integer(signed > ave(signed, d$cohort, FUN = median))], levels = groups)
  d
}

#' Test the median split: cohort-stratified log-rank, stratified Cox hazard ratio and Schoenfeld test.
#' @param d Data frame from split_program().
#' @param donor_cluster Use a robust Cox variance clustered on `donor_id`.
#' @return One-row data frame with the hazard ratio (higher vs lower risk), its 95% CI and the two p-values.
#' @examples
#' \\dontrun{test_split(split_program(1, scores, beta))}
test_split <- function(d, donor_cluster = FALSE) {
  lr <- survdiff(Surv(time, event) ~ group + strata(cohort), data = d)
  cx <- coxph(Surv(time, event) ~ group + strata(cohort), data = d)
  zph <- cox.zph(cx, transform = "km")
  if (donor_cluster) {
    stopifnot(length(d$donor_id) == nrow(d), !anyNA(d$donor_id))
    cx <- coxph(Surv(time, event) ~ group + strata(cohort), data = d, cluster = donor_id)
  }
  ci <- exp(confint(cx))
  data.frame(hr = unname(exp(coef(cx))), lo = ci[1], hi = ci[2],
             logrank_p = pchisq(lr$chisq, df = 1, lower.tail = FALSE),
             schoenfeld_p = unname(zph$table["group", "p"]))
}

#' Format a p-value for the pooled survival curves.
#' @param p A numeric p-value.
#' @return A character label.
#' @examples
#' fmt_p(0.01)
fmt_p <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)

#' Draw one pooled Kaplan-Meier panel with numbers at risk and test results.
#' @param d Data frame with `group` (factor of `groups`), time, event and cohort.
#' @param heading Panel title.
#' @param subtitle Optional line under the title that says how the groups were defined.
#' @param donor_cluster Use a robust Cox variance clustered on `donor_id`.
#' @param label_size Text size for the at-risk counts and curve annotation.
#' @return A ggplot object with tests and monthly KM summaries in its attributes.
#' @examples
#' \dontrun{km_panel(split_program(1, scores, beta), "Program 1")}
km_panel <- function(d, heading, subtitle = NULL, donor_cluster = FALSE, label_size = 8.5) {
  tests <- test_split(d, donor_cluster)
  fit_km <- survfit(Surv(time, event) ~ group, data = d)
  curve <- do.call(rbind, lapply(seq_along(groups), function(i) {
    s <- summary(fit_km, extend = TRUE)
    idx <- as.character(s$strata) == paste0("group=", groups[i]) & s$time <= max(months)
    data.frame(group = groups[i], month = c(0, s$time[idx]), survival = c(1, s$surv[idx]))
  }))
  curve$group <- factor(curve$group, levels = groups)
  risk <- expand.grid(group = groups, month = months)
  risk$n <- mapply(function(g, t) sum(d$group == g & d$time >= t), risk$group, risk$month)
  risk$y <- -0.14 - 0.16 * match(risk$group, groups)
  label <- if (donor_cluster) {
    sprintf("HR %.2f (%.2f to %.2f)\nDonor-clustered 95%% CI",
            tests$hr, tests$lo, tests$hi)
  } else {
    sprintf("Hazard ratio %.2f (%.2f to %.2f)\nLog-rank p %s\nSchoenfeld p %s",
            tests$hr, tests$lo, tests$hi, fmt_p(tests$logrank_p), fmt_p(tests$schoenfeld_p))
  }
  p <- ggplot(curve, aes(month, survival, colour = group, linetype = group)) +
    geom_hline(yintercept = seq(0, 1, 0.25), colour = "grey89") +
    geom_step(linewidth = 1) +
    geom_text(data = risk, aes(month, y, label = n, colour = group), inherit.aes = FALSE,
              show.legend = FALSE, size = label_size) +
    geom_text(data = data.frame(month = months), aes(month, y = -0.14, label = month),
              inherit.aes = FALSE, size = label_size) +
    # Row labels sit left of the first count in each row of the table under the axis.
    annotate("text", x = -4.5, y = c(-0.14, risk$y[1:2]), label = c("Months", "Low", "High"),
             colour = c("black", colours), hjust = 1, size = label_size, fontface = "bold") +
    annotate("text", x = 63, y = 0.97, label = label, hjust = 1, vjust = 1, size = label_size - 0.5, lineheight = 1.05) +
    scale_colour_manual(values = colours, breaks = groups, name = NULL) +
    scale_linetype_manual(values = patterns, breaks = groups, name = NULL) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(-6, 65), ylim = c(-0.62, 1.03), expand = FALSE, clip = "off") +
    labs(x = "Time & Count at risk", y = "Survival probability", title = heading, subtitle = subtitle) +
    theme_minimal(base_size = 27) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(),
          plot.title = element_text(face = "bold", size = 30), plot.subtitle = element_text(size = 24),
          axis.title.y = element_text(hjust = 0.88),  # center the title over the curves, not the count table
          legend.position = "bottom")
  attr(p, "tests") <- cbind(n = nrow(d), events = sum(d$event), high = sum(d$group == "Higher risk"), tests)
  monthly <- summary(fit_km, times = months, extend = TRUE)
  attr(p, "monthly") <- data.frame(group = sub("^group=", "", monthly$strata), month = monthly$time,
                                    n = monthly$n.risk, survival = monthly$surv)
  p
}

if (sys.nframe() == 0L) {
  base <- "results/benchmark_sim/outputs/k5_working_2026-11-12"
  out <- "presentation/prelim-slides/figures"
  scores <- readRDS("data/k5_working_2026-11-12/external_patient_scores_ws1.rds")
  fit <- readRDS(file.path(base, "s11/fits/size_D4_N2218_w1_f0.rds"))
  beta <- fit$state$EBeta
  stopifnot(length(beta) == 5L, nrow(scores) == 616L, !anyNA(scores[c("time", "event", paste0("Z", 1:5))]),
            isTRUE(all.equal(drop(as.matrix(scores[paste0("Z", 1:5)]) %*% beta), scores$risk)))

  p2 <- km_panel(split_program(2, scores, beta), "Program 2 (protective)", "Higher risk = below-median Program 2 score")
  p4 <- km_panel(split_program(4, scores, beta), "Program 4 (adverse)", "Higher risk = above-median Program 4 score")
  combined <- (p2 | p4) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  png_file <- file.path(out, "rashid_pooled_program_km.png")
  ggsave(png_file, combined, width = 18.4, height = 8.4, dpi = 150)

  # Overall risk score with the training cutpoint ----
  # The saved scores are centered within each series. The training cutpoint (0.618 training SD of the
  # overall score, cutpoints.csv) is applied in raw units between the 128th and 129th largest scores; the
  # per-series high-risk counts of the saved fixed-cutpoint run must be reproduced exactly.
  at_risk <- read.csv(file.path(base, "prompt7_desurv_style/at_risk.csv"))
  expected <- subset(at_risk, model == "w1" & month == 0 & high == 1)
  expected <- setNames(expected$n, expected$cohort)
  sorted <- sort(scores$risk, decreasing = TRUE)
  threshold <- mean(sorted[128:129])
  risk_data <- scores
  risk_data$group <- factor(groups[1 + as.integer(risk_data$risk > threshold)], levels = groups)
  got <- table(risk_data$cohort[risk_data$group == "Higher risk"])
  stopifnot(all(got[names(expected)] == expected), sum(got) == 128L)
  p_risk <- km_panel(risk_data, "Overall SSBMF risk score", "Higher risk = above the training cutpoint")
  ggsave(file.path(out, "rashid_pooled_risk_km.png"), p_risk, width = 11, height = 8.4, dpi = 150)

  results <- rbind(cbind(item = "Program 2", attr(p2, "tests")), cbind(item = "Program 4", attr(p4, "tests")),
                   cbind(item = "Overall risk", attr(p_risk, "tests")))
  cat("Wrote", normalizePath(png_file), "\n")
  print(results)
}
