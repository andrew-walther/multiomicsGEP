# ============================================================
# Script: make_schematics.R
# Purpose: Build the Part III biology, modeling and simulation diagrams.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: base R and Cairo
# Run from the repository root: Rscript presentation/prelim-slides/tools/make_schematics.R
# Append --expanded-only to rebuild just the figures added for the expanded deck.
# On macOS without XQuartz, append --base-devices to use PDF and Quartz PNG.
# ============================================================

# Sources and visual settings ----

figures <- "presentation/prelim-slides/figures"
base_devices <- "--base-devices" %in% commandArgs(trailingOnly = TRUE)
literature_review <- paste0(
  "../bios-dissertation/prelim/literature-review/draft/",
  "literature-review-draft.qmd"
)
# The literature review cites SEER for the estimate across pancreatic cancers.
survival_pattern <- "five-year relative survival of ([0-9.]+) percent"
survival_line <- grep(
  survival_pattern, readLines(literature_review, warn = FALSE), value = TRUE
)
stopifnot(length(survival_line) == 1L)
survival_label <- paste0(
  sub(paste0(".*", survival_pattern, ".*"), "\\1", survival_line), "%"
)

metrics <- read.csv(file.path(
  "results/benchmark_sim/outputs/yfb_near_threshold_k5_2026-11-19",
  "metrics.csv"
))
# One arm supplies one true-risk concordance per simulated dataset.
two_step <- subset(metrics, arm == "twostep")
strength <- c("real_like", "realistic", "middle", "strong")
oracle_c <- tapply(two_step$oracle_c, two_step$strength, mean)[strength]
variance_share <- sort(unique(two_step$share))
settings <- with(two_step, table(share, strength))
datasets_per_setting <- unique(as.vector(settings))
stopifnot(length(variance_share) == 3L, !anyNA(oracle_c),
          all(settings > 0), length(datasets_per_setting) == 1L,
          !anyDuplicated(two_step[c("share", "strength", "seed")]))
share_label <- paste0(100 * variance_share, "%")
message("Mean true-risk C by survival strength:")
print(round(oracle_c, 3))

# True risk score SD by survival setting. The three rescaled settings fix the
# SD in the simulation script; the strongest setting keeps the generator's
# coefficient, so its SD is computed from the generated training data.
sim_script <- "results/benchmark_sim/run_yfb_near_threshold.R"
eval(parse(text = grep("^S14_RISK_SD <-", readLines(sim_script), value = TRUE)))
suppressMessages({
  source("results/benchmark_sim/run_yfb_survival_weight_p2000.R")
  s9_load()
})
strongest_sd <- unlist(lapply(variance_share, function(share) {
  vapply(unique(two_step$seed), function(seed) {
    sd(yfb_decision_data(seed, 2000L, share, truth_mode = "shared")$training_eta)
  }, numeric(1))
}))
risk_sd <- c(S14_RISK_SD[c("real_like", "realistic", "middle")],
             strong = NA_real_)
risk_sd_label <- c(sprintf("%.1f", risk_sd[1:3]),
                   sprintf("%.1f to %.1f", min(strongest_sd), max(strongest_sd)))
# Hazard ratio for a patient one SD above the mean true risk score.
hr_label <- c(sprintf("%.1f", exp(risk_sd[1])), sprintf("%.1f", exp(risk_sd[2])),
              sprintf("%.0f", exp(risk_sd[3])),
              sprintf("%s to %s", format(round(exp(min(strongest_sd)), -1), big.mark = ","),
                      format(round(exp(max(strongest_sd)), -2), big.mark = ",")))
stopifnot(!anyNA(risk_sd[1:3]), length(strongest_sd) == 30L)
message("True risk score SD and hazard ratio per SD:")
print(rbind(risk_sd_label, hr_label))

# Blues match the deck theme. Orange distinguishes the negative pole.
navy <- "#13294B"
blue <- "#34688D"
blue_light <- "#E4F1FA"
gray <- "#4E5A68"
gray_light <- "#F4F5F6"
orange <- "#9B532E"
orange_light <- "#FAEBE1"
line <- "#CBD5DF"

# Figure helpers ----

#' Draw the same schematic on a Cairo PDF and PNG canvas.
#' @param stem Character file name without the extension.
#' @param height Numeric canvas height in inches; the y axis spans 9 units per inch.
#' @param draw Zero-argument function that creates the schematic.
#' @return Invisibly, NULL. Writes PDF and PNG into figures/.
#' @examples
#' \dontrun{save_schematic("example", function() text(50, 20, "Example"))}
save_schematic <- function(stem, draw, height = 5.0) {
  for (extension in c("pdf", "png")) {
    path <- file.path(figures, paste0(stem, ".", extension))
    if (extension == "pdf") {
      pdf_device <- if (base_devices) pdf else cairo_pdf
      pdf_device(path, width = 11.5, height = height, pointsize = 14)
    } else {
      png(path, width = 11.5, height = height, units = "in", res = 180,
          type = if (base_devices) "quartz" else "cairo", pointsize = 14)
    }
    stopifnot(dev.cur() != 1L)
    tryCatch({
      par(mar = rep(0, 4), family = "sans", col = navy, fg = navy)
      plot.new()
      plot.window(c(0, 100), c(0, 9 * height), xaxs = "i", yaxs = "i")
      draw()
    }, finally = dev.off())
  }
  invisible(NULL)
}

#' Add a labeled process box.
#' @param x,y Numeric coordinates for the center.
#' @param label Character box label. Use line breaks as needed.
#' @param width Numeric horizontal span.
#' @param fill Character background color.
#' @return Invisibly, NULL. Adds the box to the active schematic.
#' @examples
#' \dontrun{process_box(50, 20, "Expression", 25, blue_light)}
process_box <- function(x, y, label, width, fill = gray_light) {
  rect(x - width / 2, y - 3.3, x + width / 2, y + 3.3,
       col = fill, border = line, lwd = 1.5)
  text(x, y, label, col = navy, font = 2, cex = 1.22)
  invisible(NULL)
}

# III.1 Expression program ----

#' Draw the program poles and patient scores beside the SEER estimate.
#' @return Invisibly, NULL. Draws on the active schematic.
#' @examples
#' \dontrun{save_schematic("schematic_expression_program", draw_expression_program)}
draw_expression_program <- function() {
  text(15, 26.7, survival_label, cex = 3.9, font = 2)
  text(15, 19.4, "five-year relative survival,\npancreatic cancer",
       col = gray, cex = 1.12)
  segments(30, 10, 30, 38.5, col = line, lwd = 1.5)

  # This is a schematic expression matrix. Colored cells mark loading poles;
  # they do not show observed patient expression values.
  columns <- seq(44, 73, length.out = 9)
  rows <- seq(27, 11, length.out = 5)
  for (column in seq_along(columns)) {
    fill <- rep(gray_light, length(rows))
    if (column %in% 2:3) fill <- blue_light
    if (column %in% 7:8) fill <- orange_light
    rect(columns[column] - 1.8, rows - 2, columns[column] + 1.8, rows + 2,
         col = fill, border = line)
  }
  text(58.5, 41, "Genes", cex = 1.2, font = 2)
  text(37, 19, "Patients", cex = 1.13, srt = 90)
  text(mean(columns[2:3]), 34, "Positive pole", col = blue, cex = 1.09)
  text(mean(columns[7:8]), 34, "Negative pole", col = orange, cex = 1.09)
  segments(columns[2] - 1.6, 31, columns[3] + 1.6, 31, col = blue, lwd = 2.5)
  segments(columns[7] - 1.6, 31, columns[8] + 1.6, 31, col = orange, lwd = 2.5)

  # Bars show one hypothetical signed score per patient on a common scale.
  text(87, 34, "Program score", cex = 1.16, font = 2)
  segments(87, 8.8, 87, 29.2, col = line, lwd = 1.5)
  scores <- c(5.5, -2.8, 2.5, 6.2, -4.2)
  segments(87, rows, 87 + scores, rows,
           col = ifelse(scores > 0, blue, orange), lwd = 8)
  text(50, 3.4, "A program is a set of genes that vary together. Each patient has a score.",
       cex = 1.29)
}

# III.2 Two-step pipeline versus joint fit ----

#' Draw the two-step and joint workflows.
#' @return Invisibly, NULL. Draws on the active schematic.
#' @examples
#' \dontrun{save_schematic("schematic_two_step_vs_joint", draw_workflows)}
draw_workflows <- function() {
  text(50, 41, "Step 1 factor expression, then Step 2 Cox model on the scores",
       font = 2, cex = 1.44)
  process_box(12.5, 31.5, "Expression", 19)
  process_box(36.5, 31.5, "Factorization", 19, blue_light)
  process_box(61.5, 31.5, "Scores", 17)
  process_box(86.5, 31.5, "Cox model", 19, blue_light)
  arrows(c(22, 46, 70), 31.5, c(27, 53, 77), 31.5,
         length = 0.09, col = gray, lwd = 2)

  segments(36.5, 24.2, 36.5, 27.5, col = orange, lwd = 2, lty = 2)
  segments(35.4, 27.5, 37.6, 27.5, col = orange, lwd = 2.5)
  text(36.5, 22.2, "Survival does not guide which programs step 1 finds.",
       cex = 1.15, col = orange)
  segments(3, 17.8, 97, 17.8, col = line, lwd = 1.5)

  text(50, 13.3, "Joint: one fit uses expression and survival",
       font = 2, cex = 1.44)
  process_box(25, 4.7, "Expression", 19)
  process_box(49, 4.7, "Survival", 19)
  process_box(83, 4.7, "Joint fit", 21, blue_light)
  arrows(58.5, 4.7, 72.5, 4.7, length = 0.09, col = gray, lwd = 2)
  segments(34.5, 3.4, 37.3, 3.4, col = gray, lwd = 1.5)
  segments(37.3, 3.4, 37.3, 0.65, col = gray, lwd = 1.5)
  segments(37.3, 0.65, 67, 0.65, col = gray, lwd = 1.5)
  segments(67, 0.65, 67, 3.35, col = gray, lwd = 1.5)
  arrows(67, 3.35, 72.5, 3.35, length = 0.09, col = gray, lwd = 1.5)
}

# III.6 Simulation design ----

#' Draw the simulation program panels and crossed design.
#' @return Invisibly, NULL. Draws on the active schematic.
#' @examples
#' \dontrun{save_schematic("schematic_simulation_design", draw_simulation)}
draw_simulation <- function() {
  process_box(21, 38.9, "Program 1", 25)
  process_box(50, 38.9, "Program 2", 25)
  process_box(79, 38.9, "Program 3 · prognostic", 25, blue_light)

  segments(50, 15, 50, 30.3, col = line, lwd = 1.5)
  text(25, 28.7, "How much expression variation?", font = 2, cex = 1.45)
  text(25, 23.9, "Share explained by the prognostic program", cex = 1.05)
  text(25, 18.9, paste(share_label, collapse = "  ·  "), cex = 1.36)

  text(75, 28.7, "How strong is the survival association?", font = 2, cex = 1.45)
  text(75, 23.9, "Concordance of the true simulated risk score", cex = 1.05)
  text(75, 18.9, paste(sprintf("%.2f", oracle_c), collapse = "  ·  "), cex = 1.36)

  text(50, 11.6, sprintf("Cross the two factors: %d settings, %d datasets per setting.",
                         length(settings), datasets_per_setting), font = 2, cex = 1.19)
  text(50, 4, expression(paste(
    "Compare supervised fit (", w[S] == 1, ") with two-step fit (",
    w[S] == 0, " factorization, then Cox)."
  )), cex = 1.28)
}

# Expanded Part III diagrams ----

score_green <- "#277A6A"
purple <- "#765995"
# Colors of arbitrary tiles identify the matrix or assay. They do not encode estimates.

#' Draw a compact schematic matrix centered at a coordinate.
#' @param x,y Numeric coordinates of the matrix center.
#' @param nr,nc Integer numbers of schematic rows and columns.
#' @param color Character base color to mix with white.
#' @param dx,dy Numeric tile spacing in canvas units.
#' @return Invisibly, NULL. Draws only on the current device.
#' @examples
#' \dontrun{draw_matrix(10, 20, 4, 6, blue)}
draw_matrix <- function(x, y, nr, nc, color, dx = 1.5, dy = 1.5) {
  cells <- expand.grid(r = seq_len(nr), c = seq_len(nc))
  left <- x + (cells$c - (nc + 1) / 2) * dx - dx / 2
  bottom <- y + ((nr + 1) / 2 - cells$r) * dy - dy / 2
  palette <- colorRampPalette(c("#FFFFFF", color))(6)
  shade <- (3 * cells$r + 7 * cells$c + cells$r * cells$c) %% 5 + 2L
  rect(left, bottom, left + dx, bottom + dy,
       col = palette[shade], border = "white", lwd = 0.8)
  invisible(NULL)
}

#' Illustrate one bulk measurement with three sources of RNA.
#' @return Invisibly, NULL. Draws only on the current device.
#' @examples
#' \dontrun{save_schematic("schematic_bulk_expression", draw_bulk_expression)}
draw_bulk_expression <- function() {
  text(23, 42, "Pancreatic tumor sample", cex = 1.65, font = 2)
  text(78, 42, "Bulk RNA measurement", cex = 1.65, font = 2)

  # The symbols distinguish cell types. The number of symbols is illustrative.
  polygon(c(4, 8, 18, 33, 43, 43, 35, 19, 8, 4),
          c(26, 34, 37, 36, 29, 16, 11, 10, 13, 20),
          col = "#F7F9FC", border = line, lwd = 2)
  symbols(c(10, 15, 15, 20, 24, 25, 30, 31), c(23, 28, 19, 24, 30, 16, 25, 32),
          circles = rep(1, 8), inches = 0.14, add = TRUE, bg = blue, fg = "white")
  symbols(c(13, 20, 25, 35, 37), c(15, 32, 23, 18, 27),
          squares = rep(1, 5), inches = 0.14, add = TRUE, bg = score_green, fg = "white")
  points(c(10, 18, 29, 33, 39), c(30, 14, 20, 13, 22),
         pch = 24, bg = purple, col = "white", cex = 3.1)
  points(c(4.7, 4.7, 4.7), c(8, 4.9, 1.8), pch = c(21, 22, 24),
         bg = c(blue, score_green, purple), col = "white", cex = 2.1)
  text(7, c(8, 4.9, 1.8), c("Malignant epithelial cells", "Fibroblasts", "Immune cells"),
       adj = 0, cex = 1.25)

  arrows(45.5, 24, 57, 24, col = gray, lwd = 3, length = 0.12)
  text(51.2, 27.3, "Pool RNA", cex = 1.25)
  draw_matrix(78, 24, 1, 9, blue, dx = 4, dy = 5.5)
  text(78, 31.3, "Genes", cex = 1.25, font = 2)
  text(78, 15.8, "One row per sample (tumor)", cex = 1.42, font = 2)
}

#' Illustrate how a signed gene program assigns a score to each patient.
#' @return Invisibly, NULL. Draws only on the current device.
#' @examples
#' \dontrun{save_schematic("rashid_program_expanded", draw_program_expanded)}
draw_program_expanded <- function() {
  text(23, 42, "Gene loadings", cex = 1.66, font = 2)
  text(23, 37.4, "Which genes define the program?", cex = 1.28)
  text(74, 42, "Patient scores", cex = 1.66, font = 2)
  text(74, 37.4, "Where does each tumor lie?", cex = 1.28)
  segments(45, 4, 45, 34, col = line, lwd = 2)
  # Bar lengths and patient positions are synthetic.
  weights <- c(-13.4, -10.2, -7.8, 7, 10.7, 14.3)
  y <- c(29, 25.5, 22, 16, 12.5, 9)
  segments(27, 7, 27, 31.4, col = line, lwd = 2)
  segments(27, y, 27 + weights, y, col = rep(c(orange, blue), each = 3), lwd = 12)
  text(18.6, 32.4, "Basal-like genes", cex = 1.18, col = orange)
  text(35.7, 17.5, "Classical-like genes", cex = 1.18, col = blue)
  text(27, 3.9, "Zero loading", cex = 1.08, col = gray)

  segments(55, 21, 94, 21, col = gray, lwd = 2)
  segments(c(55, 74.5, 94), 20.3, c(55, 74.5, 94), 21.7, col = gray, lwd = 2)
  positions <- c(57.8, 63.6, 69.2, 72.4, 76.8, 80.1, 89.7, 92.6)
  points(positions, rep(21, length(positions)), pch = 21, cex = 2.4,
         bg = ifelse(positions < 74.5, orange, blue), col = "white", lwd = 1.3)
  text(55.5, 14.8, "More basal-like", cex = 1.27, col = orange, adj = 0)
  text(94, 14.8, "More classical-like", cex = 1.27, col = blue, adj = 1)
  text(74, 7.5, "One dot per tumor", cex = 1.25, col = gray)
  text(74, 3.6, "Illustrative values", cex = 1.04, col = gray)
}

#' Compare the rank-matched two-step and joint fits using aligned inputs.
#' @return Invisibly, NULL. Draws only on the current device.
#' @examples
#' \dontrun{save_schematic("rashid_matrix_workflow", draw_matrix_workflow)}
draw_matrix_workflow <- function() {
  rect(0.8, 24, 99.2, 44.5, col = "#F8FAFC", border = line)
  rect(0.8, 0.5, 99.2, 22, col = "#F3F8FC", border = line)
  text(3, c(41.2, 18.8), c("EBMF followed by a Cox fit", "SSBMF"),
       cex = 1.55, font = 2, adj = 0)
  for (y in c(34, 11.6)) {
    draw_matrix(8.2, y, 4, 7, blue)
    draw_matrix(29, y, 4, 3, score_green)
    draw_matrix(42.5, y, 7, 3, blue, dy = 0.8)
    draw_matrix(65, y, 4, 3, blue)
    draw_matrix(89, y, 3, 1, orange)
    text(c(8.2, 29, 42.5, 65, 89), y - 5.1,
         expression("Expression Y", "Weights L", "Loadings F", "Projection YF",
                    paste("Cox coefficients ", beta)),
         cex = 1.21, font = 2)
    arrows(c(14.7, 46, 69), y, c(24.7, 61, 86.2), y, col = gray, lwd = 2, length = 0.10)
    text(35.75, y + 0.1, "and", cex = 1.10, col = gray)
    text(77, y + 4.8, "Survival time and event", cex = 1.20, col = orange)
    arrows(77, y + 2, 77, y + 0.2, col = orange, lwd = 2, length = 0.10)
  }
  text(50.3, 25.95, "Cox step uses fixed F", cex = 1.22, col = gray)
  # The Cox projection depends on F, while L updates through reconstruction.
  segments(77, 11.6, 77, 3.4, col = orange, lwd = 2, lty = 2)
  segments(77, 3.4, 49.5, 3.4, col = orange, lwd = 2, lty = 2)
  segments(49.5, 3.4, 49.5, 9.1, col = orange, lwd = 2, lty = 2)
  arrows(49.5, 9.1, 45, 9.1, col = orange, lwd = 2, lty = 2, length = 0.10)
  text(61.5, 2.0, "Survival can update F", col = orange, cex = 1.2, font = 2)
}

#' Draw the expression-variance and survival settings of the simulation.
#' @return Invisibly, NULL. Draws only on the current device.
#' @examples
#' \dontrun{save_schematic("rashid_threshold_design", draw_threshold_design, height = 4.4)}
draw_threshold_design <- function() {
  # Left column: the three true programs stacked; right: survival settings.
  box <- function(y, label, note, fill, note_col, note_font = 1) {
    rect(3.2, y - 3.9, 30.8, y + 3.9, col = fill, border = line, lwd = 1.5)
    text(17, y + 1.2, label, font = 2, cex = 1.1)
    text(17, y - 1.9, note, cex = 0.98, col = note_col, font = note_font)
  }
  # One outer box groups the three true programs with the planted share.
  rect(1, 0.6, 33, 38.8, col = "white", border = line, lwd = 1.5)
  box(33.6, "Program 1", "No survival effect", gray_light, gray)
  box(24.6, "Program 2", "No survival effect", gray_light, gray)
  box(15.6, "Planted prognostic program", "Survival-associated program",
      blue_light, blue, 2)
  text(17, 8.2, "Share of expression variance", cex = 1.0, font = 2)
  text(17, 4.3, paste(share_label, collapse = "  \u00b7  "), cex = 1.2, col = blue)

  x <- c(36, 63, 78, 92)
  rect(34, 30.2, 98.5, 38.9, col = blue_light, border = NA)
  text(x[1], 34.5, "Survival association", cex = 1.25, font = 2, adj = 0)
  text(x[-1], 34.5, c("True risk\nscore SD", "Hazard ratio\nper SD", "True-risk C"),
       cex = 1.2, font = 2)
  y <- c(25.8, 19.8, 13.8, 7.8)
  for (i in seq_along(y)) {
    if (i %% 2L == 1L) {
      rect(34, y[i] - 3.0, 98.5, y[i] + 3.0, col = gray_light, border = NA)
    }
    # A fixed vertical adjustment keeps rows level whether or not the text has descenders.
    text(x[1], y[i], c("Realistic survival", "Moderate", "Strong", "Very strong")[i],
         cex = 1.3, adj = c(0, 0.35))
    text(x[-1], y[i], c(risk_sd_label[i], hr_label[i], sprintf("%.2f", oracle_c[i])),
         cex = 1.3, adj = c(0.5, 0.35))
  }
  segments(34, 4.6, 98.5, 4.6, col = line)
  text(66, 2.2, sprintf("%d settings \u00b7 %d simulated datasets per setting",
       length(settings), datasets_per_setting), cex = 1.2, font = 2)
}

#' Show two matched modalities sharing scores but keeping separate loadings and priors.
#' @return Invisibly, NULL. Draws only on the current device.
#' @examples
#' \dontrun{save_schematic("schematic_multimodal_extension", draw_multimodal_extension)}
draw_multimodal_extension <- function() {
  text(30, 42, "Reconstruction by modality", cex = 1.63, font = 2)
  text(80, 42, "One Cox risk score", cex = 1.63, font = 2)
  segments(61, 5, 61, 39, col = line, lwd = 2)
  for (i in 1:2) {
    y <- c(29, 13)[i]
    assay_color <- c(blue, purple)[i]
    draw_matrix(10, y, 4, c(6, 8)[i], assay_color, dx = 1.7, dy = 1.9)
    draw_matrix(30, y, 4, 3, score_green, dx = 1.8, dy = 1.9)
    draw_matrix(49, y, 3, c(6, 8)[i], assay_color, dx = 1.65, dy = 1.9)
    text(20.3, y, expression(phantom(A) %~~% phantom(A)), cex = 1.79, font = 2)
    text(38.7, y, "×", cex = 1.79, font = 2)
    assay_labels <- expression(paste("Expression ", Y[1]), paste("Methylation ", Y[2]))
    loading_labels <- expression(paste("Gene loadings ", F[1]^T), paste("CpG loadings ", F[2]^T))
    text(10, y - 6.2, assay_labels[i], cex = 1.25, font = 2)
    text(30, y - 6.2, "Same L", cex = 1.25, font = 2)
    text(49, y - 6.2, loading_labels[i], cex = 1.25, font = 2)
    text(49, y - 9.7, "Separate point-Laplace prior", cex = 1.06, col = gray)
  }
  process_box(80, 30, "Add the projections", 30, blue_light)
  text(80, 23.4, expression(Z == Y[1] * F[1] + Y[2] * F[2]), cex = 1.63)
  arrows(80, 20.5, 80, 16.8, col = orange, lwd = 2, length = 0.10)
  process_box(80, 12.4, "Apply Cox coefficients", 30, orange_light)
  text(80, 5.4, expression(eta == Z * beta), cex = 1.63)
}

#' Draw the training and external expression preprocessing sequence.
#' Two lanes read left to right: the training cohorts fix the gene list and
#' the external series reuse it.
#' @return Invisibly NULL; draws the sequence on the current device.
#' @examples
#' \dontrun{save_schematic("rashid_preprocessing", draw_preprocessing)}
draw_preprocessing <- function() {
  dat <- readRDS("data/yfb_supervised_real_2026-11-04.rds")
  fit <- readRDS("results/benchmark_sim/outputs/k5_working_2026-11-12/s11/fits/size_D4_N2218_w1_f0.rds")
  stopifnot(length(dat$sets$size3000) == 3000L, length(dat$d4) == 2218L,
            setequal(dat$d4, fit$genes), !anyDuplicated(fit$genes))
  n_screen <- format(length(dat$sets$size3000), big.mark = ",")
  n_genes <- format(length(dat$d4), big.mark = ",")
  nl <- intToUtf8(10)
  x <- c(13.5, 37.5, 62.5, 86.5)
  half_width <- 10.8
  draw_lane <- function(y, title, headings, detail, shaded) {
    text(2, y + 9.6, title, font = 2, cex = 1.4, adj = 0, col = blue)
    for (i in seq_along(x)) {
      rect(x[i] - half_width, y - 7, x[i] + half_width, y + 7,
           col = if (i %in% shaded) blue_light else gray_light,
           border = line, lwd = 1.5)
      text(x[i], y + 4.2, headings[i], font = 2, cex = 1.32)
      text(x[i], y - 1.6, detail[i], cex = 1.12)
      if (i < length(x)) {
        arrows(x[i] + half_width + 0.6, y, x[i + 1] - half_width - 0.6, y,
               length = 0.09, lwd = 2, col = gray)
      }
    }
  }
  scale_text <- paste("Scale each gene to", "mean 0, SD 1", "within each cohort", sep = nl)
  draw_lane(
    32.5, "Training cohorts",
    c("Log-transform", "Screen genes", "Intersect", "Standardize"),
    c("RNA-seq cohorts",
      paste("Rank genes by mean", "and by variance. Keep", paste("the", n_screen, "smallest"),
            "rank sums per cohort", sep = nl),
      paste(paste("Retain", n_genes, "genes"), "shared by both", "training cohorts", sep = nl),
      scale_text),
    shaded = 3)
  draw_lane(
    10.5, "External cohorts",
    c("Log-transform", "Standardize", "Restrict", "Zero-fill"),
    c("RNA-seq cohorts",
      scale_text,
      paste(paste("Filter to the", n_genes), "training genes", sep = nl),
      paste("Set missing gene", "expression to 0", "(standardized", "cohort mean)", sep = nl)),
    shaded = 3)
  arrows(x[3], 25.0, x[3], 17.9, length = 0.12, lwd = 3, col = orange)
  text(x[3] + 1.6, 21.5, "gene list", adj = 0, cex = 1.2, font = 2, col = orange)
  invisible(NULL)
}

# Export ----

if (!"--expanded-only" %in% commandArgs(trailingOnly = TRUE)) {
  save_schematic("schematic_expression_program", draw_expression_program)
  save_schematic("schematic_two_step_vs_joint", draw_workflows)
  save_schematic("schematic_simulation_design", draw_simulation)
}
save_schematic("rashid_preprocessing", draw_preprocessing)
save_schematic("schematic_bulk_expression", draw_bulk_expression)
save_schematic("rashid_program_expanded", draw_program_expanded)
save_schematic("rashid_matrix_workflow", draw_matrix_workflow)
save_schematic("rashid_threshold_design", draw_threshold_design, height = 4.4)
save_schematic("schematic_multimodal_extension", draw_multimodal_extension)
