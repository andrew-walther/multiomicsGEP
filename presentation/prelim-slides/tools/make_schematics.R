# ============================================================
# Script: make_schematics.R
# Purpose: Build the expression, fitting and simulation diagrams for Part III.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: base R and Cairo
# Run from the repository root: Rscript presentation/prelim-slides/tools/make_schematics.R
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
#' @param draw Zero-argument function that creates the schematic.
#' @return Invisibly, NULL. Writes PDF and PNG into figures/.
#' @examples
#' \dontrun{save_schematic("example", function() text(50, 20, "Example"))}
save_schematic <- function(stem, draw) {
  for (extension in c("pdf", "png")) {
    path <- file.path(figures, paste0(stem, ".", extension))
    if (extension == "pdf") {
      pdf_device <- if (base_devices) pdf else cairo_pdf
      pdf_device(path, width = 11.5, height = 5.0, pointsize = 14)
    } else {
      png(path, width = 11.5, height = 5.0, units = "in", res = 180,
          type = if (base_devices) "quartz" else "cairo", pointsize = 14)
    }
    stopifnot(dev.cur() != 1L)
    tryCatch({
      par(mar = rep(0, 4), family = "sans", col = navy, fg = navy)
      plot.new()
      plot.window(c(0, 100), c(0, 45), xaxs = "i", yaxs = "i")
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

# Export ----

save_schematic("schematic_expression_program", draw_expression_program)
save_schematic("schematic_two_step_vs_joint", draw_workflows)
save_schematic("schematic_simulation_design", draw_simulation)
