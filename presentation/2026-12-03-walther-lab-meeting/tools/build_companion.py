#!/usr/bin/env python3
# ============================================================
# Script: build_companion.py
# Purpose: Build notes/lab_meeting_dec3_companion.tex (and the PDF) from the speaker
#          notes in rashid_lab_talk.qmd plus hand-written context in this file.
# Author: Andrew Walther
# Created: 2026-12-03
# Dependencies: python3 standard library; pandoc (Markdown to LaTeX); xelatex (TinyTeX)
# ============================================================
"""Usage (from anywhere):

    PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH" python3 tools/build_companion.py

Per-slide scripts and the "Question" answers come straight from the speaker notes in
rashid_lab_talk.qmd, so they stay in step with the deck. The executive summary, the
figure guides, the glossary, the number-source table and the cross-cutting questions are
written below. Every number in the hand-written text appears in the speaker notes or in
the source table at the end, with the file it comes from.
"""
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_notes_view as nv  # noqa: E402

OUT_TEX = nv.HERE / "notes" / "lab_meeting_dec3_companion.tex"


def md2tex(md):
    """Convert a Markdown fragment to LaTeX with pandoc (escapes special characters)."""
    r = subprocess.run(["pandoc", "-f", "markdown", "-t", "latex", "--wrap=none"],
                       input=md, capture_output=True, text=True, check=True)
    return r.stdout.strip()


def inline(md):
    """Inline Markdown to LaTeX (strips the paragraph wrapper)."""
    return md2tex(md.strip())


# ---- Hand-written context -------------------------------------------------------------

SUMMARY = """
Pancreatic ductal adenocarcinoma (PDAC) tumors differ in expression, and published subtype
classifications assign each patient to one group. This project asks whether a factorization of
bulk tumor expression that is **informed by survival** finds prognostic molecular programs that an
expression-only factorization can miss. The model is survival-supervised Bayesian matrix
factorization (SSBMF). The comparison method is the two-step pipeline: empirical Bayes matrix
factorization (EBMF), then a Cox fit on the projection **YF** with the loadings **F** held fixed.
Throughout the talk "EBMF" means this two-step pipeline.

- **Simulation.** A faint planted program (0.05%, 0.1% or 0.2% of expression variance) was recovered
  by SSBMF only when survival was strongly tied to it (3 and 4 of 10 datasets in the strong and very
  strong settings, 0 of 10 for EBMF). At the setting closest to PDAC (true-risk C 0.69) neither fit
  recovered it, and the concordance gain from supervision was small.
- **PDAC, unit weight.** Training used TCGA-PAAD (144) and CPTAC (129). Cross-validation chose five
  programs on a concordance plateau and a survival weight of one. Survival supplied less than three
  parts per million of the loading precision, so SSBMF and EBMF found nearly identical loadings.
- **PDAC, external.** Five held-out cohorts (616 records from 568 donors): mean concordance 0.630
  (SSBMF) and 0.631 (EBMF), similar. Program 2 is protective and Program 4 adverse in the pooled
  external cohorts (hazard ratios 1.49 and 1.40 for the higher-risk groups), with three of five
  intervals excluding one for each program in the separate cohort fits.
- **Biology.** Program 2 contrasts classical-like genes (protective pole) with basal-like and
  epithelial–mesenchymal transition genes (adverse pole). Program 4 has pancreatic digestive-enzyme
  genes at its adverse pole and immune genes at the other.
- **Extension.** A multimodal version shares patient weights across expression and methylation. In a
  prototype on 144 matched TCGA patients, the joint fits did not improve held-out concordance over
  expression alone and found no program unique to the joint model. A methylation-alone program
  related to allograft rejection and TNF-α signaling is descriptive and preliminary.
- **Ongoing work.** Choose the supervision weight from the data (recovery, false-active programs,
  calibration), re-select the number of programs at that weight, and balance the two data types
  (10,000 CpG sites against 2,218 genes).
"""

# Figure guides: what is on the slide and how to read it (no numbers beyond the notes).
GUIDE = {
    3: "Left card: the SEER five-year relative survival figure for pancreatic cancer overall. Right card: the published subtype classifications. Below: the four study aims.",
    4: "Left: a tumor sample contains malignant epithelial cells, fibroblasts and immune cells; the arrow marks pooling of RNA in a bulk measurement. Right: each row of the expression matrix is one tumor sample and holds its expression across all genes.",
    5: "Left: one bar per gene; orange bars are negative loadings (basal-like genes) and blue bars are positive loadings (classical-like genes). Right: one dot per tumor along the same contrast, basal-like tumors on the left and classical-like tumors on the right. This is an illustration, not data.",
    6: "Top diagram: the two-step fit (EBMF, then Cox on YF with F fixed). Bottom diagram: SSBMF, with a dashed arrow from the Cox term back to F, which is where survival can change the loadings.",
    7: "The table lists Y (n×p, standardized within cohort), L (n×K patient weights), F (p×K signed loadings), β (K Cox coefficients), τ_j (noise precision for gene j) and η_i (log-risk score, (YF)β). The prior box gives the point-Laplace prior. The navy card gives the reason for signed priors.",
    8: "The equation shows the log-risk score, the Normal prior on each coefficient, and the Cox partial log-likelihood. The right card shows how a new patient is scored from expression alone.",
    9: "The equation has three terms: the expected expression log-likelihood, the Cox term multiplied by the survival weight w_S, and the divergence from the priors. The left card describes the variational family. The right card describes what w_S does.",
    10: "Left panel: the simulation design. Middle panel: the two PDAC training cohorts, with cross-validation. Right panel: the five external cohorts. The card notes the donors shared between the two PACA-AU cohorts.",
    11: "The table on the right gives four levels of survival association with the planted program. Each level is set by the standard deviation of the true risk score, with the hazard ratio per SD and the true-risk C shown. The two boxes below define those columns.",
    12: "Each point is one simulated dataset. Points above the diagonal had higher validation concordance with SSBMF than with EBMF. The left panel is realistic survival and the right panel is very strong survival, with ovals marking the realistic cloud and the 0.05% points.",
    13: "Each panel is one survival strength and each point is one dataset. The vertical axis is the absolute correlation between the planted loadings and the best-matching fitted program. The dashed line marks the recovery threshold of 0.7.",
    14: "Mean cross-validated concordance in the two training cohorts for each rank from 2 to 12, with one-standard-error bars. The gold point is the highest mean (rank 10), the dashed line is one standard error below it, and the blue point (rank 5) is the smallest rank above that line.",
    15: "Left: for each of the five SSBMF programs, the share of loading precision supplied by survival. Right: correlations between SSBMF loadings and EBMF loadings, which is the same model at survival weight zero.",
    16: "Left panel: external concordance by cohort for SSBMF (blue) and EBMF (orange). Right panel: calibration slopes, where 1 is nominal.",
    17: "Pooled external Kaplan–Meier curves. Each cohort is split at its own median program score, signed so that higher risk follows the training coefficient. Program 2 is on the left and Program 4 on the right.",
    18: "Forest plots of the unadjusted hazard ratio for each program, estimated separately in each cohort, for SSBMF (blue) and EBMF (orange).",
    19: "Heatmap of normalized enrichment scores (NES) for Programs 2, 4 and 5 against published signatures and Hallmark gene sets. Red places a set at the positive-loading pole and blue at the negative-loading pole. An asterisk marks adjusted p below 0.05.",
    20: "Each block of columns holds one program's largest positive and negative loadings. Rows show every program's scaled loading on those genes.",
    21: "Banner: the two take-home findings. Left card: simulation. Right card: PDAC. Bottom bar: the open issue.",
    22: "Equations show the shared patient weights and the projection summed over data types. The cards give the feature-count imbalance, the methylation-alone program, and the prediction result.",
    23: "Left column: limitations. Right column: ongoing work.",
}

GLOSSARY = [
    ("SSBMF", "Survival-supervised Bayesian matrix factorization: expression and a Cox model fit together."),
    ("EBMF (two-step)", "Empirical Bayes matrix factorization of expression alone, then a Cox fit on the projection YF with F fixed."),
    ("L, patient weights", "n×K matrix: how strongly each patient expresses each program. It reconstructs expression."),
    ("F, gene loadings", "p×K matrix of signed loadings: which genes make up each program."),
    ("Score, YF", "Expression projected onto the loadings. The log-risk score is η = (YF)β."),
    ("Point-Laplace prior", "A point mass at zero plus a Laplace component, so a loading can be exactly zero or take either sign. Its parameters are estimated from the data by empirical Bayes."),
    ("ELBO", "Evidence lower bound, the objective maximized by coordinate ascent variational inference."),
    ("w_S, survival weight", "Multiplies the Cox term in the ELBO. At zero, survival drops out and the fit is EBMF."),
    ("Rank, K", "The number of programs."),
    ("Concordance (C)", "Probability that a comparable pair of patients is ranked in the correct survival order."),
    ("Calibration slope", "Coefficient from a Cox model of validation survival on the risk score. A slope of 1 means score differences match the hazard differences."),
    ("Survival-active", "A program whose posterior mean Cox coefficient is at least 1.96 posterior standard deviations from zero."),
    ("Recovered program", "A fitted program matches the planted loadings with absolute correlation at least 0.7, is survival-active, and has the correct coefficient sign."),
    ("True-risk C", "Concordance of the true simulated risk score with validation survival times: the benchmark a fitted score can reach."),
    ("NES", "Normalized enrichment score from preranked gene set enrichment on the signed loadings; positive places a set at the positive pole."),
    ("ADEX", "Aberrantly differentiated endocrine exocrine signature (Bailey 2016)."),
]

# (number, where used, source). Paths are relative to ~/GithubProjects/multiomicsGEP.
SOURCES = [
    ("Training 144 + 129 = 273; five external cohorts 616 records, 568 donors, 47 shared donors; 414 deaths",
     "Slides 10, 17, 18", "paper/prelim/project3-ssbmf.qmd, cohort table (app:data, near line 646)"),
    ("Mean external C 0.630 (SSBMF), 0.631 (EBMF); paired difference −0.001 (−0.010 to 0.008); calibration slopes 0.35/0.33 and 1.85/1.60",
     "Slides 16, 21", "paper/prelim/project3-ssbmf.qmd, lines 298–340 (external table)"),
    ("Rank plateau 0.649–0.666; rank 10 highest; 4 of 5 partitions chose rank 5; converged folds 25 (rank 5), 18 (rank 7), 1 (rank 12)",
     "Slide 14", "paper/prelim/project3-ssbmf.qmd, lines 676, 731, 764; docs/findings/2026-11-12-training-cv-redo-findings.md, lines 135–152"),
    ("Weight grid {1,2,5,10,20,50}; partial log-likelihood −773.551 and −774.186 (range 0.635); fixed weights of 40 or more hit the 300-sweep limit in simulation",
     "Slides 9, 21", "paper/prelim/project3-ssbmf.qmd, lines 178, 193, 785"),
    ("Simulation: gains 0.017, 0.030, 0.077, 0.112 at 0.05%; recovery 0, 0, 3, 4 of 10 (SSBMF) and 0 (EBMF); true-risk C 0.69, 0.74, 0.86, 0.95",
     "Slides 11–13, 21", "results/benchmark_sim/outputs/yfb_near_threshold_k5_2026-11-19/cell_summary.csv and metrics.csv"),
    ("Survival share of loading precision 0.70, 1.16, 2.46 ppm (active programs), 0.20 ppm (Program 3), about 3×10⁻¹⁵ (Program 1); loading correlations 0.999994–0.9999997 matched, at most 0.12 otherwise",
     "Slide 15", "results/benchmark_sim/outputs/k5_working_2026-11-12/s15/programs_full_fit.csv; Chapter 4 lines 292 and 882"),
    ("Pooled external HR (higher vs lower risk): Program 2 1.49 (1.23–1.81), Program 4 1.40 (1.15–1.70), Program 5 0.99 (0.82–1.21, log-rank p 0.941); Schoenfeld p 0.033 and 0.008 for Programs 2 and 4",
     "Slide 17 and its questions", "presentation/prelim-slides/tools/make_fig_pooled_program_km.R on data/k5_working_2026-11-12/external_patient_scores_ws1.rds (Program 5 recomputed 2026-12-03 with the same code)"),
    ("Per-cohort HR: three of five intervals exclude one for each of Programs 2 and 4; largest SSBMF–EBMF difference 0.00604",
     "Slide 18", "presentation/prelim-slides/figures/rashid_program_hr_comparison.csv"),
    ("NES values for Programs 2, 4 and 5; Benjamini–Hochberg adjustment within program; gene sets 10–500 genes; MSigDB release 2026.1",
     "Slide 19", "paper/prelim/project3-ssbmf.qmd, lines 416–439 and programs_enrichment.csv"),
    ("Methylation prototype: 10,000 of 182,934 CpG sites; precision share 29–97%; R² 0.06 and 0.04; joint C 0.531 and 0.536 against 0.591 (expression) and 0.545 (methylation)",
     "Slide 22", "paper/prelim/project3-ssbmf.qmd, lines 455–482 (Table tab:joint-tcga)"),
    ("Nonnegative prior concordance 0.573–0.635 against 0.658 (rank 7); 0.519 against 0.655 (rank 5, 0 of 5 folds converged, maximum correlation with cohort 0.998)",
     "Slide 7 questions", "paper/prelim/project3-ssbmf.qmd, lines 795 and 828–830; docs/findings/2026-11-12-training-cv-redo-findings.md, lines 160–163"),
]

CROSS = [
    ("Why is the concordance the same if the method is supervised?",
     "At a survival weight of one, survival supplied less than three parts per million of the loading precision in PDAC, so the loadings and the rankings were nearly identical to EBMF. The simulation shows where supervision helps: only when survival is strongly tied to a faint program."),
    ("Does supervision help on real data at all?",
     "Not in the results shown. Mean external concordance was 0.630 for SSBMF and 0.631 for EBMF. Choosing the weight from the data is the open item."),
    ("Which program is which, biologically?",
     "Program 2 contrasts classical-like genes at its protective pole with basal-like and glycolytic genes at its adverse pole. Program 4 has digestive-enzyme (acinar) genes at its adverse pole and B-cell and immune genes at its protective pole. Program 4's acinar pole may reflect normal pancreas in the bulk sample, and it was survival-active in three of five training folds."),
    ("Did you adjust for clinical covariates or tumor purity?",
     "No clinical covariates: stage, grade, age and margin are each missing from at least one training cohort or validation series, so the hazard ratios are unadjusted. A purity comparison was run for the methylation programs (the program most related to purity correlated up to 0.87 with ABSOLUTE purity); no purity comparison for the five expression programs is among the results shown."),
    ("Can you score a single new patient?",
     "Yes, from expression alone with the stored loadings and coefficients. Expression is standardized within each cohort, so a score is relative to the other patients in that cohort, and a single-patient score would need a fixed reference."),
    ("What about proportional hazards?",
     "The Schoenfeld tests for the pooled median splits gave p of 0.033 for Program 2 and 0.008 for Program 4, so each hazard ratio is an average over follow-up. For Program 4 the curves separate early and move closer after about 36 months."),
    ("Why signed loadings instead of a nonnegative factorization?",
     "Expression is z-standardized within each cohort and takes negative values. A nonnegative point-exponential prior lowered training concordance (0.573 to 0.635 against 0.658 at rank 7). The cost of signed programs is that each reads as a contrast between two sets of genes."),
    ("Is the choice of five programs stable?",
     "Four of five random partitions chose rank 5. Convergence within 300 sweeps was 25 of 25 folds at rank 5, 18 at rank 7 and 1 at rank 12."),
    ("What does the methylation extension show so far?",
     "It is a prototype on 144 matched TCGA patients. Joint fits did not improve held-out concordance over expression alone and produced no program unique to the joint model. A methylation-alone program related to allograft rejection and TNF-α signaling is descriptive, in-sample and preliminary. PACA-AU/ICGC is the planned validation set."),
    ("Why call the 0.69 setting 'Realistic'?",
     "Its true-risk C of 0.69 is close to the 0.63 to 0.66 concordance of the PDAC fits. It is the weakest survival setting in the deck. Chapter 4's 'realistic' row has a true-risk C of about 0.74, which corresponds to the second row on slide 11."),
]

PREAMBLE = r"""\documentclass[11pt]{article}
\usepackage{fontspec}
\setmainfont{Times New Roman}
\usepackage[margin=0.9in]{geometry}
\usepackage{enumitem}
\usepackage{xcolor}
\usepackage{hyperref}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{array}
\usepackage{needspace}
\hypersetup{colorlinks=true, linkcolor=blue!50!black, urlcolor=blue!50!black}
\definecolor{keyblue}{RGB}{19,41,75}
\setlist[itemize]{leftmargin=1.4em, itemsep=0.25em, topsep=0.35em}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.55em}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\newcommand{\key}[1]{\textcolor{keyblue}{\textbf{#1}}}
\newcommand{\lbl}[1]{\needspace{5\baselineskip}\textbf{#1}}
\title{Survival-Supervised Bayesian Matrix Factorization\\for Prognostic Molecular Program Discovery in Pancreatic Cancer\\[0.8em]\large Presentation Notes}
\author{Andrew Walther}
\date{December 3, 2026}
\begin{document}
\maketitle
"""


def question_items(lines):
    """Turn the '- **Question: topic.** answer' bullets into LaTeX items."""
    items = []
    for raw in lines:
        s = raw.strip()
        m = re.match(r"- \*\*Question: (.*?)\.\*\* (.*)$", s)
        if m:
            topic, ans = m.group(1), m.group(2)
            items.append(f"\\item \\key{{{inline(topic[0].upper() + topic[1:])}.}} {inline(ans)}")
    return items


def main():
    slides = [s for s in nv.parse_slides() if s["min"] is not None]
    tex = [PREAMBLE]
    tex.append("\\noindent This companion supports a roughly 25 minute lab meeting talk on Part III "
               "of the dissertation. Each slide below has a short guide to what is on it, the "
               "spoken script, and the questions that may come up (the same answers sit below the "
               "line in the speaker notes). Numbers are sourced in the table at the end.\n")
    tex.append("\\section*{Executive Summary}\n" + md2tex(SUMMARY) + "\n")
    tex.append("\\section*{Slides}\n")
    for s in slides:
        n = s["idx"] + 1
        title = inline(re.sub(r"\s*\{.*\}\s*$", "", s["title"]))
        tex.append("\\needspace{9\\baselineskip}")
        tex.append(f"\\subsection*{{Slide {n}: {title}}}")
        tex.append(f"\\textit{{Planned time: {s['min']:g} min (running {s['run']:g}).}}\n")
        if n in GUIDE:
            tex.append("\\lbl{On the slide.} " + inline(GUIDE[n]) + "\n")
        script = re.sub(r"<!--.*?-->", "", "\n".join(s["notes"]), flags=re.S)
        spoken, asked = nv.split_asked(script)
        tex.append("\\lbl{Script.}\n" + md2tex(spoken.strip()) + "\n")
        qs = question_items(asked.split("\n"))
        if qs:
            tex.append("\\lbl{Likely questions.}\n\\begin{itemize}\n" + "\n".join(qs) + "\n\\end{itemize}\n")
    tex.append("\\section*{Questions Beyond the Slides}\n\\begin{itemize}")
    for q, a in CROSS:
        tex.append(f"\\item \\key{{{inline(q)}}} {inline(a)}")
    tex.append("\\end{itemize}\n")
    tex.append("\\section*{Glossary}\n\\begin{itemize}")
    for t, d in GLOSSARY:
        tex.append(f"\\item \\key{{{inline(t)}.}} {inline(d)}")
    tex.append("\\end{itemize}\n")
    tex.append("\\section*{Number Sources}\n\\begin{itemize}")
    for num, where, src in SOURCES:
        tex.append(f"\\item {inline(num)} ({inline(where)}). \\textit{{Source:}} {inline(src)}")
    tex.append("\\end{itemize}\n\\end{document}\n")
    OUT_TEX.write_text("\n".join(tex))
    print(f"Wrote {OUT_TEX}")
    r = subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", OUT_TEX.name],
                       cwd=OUT_TEX.parent, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-2500:])
        raise SystemExit("xelatex failed")
    subprocess.run(["xelatex", "-interaction=nonstopmode", OUT_TEX.name], cwd=OUT_TEX.parent,
                   capture_output=True, text=True)
    print("Wrote", OUT_TEX.with_suffix(".pdf"))


if __name__ == "__main__":
    main()
