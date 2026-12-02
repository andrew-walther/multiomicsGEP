# Rashid Lab deck (Part III) revision plan, 2026-12-02

Author: Andrew Walther. Decisions from Andrew's slide notes on `rashid_lab_talk.qmd`
(34 main slides, 34.5 minutes, then backups). Slide numbers below are the
numbers of the deck Andrew reviewed.

## How we work

- Go front to back through the deck as it stands. Reorganize as each slide is
  reached, so Andrew's notes stay tied to his slide numbers.
- Merges: name the current slides being combined, then show the result beside them.
- Moves to backup happen when the slide is reached. Nothing is deleted.
- New slides go to backup first unless Andrew chooses the main deck.
- Each step: edit, rerun the figure script in `tools/`, render, check at
  1920x1080, show before/after, get approval, commit only changed paths.
- Keep the `[time | running total]` note lines current. Full timing review and
  trim suggestions come after the whole main deck is done.
- Reference for the process: the "Revise Parts I and II slide by slide" session
  and the presentation plan Log in bios-dissertation.

## Length

- 20 to 25 minutes for both the 2026-12-03 lab meeting and the 2026-12-07
  prelim (Andrew, 2026-12-02). The 16-minute slot in OUTLINE.md is superseded.
  Suggest easy cuts toward 15 to 20 minutes only if they are clear.

## Global

- Callout boxes: replace thick left bars with thin outlined boxes, as in Parts I
  and II. Show before/after on two or three slides first.
- Merge "Simulation Results" and "Application" into one "Results" section:
  data, then simulation, then PDAC. Rank selection (slide 13) moves to the PDAC part.
- Label Program 2 protective and Program 4 adverse wherever programs appear.
- Replace or define "calibrated" wherever it appears.

## Decisions by slide

- 1: no change. 2: outline with four sections (Background, Methods, Results, Discussion).
- 3: thin boxes. 4: "One row per sample (tumor)"; say a row is a tumor's
  expression across genes. 5: take-home callout. 6: new title (unsupervised EBMF
  omits low-variance programs, which motivates supervision) and a short EBMF introduction.
- 7-11 (methods): give the committee a full, clear account of the model. Merge 7
  and 8: expression model and noise, then the Cox link. Main slide explains why
  point-Laplace over point-exponential (signed within-cohort inputs, programs
  read as two-pole contrasts). Full table of estimated pi0 and lambda for L and F
  goes to backup. Slide 9: narrower pale-blue bordered eta_new box. Slide 10:
  label expression, survival and KL terms, state the variational family
  q = prod_k q(l_k) q(beta_k) prod_j q(f_jk) and the ELBO's purpose, and note
  that expression dominates loading precision at w_S = 1. Slide 11: name
  variational inference and CAVI; say what is updated, held fixed and estimated
  (Chapter 4 lines 105-109). The 8/27 slides are layout references only; every
  formula and number comes from Chapter 4.
- 12: preprocessing drawn as a left-to-right process.
- 13: fix clipped "Selected rank" label; mark the maximum-C rank; move to Results (PDAC).
- 14-17: keep the rank-5 near-threshold study as the main simulation result.
  Define HR per SD and true-risk C, quantify survival levels, explain how the
  programs are generated, highlight the planted program. 15: interpretation
  callout, circles on Very strong and Realistic, loading similarity. 16: new
  title, highlight 0.05% Strong and Very strong cells. 17: takeaway callout
  (merge with 16 if it fits).
- 18: rework or replace. New backup slides: the cross-validated-weight
  SSBMF vs two-step comparison and the mixed-signal study, each noted as run at
  K = 7 (no run dates).
- 19: data slide titled along the lines of "SSBMF is trained and evaluated with
  external PDAC cohorts"; callouts for frozen-fit scoring and shared donors;
  add simulation data context; move to the front of Results.
- 20: define unit weight and loading precision; callout that supervision barely
  moves the loadings; explain the five programs; y-axis "SSBMF programs"; add a
  shrunk version of backup slide 46 (SSBMF-EBMF correspondence).
- 21: new title; definitions and take-home in separate callouts; explain what
  the calibration slope means and why it matters.
- 22: comparators to backup, with one-line method descriptions.
- 23-24: merge. Main: pooled P2 (protective) and P4 (adverse) Kaplan-Meier plots
  with log-rank and Schoenfeld tests computed from saved risk scores. Backup:
  the same split within each series. Log note: these tests belong in Chapter 4.
- 25: clear purpose, axis-row explanations, adverse/protective labels.
- 26: better title, note in callout, trim unused halves, top 10 genes per pole,
  report the largest loading, x-axis "Loading / max(|loading|)". Add a Program 4
  chart (backup, or main if the comparison works).
- 27: heatmap stays in the main deck; drop the program labels across the top;
  workshop the title.
- 28: mark protective and adverse programs.
- 29: new title (supervision helps in simulation with strong survival signal);
  plain-words w_S = 1; "Both unsupervised and supervised PDAC fits"; bulleted
  boxes; "Key next step" box.
- 30-32: one slide (two at most) for the extension: model setup,
  modality-specific priors, feature-count imbalance, the methylation-specific
  program. Concordance table and precision figure go to backup.
- 33: add a limitation that signed programs are contrasts, harder to read than additive nonnegative programs; the point-exponential prior (nonnegative, shifted inputs) lowered training concordance by 0.023 to 0.085 under every input (Chapter 4, Appendix lf-prior; Discussion). Add the prior comparison to backup. Combine and shorten limitations and next steps; title says survival must
  shape the factorization, plus balanced modalities; R package line to trimmed material.
- 34: drop the DeSurv citation; navy headings.

## Backup additions

- Prior values table; validation-methods slide (only methods Chapter 4 used:
  preranked GSEA, signature-score correlations, PurIST composition of risk
  groups, external hazard ratios); K = 7 simulation slides; per-series
  Kaplan-Meier panels; Program 4 loadings.

## After the main deck

- Timing review and trim suggestions.
- Merge into `bios-dissertation/slides/prelim` (the existing part-3 content can
  be overwritten), move `two-step-vs-joint.svg` to `prelim-slides/figures/`,
  rebuild the combined deck, then the full-length review and a unified script
  for all three parts.

## Added 2026-12-02

- Backup slides are being appended as the main deck is revised. After the main
  deck is done, review and reorganize the whole backup section (order, grouping,
  what to keep), per Andrew.
