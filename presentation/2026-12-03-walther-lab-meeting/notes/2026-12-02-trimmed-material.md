# Trimmed material from the 2026-12-03 lab-meeting deck

## 2026-12-03: limitations and next steps slide

- Next-step bullet removed to shorten the slide: "Release both models as an R package."
- Limitation removed because it duplicates the take-home slide: "SSBMF and EBMF found the same PDAC programs."
- Limitation shortened: "Methylation dominates shared scores at rank 5 with 10,000 sites on 144 TCGA patients" (the feature-count imbalance is now on the extension slide).

## 2026-12-02: coordinate ascent and preprocessing moved to backup

- "CAVI updates one block at a time…" and "Expression is screened and standardized within each cohort before fitting" moved from the Methods section to the backup, directly after "Questions for the lab" and before "The coefficient update uses the loading second moment". Main deck drops from 29.75 to 27.5 min.
- Backup slide "Cohort preprocessing and the shared baseline hazard" removed as redundant with the preprocessing slide (its speaker notes already cover standardization, zero-filling, and the shared baseline hazard). Its text was: "Standardize expression within each cohort. Replace unavailable standardized gene values with zero. Use a shared baseline hazard for both training cohorts." Use-note: cohort centering, missing genes, baseline hazard assumptions (Submitted Chapter 4, lines 113, 170 and 503).

## 2026-12-02: "Questions for the lab" backup removed

- Text: "What criterion should choose a weight that changes the loadings and preserves calibration? How should expression and methylation contribute to shared scores?" Use-note: start a discussion after questions (November 20 progress book and submitted Chapter 4).

## 2026-12-02: two backups removed

- "Program 2 risk groups by external cohorts" (B: Program 2 tertiles): within-cohort tertile Kaplan–Meier figure `rashid_program2_tertile_km.png`, note "Split into thirds within each cohort. Higher risk follows the adverse direction of the Program 2 training coefficient." Use-note: how three within-cohort risk groups compare with the median split (Submitted Chapter 4, external program risk curves). Dropped because the median split is shown in the main deck and the Program 2 survival backup.
- "SSBMF and EBMF programs correspond one to one" (B: Loading correspondence): figure `rashid_program_correspondence.png`, which is already shown on the main external-performance slide. Use-note: whether training survival changed the loadings in the PDAC data (Submitted Chapter 4, line 882).

## 2026-12-02: pooled risk-score KM moved to backup

- "A training cutpoint on the SSBMF risk score separates external survival" moved from the main deck to the backup ("B: Pooled risk-score survival"), directly before "B: Fixed-cutpoint survival". Reason: it rests on a cutpoint, the concordance slide already supports the same claim, and the program-level slides carry the PDAC findings. Main deck is now 26.5 min.

## 2026-12-02: backup reorganization

- Backup slides regrouped by topic: methods, simulation, PDAC performance, programs, multimodal extension.
- "Why signed loadings" and "A nonnegative point-exponential prior lowered training concordance" merged into one slide (B: Prior comparison). The merged slide keeps the rank-7 table with the cohort-correlation column and the rank-5 line, and adds the simulation recovery counts and the false-active note from the second slide. The second slide's table (same five rows without the cohort-correlation column) is dropped as a duplicate.
- "Program 4 has an acinar pole" (B: Program 4 pole) removed: figure `chapter_program4.png` ("Program 4 has an acinar pole of limited stability"). Use-note: acinar expression pattern; Program 4 active in three of five training folds (Submitted Chapter 4, lines 389–439). The acinar pole is described on "B: Program 2 and 4 poles" and "B: Program 4 and 5 poles".

## 2026-12-02: "Programs 4 and 5 have distinct gene poles" backup removed

- Table: Program 4 positive pole SERPINA5, CTRB2, CPB1, REG1B; negative pole SLAMF6, BANK1, AKNA, EMB. Program 5 positive pole UHMK1, ARHGAP5, RAD21, PRKDC; negative pole RCN3, CHPF, MXRA8, LOXL1. Use-note: other gene poles; Program 4 positive pole includes acinar enzyme genes; training-fold activity less consistent than for Program 2 (Submitted Chapter 4, Table tab:programs and lines 389–449).
- Removed because the main-deck heatmap (slide 20, `rashid_programs_heatmap.png`) shows the five largest positive and negative loadings of every program, including these genes.

## 2026-12-02: "Where survival enters the factorization" backup removed

- Figure `supervision-states.svg` (three panels: EBMF followed by Cox with fixed loadings; working single-modality SSBMF fit, called YFB in the code, using YF in the Cox model; proposed multimodal extension with shared patient scores and separate loadings per data type). Caption: "EBMF followed by Cox uses fixed loadings. At unit weight, survival has little influence on the working SSBMF loadings." Removed because "Joint supervised fitting allows survival to inform the factorization" shows the two-step versus joint contrast and the extension slide shows the multimodal model.
