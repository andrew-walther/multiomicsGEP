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
