# Part III · Survival-supervised Bayesian matrix factorization

> **Status (2026-12-06):** the slide-by-slide entries below describe the earlier 37-slide deck. `ssbmf_talk.qmd` now holds the final prelim Part III deck (the Brief A edits, proposal slide, and backup subsection dividers). The prior outline is in `archive/OUTLINE_2026-12-06_pre-brief-a.md`. `tools/outline_from_deck.py` expects the older slide labels and needs updating before it is rerun.

Author: Andrew Walther

Preliminary oral exam, December 7, 2026. Part III presents the single-modality
model, its evaluation in simulation and external pancreatic cancer cohorts,
and the proposed extension to several molecular data types.

| Section | Slides | Minutes |
|---|---|---:|
| Biology and motivation | 1–4 | 2.5 |
| Model and evaluation | 5–8 | 2.6 |
| Simulation | 9–11 | 2.8 |
| PDAC application | 12–17 | 4.8 |
| Extension and conclusions | 18–21 | 3.3 |
| Main body | 1–21 | 16.0 |
| Backup | III-B1–III-B16, plus divider | as needed |

The slide deck is in `ssbmf_talk.qmd`. Render it with Quarto and press **S** in
the rendered deck to view the speaking script. Rebuild the exhibits from the
repository root with the scripts in `presentation/prelim-slides/tools/`.
Run `make_schematics.R` or `make_diagrams.py` for schematics,
`make_chapter_exhibits.R` for chapter results, and
`make_fig_near_threshold_gain.R` for the November 19 rank-five simulations.
Then run `outline_from_deck.py` followed by `build_outline_html.py` to update
the deck outline and visual index.

<!-- SLIDES (generated) -->

## 1. Biology and motivation

### 1. Part III · SSBMF
- Figure: none
- Slide text: Part III · SSBMF Survival-Supervised Bayesian Matrix Factorization for Prognostic Molecular Program Discovery in Pancreatic Cancer
- Notes: This project uses Survival-Supervised Bayesian Matrix Factorization, or SSBMF, to estimate molecular programs. We test when survival information changes the programs in simulation, then compare the fits in pancreatic cancer data.
- Time: 0.25
- Carry-over: prelim

### 2. Bulk expression combines signals from different cells in a tumor
- Figure: schematic_bulk_expression.png
- Slide text: (title or image only)
- Notes: Pancreatic ductal adenocarcinoma, or PDAC, is the most common form of pancreatic cancer. In a bulk sample, each gene measurement combines expression across malignant cells and surrounding cells, including fibroblasts and immune cells. What we measure can change with both the mix of cells and their expression. Published PDAC studies distinguish classical and basal-like tumor expression and also describe stromal variation. Our goal is to estimate gene programs from the bulk measurements and test which programs are associated with survival.
- Time: 0.65
- Carry-over: prelim

### 3. Gene loadings define a program, and patient scores describe its expression
- Figure: schematic_program_expanded.png
- Slide text: (title or image only)
- Notes: A program is a pattern of genes that vary together or in opposite directions. A loading tells us how a gene contributes to the pattern. In this example, some genes have positive loadings and others have negative loadings. A patient’s score tells us where their expression falls along that contrast. Patients can fall anywhere on the scale. Later I’ll show a program from the pancreatic cancer fit whose positive pole is classical-like and whose negative pole is basal-like.
- Time: 0.70
- Carry-over: prelim

### 4. Joint fitting lets survival inform the gene loadings
- Figure: schematic_matrix_workflow.png
- Slide text: (title or image only)
- Notes: Both rows start with the same patient-by-gene expression matrix and the same survival outcomes. In the two-step comparator, empirical Bayes matrix factorization, or EBMF, finds the loadings from expression. We then hold those loadings fixed, project expression onto them, and estimate Cox coefficients. That first step may miss a program that explains little expression variation. The joint approach estimates the factorization and the Cox coefficients together. Gene loadings enter both terms, which gives survival a way to change the estimated programs. The next slides show where the loadings appear in each model.
- Time: 0.90
- Carry-over: prelim


## 2. Model and evaluation

### 5. The expression model estimates patient scores and gene loadings
- Figure: none
- Slide text: $$ \begin{gathered} \mathbf{Y}=\mathbf{L}\mathbf{F}^{\mathsf T}+\mathbf{E}, \qquad E_{ij}\sim\mathrm{N}(0,\tau_j^{-1}) \\[0.85em] L_{ik}, F_{jk}:\quad \text{point-Laplace priors fit by empirical Bayes} \end{gathered} $$ $\mathbf{L}$ holds patient scores. $\mathbf{F}$ holds signed gene loadings. The fit estimates each gene’s noise precision $\tau_j$.
- Notes: We arrange standardized expression in Y, with patients in the rows and genes in the columns. The model approximates Y with the product of L and F transpose. Column k of each matrix corresponds to the same program. The model allows a different residual variance for each gene. We estimate its inverse, tau j. For both the patient scores and the gene loadings, the point-Laplace prior combines a point mass at zero with a continuous distribution that allows either sign. We estimate the prior parameters separately for each program and separately for scores and loadings.
- Time: 0.85
- Carry-over: prelim

### 6. The Cox model uses expression projected onto the loadings
- Figure: none
- Slide text: $$ \begin{gathered} \mathbf{Z}=\mathbf{Y}\mathbf{F}, \qquad \eta_i=\textstyle\sum_k z_{ik}\beta_k,\qquad \beta_k\sim\mathrm{N}(0,\sigma_k^2)\\[0.85em] \ell_{\mathrm{Cox}}(\boldsymbol\eta)=\sum_i\delta_i\left[\eta_i- \log\sum_{l:t_l\geq t_i} e^{\eta_l}\right] \end{gathered} $$ $\mathbf{Z}$ contains projected program scores. The fit estimates the prior variance $\sigma_k^2$ separately for each survival coefficient.
- Notes: We multiply each patient’s expression by the loadings to get projected program scores. The Cox risk score combines them with coefficients beta. The partial likelihood compares each patient who dies with the patients still at risk. In the equation, delta marks a death and t is the observed time. The Normal prior shrinks each coefficient toward zero. The joint coefficient update uses information about loading uncertainty. For a new patient we use their expression and the training loadings and coefficients to compute the risk score.
- Time: 0.80
- Carry-over: prelim

### 7. The survival weight controls how much the Cox term contributes
- Figure: none
- Slide text: $$ \begin{aligned} \mathcal F={}&\underbrace{\mathbb E[\log p(\mathbf Y\mid\mathbf L,\mathbf F,\boldsymbol\tau)]}_{\text{expression}} +\underbrace{w_S\mathbb E[\ell_{\mathrm{Cox}}(\mathbf Y\mathbf F\boldsymbol\beta)]}_{\text{weighted survival}}\\[0.85em] &-\underbrace{\sum_k[\mathrm{KL}(q_{l_k}\Vert g_{l_k})+\mathrm{KL}(q_{f_k}\Vert g_{f_k})+\mathrm{KL}(q_{\beta_k}\Vert g_{\beta_k})]}_{\text{divergence from …
- Notes: We maximize this objective by updating the approximate posteriors in turn. The first term rewards expression reconstruction. The second rewards agreement with survival. The final terms measure how far the approximate posteriors move from the priors. At zero weight, we estimate the factorization from expression alone and then fit Cox separately. At a weight of one, survival contributes to the working precision of the loadings. How much it contributes is an empirical question.
- Time: 0.65
- Carry-over: prelim

### 8. We evaluate recovery, prediction, and biological interpretation
- Figure: none
- Slide text: Can the joint fit recover a known prognostic program? How well do fixed risk scores predict survival in held-out cohorts? What biological patterns do the gene loadings describe?
- Notes: First we test recovery in simulation where we know the program. Then we score patients in external pancreatic cancer cohorts and examine what the genes in the estimated programs represent.
- Time: 0.30
- Carry-over: prelim


## 3. Simulation

### 9. The simulation varies expression variance and survival association independently
- Figure: schematic_threshold_design.png
- Slide text: (title or image only)
- Notes: Each simulated dataset has three programs. Two explain expression only. The third affects survival, and we set it to explain as little as 0.05 percent of expression variance. We vary that share independently of the strength of the survival association. The hazard ratios compare patients one standard deviation apart on the known log-risk score. True-risk C is Harrell’s concordance calculated using that known score, a reference for how well risk orders survival in each setting. We fit both methods at rank five on the same datasets, with ten datasets in each cell. “Real-data-like” labels the weakest simulated setting. The true risk score in patients is unobserved.
- Time: 0.90
- Carry-over: prelim

### 10. The largest concordance gains occur with strong survival associations
- Figure: near_threshold_paired_c.png
- Slide text: (title or image only)
- Notes: Each panel is a survival setting. Each dot is one simulated dataset scored by both methods. The diagonal marks equal concordance. Dots above it favor the joint fit. The colors and shapes identify the fraction of expression variance explained by the prognostic program. Follow the points for 0.05 percent. In the two weaker panels, their average gains are small. At the same expression share, mean validation concordance increased by 0.077 with strong survival and 0.112 with very strong survival. In the strongest setting, 29 of 30 datasets favored the joint fit across the three expression shares. The figure shows the November 19 rerun at rank five, completed after the chapter was submitted.
- Time: 1.10
- Carry-over: prelim

### 11. Joint fitting recovers the faintest program in some strong-survival datasets
- Figure: chapter_threshold_recovery.png
- Slide text: (title or image only)
- Notes: We match the estimated program to the true one by loading correlation. Recovery requires an absolute correlation of at least 0.7 and the correct survival direction after alignment. The coefficient must also be at least 1.96 standard errors from zero for the Cox fit, or 1.96 posterior standard deviations for the joint fit. At the smallest expression share, both methods missed the program in the two weaker settings. With strong survival the joint fit recovered it in three of ten datasets. With very strong survival it recovered four of ten, compared with zero for two-step. At the two larger expression shares, even the weaker survival settings gave eight to ten recoveries in ten datasets for each fit. This is the same post-submission rank-five study.
- Time: 0.80
- Carry-over: prelim


## 4. PDAC application

### 12. Two cohorts train the models and five external series test them
- Figure: chapter_cohorts.png
- Slide text: (title or image only)
- Notes: We use TCGA-PAAD and the Clinical Proteomic Tumor Analysis Consortium cohort for training. Cross-validation chooses five programs and a survival weight of one. We then freeze the modeling choices and apply each fit to five external series measured by RNA sequencing or microarray. The validation data contain 616 records from 568 donors. The two Australian PACA-AU series share 47 donors, and the RNA-sequencing series has one repeated donor. The external comparison accounts for this overlap when estimating uncertainty.
- Time: 0.65
- Carry-over: prelim

### 13. Survival contributed little to the PDAC gene loadings at unit weight
- Figure: chapter_pdac_precision.png
- Slide text: Matched loading correlations exceeded 0.99999.
- Notes: The horizontal axis shows the share of working loading precision contributed by the Cox term. It is on a log scale. Across the training and fold fits, the median share among survival-active programs was of order one part per million. In the full training fits, the five programs matched one to one, with loading correlations above 0.99999. These comparisons show how little survival moved the loadings at unit weight. The joint model still estimates the Cox coefficients under a Normal prior while accounting for loading uncertainty.
- Time: 0.85
- Carry-over: prelim

### 14. The two fits rank survival similarly in external PDAC series
- Figure: chapter_external_expanded.png
- Slide text: Mean C: joint 0.630, two-step 0.631.
- Notes: Each row compares the two fixed risk scores in one held-out series. The left panel shows concordance, which measures how well the scores order survival. The right panel shows calibration slopes, which compare the predicted and observed scales of the hazard differences. The equal-weight mean over the five series was 0.630 for joint and 0.631 for two-step. The paired difference was minus 0.001, with a 95 percent donor-bootstrap interval from minus 0.010 to 0.008. The plot shows per-fit bootstrap intervals for concordance and Wald intervals for calibration. The paired interval I just gave also accounts for shared donors. Calibration slopes varied across series.
- Time: 1.00
- Carry-over: prelim

### 15. Program 2 contrasts classical-like and basal-like expression
- Figure: chapter_program2_expanded.png
- Slide text: Higher Program 2 scores were associated with lower hazard in training.
- Notes: Program 2 was the only program that met our training stability rule for a main prognostic program. The left column shows eight of its largest positive loadings. The right shows eight of its most negative loadings. The positive pole was enriched for classical-like and exocrine-related signatures. The negative pole was enriched for basal-like genes and epithelial–mesenchymal transition. A one-standard-deviation higher projected score had an estimated log hazard ratio of minus 0.37 in the joint training fit, conditional on the other projected scores.
- Time: 0.75
- Carry-over: prelim

### 16. Signed loadings show how selected genes contribute across programs
- Figure: chapter_programs_heatmap.png
- Slide text: Rows show selected genes. Colors show signed loadings within each program. Stars mark survival-active programs.
- Notes: The columns are the five programs. Each row is a selected gene. The colors show the sign and relative size of its loading within each column. Look at the Program 2 blocks: the opposite signs show the contrast we just saw, and the other columns show where those same genes contribute elsewhere. Asterisks mark programs classified as survival-active in the full fit. Program 2 met the additional stability rule across training folds.
- Time: 0.65
- Carry-over: prelim

### 17. Program 2 hazard-ratio estimates were below one in all five external series
- Figure: chapter_external_program_hr.png
- Slide text: Separate Cox regressions per cohort-specific standard deviation.
- Notes: For each series, we took the fixed program scores and estimated a separate Cox association for each program. These are unadjusted hazard ratios per standard deviation within that series. Every Program 2 estimate was below one. Three intervals excluded one and two included it. Program 4 estimates consistently pointed toward higher hazard. Program 5 varied in direction. These results describe the individual program associations in external data. The earlier concordance comparison evaluates the full joint and two-step risk scores.
- Time: 0.90
- Carry-over: prelim


## 5. Extension and conclusions

### 18. The proposed M-modality model shares patient scores across data types
- Figure: schematic_multimodal_extension.png
- Slide text: (title or image only)
- Notes: The extension starts with matched expression and DNA methylation measured on the same patients. Each data type has its own feature loadings, F sub m. We estimate a separate point-Laplace loading prior for each program within each data type, since genes and methylation sites can have different loading patterns. The reconstruction models share the patient scores in L. For survival, we project each data matrix onto its own loadings, add those projections, and apply the Cox coefficients. The next slide shows a preliminary result from the two-modality fit.
- Time: 0.75
- Carry-over: prelim

### 19. M-modality extension · Methylation supplied over 80% of shared-score precision in three programs
- Figure: chapter_methylation_precision.png
- Slide text: Preliminary fit on matched TCGA patients. Precision refers to score reconstruction.
- Notes: These bars show the contributions of expression and methylation to the working precision of the shared patient scores. In the preliminary fit with separate loading priors, methylation supplied more than 80 percent in three of the five programs. A large precision contribution means the score update relies heavily on the methylation measurements. In the separate matched cross-validation analysis, the preliminary joint fits had lower held-out concordance than expression alone. This motivates balancing how much each data type contributes when estimating the shared scores.
- Time: 0.80
- Carry-over: prelim

### 20. The benefit of survival supervision depended on the setting
- Figure: none
- Slide text: Supervision helped most with very strong simulated survival. Simulation. 4/10 vs 0/10 recovered, +0.112 validation C at 0.05% expression variance. External PDAC. Mean C 0.630 vs 0.631. Preliminary extension. Methylation supplied >80% of shared-score precision in 3/5 programs.
- Notes: Our simulation shows where the joint approach can help. When the prognostic program accounted for the smallest share of expression variance and had a very strong survival association, the joint fit recovered it in four of ten datasets and increased mean concordance by 0.112. The two-step fit recovered it in none. With weaker survival associations, the gains were smaller. In pancreatic cancer the current joint fit and the two-step fit both had external concordance near 0.63. They found nearly the same programs, including the classical-like to basal-like contrast. In the preliminary extension, methylation contributed most of the shared-score precision in three programs. That is an issue for estimating the scores and motivates the next set of model comparisons.
- Time: 0.95
- Carry-over: prelim

### 21. Limitations and continuing work
- Figure: none
- Slide text: Limitations One simulation model for gene expression and survival. Near-identical programs at realistic survival signal strengths with the current weight. Shared training baseline hazard and no clinical adjustment. Continuing work Select a survival weight that changes the programs when the data support it. Extend the framework to additional molecular data types. Balance expression and methylation in the …
- Notes: We used one simulation model. In the weaker settings and in PDAC, survival changed the loadings little. The PDAC fit shares a baseline hazard across training cohorts and uses molecular predictors without clinical adjustment. We will look for a weight that changes programs at realistic signal strengths and preserves stable fits. We will test recovery and false activity before evaluating it in patients. For the extension, we will add molecular data types and test how to balance expression and methylation when estimating shared scores.
- Time: 0.80
- Carry-over: prelim


## Backup

### Backup divider. Backup · Part III · SSBMF
- Figure: none
- Slide text: Backup · Part III · SSBMF
- Notes: Use the slide that answers the committee question.
- Time: 0.0
- Carry-over: technical

### B1. The coefficient update uses the loading second moment
- Figure: none
- Slide text: $$ \begin{gathered} \mathbb E[z_{ik}^2]=\bar z_{ik}^2+\sum_j y_{ij}^2\operatorname{Var}(f_{jk}) \\ \ell(\boldsymbol\eta)\approx \ell(\boldsymbol\eta_0)+\mathbf g^{\mathsf T}(\boldsymbol\eta-\boldsymbol\eta_0) -\tfrac12(\boldsymbol\eta-\boldsymbol\eta_0)^{\mathsf T}\mathbf W (\boldsymbol\eta-\boldsymbol\eta_0) \end{gathered} $$
- Notes: Use when asked Q-05 or Q-13. The working Cox likelihood uses a second-order expansion around the current risk score with diagonal curvature W. The squared projection contributes its mean squared and its variance. The fit drops the term in the Hessian diagonal that contains squared risk-set denominators. This term is relatively small when risk sets are large. Chapter 4, lines 107 and 556–583.
- Time: 0.0
- Carry-over: technical

### B2. Survival contributes different shares of loading precision
- Figure: chapter_sim_precision.png
- Slide text: (title or image only)
- Notes: Use when asked Q-01, Q-02. Survival share rises with w_S, E[β_k²] and the event proportion and falls with the number of genes and the program's variance share (C4:101). Median PDAC share 4.9×10⁻⁷ to 1.2×10⁻⁶ against 0.01 to 0.20 in simulation (C4:292). Visual: share panel of F/sup_sim_weight_s9.pdf.
- Time: 0.0
- Carry-over: technical

### B3. Large fixed weights reach the sweep limit in simulation
- Figure: chapter_convergence.png
- Slide text: (title or image only)
- Notes: Use when asked Q-02, Q-17. Convergence panel of F/sup_sim_weight_s9.pdf: every fit with w_S of 40 or more reached 300 sweeps at 2,000 genes (C4:219). The proposed coefficient-calibration rules tune posterior uncertainty. Changing the loadings is a separate aim for weights selected by cross-validation or by normalizing the two loss terms (C4:197–199).
- Time: 0.0
- Carry-over: technical

### B4. Chapter 4's near-threshold simulation, starting from seven programs
- Figure: chapter_near_threshold_k7_expanded.png
- Slide text: (title or image only)
- Notes: Use when asked Q-01. F/sup_sim_near_threshold.pdf: recovery 5 against 0, C gain 0.156 at the 0.05% share with strong survival (C4:256, C4:267).
- Time: 0.0
- Carry-over: technical

### B5. Calibration at unit survival weight
- Figure: chapter_calibration.png
- Slide text: (title or image only)
- Notes: Use when asked Q-21. The fixed-weight S-9 run gave median slopes of 1.45, 2.16, and 3.23. The two-step slopes of 0.96 to 1.16 come from the cross-validated-weight study with the same generator. Chapter 4, lines 229 and 243–246.
- Time: 0.0
- Carry-over: technical

### B6. Training cross-validation gives similar concordance
- Figure: chapter_training_cv.png
- Slide text: (title or image only)
- Notes: Use when asked Q-06. Table C4:283–286: fold C 0.660 against 0.656, paired difference +0.004 (SE 0.004). The joint update shrinks the Cox coefficients under program-specific working precision (C4:292).
- Time: 0.0
- Carry-over: technical

### B7. Training selects rank 5 on a plateau
- Figure: chapter_rank.png
- Slide text: (title or image only)
- Notes: Use when asked Q-08. Cross-validated C by rank with the one-standard-error choice marked (C4:176, C4:294). All first-partition folds converged at rank 5. Nonconverged fits at higher ranks remain on the curve. See the Q-08 preparation note.
- Time: 0.0
- Carry-over: technical

### B8. External concordance by cohort
- Figure: chapter_external_table.png
- Slide text: (title or image only)
- Notes: Use when asked Q-01, Q-20. Table C4:312–320 with the donor-bootstrap pooled difference.
- Time: 0.0
- Carry-over: technical

### B9. Comparison with DeSurv, elastic-net Cox and PurIST
- Figure: chapter_comparators.png
- Slide text: (title or image only)
- Notes: Use when asked Q-12, Q-20. Table C4:363–369: 0.614, 0.619, 0.599, all with paired intervals that include zero.
- Time: 0.0
- Carry-over: technical

### B10. A fixed training cutpoint separates risk groups unevenly
- Figure: chapter_fixed_km.png
- Slide text: (title or image only)
- Notes: Use when asked Q-18. F/sup_external_km_fixed_k5.pdf, cutpoint 0.618 training SD (C4:375, C4:382).
- Time: 0.0
- Carry-over: technical

### B11. Program 4 has an acinar pole of limited stability
- Figure: chapter_program4.png
- Slide text: (title or image only)
- Notes: Use when asked Q-14. Program 4 row of Table C4:403 and the enrichment rows C4:426–429, survival-active in three of five folds (C4:389, C4:439).
- Time: 0.0
- Carry-over: technical

### B12. Signed priors give contrasts, and a nonnegative prior lowered concordance
- Figure: chapter_priors.png
- Slide text: (title or image only)
- Notes: Use when asked Q-09. Table tab:lf-prior-real (C4:820–836) and the paragraph at C4:795, with the summary at C4:791 (point-Laplace and Normal priors gave the highest concordance). In training cross-validation at rank 7 the point-exponential (nonnegative) prior lowered concordance by 0.023 to 0.085 under every input, and at most one of five folds converged. At rank 5 it gave 0.519 against 0.655. In simulation at the 0.05% share it recovered the planted program in 8 of 10 datasets against 5 of 10 for point-Laplace, with more false-active programs (Table tab:lf-prior-sim). Signed loadings give contrasts (C4:499).
- Time: 0.0
- Carry-over: technical

### B13. Cohort preprocessing and the shared baseline hazard
- Figure: none
- Slide text: Standardize expression within each cohort. Replace unavailable standardized gene values with zero. Use a shared baseline hazard for both training cohorts.
- Notes: Use when asked Q-10, Q-11. Within-cohort standardization, zero-filling of missing genes and the one baseline hazard for the two training cohorts (C4:113, C4:170, C4:503).
- Time: 0.0
- Carry-over: technical

### B14. Coefficient intervals undercover in the strong-survival simulation
- Figure: chapter_beta_coverage.png
- Slide text: (title or image only)
- Notes: Use when asked Q-21. In the fixed-weight strong-survival study, the nominal 95% interval covered the projected true-risk coefficient in 0 of 30 fits at 2,000 genes and 6 of 30 at 50 genes. Coverage means the truth is within 1.96 posterior standard deviations of the posterior mean. The results apply to this generator and weight, with ten datasets per variance share.
- Time: 0.0
- Carry-over: technical

### B15. Methylation: precision contributed by each data type
- Figure: chapter_methylation_precision.png
- Slide text: (title or image only)
- Notes: Use when asked Q-15, Q-16. Per-program precision shares from 29% to 97% (C4:482).
- Time: 0.0
- Carry-over: technical

### B16. Paired concordance gains by simulated signal setting
- Figure: near_threshold_gain.png
- Slide text: (title or image only)
- Notes: Use when asked Q-01. Each point is joint minus two-step validation concordance for one dataset. Lines join means for each expression variance share over the four ordered simulation settings. The scatterplots in III.9 show the two original concordance values for each dataset. This post-submission rank-five summary uses SIM5 metrics.csv and cell_summary.csv.
- Time: 0.0
- Carry-over: technical
