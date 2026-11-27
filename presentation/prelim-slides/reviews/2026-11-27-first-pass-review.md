# Part III and Rashid Lab first-pass review

Author: Andrew Walther

## Part III prelim

Committee and audience review of build commit `cefc538d`. Evidence uses build-source line numbers. The 1920 × 1080 check found no clipped content or missing exhibits.

| Slide | Problem | Evidence | Proposed fix | Priority | Status |
|---|---|---|---|---|---|
| III.1 | PDAC and the patient-score display need an introduction. | ssbmf_talk.qmd:40 at cefc538d | Define pancreatic ductal adenocarcinoma and describe the rows, loadings, and scores. | MUST | Applied |
| III.4 | Scoring notes omit the preprocessing named in the outline. | ssbmf_talk.qmd:92 and Chapter 4 line 113 | Describe within-cohort standardization and zero filling. | SHOULD | Applied |
| III.5 | The unit weight label includes the two-step comparator. | ssbmf_talk.qmd:107–112 | Scope the label to the main joint PDAC fit and define the prior terms aloud. | MUST | Applied |
| III.6 | Concordance and the recovery criterion need definitions. | ssbmf_talk.qmd:124 and November 20 progress chapter lines 118–142 | Define C as ordering survival, and describe the loading correlation, activity, and sign requirements. | SHOULD | Applied |
| III.7 | The loading correlations are cell medians, and the 0.112 gain is a mean paired estimate. | ssbmf_talk.qmd:136 and cell_summary.csv rows 2–13 | Identify both summaries and the shares and strengths to which they apply. | MUST | Applied |
| III.7 | The notes jump to the numbers without describing the exhibit. | ssbmf_talk.qmd:136 | Explain a plotted paired difference, the lines, and a positive gain. | SHOULD | Applied |
| III.8 | The comparator sentence conflates training with external evaluation. | ssbmf_talk.qmd:150 and Chapter 4 lines 298, 350, 363–367 | Separate training and scoring, name the shared donors, and identify the paired interval. | MUST | Applied |
| III.9 | Protective can imply a causal effect and the script omits the exhibit's gene columns. | ssbmf_talk.qmd:155–166 and Chapter 4 lines 389–406 | Use lower and higher hazard, and explain that the columns show the largest signed loadings. | SHOULD | Applied |
| III.10 | The joint comparison is generalized beyond matched TCGA cross-validation. | ssbmf_talk.qmd:176 and Chapter 4 lines 461–482 | Scope the lower concordance to the matched TCGA comparison. | MUST | Applied |
| III.11 | The script says that the scores produce the same predictions. | ssbmf_talk.qmd:190 and Chapter 4 lines 292–298 | Describe nearly the same loadings and external concordance. | MUST | Applied |
| III.11 | The three approved summary rows and full project title exceed the text guide together. | Slide III.11 in the build HTML | Keep the author-specified project title and three rows. Ask whether to shorten the project title or move it into notes. | SHOULD | Open |
| III-B1 | The working approximation note gives no reason for dropping a Hessian term. | ssbmf_talk.qmd:220 and Chapter 4 lines 556–562 | Name the omitted risk-set term and when the approximation is reasonable. | SHOULD | Applied |
| III-B3 | The slide linked to Q-17 does not distinguish calibration from changing loadings. | ssbmf_talk.qmd:240 and Q&A preparation lines 198–205 | Add the distinction in the notes. | MUST | Applied |
| III-B5 | The two calibration columns come from different studies with the same generator. | ssbmf_talk.qmd:260 and Chapter 4 lines 229, 243–246 | Identify the comparison as descriptive across studies. | MUST | Applied |
| III-B6 | The title equates different estimates, and the note lacks context for the paired result. | ssbmf_talk.qmd:263–270 and Chapter 4 lines 271–292 | Say similar concordance and describe coefficient shrinkage. | SHOULD | Applied |
| III-B7 | The rank backup does not answer the convergence concern in Q-08. | ssbmf_talk.qmd:280 and Q&A preparation lines 118–125 | State convergence at the selected rank and inclusion of nonconverged higher-rank fits. | MUST | Applied |
| III-B14 | The build omitted the scheduled interval coverage backup before its source was confirmed. | Build HTML and results/benchmark_sim/outputs/yfb_survival_weight_2026-11-04/grid/metrics.csv | Add a saved coverage exhibit for unit weight in the fixed-weight study, with the interval definition and Q-21. | MUST | Applied |

## Rashid Lab

Committee and audience review of build commit `93f919a1`. Evidence uses build-source line numbers.

| Slide | Problem | Evidence | Proposed fix | Priority | Status |
|---|---|---|---|---|---|
| Lab 07 | The equation script omits the gradient and confuses the mean projection with its square. | Lab source lines 125–136 | Define the gradient, the diagonal curvature, and the squared mean plus variance. | SHOULD | Applied |
| Lab 09 | The title can be read as a claim about observed data, and the script omits the comparable-pair restriction of C. | Lab source lines 155–162 | Scope the title to simulation and describe ranking among comparable pairs. | SHOULD | Applied |
| Lab 12 | The exhibit gives no visible cue that the calibration summaries come from separate studies. | Lab source lines 197–204 and Chapter 4 lines 229 and 243–246 | Label the exhibit as separate simulations with the same generator. | MUST | Applied |
| Lab 15 | The plot shows all five full-fit programs. The alt text and notes say it shows only active programs, and the range uses a different summary. | Lab source lines 243–248 and make_chapter_exhibits.R lines 253–258 | Describe the five plotted medians over genes and separately report the range of within-fit active-program medians. | MUST | Applied |
| Lab 17 | The title suggests a uniform precision imbalance. | Lab source lines 265–272 and Chapter 4 line 482 | Title the result using the three programs above 80% and identify the separate-prior full fit. | SHOULD | Applied |
| Lab 19 | The title repeats the three items and brings the text beyond the approximate guide. | Slide 19 and lab source lines 289–291 | Shorten the title and preserve the three items. | SHOULD | Applied |
| Lab 11 | The seven-program figure includes two supervision weights, but the script does not name which weight the comparison uses. | Lab source lines 187–192 and Chapter 4 figure | Identify the weight-one bars for the five versus zero comparison. | SHOULD | Applied |
| Lab 16 | The notes omit that CpG screening and imputation preceded the fold split. | Lab source lines 253–262 and Chapter 4 lines 459–466 | State the screening and imputation timing and scope the result as descriptive. | SHOULD | Applied |
