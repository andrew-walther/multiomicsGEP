# Likely Committee Questions for Part III (SSBMF)

Author: Andrew Walther

These 24 questions prepare for the December 7, 2026 oral prelim. They use the
[current Chapter 4](../../paper/prelim/project3-ssbmf.qmd), the November 20
progress chapter and the [current standalone deck](../2026-12-03-walther-lab-meeting/rashid_lab_talk.html).
SSBMF is the joint survival-supervised fit. The EBMF comparison fits empirical Bayes
matrix factorization followed by Cox regression. The current rank is 5.

## Rehearsal index

Slide titles refer to the current standalone deck. “Spoken” marks material
without a corresponding slide.

| Question | Where to answer |
|---|---|
| Q-01 Joint fitting | Survival contributed little to the PDAC loadings at unit weight; Backup · Paired gains by survival setting |
| Q-02 Fixed survival weight | Backup · Large fixed weights reach the sweep limit |
| Q-03 Cox partial likelihood | The survival weight sets how much the Cox term contributes; spoken |
| Q-04 Expression in both terms | Survival enters through a Cox model on expression projected onto the loadings; spoken |
| Q-05 Loading uncertainty | Backup · The coefficient update uses the loading second moment; With wₛ = 1, SSBMF risk scores varied too little in a separate simulation |
| Q-06 Training concordance | Backup · Training cross-validation gives similar concordance |
| Q-07 Survival-active | spoken |
| Q-08 Rank and convergence | Training cross-validation chose five programs on a concordance plateau |
| Q-09 Signed loadings | Backup · Why signed loadings |
| Q-10 Cohort scaling | Backup · Cohort preprocessing and the shared baseline hazard |
| Q-11 Baseline hazard | Backup · Cohort preprocessing and the shared baseline hazard |
| Q-12 Comparators | DeSurv, elastic-net Cox and PurIST have similar external concordance to SSBMF; spoken |
| Q-13 Cox Hessian | spoken |
| Q-14 Program 4 | Backup · Program 4 has an acinar pole |
| Q-15 Methylation scale and priors | Methylation shares variation with expression and also identifies a distinct program; spoken |
| Q-16 Joint model | Methylation supplied over 80% of shared-score precision in three programs |
| Q-17 Weight calibration | Stronger survival supervision and balanced shared scores are the next steps; spoken |
| Q-18 Risk-group cutpoint | A training cutpoint separates external risk groups in most series |
| Q-19 Earlier models | spoken |
| Q-20 External comparators | DeSurv, elastic-net Cox and PurIST have similar external concordance to SSBMF |
| Q-21 Coefficient interval coverage | spoken |
| Q-22 Recovery threshold | In simulation, survival supervision improves loading recovery as survival strengthens |
| Q-23 Joint prediction | Methylation shares variation with expression and also identifies a distinct program |
| Q-24 Methylation contribution | Methylation shares variation with expression and also identifies a distinct program |

### Q-01. Does survival supervision change the PDAC programs?

**Suggested answer.** At $w_S=1$, matched PDAC loadings correlated above 0.99999. The
SSBMF update incorporates loading uncertainty and shrinks the Cox coefficients, including
setting Program 1's coefficient to zero. Equal-weight mean external concordance was 0.630
for SSBMF and 0.631 for EBMF, with paired difference $-0.001$ (95% donor-bootstrap interval $-0.010$ to 0.008). The median survival share of loading
precision among active programs was about one part per million across the full and fold fits
(Chapter 4, Training Cross-Validation, Concordance in Five External PDAC Cohorts,
and Agreement of Joint and Two-Step Molecular Programs).

In the [November 19 rank-5 rerun](../../results/benchmark_sim/outputs/yfb_near_threshold_k5_2026-11-19/cell_summary.csv)
shown in the talk, the SSBMF fit recovered the planted program in 4 of 10 datasets versus
none at the 0.05% planted share in the **Very strong** setting, with true-risk $C=0.95$. Mean validation
concordance rose by 0.112. At that share in the Realistic survival setting, with true-risk $C=0.69$, neither fit recovered
the program and the gain was 0.017. The submitted Chapter 4 used rank 7 and reports 5 of 10
versus none and a gain of 0.156 in the cell then labeled Strong, with true-risk $C=0.936$. That historical result appears on “Backup · The submitted seven-program simulation shows the same pattern.”
**Rehearsal note.** In the current rank-5 study, true-risk concordance is 0.69 for
Realistic survival, 0.74 for Moderate, 0.86 for Strong and 0.95 for Very strong
([November 20 progress chapter](../../docs/progress_book/chapters/2026-11-20.qmd)).

### Q-02. Survival supplies $10^{-6}$ of the loading precision. Why not just raise $w_S$ to $10^4$?

**Suggested answer.** The approximation
$\rho_{jk}\approx w_SE[\beta_k^2](D/n)/(\tau_jp^2v_k^2)$ describes the ratio of
survival to expression precision for a loading. With the other terms fixed and the
approximation's assumptions satisfied, matching that ratio would require
$w_S\propto p^2$. The approximation gives a scaling relationship. In the historical rank-7
fixed-weight simulation with 2,000 genes, every fit at $w_S\ge 40$ reached the 300-sweep limit, and
recovery fell in most cells. The cause remains open. The block-weighted cross-validation
procedure selected $w_S=1$ on the PDAC training data. Chapter 4 proposes comparing that
approach with calibrated and normalized weights (Chapter 4, Simulation Studies,
Recovery of Prognostic Programs in Simulation, and Supervision Weight Tuning).

### Q-03. Is it legitimate to put a Cox partial likelihood in a Bayesian or variational objective?

**Suggested answer.** For a fixed weight, the objective has a generalized Bayesian
interpretation. The loss combines the negative expression log-likelihood and the weighted
negative Cox partial log-likelihood. The variational fit minimizes expected loss plus the
KL divergence from the prior within the chosen variational family, using the approach of
Bissiri, Holmes and Walker (2016). In computation, each sweep uses a quadratic approximation
to the Cox term. The block-weighted variant also weights the coefficient KL term, which
changes this interpretation for the coefficients (Chapter 4, Supervision Weight Tuning).

### Q-04. You use $\mathbf{Y}$ twice, as the outcome of the factorization and as the covariate in the Cox model. Is that a problem?

**Suggested answer.** The expression term models $\mathbf Y$ given the factors and
noise precisions. The Cox term conditions on the observed $\mathbf Y$ and uses it to form
the projection risk score. The model uses one expression density. The shared loadings
$\mathbf F$ are how survival can inform the expression factorization. The alternative
using $\mathbf L\boldsymbol\beta$ as the risk score produced nearly the same fit in
PDAC (Chapter 4, Comparison of the Two Model Parameterizations).

### Q-05. The EBMF Cox fit uses estimated scores as fixed inputs. Does your coefficient update correct the bias?

**Suggested answer.** The coefficient update uses the loading second moment
$E[z_{ik}^2]=\bar z_{ik}^2+\sum_jy_{ij}^2\operatorname{Var}(f_{jk})$. That extra term
in the working precision adds shrinkage toward zero. In the historical rank-7, 2,000-gene fixed-weight
simulation, the $w_S=1$ SSBMF calibration slopes ranged from 1.45 to 3.23 across the
three variance cells. The EBMF slopes from the separate cross-validated-weight
study, which used the same generator, ranged from 0.96 to 1.16. Slopes above one mean
the fitted risks are too close together (Chapter 4, Recovery of Prognostic Programs
in Simulation). See Q-21 for the separate interval-coverage check.

### Q-06. Why is the training concordance difference positive (0.004) if the programs are identical?

**Suggested answer.** Concordance depends on the relative weights of the program
scores. The SSBMF update shrinks coefficients by different amounts. For example, it set
Program 1's coefficient to zero, compared with about 0.070 in the EBMF Cox fit, and
changed Program 2 much less, from about $-0.388$ to $-0.372$. When we count all pairs
within each validation fold, the mean fold difference is 0.004 with SE 0.004. Over the
five external series, the equal-weight difference is $-0.001$. The fold result is
consistent with similar discrimination (Chapter 4, training cross-validation table
and saved [SSBMF versus EBMF comparison](../../results/benchmark_sim/outputs/k5_working_2026-11-12/joint_vs_twostep_check.txt)).

### Q-07. What does "survival-active" mean statistically? Does the cutoff give a calibrated 95% credible interval?

**Suggested answer.** In SSBMF, a survival-active program has at least one nonzero
loading, a positive posterior coefficient SD and an absolute posterior mean at least
1.96 posterior SDs from zero. The EBMF comparison uses the corresponding Cox Wald screen.
Under the fitted Normal prior in SSBMF, the coefficient cutoff is equivalent
to requiring $|x_k/s_k|\ge\sqrt{1+1.96^2}\approx2.20$ for the coefficient
pseudo-observation $x_k$ and its working SE $s_k$. The label screens programs using a plug-in
prior variance and a mean-field approximation. Its interval coverage is a separate question.
Only Program 2 also met the main-program thresholds for coefficient size, signed risk-variance
share and stability across training folds (Chapter 4, Model Specification and Prior Distributions and
Rules for Risk Groups and Program Classification).

### Q-08. The rank was chosen with fits that did not converge. Do you trust $K=5$?

**Suggested answer.** Rank 5 converged in all 25 fold fits across the original and
four repeat partitions. Rank 12 converged in none of the five folds in the original
partition. The rank curve includes the capped fits. The one-SE rule selected rank 5 on
the plateau from 5 to 12, and four of the five partitions selected 5 separately. Rank 5
was 0.003 below rank 7 in within-cohort training concordance, with paired SE 0.007.
The activity labels for Programs 3 and 4 change between ranks 5 and 7. Rank selection
under a stronger weight remains open (Chapter 4, Choice of Gene Set, Input Scaling,
Number of Programs and Supervision Weight).

### Q-09. Why point-Laplace priors that give signed contrasts instead of a nonnegative factorization like DeSurv?

**Suggested answer.** Within-cohort z-scores are signed, and a point-Laplace prior lets positive and negative gene weights define a contrast. In the 273-patient training comparison, four nonnegative
inputs with point-exponential priors gave concordance from 0.573 to 0.635 against 0.658
for the historical rank-7 point-Laplace reference, a decrease of 0.023 to 0.085. At rank 5, the comparison was 0.519
against 0.655. Only zero or one of five folds converged for each nonnegative specification. A
program tracked cohort membership in the uncentered fits. The comparison changes
both the input scale and the prior (Chapter 4,
Priors on the Scores and Loadings).

### Q-10. Each validation cohort is standardized with its own mean and SD, and missing genes are set to zero. How does that affect the scores?

**Suggested answer.** We apply the same within-cohort standardization rule used to
prepare the training cohorts. It aligns each gene's location and scale to its own
series. A missing gene is assigned a standardized value of zero and thus contributes
zero to the projection. A common shift or positive rescaling of an entire risk score
preserves its concordance. Gene-by-gene scaling and zero-filling can change how the
individual genes contribute and can affect rankings as well as calibration. The saved
[external scoring table](../../results/benchmark_sim/outputs/k5_working_2026-11-12/s12/external_cindex.csv)
reports 30 missing genes in Dijk, 71 in Moffitt, 13 in PACA-AU array, 27 in PACA-AU
RNA-seq and 82 in Puleo.

### Q-11. Why one baseline hazard for TCGA-PAAD and CPTAC?

**Suggested answer.** The reported fit pools TCGA-PAAD and CPTAC and assumes the same
training baseline hazard in both. Evaluating the scores using within-series pairs
keeps between-series pairs out of the concordance estimate. It leaves the training
assumption in place. The chapter describes an extension that stratifies the Cox
partial likelihood by training cohort and uses a separate Breslow baseline estimate
when computing each cohort's score and curvature (Chapter 4, Limitations and
Future Work).

### Q-12. Why not compare with supervised principal components, Cox partial least squares, or an EBMF fit with a ridge Cox model?

**Suggested answer.** We compared with the matched EBMF pipeline,
DeSurv, elastic-net Cox on the expression genes and PurIST. The gene-level elastic
net selected pure ridge. The rank-matched EBMF fit used unpenalized Cox, and
the additional higher-rank EBMF fits also used unpenalized Cox. A ridge Cox
fit on the same program scores would help test how much of the close PDAC comparison
comes from shrinkage. It, supervised principal components and Cox partial least
squares are outside the reported comparisons (Chapter 4, Comparison Methods and
Evaluation).

### Q-13. You drop part of the Hessian diagonal. Is that accurate in your strong-signal simulations?

**Suggested answer.** The omitted term is
$-\hat\theta_i^2\sum_{s\le t_i}d(s)/\hat S(s)^2$ in the exact diagonal of the negative
Hessian. The approximation is better when each individual's relative contribution
to the risk-set sum is small. With very strong simulated survival, a few individuals
may dominate some risk sets. Omitting the term overstates the diagonal before the
weight floor and could contribute to the shrinkage. A refit with the exact diagonal
would test the size of that contribution in this setting (Chapter 4, Expansion of
the Cox Partial Likelihood).

### Q-14. Program 4's acinar pole is adverse, but Young (2026) found exocrine content contributed little to survival. How do you read Program 4?

**Suggested answer.** Program 4 contrasts acinar enzyme genes with immune genes.
Its positive pole had a positive fitted survival coefficient, and its scores were
negatively correlated with the Bailey immunogenic signature. The program combines
the two poles in one score, which leaves their separate survival associations
unidentified by this comparison. It was survival-active in three of five training
folds and fell short of the stability threshold for a main program. Only Program 2
met that threshold (Chapter 4, Prognostic Programs and Rules for Risk Groups and
Program Classification).

### Q-15. Methylation was modeled as beta values. Why not M-values? And why does point-exponential expression beat point-Laplace on the 144 patients?

**Suggested answer.** The preliminary analysis used methylated fractions and screened
sites to a mean fraction between 0.1 and 0.9 before ranking them by variance. M-values
are an alternative scale to compare in a sensitivity analysis. On the 144 matched TCGA
patients, with 75 deaths, expression concordance was 0.620 for point-exponential and 0.582
for point-Laplace. The main choice was based on the broader 273-patient expression analysis,
where the comparison favored point-Laplace, and on simulation. Keep the two training
populations separate when interpreting the prior comparisons (Chapter 4, Preliminary Results
for Methylation and the Joint Model).

### Q-16. What will the joint expression and methylation model show if it works?

**Suggested answer.** The first goal is to distinguish programs shared by expression and
methylation from programs specific to one data type. In the preliminary separate-prior
joint expression and methylation fit, methylation supplied 29% to 97% of shared-score reconstruction precision, including
more than 80% in three of five programs. These are precision contributions. Held-out
concordance was lower than for expression alone in the matched training comparison. The
immune-associated methylation program, largely unexplained by the expression scores at
100,000 sites ($R^2=0.06$), gives an example to look for in a more balanced model.
The chapter proposes weighting methylation only in the score update or summarizing
CpG sites by region (Chapter 4, Extension of SSBMF to Several Data Modalities).

### Q-17. What could SafeBayes and Holmes–Walker add when the model needs stronger supervision?

**Suggested answer.** The proposed calibration methods address uncertainty under
misspecification. SafeBayes chooses a power between zero and one. Holmes–Walker matches
an expected information gain and can give a power above one. Applying either approach to
a Cox partial likelihood still needs development. A separate aim is to give survival
enough influence to change the loadings. The chapter proposes comparing cross-validated
weights and normalized losses for that aim (Chapter 4, Supervision Weight Tuning).

### Q-18. The risk-group cutpoint maximizes the log-rank statistic. Is the high-risk group at the 20% boundary?

**Suggested answer.** The SSBMF cutpoint was 0.618 training SD and put 59 of 273
training patients, or 21.6%, in the high-risk group. That is above the 20% minimum.
It was chosen on out-of-fold training scores and applied unchanged to each external
series. The pooled external high-versus-low hazard ratio was 1.69 (95% CI 1.34 to 2.14)
(Chapter 4, Risk Groups and the
[saved cutpoints](../../results/benchmark_sim/outputs/k5_working_2026-11-12/prompt7_desurv_style/cutpoints.csv)).

### Q-19. How does this model differ from earlier Bayesian outcome-guided factor models?

**Suggested answer.** The chapter's novelty claim concerns the combination of empirical
Bayes priors, several jointly estimated molecular programs, Cox associations with
posterior uncertainty, and the extension to expression and methylation with
modality-specific loading priors. The projection risk score and the analysis of
the survival contribution to loading precision are the model details we can explain.
Keep the comparison with earlier work to that combination (Chapter 4, Background and
Motivation).

### Q-20. External concordance is 0.630 for SSBMF and 0.614 for DeSurv. What can the paired comparison support?

**Suggested answer.** For those five external series, every paired concordance interval comparing the rank-5
SSBMF model with rank-matched EBMF, DeSurv, elastic-net Cox or PurIST
included zero. That supports describing the observed performance as similar, with
uncertainty about the differences. The two unpenalized Cox fits at EBMF ranks 15 and 40
had lower concordance by 0.055 and 0.049, respectively, with intervals excluding zero.
That result concerns those higher-rank comparators (Chapter 4, Concordance in Five External PDAC Cohorts).

### Q-21. Do the posterior intervals for the coefficients cover the true effects?

**Suggested answer.** In the separate November 4 fixed-weight simulation with strong
survival, the nominal 95% interval at $w_S=1$ covered the projected true-risk coefficient
in 0 of 30 fits with 2,000 genes and in 6 of 30 fits with 50 genes. These are historical rank-7 fits; the rank-5 simulation has no equivalent coverage results. The fitted means shrank substantially toward zero in the large-gene fits. Plug-in prior estimation and
the variational approximation are relevant to calibration, but the coverage check does
not isolate their contributions. The study measured coverage for this generator and
weight outside the submitted chapter
([November 4 study](../../docs/findings/2026-11-04-survival-weight-p2000-findings.md); [saved grid metrics](../../results/benchmark_sim/outputs/yfb_survival_weight_2026-11-04/grid/metrics.csv)).

### Q-22. Why define recovery at $|r| \ge 0.7$?

**Suggested answer.** The rule requires absolute loading correlation of at least 0.7
with the planted program, survival activity and the correct coefficient sign. The
chapter defines 0.7 but does not justify that cutoff. The loading-correlations slide
marks the threshold. A sensitivity backup at 0.5 and 0.8 was not constructed because
the saved rank-5 results do not retain the information needed to verify activity at
those thresholds (Chapter 4, Simulation Studies; [deck fix report](../2026-12-03-walther-lab-meeting/reviews/2026-11-28-fix-report.md)).

### Q-23. Is the joint expression and methylation model worse at prediction?

**Suggested answer.** In a descriptive five-fold comparison of 144 matched TCGA
patients, mean concordance was 0.591 for expression alone and 0.531 and 0.536 for
the joint fits with separate and pooled loading priors. Three expression folds
reached the 300-sweep limit. Expression refits run to convergence gave 0.582.
CpG screening and imputation used all 144 patients before the fold split, which
limits this comparison to a descriptive reading (Chapter 4, Preliminary
Results for Methylation and the Joint Model).

### Q-24. What does methylation add?

**Suggested answer.** The first two canonical correlations between methylation and
expression scores were 0.90 to 0.92 and 0.85 to 0.88. A recurring methylation
program at 100,000 and all eligible sites was almost unexplained by the five
expression programs, with $R^2$ of 0.06 and 0.04. Its strongest gene-set
associations included allograft rejection and TNF signaling, suggesting an immune component. These comparisons are descriptive and
in-sample (Chapter 4, Preliminary Results for Methylation and the Joint Model).
