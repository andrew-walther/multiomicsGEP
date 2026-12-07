# Likely Committee Questions for Part III (SSBMF)

Author: Andrew Walther

These 29 questions prepare for the December 7, 2026 oral prelim. Questions
Q-01 through Q-20 draw on the November 15 Chapter 4 committee review.
Q-21 covers the separate November 4 interval-coverage study. Q-22 through Q-29
cover the proposed omega objective and the preliminary restricted-survival fit
shown in the final deck (updated 2026-12-07). The answers
use the [current Chapter 4](../../paper/prelim/project3-ssbmf.qmd) and
distinguish the rank-7 chapter simulation from the rank-5 November 19
rerun shown in the [current Part III deck](ssbmf_talk.html).

## Rehearsal index

Slides are named by their title in the deck menu, with a leading "B:" for backup slides (updated
2026-12-06 for the final deck). **Main** points to material already in the talk, **backup** points
to an exhibit or technical note, and **spoken** marks details to give aloud. The earlier III.n and
III-Bn labels are retired.

| Question | Where to answer |
|---|---|
| Q-01 What joint fitting adds | Main “Concordance gains”, “Program recovery”, “Loading precision” and “Take-home”. Backup “B: Two-step versus joint fitting”, “B: Paired gains”, “B: External performance” and “B: External concordance”. |
| Q-02 Why a larger fixed survival weight failed | Main “Proposed fix” and backup “B: Sweep limit”, “B: What we tried” and “B: Survival weight paths”. |
| Q-03 Cox partial likelihood in the objective | Main “Cox model” and backup “B: Weighted ELBO derivation”. Explain the generalized Bayesian interpretation aloud. |
| Q-04 Expression in both model terms | Main “Expression model and priors”, “Cox model” and “Survival weight”, and a spoken answer. |
| Q-05 Loading uncertainty and coefficient attenuation | Backup “B: Coordinate ascent” and “B: Coefficient update”, and the reserve notes on main “PDAC and study aims” (aim 1 and interval calibration). |
| Q-06 Training concordance difference | Backup “B: Training concordance”. |
| Q-07 Meaning of survival-active | Main “Program recovery” and backup “B: Enrichment detail”. Explain the screening rule for the fitted programs aloud. |
| Q-08 Rank choice and convergence | Main “Restricted survival rank” and backup “B: Rank selection at unit weight”. |
| Q-09 Signed versus nonnegative priors | Main “Expression model and priors” and backup “B: Prior comparison” and “B: Signed loadings”. |
| Q-10 Cohort scaling and missing genes | Backup “B: Expression preprocessing” and spoken details on the missing-gene counts. |
| Q-11 Shared baseline hazard | Main “Limitations and future work” and backup “B: Expression preprocessing”. |
| Q-12 Other comparators | Backup “B: Comparators” and a spoken answer about comparisons still open. |
| Q-13 Cox Hessian approximation | Backup “B: Weighted ELBO derivation” and “B: Coefficient update”. |
| Q-14 Program 4 and exocrine expression | Backup “B: External hazard ratios” and “B: Program 2 and 4 poles”. |
| Q-15 Methylation scale and expression priors | Main “Multimodal model” and backup “B: Shared-weight precision”. Explain the scale and prior comparisons aloud. |
| Q-16 What the joint expression and methylation model should show | Main “Multimodal model” and “Limitations and future work”. Backup “B: Matched TCGA” and “B: Shared-weight precision”. |
| Q-17 SafeBayes and Holmes–Walker | Main “Proposed fix” and “Limitations and future work” and backup “B: Sweep limit”. Explain the distinction between calibration and stronger supervision aloud. |
| Q-18 Risk-group cutpoint | Backup “B: Pooled risk-score survival” and “B: Fixed-cutpoint survival”. |
| Q-19 Other Bayesian survival-guided factor models | Spoken. |
| Q-20 External concordance and comparators | Backup “B: External performance”, “B: External concordance” and “B: Comparators” (unit weight), and “B: Restricted fit external performance”. |
| Q-21 Coverage of coefficient intervals | Reserve notes on main “PDAC and study aims”, and backup “B: Simulation calibration”. |
| Q-22 Why ω rather than a larger fixed weight | Main “Proposed fix” and its reserve notes. Backup “B: Weighted ELBO derivation”, “B: Sweep limit”, “B: What we tried” and “B: Survival weight paths”. |
| Q-23 Does a larger survival weight overfit the training data | Main “Restricted survival rank”, “Restricted survival loadings” and “Take-home”, and their reserve notes. Backup “B: CV weight” and “B: Restricted fit external performance”. |
| Q-24 Why survival had so little influence in the PDAC fits | Main “Loading precision” and “Proposed fix”. Backup “B: Precision in simulation”. |
| Q-25 Why external concordance fell with the restricted fit | Main “Take-home” and its reserve notes. Backup “B: Restricted fit external performance”, “B: Restricted fit pooled program survival” and “B: Restricted fit external hazard ratios”. |
| Q-26 How 50 directions and ω = 0.15 were chosen | Main “Restricted survival loadings” and its reserve notes. Backup “B: Survival weight paths”. |
| Q-27 What the leading expression directions are and what they might miss | Main “Restricted survival rank” and its reserve notes. Backup “B: Survival weight paths”. |
| Q-28 Why two different survival shares of loading precision | Main “Loading precision” and “Restricted survival loadings”, and their reserve notes. |
| Q-29 Calibration slopes below one in the restricted fit | Main “Take-home” and “Limitations and future work”. Backup “B: Restricted fit external performance” and “B: External performance”. |

### Q-01. What does the Bayesian joint model add when the two fits find nearly the same programs on PDAC?

**Suggested answer.** At $w_S=1$, the PDAC fits found nearly identical programs. The
joint update incorporates loading uncertainty and shrinks the Cox coefficients, including
setting Program 1's coefficient to zero. Equal-weight mean external concordance was 0.630
for the joint fit and 0.631 for the two-step fit. The small median survival share of loading
precision, about $10^{-6}$ across the full and fold fits, helps explain the agreement
(Chapter 4, training cross-validation and external concordance).

In the [November 19 rank-5 rerun](../../results/benchmark_sim/outputs/yfb_near_threshold_k5_2026-11-19/cell_summary.csv)
shown in the talk, the joint fit recovered the planted program in 4 of 10 datasets versus
none at the 0.05% planted share in the **very strong** survival setting. Mean validation
concordance rose by 0.112. At that share in the setting closest to PDAC, neither fit recovered
the program and the gain was 0.017. The submitted Chapter 4 used rank 7 and reports 5 of 10
versus none and a gain of 0.156 in its strong-survival cell. The rank-7 result is in backup “B: Rank 7 simulation”.
The discussion asks how to give survival more influence when the observed data support it
and how to calibrate coefficient uncertainty.

### Q-02. Survival supplies $10^{-6}$ of the loading precision. Why not just raise $w_S$ to $10^4$?

**Suggested answer.** The approximation
$\rho_{jk}\approx w_SE[\beta_k^2](D/n)/(\tau_jp^2v_k^2)$ describes the ratio of
survival to expression precision for a loading. With the other terms fixed and the
approximation's assumptions satisfied, matching that ratio would require
$w_S\propto p^2$. It does not specify a stable weight for these data. In the fixed-weight
simulation with 2,000 genes, every fit at $w_S\ge 40$ reached the 300-sweep limit, and
recovery fell in most cells. The cause remains open. The block-weighted cross-validation
procedure selected $w_S=1$ on the PDAC training data. Chapter 4 proposes comparing that
approach with calibrated and normalized weights. A later screen on the full expression
scores found the same failure on the PDAC data: every fit at $\omega\ge0.10$
($w_S\approx480$) separated the training survival times. Restricting survival to the leading
expression directions removed the separation, which is the preliminary fit in the final deck
(backup “B: Survival weight paths”).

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

### Q-05. Your Introduction says two-step pipelines ignore measurement error in the scores. Does your coefficient update correct the bias?

**Suggested answer.** The coefficient update carries loading uncertainty through
$E[z_{ik}^2]=\bar z_{ik}^2+\sum_jy_{ij}^2\operatorname{Var}(f_{jk})$. That extra term
in the working precision adds shrinkage toward zero. In the 2,000-gene fixed-weight
simulation, the $w_S=1$ joint calibration slopes ranged from 1.45 to 3.23 across the
three variance cells. The matched two-step slopes from the cross-validated-weight
study, which used the same generator, ranged from 0.96 to 1.16. Slopes above one mean
the fitted risks are too close together. The separate coverage check (reserve notes on “PDAC and study aims”)
shows the resulting uncertainty still needs calibration (see Q-21).

### Q-06. Why is the training concordance difference positive (0.004) if the programs are identical?

**Suggested answer.** Concordance depends on the relative weights of the program
scores. The joint update shrinks coefficients by different amounts. For example, it set
Program 1's coefficient to zero, compared with about 0.070 in the two-step Cox fit, and
changed Program 2 much less, from about $-0.388$ to $-0.372$. When we count all pairs
within each validation fold, the mean fold difference is 0.004 with SE 0.004. Over the
five external series, the equal-weight difference is $-0.001$. The fold result is
consistent with similar discrimination (Chapter 4, training cross-validation table
and saved [joint versus two-step comparison](../../results/benchmark_sim/outputs/k5_working_2026-11-12/joint_vs_twostep_check.txt)).

### Q-07. What does "survival-active" mean statistically? Does the cutoff give a calibrated 95% credible interval?

**Suggested answer.** A program is survival-active when the absolute posterior mean
is at least 1.96 posterior SDs from zero. Under the fitted Normal prior, this is equivalent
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
under a stronger weight remains open. The restricted fit in the final deck used $K=5$ without
cross-validating rank jointly with $\omega$ and the number of directions. At $K=5$ its held-out
concordance was 0.6405 against 0.6444 for two-step EBMF, and held-out concordance changed
little across ranks 3 to 7 relative to the fold standard errors (Chapter 4, Choice of Gene Set,
Input Scaling, Number of Programs and Supervision Weight).

### Q-09. Why point-Laplace priors that give signed contrasts instead of a nonnegative factorization like DeSurv?

**Suggested answer.** A point-Laplace prior lets positive and negative gene weights
define a contrast. In the 273-patient training comparison, the nonnegative
point-exponential alternatives gave concordance from 0.573 to 0.635 against 0.658
for the rank-7 point-Laplace reference. At rank 5, the comparison was 0.519
against 0.655. At most one of five folds converged under the nonnegative
specifications. These comparisons change the input scaling as well as the prior
because the point-exponential model requires nonnegative inputs (Chapter 4,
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

### Q-12. Why not compare with supervised principal components, Cox partial least squares, or a two-step fit with a ridge Cox model?

**Suggested answer.** We compared with the matched two-step EBMF and Cox pipeline,
DeSurv, elastic-net Cox on the expression genes and PurIST. The gene-level elastic
net selected pure ridge. The rank-matched two-step fit used unpenalized Cox, and
the additional higher-rank two-step fits also used unpenalized Cox. A ridge Cox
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
joint fit, methylation supplied 29% to 97% of shared-score reconstruction precision, including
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

**Suggested answer.** The joint cutpoint was 0.618 training SD and put 59 of 273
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
joint model with the rank-matched two-step model, DeSurv, elastic-net Cox or PurIST
included zero. That supports describing the observed performance as similar, with
uncertainty about the differences. The two unpenalized Cox fits at EBMF ranks 15 and 40
had lower concordance by 0.055 and 0.049, respectively, with intervals excluding zero.
That result concerns those higher-rank comparators (Chapter 4, Concordance in Five External PDAC Cohorts).
These statements describe the unit-weight fit. For the restricted fit with $\omega=0.15$, mean external
concordance was 0.583 against 0.631 for two-step EBMF, and the donor-paired difference was $-0.047$
(95% CI $-0.082$ to $-0.013$). See Q-25.

### Q-21. Do the posterior intervals for the coefficients cover the true effects?

**Suggested answer.** In the separate November 4 fixed-weight simulation with strong
survival, the nominal 95% interval at $w_S=1$ covered the projected true-risk coefficient
in 0 of 30 fits with 2,000 genes and in 6 of 30 fits with 50 genes. The fitted means were
shrunk substantially toward zero in the large-gene fits. Plug-in prior estimation and
the variational approximation are relevant to calibration, but the coverage check does
not isolate their contributions. The study measured coverage for this generator and
weight outside the submitted chapter
([November 4 study](../../docs/findings/2026-11-04-survival-weight-p2000-findings.md),
“PDAC and study aims”).

### Q-22. Why introduce ω instead of simply using a larger survival weight?

**Suggested answer.** The proposal is a larger survival weight placed on a bounded scale that is
normalized for the data size. Expression is weighted by $(1-\omega)/(NP)$, survival by $\omega/d$,
and the prior term is scaled like expression, so $\omega=0$ is exactly EBMF. The weights relate by
$w_S=\omega/(1-\omega)\times NP/d$, with $NP/d=4{,}356$ here. For these data $\omega=0.025$ corresponds
to $w_S\approx110$, the break-even above which fitting training survival through low-variance
directions outweighs describing expression, $\omega=0.15$ to about 770 and $\omega=0.3$ to about
1,870. In the weight screen with the full expression scores, $\omega=0.09$ ($w_S\approx430$) converged
on the full training data but in none of five cross-validation folds at $K=5$, and every fit at
$\omega\ge0.10$ separated the training survival times and reached the 300-sweep limit. DeSurv
increases the influence of supervision by weighting its two losses in a similar way, and this adapts
that idea to the Bayesian objective. Two safeguards were added: survival is restricted to the leading
expression directions, and an update is kept only if the objective improves. Holding each gene's noise
variance at its unsupervised value admitted the same weights, so the preliminary fits estimate the
noise variances. The slide's reserve notes give the derivation and the DeSurv comparison.

### Q-23. A larger survival weight could fit the training survival times. How would you know it was not overfitting?

**Suggested answer.** The preliminary restricted fit does not yet answer this fully. The weight and the
number of directions were screened on the training cohorts, with held-out concordance and the survival
share of loading precision tracked, but there was no nested tuning step, and rank was not cross-validated
jointly with them. Training cross-validation did not flag a problem (held-out concordance 0.641 against
0.644 for two-step EBMF), yet the external cohorts, which only scored the frozen fits, showed lower
concordance (0.583 against 0.631) and calibration slopes below one. One possibility is
overfitting to the training cohorts, and we have not isolated the cause. The planned work cross-validates
the weight, the number of directions and the rank together and tracks recovery, false activity and
calibration in simulation. Earlier fixed weights showed the failure mode: a few genes' noise variances
shrank toward zero and the fit used them to separate training survival.

### Q-24. Why did survival have so little influence on the PDAC loadings at unit weight?

**Suggested answer.** We attribute it mostly to a technical issue. The expression term sums over
605,514 entries ($N\times P$ with 273 patients and 2,218 genes), while the survival term sums over
139 events. The fitted Cox coefficients are also small because programs close to EBMF are only
weakly prognostic, and survival's pull on a loading grows with the squared coefficient. The programs
carry about 4 to 11 percent of the expression variance as well. Together these keep the loadings
close to EBMF, with survival supplying only a small fraction of the loading precision. The
small coefficients also reflect the data, since the current programs are weakly prognostic.

The restricted fit changes this at the loading level. Along Program 5's loading direction survival
supplied 94.1% of the working precision, up from 0.0153% at unit weight (see Q-28), and the matched
loading correlation with EBMF fell to 0.155.

### Q-25. External concordance was lower for the restricted fit. What happened and what does it mean?

**Suggested answer.** Mean external concordance was 0.583 for the restricted SSBMF fit against 0.631 for
two-step EBMF, with a donor-paired difference of $-0.047$ (95% CI $-0.082$ to $-0.013$). Training
cross-validation was close (0.641 against 0.644). We have not isolated a cause. The restricted score was
more dispersed than the unit-weight and EBMF scores in every cohort, and all five calibration slopes were
between 0.12 and 0.32 (Q-29). The largest drop was in PACA-AU RNA-seq ($-0.108$); without it the difference
was $-0.032$ (95% CI $-0.065$ to $0.001$). The loading change itself showed no clear external benefit:
the matched Program 5 had pooled hazard ratio 0.95 (95% CI 0.78 to 1.15), with all five cohort intervals
including one, while Programs 2 and 4 kept their external associations. The result is reported as it
came out, and diagnosing it is the first item of ongoing work (backup “B: Restricted fit external
performance”).

### Q-26. How were 50 directions and ω = 0.15 chosen?

**Suggested answer.** It was a judgment call made after the training screen and before any external cohort
was loaded, and the setting was frozen on December 6. We used 50 directions because that setting let
survival change Program 5's gene loadings substantially. At $\omega=0.15$, Program 5's matched loading
correlation with EBMF was 0.155 with 50 directions and 0.80 with 25. At 50 directions, 0.15 was the lowest
tested weight at which most of that change had occurred, since $\omega=0.10$ gave 0.92 and $\omega=0.20$
gave 0.149. Held-out training concordance at $K=5$ was 0.6405 against 0.6444 for two-step EBMF. The
comparisons used settings screened on the full training data with no nested tuning step, and no external
result informed the choice.

### Q-27. What are the leading expression directions, and could the restriction hide a prognostic program?

**Suggested answer.** An expression direction is a weighted combination of genes, with positive weight on
one set and negative weight on another, and each patient has a score on it. The leading directions are the
patterns that account for the most variation across patients. They are the leading right singular vectors
of the training expression matrix, computed within each training fold and applied to its held-out data.
The Cox model sees only the 50 leading directions, while the expression model uses all genes. The
directions carry the most expression variance, not necessarily the most prognostic signal, so a faint
program outside them would be invisible to survival. The number of directions is therefore a tuning choice
that the simulation check has to test. The idea is the one behind supervised principal components.

### Q-28. Why is Program 5's survival share 0.0153% here and under three parts per million earlier?

**Suggested answer.** They are different measures of the same fit. The earlier slide reports the median
across individual genes of survival's share of each gene's loading precision, about $10^{-6}$. The later
slide reports the share along each program's loading direction, which asks what fraction of the working
precision along that direction comes from the Cox term. For Program 5 at unit weight that share was 0.0153%,
and with weighting, scaling and the restriction it was 94.1%. The directional measure is the one that
matters for how far survival can move a program's loadings, which is why the restricted-fit slide uses it
for both fits.

### Q-29. The external calibration slopes were all below one. What does that mean?

**Suggested answer.** A slope below one means the risk scores implied larger differences in log hazard than
were observed in the external cohorts. For the restricted fit the five slopes ranged from 0.12 to 0.32.
At unit weight they ranged from 0.35 to 1.85. Ranking is measured by concordance and scale by the
calibration slope, so a fit can rank patients reasonably while overstating the spread. The restricted score
was more dispersed than the other scores in every cohort, which fits the observation. We have not isolated a
cause. The planned work checks calibration alongside recovery and false activity when the weight, the
number of directions and the rank are cross-validated together (see Q-25 and the Limitations and
future work slide).
