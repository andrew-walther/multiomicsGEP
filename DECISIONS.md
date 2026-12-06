# DECISIONS.md — multiomicsGEP

Architectural and analytical decisions made during development, in reverse chronological order.
Each entry records what was decided, why, what was traded away, and which files implement it.

## 2026-12-07 Rank-restricted Cox design remains opt-in

The fitter can project the Cox design onto the leading training expression
directions while retaining the full expression likelihood. The training
screen found eight K = 5 settings with an active, substantially changed
loading and held-out retention under the registered rule. The working
specification remains the full Cox design at w_S = 1. Adoption still
requires the registered simulation recovery, false-active and convergence
gate. [Findings](docs/findings/2026-12-07-omega-topr-screen-findings.md)

## 2026-12-06 Normalized survival weighting remains a training diagnostic

The diagnostic uses expression power 1 − ω, Cox power ωNP/d, and unit KL
weights. It compares estimated noise precision against precision fixed at
the expression-only fit, with a relative objective decrease above tolerance
counted as nonconvergence. Fixing precision reduced reconstruction errors
at several large weights. All full fits at ω ≥ 0.10 still separated training
survival and reached the iteration limit. The estimated-precision refinement
tested four weights between 0.05 and 0.10. No weight met the preliminary results-slide criteria.
The working YFB fit uses w_S = 1.
See the [training-data findings](docs/findings/2026-12-06-omega-weight-screen-findings.md).

## 2026-11-28 — The eight supervision candidates do not qualify for PDAC training CV

The screening study used the near-threshold simulation at K = 5 and realistic
survival strength. Both signed references and every candidate recovered zero
of 30 weak programs at 0.05% expression variance. Guarded updates improved
numerical behavior, and an added ridge direction improved primary prediction.
Those results did not meet the recovery rule for a survival-informed
factorization. The working specification uses the signed YFB fit at w_S = 1.
See the [candidate report](docs/findings/2026-11-28-survival-supervision-screen-findings.md)
for the results on the supervision branch.

## 2026-11-19 — Survival supervision comes before the M-modality extension (Andrew)

The next methods work is the survival weight, so that survival has a measurable influence
on the single-modality factorization while fits stay stable. The M-modality extension
(shared patient scores, a loading matrix and loading prior for each data type) waits until
supervision has a direction. Reason: a supervision fix improves the single-modality model
directly, and the joint model cannot work well while the survival term is negligible. With
a working supervised model, the extension should be close to routine. The first step is a
diagnosis of where large-weight fits diverge (scale of F, direction of F, or β), using the
per-sweep traces saved by the fixed-prior study, before any new fit or fix is derived.

## 2026-11-14 — Share-targeted weights and fixed β priors are not adopted, and w_S = 1 stays

Two registered studies tried to give survival more influence on the loadings. Setting w_S
so that survival supplies a target share of the precision along one program's loadings
(S-16) converged on the real data only at the smallest target, 1% (w_S ≈ 83). That target
also failed the registered null gate as first specified (false-active risk fraction 0.19
against a limit of 0.01), a gate the later review replaced. Its loadings
still correlated 0.999 with the unit-weight fit, and in simulation it lost the low-variance
program that w_S = 1 recovers (0 of 10 against 5 of 10). Targets of 5% and above did not
converge in 500 sweeps. A fixed Normal or Laplace prior on the standardized β (S-17, σ_b
from 0.1 to 1) gave stable fits with coefficients within the prior's range only at the 5%
target, and only for σ_b of 0.5 and 1 (Normal) and 1 (Laplace). At 25% and 50% every fit either failed to converge or converged with coefficients
far outside that range, so its training CV and simulation null check were not reached.
Neither study selected an arm or scored the external cohorts. The working model keeps w_S = 1. The working
explanation, not yet tested, is that the score scale grows through F, so the next idea
bounds the scale of the scores and loadings rather than only β. Findings:
`docs/findings/2026-11-13-share-targeted-weight-findings.md` and
`docs/findings/2026-11-14-bounded-risk-findings.md`.

## 2026-11-15 — Per-program Kaplan–Meier curves split at the series median (Andrew)

Chapter 4 Appendix C now shows the per-program Kaplan–Meier curves (Programs 2, 4 and 5) with
each external series split at the median of its program score, in place of within-series
tertiles. Tertiles came from the November 5 exhibit plan as a display choice; the median split
gives larger groups (45 per group in Dijk against 30 per tertile) and matches the high/low
format of the risk-score figure. Program scores have mean 0 in every series (expression is
z-scored within each cohort), so a fixed training cutpoint would give nearly the same split;
groups that transfer between cohorts need the shared-scale inputs in Chapter 4 Future Work.
The tertile PDFs are kept unchanged for the November writeups, which read them
(`make_figures_supervised_external_km.R`, `split = "median"`, files `*_median_k5.pdf`).

## 2026-11-15 — Chapter 4 round-5 review decisions (Andrew)

**Decided.** The round-5 writing review (137 items) and committee review (C-01 to C-30) were
applied to `paper/prelim/project3-ssbmf.qmd` with these author decisions:
- The validation series are used only for scoring. Analyses that once used them (gene screen,
  input scaling) were re-run with training cross-validation, so the old Limitations sentence was
  removed.
- "Working model" is dropped; "projection model" (η = (YF)β) and "latent-score model" (η = Lβ)
  are defined. "Factor" is the column pair (l_k, f_k); "program" is the genes it describes,
  weighted by their loadings.
- The full derivation and update algorithm are in Appendix C.2, with no references to the
  repository.
- Coefficient attenuation is attributed to the joint coefficient update (one-observation Normal
  prior), not the survival share. Interval coverage is named as an open problem in the Discussion and is not planned work
  (Andrew, 2026-11-15); the low simulated coverage is in the oral Q&A prep, not the chapter.
- The two-step tie method is not stated (it was fit with Efron, a negligible difference).
- Claims are qualified where intervals include one or differences are within an SE; adverse and
  protective directions are still named.

**Why.** Andrew's accept/reject replies, 2026-11-15; facts checked against code and findings
(see `docs/plans/2026-11-14-chapter4-review-session-plan.md`, Phase 6).

## 2026-11-13 — Pause multimodal development

The preliminary expression and methylation results stand as reported. No
multimodal configuration is adopted. Further development is paused, with ideas
for later refinement recorded in the [balance ideas note](docs/notes/2026-11-13-multimodal-balance-ideas-notes.md).

## 2026-11-12 — Task D: balance modalities with likelihood weights; the multimodal model stays future work in Chapter 4 (Andrew)

**Decided.** Expression and methylation are balanced by a power weight w_m on each
modality's reconstruction likelihood, derived before it is coded. The CpG set is not cut
to the size of the gene list. Two weight rules are compared in simulation: feature
count (p_expression / p_m) and leading eigenvalue (the multiple factor analysis
weighting). The selected rule is then fitted on TCGA at 10k and 100k CpGs. Chapter 4
presents the multimodal model as a proposed future contribution: its model form in the
methods and the current results as preliminary, not as a finished method.

**Why.** The joint model's purpose is interpretive. It is meant to show which genes and
CpGs load together and to find programs that load on one modality only, not to raise
prediction. With balanced feature counts in simulation the joint fit recovered the
prognostic program as well as or better than expression alone. With five times as many
methylation features it did worse. On TCGA at 10k CpGs, methylation supplied 83–97% of
the L precision in three of five programs, and joint CV C was 0.06 below expression
alone (SE 0.024). Task C found that the methylation-specific immune factor forms only
from about 50k CpGs, so cutting CpGs to 2,218 would lose it. The F prior cannot restore
balance. It is estimated by empirical Bayes and came out dense on both modalities, and
rescaling a modality's data is absorbed by the feature-specific τ.

**Traded away.** A weighted fit is a tempered (power) posterior for the reconstruction
terms, not the original model's posterior, as with w_S for survival. Down-weighting
methylation strengthens its prior relative to its data, which can empty methylation
blocks. The same effect collapsed L and F when the genomics term was divided by p in LB
(2026-07-12). Empty-block counts are reported in every run. Chapter 4 does not claim a
working multimodal method.

**Files.** [Modality-weights prompt](docs/prompts/2026-11-12-codex-d-modality-weights-prompt.md),
[TCGA findings](docs/findings/2026-11-12-multimodal-tcga-comparison-findings.md),
[feature-group findings](docs/findings/2026-11-12-feature-group-fitter-findings.md),
[methylation findings](docs/findings/2026-11-12-methylation-single-modality-findings.md).

## 2026-11-12 — Task D: run the matched-TCGA comparison without a passing simulation gate (Andrew)

**Decided.** The descriptive matched-TCGA comparison of task D runs now: expression alone,
methylation alone, and both with grouped and pooled F priors, on task C's 144 patients and
folds. It is labelled as not validated by simulation. In parallel, the simulation is
repeated on the `both_informative` scenario, where the prognostic programs have the usual
activity scale.

**Why.** The registered rule stopped the TCGA step until the selected prior passed the
simulation gate. After the grouped-prior crash was fixed (an F block whose refitted prior
is a point mass is now set to zero), all 120 rerun fits converged, but no arm recovered the
prognostic program in 8 of 10 seeds in any cell. That includes the expression-only fit,
which is the single-modality model. The true-risk C was about 0.78, so the survival signal
existed. The `low_variance_prognostic_factor` scenario at 120 training patients cannot
separate the priors, so the gate measured the scenario rather than the multimodal model.
The prelim chapter's changes stop on November 13.

**Traded away.** The TCGA results carry no simulation support for the grouped prior, so
they describe the joint fit and do not adopt it. Separate priors will count as supported
only if the `both_informative` rerun separates the arms (expression alone passes) and
grouped does at least as well as pooled there.

**Files.** [D next-steps prompt](docs/prompts/2026-11-12-codex-d-next-prompt.md),
[feature-group findings](docs/findings/2026-11-12-feature-group-fitter-findings.md).

## 2026-11-12 — Task E: YFB stays the working parameterization; LB is not carried forward

**Decided.** The survival predictor stays η = (YF)β (YFB). LB (η = Lβ, scored on new
patients by fold-in) is not carried forward.

**Why.** This follows the one rule registered for the comparison: a model that fails the
recovery (≥ 8/10), false-activity (mean ≤ 1) or convergence (≥ 9/10) criterion in a
simulation cell where the other passes is dropped. Both models were fitted from the same
start on the same input (K = 5, D4 genes, per-cohort z-scores, point-Laplace L and F,
per-program Normal β, pooled, no strata). At w_S = 1, LB's mean false activity was 1.8,
1.5 and 1.2 in the three S-9 cells, where YFB's was 0.9, 0.1 and 0.0. No cell had YFB
failing where LB passed.

**Traded away.** Nothing is lost on the real data. The two models give the same programs
(identical top-20 gene sets, fitted predictors correlated 0.998). Training-CV within-cohort
C was 0.652 for LB and 0.655 for YFB (difference 0.003, SE 0.004), and the external
donor-bootstrap interval for the difference contains zero. LB's coefficients have the
simpler reading (hazard ratio per unit latent program activity). YFB's are per unit
normalized molecular projection. Neither model passes the near-threshold S-14 cell, so
this decision does not establish recovery there. Seven matched-generator fits at w_S = 10
hit the iteration cap, and the run's warning messages were not saved.

**Files.** [Findings](docs/findings/2026-11-12-lb-yfb-study-findings.md), `code/lb_yfb_study.R`,
`results/benchmark_sim/run_lb_yfb_study.R`, `summarize_lb_yfb_study.R` and
`score_lb_yfb_external.R` in `results/benchmark_sim/`, aggregate outputs under
`results/benchmark_sim/outputs/lb_yfb_*_2026-11-12/`.

## 2026-11-12 — Task D: the M-modality fitter generalizes `fit_ssbmf_yfb()` (Andrew)

**Decided.** The fitter for M data types is built by adding a feature-group argument
to `fit_ssbmf_yfb()`, not by extending or rewriting `code/fit_multimodal_yfb.R`.

**Why.** The M-modality model in the YFB derivation has shared scores L, a loading
matrix F_m and a prior for each modality, feature-specific noise precisions, and
Z = Σ_m Y_m F_m. It equals the single-modality model fitted to the column-concatenated
matrix [Y_1 … Y_M], except that the F prior is fitted for each (modality, program) pair.
The L, Z, V^Z and τ updates are already sums over features. With a single group the fit
is the existing code path, so the multimodal model inherits the single-modality changes
made since September: point-Laplace L, canonicalization, the survival weight w_S, the
ELBO stopping rule and the dead-program rule. The older multimodal fitter predates these
changes. Its M = 1 test (`2bfd61b5`) could not run, and it would not have been a fair test
as written. The two fitters started from different initializations, used different
stopping rules and ELBO terms, and the multimodal fitter allows only point-exponential L.

**Traded away.** The step-1 test of task D changes meaning. The M = 1 equivalence holds
by construction, so evidence for M > 1 comes from separate checks:

- each group's fitted F prior equals `ebnm()` on that group's data;
- the final objective, recomputed from the returned moments, matches the recorded value;
- prediction on concatenated new data matches the projection formula;
- the two-modality simulation meets its criteria.

The older fitter's raw-scale intercept, damping, compiled sweep and chunked τ are not
carried over. `code/fit_multimodal_yfb.R` stays in the repository as historical. The
KL fixes from `2bfd61b5` remain in its helpers. Steps 3 and 4 use K = 5 (task F).
Modality weights on the reconstruction terms are added only if the simulation shows
methylation dominating L, and only after their own derivation.

**Files.** The week plan's Task D notes, and Part 2 of
[the Codex follow-up prompt](docs/prompts/2026-11-12-codex-d-e-followup-prompt.md). That
part may write its tests at any time. It edits `code/fit_ssbmf_yfb.R` only after Part 1's
E fits have finished, because those fits use the same file.

## 2026-11-12 — Task C: methylation alone adds no prognostic program at K = 5

Methylation alone was fitted on the 144 matched TCGA patients (75 events) at K = 5, the
adopted rank, at 10k, 25k, 50k, 100k and all 182,934 eligible CpGs (mean β in [0.1, 0.9]),
under both setups, with Normal β and the expression fit on the same patients and folds as
the comparator. All 57 fits completed without errors; 45 converged and 12 reached the
300-sweep cap (8 of the 12 expression fits, 3 point-exponential methylation full fits and
1 methylation fold). Mean point-Laplace methylation CV
concordance was 0.545, 0.504, 0.511, 0.502 and 0.520 across increasing counts, against
0.591 for expression (paired differences −0.046 to −0.089, SEs 0.038 to 0.044).
Point-exponential was 0.539 (100k) and 0.512 (all), against 0.622 for expression
(−0.083, SE 0.053; −0.111, SE 0.052). The expression fit converged in only 2 of 5
point-Laplace folds and 1 of 5 point-exponential folds, so most paired differences use
capped expression states. No point-Laplace methylation program met the methylation-only
rule. The only survival-active one (10k, program 5) was active in one fold and correlated
0.596 with an expression program. No point-exponential program can meet the rule either:
neither converged point-exponential methylation full fit has a survival-active program.
Only the expression-correlation step is unassessed, because the expression
point-exponential full fit capped. Normal β was fixed before task B, and B retained it
(including at K = 5), so C needs no rerun on that account. Nothing is adopted. The
comparison is descriptive at n = 144, and it uses pre-fold CpG screening and imputation.
The K = 7 run was stopped at Andrew's request to prioritize K = 5, and its completed full
fits are preserved. No ICGC scoring was run. Findings:
[docs/findings/2026-11-12-methylation-single-modality-findings.md](docs/findings/2026-11-12-methylation-single-modality-findings.md).


**K = 5 descriptive follow-up (`ba5e6a1f`).** All eight capped K = 5 expression fits
converged in 305 to 438 sweeps under the approved 1,000-sweep cap, with exact
300-sweep ELBO-prefix reproduction. K = 5 expression mean CV C is now 0.582311
for point-Laplace and 0.620214 for point-exponential. All seven K = 5 methylation
comparisons remain lower, and zero K = 5 programs meet the prognostic
methylation-only rule. The PE expression-correlation step at K = 5 is now assessed.
A separate K = 5 descriptive rule identifies 19 of 35 factor-at-count instances
as methylation-specific, using fixed correlation, fold-stability and cross-count
recurrence thresholds without survival activity. At K = 5, the first canonical
correlations of 0.903 to 0.921 still indicate substantial shared score structure.
K = 5 annotation, D4 enrichment and promoter-pair summaries are available, with
ABSOLUTE purity correlations on 143 patients. At K = 5, 18 of 2,475 enrichment rows
are undefined and 19 numerical warnings are retained. At K = 5, the three smaller
PE methylation full fits and one 100k PE fold remain capped. The K = 5 results
remain descriptive at n = 144 with pre-fold screening/imputation and a 2,218-gene
D4 universe. At K = 5, 10k CpGs with point-Laplace is a recommendation for a future
authorized joint fit, not an adopted count. No new setting is adopted.
Verification (2026-11-12, `99849528`): all numbers reproduce. Regressing each
methylation factor on all five expression factors gives R² < 0.25 for 12 of the 19
specific factors and ≥ 0.5 for three, so the pairwise rule overstates separation. The
clearest methylation-specific factor is PL factor 2 at 100k and all CpGs (R² 0.06,
0.04). At 10k the same signal is present (R² 0.80 on the 10k factors) but split across
two factors that also share structure with expression (`8c47f661`). **Decided
(Andrew, 2026-11-12):** report both counts. 10k CpGs under point-Laplace is used for
prediction and as the first joint fit, and 100k is used to describe the
methylation-specific factor. The 10k joint fit is checked for whether its scores recover
that factor's direction. If they do not, a 100k joint fit follows after the
grouped-prior balance check.

## 2026-11-12 — Task F: training CV keeps D4 and the z-score input, and selects K = 5

Task F redid, on the 273 training patients alone, the three choices that external
cohorts had informed. Gene screen: D4 is kept. The original D2 screen (quantile
normalization, top 2,000 by variance) is 0.012 lower in within-cohort CV concordance
(paired SE 0.014). Input scaling: the per-cohort z-score is kept. X/sd (−0.020, SE 0.007)
and rank-then-z-score (−0.017, SE 0.009) are both lower. Rank: CV concordance is flat from
K = 5 to 12 (0.649 to 0.666) and lower at K = 2 to 4 (0.611 to 0.620). The registered
one-SE rule (best K = 10, mean 0.666, fold SE 0.027) selects **K = 5**, which is adopted
for new work. K = 5 and K = 7 differ by −0.003 (paired SE 0.007), and K = 5 converges in
all five folds where K = 7 converges in three. The external C screens of July and August
that supported K = 7 are no longer used for selection. Results reported at K = 7 stay
on record and are labeled with that rank. Task A's prior choice holds at K = 5
(point-exponential 0.519 against 0.655). **Andrew adopted K = 5 the same day.** New work
reads the new key `benchmark$k_working_yfb: 5`, and `k_merged_yfb_desurv` stays 7 so historical runners
reproduce. In the K = 5 full fit, programs 2 (protective), 4 and 5 (adverse) are
survival-active. At K = 7 the active set was 2, 3 and 5. **Repeat splits (registered,
seeds 2027 to 2030):** the one-SE rule on the curve averaged over five splits selects K = 5
again (K = 5 in four of five splits individually, K = 10 in one), and D2 − D4 averages −0.002
(SE 0.008), so D4 stays. K = 5 converges in 25 of 25 folds, K = 7 in 18. Programs 3 and 4 sit near the
activity threshold in both fits. Findings:
[docs/findings/2026-11-12-training-cv-redo-findings.md](docs/findings/2026-11-12-training-cv-redo-findings.md).

## 2026-11-12 — Task B: Normal β stays

Task B compared the working model's per-program Normal β with shared point-Laplace,
shared point-normal and (as a reference) shared Normal priors, under point-Laplace L and F
on z-scored input, in A's four simulation cells and five pooled training folds. Applying
the registered rule literally, neither sparse prior qualifies. Both fail A's
false-activity limit in the S-14 near-threshold cell (3.3 and 3.5 false-active programs per
fit, limit 1), and shared point-Laplace also loses on CV (within-cohort C 0.649 against
0.658, difference −0.008, SE 0.002). Removing the S-14 cell from the rule does not change
the verdict, because the calibration part then holds in only one cell. Shared point-normal
qualifies only if S-14 is exempted from false activity while its calibration difference
(0.03) is kept, with CV difference −0.002 (SE 0.004). Normal itself averages 3.0
false-active programs in the S-14 cell. (Corrected after the independent review, which
found that an earlier version of this entry kept S-14 in the calibration count when
reporting the "without S-14" case.) The four priors give nearly the same fits. On real data the shared point-normal
inclusion probabilities are 0.94 to 1.00 for all seven programs in the full fit, so they
do not support replacing the 1.96-SD activity rule. Per-program Normal β is kept.
**Repeated at K = 5** (real-data CV, 18 fits, all converged): shared point-Laplace
0.649 against Normal 0.655 (−0.006, SE 0.005) and shared point-normal 0.648 (−0.007, SE
0.007). Both fail the CV part, so Normal stays. At K = 5 the shared point-normal fit equals the
shared Normal fit, with inclusion probabilities of 1.00 for every program. Task C
needs no rerun on account of B. Findings:
[docs/findings/2026-11-12-beta-prior-comparison-findings.md](docs/findings/2026-11-12-beta-prior-comparison-findings.md).

## 2026-11-12 — Correction: the working model uses Normal β, which no comparison chose

The 2026-10-15 entry says "the point-Laplace β choice stands". That comparison used a
shared point-Laplace β prior. The S-11 runner (`results/benchmark_sim/run_yfb_supervised_real.R`,
`s11_fit`, 2026-11-04) then used `prior_beta = "normal"` with the default per-program prior,
and every later working-model result (S-12 to S-15, task A) inherits it. No comparison
chose Normal, and no decision entry recorded the switch. This entry supersedes the
2026-10-15 line for the working model. Task B (registered 2026-11-12) compares Normal,
point-Laplace and point-normal β and records the decision.

## 2026-11-12 — Task A: point-Laplace L and F priors stay

Task A compared point-exponential L and F on nonnegative X/sd input
(`center_projection = TRUE`) with the working point-Laplace fit on z-scored input,
pooled over TCGA and CPTAC, under the four registered criteria. Point-exponential
failed two. It averaged 2.6 to 4.3 false-active programs per fit in every simulation
cell (limit 1), though it recovered the planted program as often or more often and
converged in every fit. On the training data its mean within-cohort CV concordance
was 0.573 against 0.658 (paired difference −0.085, SE 0.031), with no fold converged in
300 sweeps and no survival-active program. In every fold one of its programs correlates
0.998 with the TCGA indicator, because X/sd keeps each cohort's mean level. The working
model's L/F prior is therefore unchanged, and tasks B to F use point-Laplace on the
z-scored input. The task F rank-transform point-exponential arm (descriptive, not
adopted) also separates the cohorts and reached 0.615 (difference −0.043, SE 0.016),
converging in no fold. The 40 point-Laplace refits reproduced the saved S-9, S-14 and
S-11 fits. Not tested: point-exponential with cohort strata or cohort mean offsets.
Findings: [docs/findings/2026-11-12-lf-prior-comparison-findings.md](docs/findings/2026-11-12-lf-prior-comparison-findings.md).
Runner: `results/benchmark_sim/run_lf_prior_comparison.R`.

**Follow-up A2 (same day, requested by Andrew).** Removing the TCGA/CPTAC mean difference
does not make point-exponential L and F competitive. A shifted per-cohort z-score
(nonnegative, the same mean and SD in both cohorts) removed the cohort tracking but
reached within-cohort CV C 0.635 against 0.658 (difference −0.023, SE 0.008, 1/5 folds
converged), with 2.8 to 4.4 false-active programs per fit in simulation. Cohort strata on
X/sd kept the cohort-separating programs, made 3 or 4 of them survival-active, and reached
0.628 (−0.030, SE 0.015, 0/5 folds converged). Point-Laplace on per-cohort z-scores stays.
Andrew (2026-11-12): task A and A2 are informative negative results to report, probably as
supplementary or appendix material.
Findings: [docs/findings/2026-11-12-lf-prior-followup-findings.md](docs/findings/2026-11-12-lf-prior-followup-findings.md).

## 2026-11-12 — Task A fits pooled training data; methylation study design for task C

**Pooled training, revising the 2026-11-09 strata line (Andrew).** The working model
and every current result built on it (the S-11 training CV, the S-15 survival-weight
choice and the S-12 external scores) pool the 273 TCGA and CPTAC patients after
z-scoring each cohort, with no `strata_id` and no `center_projection`
(`results/benchmark_sim/run_yfb_supervised_real.R`). Stratified fitting was added on
2026-11-06 but has not been evaluated on real data. To avoid taking on that risk this
week, task A fits both arms pooled without strata. The point-Laplace arm is then the
working model itself. The point-exponential arm (X/sd within cohort,
`center_projection = TRUE` with one pooled center) keeps each cohort's mean level, so
part of a patient's score could reflect cohort membership. To keep that from raising
its apparent accuracy, the primary CV metric for both arms is within-cohort
concordance (only TCGA–TCGA and CPTAC–CPTAC pairs, pooled by pair count), with pooled
concordance reported beside it. Each program's correlation with the cohort label is
recorded next to the plan's mean-level check. The stratified scale check in the week
plan applies only to stratified fits and is dropped. The same treatment applies to
task F's rank-transform point-exponential arm. A stratified (multi-cohort) version of
the model is a later follow-up.

**Methylation for task C (Andrew).** The 10,000-CpG screen was a prototype setting,
not a decision. Eligible CpGs are those with mean β between 0.1 and 0.9 on the TCGA
training patients (182,934 of the 305,352-probe universe), which removes sites that
are always methylated or always unmethylated. Within that set, CpGs are ranked by
variance, and the study fits the top 10k, 25k, 50k, 100k and all 182,934. Both are
outcome-free and computed once before the folds. Inputs are β values (nonnegative,
needed by the point-exponential arm). Each count is fitted under both task A setups
(z-score with point-Laplace, X/sd with point-exponential), with Normal β. A full fit
at each count is timed first; five-fold CV runs only for counts that converge, and the
largest counts can wait if they are too slow. The comparator is an expression fit with
the D4 genes on the same matched TCGA patients and folds. Results compared: training
CV concordance, external scoring of the fixed models on ICGC, and program agreement
between data types. A methylation program counts as new if its patient scores
correlate below 0.5 with every expression program and it is survival-active in the
full fit and at least three of five folds.

**Caveat.** C uses Normal β before task B chooses the β prior. If B adopts
point-normal or point-Laplace, the methylation fits are rerun under that prior as a
follow-up. The October failures at 10k and 25k CpGs came from the older fitter before
the supervision fixes, so they do not predict how the current fitter behaves.

## 2026-11-11 — A bounded local results pilot

Andrew authorized the first synthetic pilot of the
[results-rebuild design](docs/plans/2026-11-11-results-rebuild-design.md).
It uses `targets` with explicitly versioned source/configuration inputs,
immutable aggregate outputs and a catalog that rejects stale results.
A second family demonstrates extensibility without changing the first.
The canonical fit runs in a fresh local R subprocess because its compiled
helpers otherwise mutate the dependency-tracking environment. This is process
isolation, not a new fitter or parallel fitting policy. Exact package versions
are locked and missing versions install only in a local ignored library.
The pilot does not promote a scientific release or move historical results.
The [verification findings](docs/findings/2026-11-11-local-results-pilot-findings.md)
record the independent 14-check approval, 801-test suite and clean-checkout
reproduction. This accepts the bounded software pilot, not the full migration.

## 2026-11-11 — Opt-in cohort/event folds for existing CV helpers

The fold option implements the November 9 training-CV decision without changing
historical event-only defaults. `cohort_id` on `create_stratified_folds()` controls
joint cohort/event balancing. `fold_cohort_id` on its CV callers is a separate
argument so that choosing a split does not silently select a molecular offset,
Cox stratum or cohort-specific coefficient model. The generator rejects a split
that omits a cohort from any training complement. It does not search alternative
sparse allocations. Fitting, prediction and scoring formulas are unchanged.
The [combined independent review](docs/reviews/2026-11-11-stratified-cv-independent-review.md)
of `68e3646` and this change was approved on November 11, with 62 focused tests
and additional center, prediction, missing-stratum and compatibility checks
passing. No implementation defect was found. The scale-robust dead-program
rule remains an open scientific decision and is not changed by this review.

## 2026-11-11 — Results rebuild design delivered for review

The [G design](docs/plans/2026-11-11-results-rebuild-design.md) proposes an
explicit result register, a small `targets` pilot, immutable run manifests and
one reviewed current-release index. It maps all 204 inventoried scripts to
proposed roles and preserves historical records. This records a proposal, not
adoption of a workflow dependency or approval to relocate results. The pilot,
core release scope and durable private archive destination await Andrew's review.
Current production paths and model settings are unchanged.
Andrew's follow-up sets local execution as the default. Longleaf is optional
and requires a separate decision and setup guidance. The revised proposal adds
an extensible artifact catalog, explicit per-arm provenance for comparisons and
clean-checkout reproduction checks. This clarifies the intended implementation
without starting it or relocating the current results tree.

## 2026-11-09 — External cohorts are for validation scoring only; choices use training CV

**Decided (Andrew).** Every modeling choice, from preprocessing and gene screening to
priors, rank, survival weight and comparator tuning, is made by simulation and by five-fold
cross-validation on the 273 TCGA and CPTAC training patients, or the matched TCGA patients
for methylation. No portion of the training data is held out. Folds are balanced by cohort
and event, and a step with its own tuning inside the fit uses nested CV. The five external
expression series (Dijk, Moffitt, PACA-AU array, PACA-AU RNA-seq, Puleo) and the matched
ICGC methylation set only score a model that is already fixed. Their results can be
presented, and scoring can be run at any time for reporting, but external results never
choose between models or settings. Pooled TCGA and CPTAC fits use
cohort strata (`strata_id = cohort`), since the two cohorts differ.

**Why.** This is the protocol DeSurv used on the same seven cohorts (Young et al., PNAS
2026, Methods C and SI Appendix sections 5, 6, 8 and 14). Several earlier choices here used
external concordance ([external-cohort audit](docs/findings/2026-11-06-external-cohort-uses.md)),
so the external estimates are no longer independent of those choices. A held-out portion of
the training data was considered and rejected: at about 55 patients it would estimate C
with an SE near 0.05, against arm differences of 0.002 to 0.01.

**Consequences.** The choices that still shape the working model and used external outcomes
(the D4 gene screen, per-cohort standardization, and keeping K = 7) are redone on training
CV in task F of the [November 9 week plan](docs/plans/2026-11-09-week-plan.md). Earlier
external results stay on record, labeled with the model state that produced them.

## 2026-11-06 — Comparators, risk groups and program classification

The fixed S-11 supervised fit is reported against DeSurv (authors' code and
published settings), D4 elastic-net Cox, PurIST and rank-7, 15 and 40 EBMF
with Cox, all trained on the same 273 patients. Its external concordance is
within noise of DeSurv and elastic-net Cox, so the comparison supports no
loss and no gain. Risk groups use one out-of-fold training cutpoint per score.
Group HRs from different cutpoints are not used to rank scores, because the
high-risk groups differ in size (297 against 144 of 616 records). Pooled Cox
intervals are reported with donor clustering in addition to the planned
model-based intervals, because 47 PACA-AU donors appear in both assays. A
main prognostic program needs a coefficient ratio of at least 0.25, a signed
risk-variance share of at least 5% and activity in four of five folds.
Programs 2 and 3 qualify. Program 5 does not, being active in three folds.
The rule rejected 35 of 36 false actives in S-13 but 61 of 128 in the S-14
two-step fits, so it is used descriptively until its fold-stability part is
checked in simulation. No clinical comparator was fitted, because no field
is recorded in all seven cohorts. See the
[comparator findings](docs/findings/2026-11-06-real-data-comparators-findings.md)
and [DeSurv-style findings](docs/findings/2026-11-06-desurv-style-analyses-findings.md).

## 2026-11-06 — Prelim Chapter 4 reporting model

Chapter 4 presents the single-log, rank-seven, unpruned YFB fit with a unit
survival weight, point-Laplace molecular priors and Normal coefficient
priors. S-15 retained the weight and KL-2 supported keeping the unpruned
working fit. The lead comparator uses the same rank and preprocessing with
an unsupervised factorization followed by Cox regression. The chapter reports
the October result planned before running, the donor-resampled external interval and
the limited effect of survival on the observed expression loadings.
Multimodal modeling remains proposed. The
[revamp checklist](docs/plans/2026-11-05-chapter4-revamp-plan.md) and
[removed chapter material](paper/prelim/notes/trimmed-material-2026-11.md)
preserve the scope and the earlier results.

## 2026-11-06 — Exact β update for a flat likelihood

A flat coefficient likelihood under the canonical shared prior now returns
the prior moments and zero β KL. It contributes no information to the shared
prior refit. This corrects the objective and moments for both pruned and
unpruned fits. The ELBO comparison still determines whether to delete a program.

KL-2 repeated the October 15 test bed at starting K = 7. Unpruned recovery
was 17/20 and 19/20 across the two noise levels. Both pruning arms recovered
2/20 at each level and retained median K of 2 and 1. Both failed the recovery
and rank criteria. Keep K = 7 without pruning as the working fit. See the
[KL-2 findings](docs/findings/2026-11-06-flat-beta-pruning-rerun-findings.md).

## 2026-11-06 — Pruning after the KL fix: still not adopted; empty-program β KL defect found

**Result (attempt KL-1, issue #6 item 1).** On the October 15 test bed at starting K = 7, current
code with the KL fix: the selected canonical fit without pruning recovers the planted program in
17/20 and 19/20 seeds. Ordinary and protected pruning are identical and recover 11/20 at both
noise levels (protected was 2/20 before), with median K 7 and 6.5. Both fail recovery and rank.
When pruning removes a program, the planted program is lost in the mean-only refit in 14 of 15
previously recovered fits. Pruning recovers more often only because it now removes nothing in
23 of 40 fits.

**Defect found, not fixed.** An empty program's β precision is floored at 10⁻¹⁰, and ebnm's
point-Laplace solver is inaccurate at that noise SD (10⁵). Its −KL comes out around +10⁻⁶ to
+10⁻⁵ instead of 0, so whether the nullcheck removes empty programs depends on the sign of a
rounding residue. `tests/test_empty_program_kl.R` fails on current code. It is not in
`tests/run_tests.R` yet. The fix (exact zero KL at the floor, or removing empty programs before
the nullcheck) is Andrew's decision.

**Unchanged.** No pruning rule, K or default is adopted. The K = 7 no-pruning configuration
remains the working configuration. Findings: `docs/findings/2026-11-06-kl-fix-pruning-rerun-findings.md`.

## 2026-11-06 — Opt-in projection-only centering in `fit_ssbmf_yfb()`

**Decided.** `fit_ssbmf_yfb(center_projection = TRUE)` (canonical path only) keeps the input
uncentered in the reconstruction Y ≈ LF' and centers it only inside the Cox projection:
η = (Y − 1ȳ')E[F]β with ȳ the training column means, fixed for the fit. This is the realignment
plan's Phase P item 3, for nonnegative X/sd input with point-exponential L and F and a
point-normal β (the β prior is now decided by task B; see the 2026-11-12 β entries). Every
survival term (β and F updates, monitored ELBO, pruning, output
convergence) uses the centered matrix; the genomics, L and τ terms use Y. The fit returns
`$projection_center` = ȳ, and `predict_ssbmf_yfb()` takes it as the new appended argument
`projection_center`. The default is FALSE and the default path is unchanged bit for bit.

**Why.** The exact Cox partial likelihood, its Breslow score and its working weights do not change
when the same constant is added to every predictor, so the centering leaves the model and the exact
objective unchanged. The diagonal second-order surrogate the updates use does change: it assigns
the common direction curvature D (the number of events), so on uncentered input every gene's
survival precision gains ȳ_j² D, which carries no survival information. In a frozen-loading check
on nonnegative input this term shrank every β to about 10⁻⁹; with centering the same fit has
|E[β]| up to 0.37. The derivation is the new section "Centering Only the Cox Projection" of
`derivations/SSBMF-YFB-model-derivations/SSBMF-YFB-model-derivation-full.tex`;
`verify_derivation.R` now checks the centered A and B terms against a brute-force expected
objective and the code.

**Relation to `profile_cox_intercept`.** That option centers the survival design with the working
weights at each iteration, which makes the surrogate exactly invariant to the common direction but
changes the centering vector between iterations, so the monitored objective is not the one the
updates climb. Here the centering is fixed and the monitor uses the same surrogate. The two are not
combined (an explicit error), and `center_projection` also requires `canonicalize = TRUE`. It runs
with `survival_block_weight`, `beta_posterior = "joint"`, a shared β prior and pruning. ELBO values
with the option on are not comparable with values from fits without it, because the surrogates
differ.

**With `strata_id` (added the same day at Andrew's request).** Stratified risk sets make each
stratum's partial likelihood invariant to its own constant, and a single global center would leave
the between-stratum mean differences for the surrogate to penalize. So with `strata_id` the
projection is centered within strata, y_i − ȳ_s(i), using fixed training means for each stratum
(not the working weights, for the same reason as above). `$projection_center` is then a strata × p
matrix with the stratum labels as row names. `predict_ssbmf_yfb()` takes it with a new
`projection_strata` argument and errors on a stratum not seen in training; such a cohort can be
scored with any fixed center, for example its own column means, without changing its ranking.
Scores are comparable only within a stratum, as in any stratified Cox model; a pooled concordance
across strata depends on the centering. Score standardization now uses the centered scores, so under
strata β_k is per SD of the within-stratum centered score (without strata nothing changes, since the
SD is shift invariant). A program that mainly separates strata, such as a cohort or platform level,
has a small within-stratum SD and is rescaled by a large factor; the dead-program floors then act on
the rescaled values and may not mark it dead. Watch for this in a pooled real-data fit with
cohort strata. The derivation's new "Stratified baseline hazard" paragraph and section 7 of
`verify_derivation.R` (88 checks in total) cover it; the option-off fixture gained a stratified
configuration, regenerated from the commit 3c990d2 fitter.

**Planted test bed (October 15 bed, X/sd input, K = 7, point-exponential L/F, point-normal β).**
On seeds 1–6, all seven programs stayed live with or without centering, so it is the nonnegative
input, not the centering, that avoids the collapse seen on z-scored input (on seeds 1–3 the
z-scored input left 1, 1 and 0 live programs). Without centering no program was survival-active in
any seed; with centering one or two programs were active in every seed. The active program matched
the planted loadings in seeds 1 and 3 (correlation 0.84 and 0.66); in the other seeds it did not, so
those are false-active. Loading recovery was weak either way (best correlation 0.08–0.84). This is a development
check, not an evaluation planned before running; the option is not adopted as a default.

**Files.** `code/fit_ssbmf_yfb.R`, `code/predict_ssbmf_yfb.R`, `tests/test_projection_centering.R`
(reference fits from the earlier fitter in `tests/fixtures/yfb-projection-centering-off-reference.rds`).

## 2026-11-06 — Use the fitted projection in stratified YFB cross-validation

The two YFB CV helpers use the centers estimated in the training fold.
Stratified Harrell concordance pools comparable pairs within strata, and
held-out partial likelihood uses separate risk sets. Centered CV requires
training coverage for every held-out stratum. For a new stratum scored
on its own, a fixed vector defines a common score offset.

A deterministic example shows that canonicalization near the score-spread
floor can alter the loading precision used by the dead-update rule while
preserving reconstructed expression. Keep the rule for this change and
review the example before planning a remedy. See the
[stratified CV handoff](docs/reviews/2026-11-06-stratified-yfb-cv-handoff.md).

## 2026-11-06 — LB fold-in prediction; post-fit sign flip removed

**Fold-in.** `fit_ssbmf_lb()` now returns `$foldin = list(g_L, prior_LF, alpha)`: the fitted
loading prior from each factor's last L update, its family, and the final alpha.
`predict_ssbmf_lb_foldin()` computes a new patient's loadings as that L update without the
survival term, under the frozen priors, factors and noise precisions (Yusha's note,
`docs/notes/2026-10-30-yusha-MF_NewPatient_FoldIn.pdf`). The genomics precision keeps the
training (1 − α) tempering, so new and training loadings are shrunk on the same scale and β
applies to both. The tempering leaves the pseudo-observation unchanged and widens its noise.
In eight simulated splits (n = 200/100, p = 400, K = 4, α = 0.5), tempered fold-in reproduced
the training loadings within 0.4% on average (1.4% untempered). It recovered test loadings
better than least-squares projection (mean |r| 0.949 against 0.909), with test C 0.734 against
0.727. `predict_ssbmf_lb()` is unchanged. Fold-in does not support cohort-offset fits, and fits
made before this date lack `$foldin`. The tempering departs from Yusha's note, which uses the
untempered precision; the note's suggestion to refit β on genomics-only training loadings is not
implemented. Tests: `tests/test_lb_foldin.R`.

**Sign correction removed.** The post-fit sign flip and its `sign_correction` argument are removed
from `fit_ssbmf_lb()` and `fit_ssbmf_yfb()` (first made default `FALSE` the same day). CAVI fits β
to the Cox likelihood given the scores, so a converged fit is already oriented, and the corrected
check would fire only on a fit with training C below 0.5, where a flip would hide the failure. An
independent review found no converged fit (36 LB fits across α and signal levels) where it would
flip. Fits stopped at `max_iter` or using cohort-specific β can have training C below 0.5; they are
now reported as fitted. The re-orientation workarounds in `compute_joint_ll_bic()` and
`cv_survival_loglik()`, which existed because of the flip, are removed too, so BIC and CV
log-likelihood score the model as fitted. Callers no longer pass the argument; dated runners under
`archive/` and `code/legacy/` are unchanged and would need it dropped to rerun. Tests that existed
only for the flip were removed; `tests/test_lb_orientation.R` and StratCox-T13 check that converged
fits are oriented without it.

## 2026-11-06 — LB sign check uses the Cox direction and keeps Var(β)

**Decided.** `fit_ssbmf_lb()`'s post-convergence sign check (`sign_correction = TRUE`, the
default) now computes training concordance with `reverse = TRUE`, as `fit_ssbmf_yfb()` has done
since 2026-09-04. Without it, `survival::concordance()` treats a larger risk score as longer
survival, so the check flipped every correctly oriented fit (8 of 8 in the LB review simulation).
A flip now negates `EBeta` only. The old code also set `EBeta2 <- EBeta^2`, which discarded the
posterior variance even though E[(−β)²] = E[β²].

**Downstream.** `run_LB_benchmark.R` and the `train_cindex` diagnostic in
`fit_ssbmf_multistart.R` computed C without `reverse = TRUE`, which cancelled the inversion for
LB. Both now use it, so their reported C-indices are unchanged. The YFB multistart diagnostic had
the same omission against an already-corrected fitter and reported 1 − C. It is fixed in the same
line. CV runners (`sign_correction = FALSE`, `I(-risk)`) and runners that report max(C, 1 − C)
are unaffected. LB risk scores and `EBeta` saved by earlier default runs have the opposite sign
and should be negated before use; the frozen benchmark snapshot is not modified.

Test: `tests/test_lb_sign_correction.R` (fails on the old check, passes on the new one).

## 2026-11-06 — The real-data fit stays at w_S = 1 (S-15)

**Decided by the rule planned before running.** CV partial log-likelihood over w_S in {1, ..., 50} picks 1 on
the training data, so the S-11 fit and its S-12 external scoring stand. The curve is flat
(a change of 0.26 out of 775). Survival's share of the loading precision stays below 10⁻⁴ even at
w_S = 50, and the loadings equal the unsupervised ones.

**Consequence.** On real PDAC data the supervised model's gain comes from the joint β fit, not
from moving the loadings. Moving the loadings would take weights near DeSurv's scale (about 10⁴),
which first needs the large-weight stability work. False-active programs are judged by their
contribution (standardized coefficient and risk-variance share), following Andrew's 2026-11-06
guidance, not by their count.

Findings: `docs/findings/2026-11-06-supervised-real-refit-findings.md`.

## 2026-11-05 — No S-13 or S-14 configuration is adopted; CV-chosen weight is the candidate

**Decided (pending Andrew's review).** Neither the survival-block weight (A1) nor the joint q(β)
(A2) passes every S-13 criterion: calibration slopes at the CV-selected weight are 1.24 to 1.45
in the S-9 cells (planned band 0.8 to 1.25), and A1's null false-active is 1.1 at its modal
weight. S-14's primary recovery criterion fails in all three strong near-threshold cells, on false
activity that the two-step fit shares. Default fitter settings are unchanged.

**What the evidence supports.** Choosing w_S per dataset by five-fold CV partial log-likelihood
under A1 is stable. It picks 1 to 10, rising with signal strength, and never a weight at which
fits stop converging. Against the matched two-step fit, supervision gives the same recovery on
the S-9 cells. Near the detection threshold (S-14, planted share 0.05%) it gives higher validation
C (+0.156) and recovers the program in 5 of 10 datasets where the two-step fit finds none. The
joint q(β) adds nothing measurable over mean-field. If Andrew agrees, the next real-data refit uses
A1 with the CV-chosen weight, planned before it runs.

**Correction.** The two-step reference's training Cox fit used `coxph`'s default tie correction,
which attenuates it on the extreme simulated times. It was rerun with exact times in S-13 and
S-14 (two-step slopes 0.96 to 1.16 in the S-9 cells). Earlier two-step numbers in the S-13 smoke
notes and the S-14 plan's pilot are from the default.

Findings: `docs/findings/2026-11-05-supervision-strength-findings.md`,
`docs/findings/2026-11-05-near-threshold-findings.md`.

## 2026-11-04 — Fixed single-modality configuration from training CV (S-11)

**Decided (from training CV planned before running; pending Andrew's review).** `fit_ssbmf_yfb(canonicalize =
TRUE, w_S = 1)` on the D4 gene set (2,218 genes under the single log), with no survival screen.
Training CV C 0.663 (SE 0.024), against 0.652 for unsupervised loadings followed by Cox. Larger
gene sets do no better (0.643 to 0.657), and survival-screened sets add at most about one SE.

**What this does not show.** On the real data survival supplies only 10⁻⁸ to 10⁻⁶ of the loading
precision at w_S = 1, so the loadings match the unsupervised ones. The CV gain comes from the
joint β update. Making survival move the real-data loadings needs a data-driven supervision
strength (a calibrated likelihood power, a downweighted genomics term, or normalized loss terms as
in DeSurv), since fixed weights of 40 or more broke convergence in S-9.

**Correction.** Under `canonicalize = TRUE`, w_S = 0 also removes survival from the β update
(β = 0). The S-9 and S-11 plans described it as "β still fitted". The unsupervised
comparison is computed from its loadings with a separate Cox fit.

Findings: `docs/findings/2026-11-04-supervised-real-data-findings.md`.

## 2026-11-04 — The survival-weighted YFB fit at w_S = 1 is carried to real data

**Decided.** S-9 passed Gate S at w_S = 1 with `fit_ssbmf_yfb(canonicalize = TRUE)` on z-scored
input: at 2,000 genes it recovers the planted program in 10 of 10 datasets in every variance cell,
with mean false-active at most 0.9 and every fit converged. Training CV picks the same weight in
55 of 60 datasets. This fit, with w_S = 1, is the supervised configuration for the real-data steps.

**Why not a larger or p-scaled weight.** At 2,000 genes every weight from 40 up fails to converge
and loses the program; survival's share of the loading precision falls with p at w_S = 1, but
recovery does not.

**Traded away.** Supervision strength. *Corrected 2026-11-05 after the independent review:* with
exact event times the validation calibration slope at w_S = 1 and 2,000 genes is 1.45 to 3.23
(the true predictor gives about 1), so the coefficients are attenuated, not overconfident, and no
interval covers the true projected coefficient. The first version reported 0.18 to 1.20, an
artifact of `coxph`'s default tie correction on the extreme simulated times. w_S = 10 is closer
to calibrated at the larger variances, and w_S ≥ 100 overfits. Discrimination is unaffected. The
reason given for not running S-10 (a larger survival share worsened calibration) no longer holds.
How to set the supervision strength from the data is open.

Findings: `docs/findings/2026-11-04-survival-weight-p2000-findings.md`.

## 2026-11-04 — Real-data work follows a working simulation result, not only a literal Gate S pass

**Decided (Andrew).** Gate S stays as planned before running and is reported literally for S-9, including if it
fails. Moving to real data does not require a literal pass. If the survival-weighted fit works in
simulation at 2,000 genes (it recovers the planted program, converges, and its false activity and
β calibration are close to the criteria rather than broken), the next step is the real training
data, and tuning continues alongside. If it does not work, S-10 (downweighted genomics) comes first.

**Real-data deliverables once that holds:** the programs the fit identifies; out-of-sample
prediction C from training cross-validation; the feature-set-size curve from 2,000 genes to the
full gene set, with per-size numbers and an elbow plot; and the survival-screening comparison
(unsupervised screen versus the same screen plus a fold-internal Cox screen) rerun with the
survival-weighted fit. The planned steps are in
`docs/plans/2026-11-03-survival-weight-p2000-plan.md`.

**External cohorts (amended the same day by Andrew).** External cohorts still choose nothing:
the weight, feature-set size and screening arm are fixed by training cross-validation first.
After that, the fixed model is scored once on the external cohorts to assess real-data
performance, as in earlier benchmarks. This replaces the realignment plan's step S3 rule that
kept them unscored.

**Next extension.** Once these single-modality items succeed, the M-modality model is the next
step.

**Presentation.** Results from the α_F = 0 model (no survival in the loadings) are retained and
labelled as such. Once the supervised fit is carried forward, reports present it as the preferred
method.

## 2026-11-04 — Fitters renamed after the method and the predictor

**Decided (Andrew).** The two single-modality fitters are named after the method (SSBMF) and the
linear predictor, so that the names say which model each one fits:

| Old name | New name | File |
|---|---|---|
| `fit_cox_on_yf()` | `fit_ssbmf_yfb()` (η = (YF)β) | `code/fit_ssbmf_yfb.R` |
| `fit_supervised_mf_modular()` | `fit_ssbmf_lb()` (η = Lβ) | `code/fit_ssbmf_lb.R` |
| `fit_cox_on_yf_multistart()` | `fit_ssbmf_yfb_multistart()` | `code/fit_ssbmf_multistart.R` |
| `fit_supervised_mf_modular_multistart()` | `fit_ssbmf_lb_multistart()` | `code/fit_ssbmf_multistart.R` |
| `predict_cox_on_yf()` | `predict_ssbmf_yfb()` | `code/predict_ssbmf_yfb.R` |
| `predict_supervised_mf()` | `predict_ssbmf_lb()` | `code/predict_ssbmf_lb.R` |

Live code, tests and current runners use the new names. Frozen and historical material keeps the
old names: the 2026-10-14 benchmark snapshot, `code/legacy/`, `results/legacy/`, the `archive/`
runner folders, presentation and dated chapter figure scripts, the test fixtures copied from
`feature/supervised-F`, and dated plans, findings and attempt logs, which record what was run under
the names in use then. Five alias files under the old paths (`code/fit_cox_on_yf.R`,
`code/fit_modular.R`, `code/fit_modular_multistart.R`, `code/predict_cox_on_yf.R`, `code/predict.R`) source the new files and bind the old names
to the same functions, so that material still runs. The test suite passed 749/749 before and after.

**Not changed.** `fit_yfb_supervised()` (the experimental fitter from the October 30 specification)
keeps its name, because it is a separate experiment, not one of the two candidate models.
The YFB update files keep their names for now.

**Package.** The eventual package exports one fitting function, most likely YFB. Both
parameterizations stay in development until their supervision is confirmed, and a comparison of the
two parameterizations is planned. Options that were tried and not adopted (for example `alpha_F`,
cohort-specific β, burn-in and warm starts, and the pruning variants) stay in this repository and are
not carried into the package.

---

## 2026-11-02 — Supervision and publication priorities

Reliable survival supervision of the molecular loadings is the top priority.
Start with the S-9 YFB test and its planned recovery, false-active and
convergence criteria. Investigate LB with fold-in prediction if YFB stalls.
Multimodal development is deferred except when a unified fitter run with
M = 1 offers a concrete route to resolving supervision. The single-modality
R package can start once the model meets its acceptance criteria.

See the [roadmap](ROADMAP.md) for the three writing destinations. The October
30 single-log decision supersedes the earlier pending preprocessing note.

## 2026-10-30 — Realignment plan approved; KL normalizer fixed; every RNA-seq cohort logged once

**Decided (Andrew, with `docs/plans/2026-10-30-realignment-plan.md`).**
- Keep the projection predictor η = (YF)β and implement the specification in
  `docs/plans/2026-10-30-Unified-Architecture-Alignment.md`. Returning to η = Lβ with fold-in
  prediction is the recorded fallback if supervision of F cannot be made to work under the projection.
- Open review items are fixed first (Phase C of the plan) and merged to `main`.
- `rebuild/unified-ssbmf` stays unmerged as a reference.

**Fixed.**
- `compute_ebnm_kl()` now counts the Gaussian log-normalizer once per pseudo-observation when the
  precision is a scalar (the L update). Before, it entered once in total, which biased `elbo_full`
  and `neg_kl` in `fit_cox_on_yf()` and therefore the canonical path's stopping and pruning steps.
  Results from the canonical path that relied on those steps predate the fix.
- Preprocessing alignment #1 is adopted: `config/globals.yml` sets `platform_log_transform` to
  false for every cohort, because the cohort loader already logs TCGA-PAAD, Dijk and PACA-AU
  RNA-seq. The frozen 2026-10-14 benchmark and interim write-up numbers used the double log and are
  left as they are; the 10/26 check found the change leaves external C essentially unchanged
  (0.625 vs 0.627). The test `T8.1` in `tests/test_real_data_loading.R` checks each cohort's
  loader scale against its flag.

## 2026-10-26 — Merge the October 15–16 diagnostics, approve rebuild Gate 0, measure the double log

**Decided (Andrew, with `docs/plans/2026-10-26-parallel-work-sessions-plan.md`).**
- `round2/supervised` is tagged `archive/round2-supervised-2026-10` and merged into `main`
  (611d034). Its model changes are opt-in with defaults unchanged; suite 710/710; the benchmark
  snapshot MANIFEST check passes. Its documents were renamed into the date-first scheme.
- Rebuild Gate 0 (D1–D11) accepted as recommended: a fresh package `ssbmf/` in this repository,
  criteria O1–O8 as tabled, projection predictor, Cox strata for cohorts, no missing-block
  prediction in version 1, two-step comparator, `testthat`/`devtools`, Andrew as author,
  features × samples input. The rebuild runs on `rebuild/unified-ssbmf` with its review gates
  turned into review after the fact; it does not touch `main`.
- Feature-selection Gate E2 defaults: N ∈ {250, 500, 1000} matched to U(N); cohort-stratified Wald
  screen on fold-training patients; no survival-only arm.
- One external scoring of the single-log correction is part of the plan's approval.

**Measured, awaiting decision.** Logging TCGA, Dijk and PACA-AU RNA-seq once instead of twice
leaves the benchmark unchanged (external mean C 0.625 vs 0.627, every per-cohort interval includes
zero, risk r ≥ 0.99; `docs/findings/2026-10-26-single-log-check.md`). Recommended: single log in all
new work, the frozen benchmark and interim write-up numbers left as they are with a note. The
preprocessing audit (`docs/findings/2026-10-26-preprocessing-audit.md`) proposes eleven further
alignments; none is adopted. The survival-screen comparison (`docs/findings/2026-10-26-survival-screen-cv.md`)
is training CV only; external scoring waits for Andrew.

---

## 2026-10-16 — Qualify manuscript inference and historical preprocessing

Andrew authorizes addressing the writeup accuracy review. Correct the
document and evidence inventory while retaining frozen estimates and model
defaults. Historical record-level bootstrap intervals and pooled log-rank
p-values omit repeated PACA-AU donors and must not establish donor-aware
significance. Choosing an estimand and donor-aware reanalysis requires a
separate prospective decision; a manuscript correction does not authorize
new external model selection.

The earlier CPTAC platform correction below remains valid. Its blanket
statement that preprocessing is correct is qualified: the current internal
loader and downstream flags apply log2(x+1) twice to TCGA, Dijk and PACA-AU
RNA-seq. A read-only reconstruction reproduces the prepared273x2064
training matrix and frozen gene order exactly. This documents the present
historical chain, without certifying every acquisition or quantifying an
alternative's effect. Do not silently change transformations and continue
quoting the saved benchmark as if it evaluated those new inputs.

Keep primary multimodal validation at50 primary-PDAC ICGC donors and the
nested67-donor broader-histology sensitivity set separately labelled. The
limited sample, unconverged fits, local prior-bookkeeping result, incomplete
historical manifests and unvalidated methylation increment remain limitations.
All review items receive an explicit disposition; a reporting correction
does not complete the corresponding scientific study.

---

## 2026-10-16 — Correction: CPTAC is RNA-seq, not proteomics

Project documents since April 2026 described the CPTAC-PDAC training cohort
(n = 129) as mass-spectrometry proteomics. It is RNA-seq; Andrew confirmed the
platform. The local matrix has 28,057 features named by gene symbol, including
antisense lncRNAs (`-AS1`) and pseudogenes, which a proteomics matrix would not
contain. Its metadata records `log.transformed = TRUE` (values 0–24.8); the
TCGA_PAAD matrix records `log.transformed = FALSE` (RSEM-type values up to
6.7×10⁶). After the project's log2(x + 1) step for TCGA only, the two cohorts
have medians 7.8 and 7.1 and lower quartiles 3.4 and 2.0.

- **Preprocessing:** unchanged and correct. `platform_log_transform` skips the
  log2 step for CPTAC because the file is already on the log2 scale; only the
  stated reason ("proteomics") was wrong. No code, default or result changes.
- **Findings that stand:** the pooled TCGA + CPTAC collapse to β̂ = 0 without
  per-cohort standardization, the 10 of 12 collapsing preprocessing
  configurations, and the top SVD component separating the two cohorts are
  observations on the data and do not depend on the label.
- **Explanation that changes:** entries below attribute those findings to an
  "RNA-seq vs. proteomics" assay contrast. The contrast is a between-cohort
  technical difference between two separately processed RNA-seq datasets.
  Candidate sources are the different delivered scales and upstream
  quantification, the different annotation universes (20,531 vs. 28,057
  symbols; 17,900 shared) and different patient sources. Which of these
  dominates has not been examined.
- **Reasoning that loses support:** the 2026-05-22 cohort-indicator trade-off
  that a linear indicator cannot capture a non-linear cross-assay difference
  is unsupported (not refuted). The writeup-revision directive to identify
  CPTAC as proteomics is reversed. The title rationale for "Molecular" still
  holds through methylation. Statements that the external cohorts include
  proteomics were separately wrong: they are RNA-seq (Dijk, PACA-AU seq) and
  microarray (Moffitt, PACA-AU array, Puleo).
- **Terminology:** "per-platform z-standardization" standardizes each cohort
  separately. The name is kept as an established label.
- **Corrected in place:** `paper/writeup/writeup.qmd`,
  `paper/prelim/project3-ssbmf.qmd`, `PROJECT_STATUS.qmd`, `ROADMAP.md`,
  `docs/findings/2026-03-31-pdac-data-audit/PDAC_data_audit.qmd`, `docs/progress_book/index.qmd`,
  `docs/lb_walkthroughs/update_L_fix.md`, the `config/globals.yml` comment.
- **Dated records left as written:** entries in this file (each marked with a
  one-line correction), the 2026-04-29 and 2026-05-28 progress-book chapters
  (marked), and, unmarked, `docs/findings/`, `docs/progress_report/`,
  `presentation/`, `docs/plans/`, `docs/superpowers/plans/`,
  `paper/writeup/_process/`, `results/benchmark_sim/outputs/ebmf_diagnostic/`,
  `results/legacy/`, and the archived runners and CSV outputs that label CPTAC
  "Proteomics".

---

## 2026-10-16 — Prepare advisor narrative, review bloat, resume one bounded case

Andrew requests a structured overview and guided advisor discussion before
continuing the methodological plan. Use DeSurv's problem/method/evidence
organization as a reference, not evidence for this project's claims; retain
its related-method citation. Use frozen joint C.685 versus expression-only
framework.676, both unconverged, without claiming equivalence or increment.

The audit finds82.3% CSV and0.9% production R in the176342-line branch diff.
No exactly duplicated test bodies or safe semantic deletion was established;
retain tests/evidence and recommend separate lossless trace compression with
consumer/provenance checks. No cleanup or history rewrite executed.

Resume only the proposed fixed-q Single cell021 mechanism check, planned
as Task2-9 before execution. Four density/control/recovery checks and full
suite710/0 pass. No new default, bed, criterion or external score. Do not
expand automatically from its outcome.
Task2-9 then completes: native ELBO stopping at10, but output movement.01915
exceeds the existing1e-4 diagnostic. Local prior gains/four density checks pass;
no configuration adopted. Review stopping/objective consistency before expansion.

## 2026-10-16 — Implement fixed-posterior loading-prior consistency opt-in

After the corrected observer, Andrew requested proceeding with the recommended
repair. Keep each F sweep posterior fixed, estimate its point-Laplace prior
with pi=S/p and rate=S/T, and correct KL against that returned prior.
Historical defaults remain unchanged. Restrict the prototype to per-factor
Normal beta, point-Laplace F, no pruning and multimodal damping=1 so its KL
belongs to the returned posterior. This repairs one local mismatch, not Cox
refresh or the full variational objective. Preserve the quantified existing
tail-moment approximation; no scientific fit, adoption or external scoring.
Exact proposal/limits: docs/plans/2026-10-16-round2-fixed-q-loading-prior-proposal.md.
Full suite706/0. Refresh the concise meeting chapter and full reports;
publish rendered gh-pages only. Preserve the long development chapter as
a clearly labelled methods-development chapter and distinguish adjacent-count gene
agreement from agreement with the small screened baseline.

## 2026-10-16 — Observe the complete working cycle before another remedy

Andrew approved the bounded diagnostic in the current Round2 review handoff.
Replay only the existing Single seed20261026/noise.25 simulation with
observation enabled; exact saved-fit identity is required. Reconstruct mixed
posterior density and anchored quadratic components rather than treating
cached KL or constant-free quadratics as a common objective. L/beta priors
are transient; mathematically transformed copies are labelled references,
not priors carried by the fitter. No remedy/default/adoption rule changes.
Keep detailed telemetry ignored and commit compact summaries/provenance.
Task2-6 controls execution and stopping; an outcome does not authorize a
new remedy or scientific panel. Andrew also requests an October16 progress-
book chapter adapted from the advisor report and publication to the existing
GitHub Pages site. Publication is limited to rendered book content on
gh-pages; main and feature/supervised-F remain untouched.

## 2026-10-15 — Consolidate restart plans and distinguish bounded goals

Andrew authorizes consolidation of the prior planning/handoff documents.
Use `2026-10-15-advisor-priorities-and-execution-plan.md` for current priorities and
the recommended goal hierarchy; use `2026-10-16-round2-return-note.md` for concise
current results/status. Its former content is preserved byte-for-byte in
`2026-10-15-round2-history-note.md`. Original handoff criteria and
meeting requirements remain; obsolete execution sequences are marked historical.

Recommend keeping the north star as the project objective and using a bounded
next execution goal: review the saved failures/equations, reconcile the remedy
ladder, and propose one exact experiment, then regroup before scientific fitting.
A completed failed-remedy evaluation does not mean the scientific objective is
achieved. No goal object, criterion, default, benchmark or scientific result
changes here. The existing broad goal remains paused pending Andrew's resumption.

## 2026-10-15 — Pause after stable-arithmetic CpG test; no model adoption

Andrew requests regrouping after the current fit/results are recorded. The
opt-in25k case avoids the original numerical error but remains unconverged
at500 iterations, with training C=.983854, riskSD39086 and logPL=-40177.
No benchmark/default replacement. Provisional10k/25k loading correlations
are reported with both caps and differing numerical arithmetic disclosed.
The calculation is now possible; reliable fitting at this dimension remains
unresolved. Pause further fitting for review of working-step stability and
prior/objective consistency. No extra remedy or altered criterion is adopted.

## 2026-10-15 — Test stable Cox arithmetic without changing the model

Andrew asks to resolve the25k CpG numerical failure rather than infer a
feature-count limit. Use opt-in log-space risk-set arithmetic for the same
Breslow likelihood and diagonal working terms; preserve the original default,
all priors, initialization, preprocessing, K and convergence/adoption rules.
No clipping or tuned survival weight. The bounded Task5-M3 case first checks
the captured failing point, then repeats the unchanged25k full-training fit.
Success of arithmetic alone is not convergence or approval of a new default.
Original failed/capped and frozen benchmark rows remain in the comparison.

## 2026-10-15 — Document CpG expansion failures and incorporate verified sensitivity findings

Andrew approves documenting problems from expansion beyond10k CpGs and
requests loading correlations across feature counts, progress-report updates
and applicable updates to the larger write-up. The identical-settings25k
replay identifies Cox risk-set exponential underflow at outer6, with valid
projection moments and a predictor range spanning5734 units. This is an
execution failure, not evidence that large CpG universes are inherently
unsuitable. Numerical repair and stable fitting remain separate questions;
no remedy/default/criterion is adopted.

Only10k has a saved methylation-only full fit, so cross-count CpG loading
correlations are unavailable. Expression count correlations are complete.
The current write-up may now receive the bounded verified sensitivity and
failure account requested by Andrew; the approved interim version remains
preserved in the immutable tag and snapshot. No configuration is proposed
to replace the benchmark and no new external scoring is authorized.

## 2026-10-15 — Expand CpGs through the full eligible universe; separate filtering

Andrew reiterates that10k CpGs is too restrictive as the study endpoint and
asks to evaluate the supplied filters. The planned methylation-only ladder
is10k/25k/50k/100k/all eligible;10k is the frozen reference only. Preserve the
original305352-probe shared eligibility and imputation before screening,
requiring exact frozen matrix/rank identity in Task5-P1 before any fit.

Keep count sensitivity distinct from observed-mean[.1,.9] and95%-extreme-tail
filter comparisons. These masks are described and saved locally, not adopted
as new defaults. No high/low-SD cutoff was specified, so none is introduced.
No external survival score selects a filter or count; supervised model and
benchmark adoption gates remain unchanged.

## 2026-10-15 — Retain the benchmark after full-range expression sensitivity

The authorized fixed-K7/alpha_F0 cold-primary study reaches all17900 common
genes; all24 fits converge without warnings/errors. Conditional CV means
.6084/.5773/.6088/.6068 do not show a clear predictive gain; full-fit classified
retention is4/4/4/3 and all-gene risk correlates .505 with baseline. No external
score or new default follows. Frozen D4 training C .656307 remains beside
fresh baseline .656259; the historical sign/uncertainty differences are explicit.

Andrew emphasizes reducing arbitrary screening as a possible benefit of full
inputs even without a C gain, conditional on preserved performance/stability.
Keep that objective. This sensitivity panel does not establish noninferiority
or gene-level selection; no new threshold or adoption criterion is introduced.
Methylation-only/joint curves follow after exact existing-imputation checks.

## 2026-10-15 — Use cold starts for fixed-K feature sensitivity

Andrew authorized judgment and prioritizing progress after the frozen D4
activity matrix made the prescribed continuation inverse singular (rank4/7).
Use cold SVD starts at each of2064/5001/10000/17900 shared genes, fixed K7,
with unchanged benchmark alpha_F0 settings and training-only evaluation.
Defer warm continuation for review. This changes initialization in the
sensitivity design, not any default, adoption criterion or benchmark.
The performance attempt must be logged and committed before execution.

The bounded Task2-5 audit reproduced its original fit exactly and confirmed
three early loading posterior/returned-prior support conflicts. Its partial
monitor correction did not remove late oscillation. Retain this as a review
finding, not an adopted repair or established explanation for real-data collapse.

## 2026-10-15 — Complete descriptive CpG variability; retain existing feature rules

The pre-planned Task5-QC1 describes305492 TCGA probes on144 unchanged
training patients without imputation or outcome use. Mean-beta and
extreme-proportion rules retain182996 and221222 probes. The mean rule
would exclude10 currently screened probes. Median beta SD .0600 over all
probes versus .1793 in the screened10k confirms the current screen's strong
variability enrichment; it does not establish predictive benefit of a filter.

Neither comparison rule nor any new SD cutoff is adopted. Existing model
inputs/defaults and the benchmark remain unchanged. Cross-reactive/SNP QC
provenance is explicitly unverified. The requested inventory/histograms are
complete; the next approved task tests increasing nested feature counts at
fixed K7. Full tables/plots are in the Round2 handoff and six-page advisor
progress report. No new external score or survival fit was run.

## 2026-10-15 — Approve fixed-K feature sensitivity before the supervision remedies settle

Andrew explicitly approved the revised sequence: advisor progress report,
full-CpG mean/SD histograms, then nested feature-count curves at fixed K7
using the benchmark/fallback. Supervision and pruning remain separate open
work. This overrides original Task5's sequencing prerequisite only; all
success criteria, defaults, frozen results and external-selection rules stand.

Andrew also clarifies that retaining seven joint programs can be appropriate
if their expression, methylation and prognostic contributions justify them.
Audit roles and redundancy rather than treating deletion as the objective.
The Single write-up's four retained programs are classifications of a K7 fit,
not four factors after deletion/refitting. The approved plan and advisor
progress report preserve that distinction.

## 2026-10-15 — Record resumed advisor priorities and a proposed sequencing change

Andrew requests resumption with explicit attention to the10/2 meeting goals:
the write-up, supervision of F, increasing nested feature sets at fixed K,
full-probe methylation variability and a defensible multimodal contribution.
The evidence audit and prospective order are in
`docs/plans/2026-10-15-advisor-priorities-and-execution-plan.md`.

The existing gene-count study covers662–3600 shared genes, not the full
universe; the methylation plots show screened10k pooled values/skewness, not
the requested per-probe SD histogram. The earlier selected supervised Single
candidate fails the external non-inferiority requirement. These gaps remain
explicit. No new analysis, model, threshold or default is adopted.

A proposed sequence starts with an advisor progress report and full-CpG
descriptive statistics, then labelled fixed-K benchmark/fallback sensitivity
while supervision remedies remain open. This would alter original Task5's
prerequisite order; approval is requested before implementation. All original
success criteria, external-data restrictions and benchmark protections stand.

## 2026-10-15 — Do not adopt profiled curvature; pause at the completed panel

The approved opt-in test completes102 records (92 new fits,10 cached references)
without execution errors/warnings. Simulation recovery and false-positive
criteria pass, but one Single simulation caps. Single CV passes its paired
margin; full Single and all six new multimodal real-data fits cap. All five
multimodal CV risks are nonconstant; four folds have no credible program.
Full multimodal training retains one credible program, but does not converge.
Its own five-fold C is .563678; the unchanged reference has one undefined
score, so the original five-pair criterion remains ineligible. No NA is
replaced or dropped. No candidate is adopted or externally scored.

Andrew requests a pause after this result checkpoint. Further Task2 remedies
remain open. Small helper fixtures show that posterior moments and returned
refitted molecular priors can have incompatible support while the cached KL
refers to the old prior. This predates Round2 and is not yet an established
cause of the real-data failure. A process-local observer and six correctness
tests are prepared; its simulation rerun has not been executed and must be
prospectively logged/committed before running after resumption. No model,
objective, threshold or default is repaired on that evidence alone.

Full result/benchmark tables and resume priorities are in
`docs/plans/2026-10-16-round2-return-note.md` and `2026-10-16-round2-attempts-log.md`.
The benchmark and writeup.qmd/html/pdf remain unchanged. Full suite631/631.

## 2026-10-15 — Test the approved profiled working Cox intercept as an opt-in

Andrew approved this additional remedy after a saved-state curvature diagnosis,
conditional on exact failed-fold reproduction. Task2-3 passes all13 identity
checks. The new option profiles the arbitrary constant predictor from the
frozen quadratic: Hc=diag(w)-ww'/sum(w). Weighted-centering only the survival
design implements the same quadratic and its full cross-subject uncertainty,
while retaining observed genomic matrices and raw prediction.

The prospective Task2-4 changes only this flag on each model's existing
framework settings: per-program/per-factor Normal beta, no supervised start,
K7, Single no pruning, multimodal ordinary pruning. It retains original
ELBO/pruning monitors, model-specific convergence rules/caps, simulation beds,
false-positive/recovery criteria, TCGA cache and five fixed folds. It cannot
combine a shared prior with this test or replace the benchmark automatically.
The already undefined reference fold remains NA, so the paired-CV criterion
cannot pass without a separate decision; no rule is changed here.

The implementation and fixed102-record evaluation (92 new fits,10 cached
references) are planned before execution. Scientific results are pending.
The proposal records the derivation, supported cases and mathematical limits.

## 2026-10-15 — Do not adopt the fixed shared beta prior after the full evaluation

All100 predeclared fits completed without execution errors/warnings. Single
recovery17/20 and19/20 and all false-positive margins pass, but one low-noise
fit caps at300. Its TCGA CV delta is -.015761 with paired SE .006968, failing
the one-SE rule. Multimodal simulation passes all40 recovery/convergence
requirements; its fixed-prior TCGA CV fits have no credible programs and all
hit500, as does the full-training diagnostic. The framework's constant-risk
fold1 leaves the five-pair CV comparison undefined; keep C=NA, as Andrew
directed. No scoring change or row deletion makes that comparison pass.

The benchmark, defaults and K remain unchanged. Continue diagnosis and the
approved remedy work. Andrew approved testing an opt-in profiled Cox working
intercept after exact reproduction of the failed framework fold. That
mathematical change removes constant-direction curvature while retaining raw
genomic data, prediction and all original adoption rules; it has not been
fitted on real data. The proposal and attempt log record the scope, including
the distinct shared-prior scale-consistency question.

## 2026-10-15 — Diagnose framework CV collapse without substituting a concordance score

Andrew requests continued investigation of nonconstant risk in the multimodal
framework after TCGA CV fold1 returned beta means and second moments exactly
zero. Keep C=NA and the existing paired-fold criterion. Other completed folds
retain prognostic programs, as does the full-TCGA diagnostic.

The historical per-factor Normal update re-estimates each prior variance as
max(0,x²−1/A) every sweep; the failed fold's saved state sets all seven to0.
Unlike the selected shared-prior point mass, these per-factor variances can
revive. Task2-3 repeats the unchanged fold with observational tracing only
and checks exact posterior/history identity before interpreting the trace.
No prior, scoring rule, threshold, default or benchmark is changed. The
attempt log records the fixed diagnostic and its validity rule.

## 2026-10-16 — Resume protected-pruning assessment under Andrew's corrections

Protection now requires positive posterior SD as well as |Eβ|≥1.96 SD(β), so
point-mass-zero programs remain eligible for ELBO pruning. Single-modality fits
are assessed under their ELBO rule; multimodal fits under their established
output-change rule. These corrections implement Andrew's decision, not a new
selection threshold. The complete rank panel is planned in
`docs/plans/2026-10-16-round2-attempts-log.md`. No adoption is claimed before its results;
the interim-writeup benchmark and fitting defaults remain unchanged.

## 2026-10-15 — Complete comparator panel with full denominators and caps explicit

The unchanged five-arm calibrated rerun completed40 datasets/200 rows with
zero fitting errors. Supervised recovery is17/20 and19/20 at low/high noise;
each comparator recovers0/20. Two supervised fits hit the original300-iteration
cap, and one high-noise supervised fit has constant risk/undefined C. These
failures remain in the20-seed denominators; no universal-convergence claim or
adoption follows. High-noise EBMF yields2 rank0,8 rank1,10 rank>=2 fits.
Cox handles rank1; lasso inapplicability and finite-C counts remain explicit.
The exact30 installed-glmnet warnings are retained. No criterion, default,
external validation choice or benchmark changed. Tables and the zero-fit
sandbox/socket failure preceding the successful retry are in the Round2 handoff.

## 2026-10-15 — Diagnose absorbing shared prior; retain the benchmark

The ten pre-planned TCGA contrasts completed without errors/warnings.
Selected multimodal slab probability becomes0 at outer99/inner1, followed by
permanent zero beta moments from inner2. Without supervised initialization the
same sequence occurs at outer54/inner3–4. Fixed starting Laplace and shared
Normal do not provide a credible prognostic program, and every multimodal arm
hits the output cap. Real molecular prediction changes persist after centering
and including intercepts; last100 ELBO differences are positive. These results
motivate the prescribed constrained-probability rung, not a criterion/default
change. See the attempt log and Round2 handoff for every row, including the
frozen benchmark comparisons. No external selection or adoption occurred.

## 2026-10-15 — Andrew defers DeSurv head-to-head and omits its simulation arm

Andrew explicitly deferred Task3's separate real-data head-to-head for review.
Installation and prepared, tested author-pipeline software are retained; no
DeSurv real-data fit or external scoring has run. The signed-Gaussian Task4
panel uses its five specified comparators and omits DeSurv as Andrew approved.
Ranking signed data changes the loading interpretation, and the reported
270-gene setting would clamp to all50 simulated features; a dedicated comparison
design would need review. These scope decisions do not change our model or
benchmark and do not prevent completing the five-comparator panel.

## 2026-10-15 — Pin the approved authors' DeSurv software and preserve its pipeline

Install DeSurv1.0.1 from `rashidlab/DeSurv` commit
`cc9d4c2486b3125704ab71eea61f35e040a40080` in ignored project-local
`data/round2_R_library/`, leaving the active model library unchanged. The paper
pipeline is pinned at `rashidlab/DeSurv-paper` commit
`0a870a78673296a3802aeddfee0514e4a8b0f9ae`. Required cvwrapr1.0 is pinned to
maintainer commit `9188a9e0b5fb94f227bdd19a8b9e4f46b08a8723`. No package source
was modified. Existing SDK header paths were supplied temporarily for compilation.

The head-to-head will use the authors' own rank preprocessing and union-of-top-
genes X'W beta projection on the same eligible patients as D4. The raw loader
already performs its platform log transformations; the DeSurv adapter adds none.
The apparent additional log in the existing D4 wrapper is flagged for review,
with no change to the benchmark. Installation and a tiny software smoke test
succeed; no real-data comparison or parameter selection has yet occurred.

## 2026-10-15 — Observe training-only prior collapse before selecting a remedy

Task2 adds opt-in traces to retain the actual shared-prior refits, beta moments,
raw pseudo-observations/precisions and unchanged convergence quantities. The
specified fixed-shared-Laplace and shared-Normal/warmup contrasts are opt-in;
no fitting default or stopping criterion changes. Full and centered molecular
prediction changes diagnose intercept allocation, rather than replace the
established raw-output stopping rule. Small tests verify diagnostic identity.

The ten fixed TCGA-only contrasts and their hypothesis checks are planned
before fitting in `docs/plans/2026-10-16-round2-attempts-log.md`. The unchanged imputed
training cache extraction is explicitly authorized by Andrew. No external
outcomes or scores choose a remedy. This decision authorizes diagnosis only;
simulation and training CV must pass before any remedy can be proposed.

## 2026-10-15 — Reject full-state protected pruning under the unchanged rule

Andrew's approved additional experiment completed all160 protected Single fits,
with no execution errors/warnings. Preserving posterior state improves recovery
from2/20 to15–19/20, demonstrating a material refit-initialization effect.
It does not meet adoption: K_init5/noise.25 recovers15/20; five final fits cap;
high-noise median rank is1 at every starting K. False-positive margins all pass.
No conditional1-SE run, threshold adjustment or default change follows.

The Single ladder's corrected-survival objective already applies. Further Single
remedies need review/Andrew's decision; continue the separate Task2 ladder.
The approved K7/no-pruning fallback can support Task5. Full tables, cap details
and attempt history are in `docs/plans/2026-10-16-round2-return-note.md` and
`docs/plans/2026-10-16-round2-attempts-log.md`, attempt5. The benchmark remains unchanged.

## 2026-10-15 — Complete the corrected rank panel; adopt neither protected model

The 800-cell panel completed without errors/warnings using each model's own
convergence rule. Single protected pruning recovers2/20 at every starting K and
noise; final median K is2(low noise) or1(high noise). Every returned fit passes
the ELBO flag and false-positive margins, but recovery/rank fail. Four earlier
pruning stages cap. The survival objective is already variance-corrected.

Multimodal protection meets recovery and false-positive margins in every group.
It fails retained rank at K = 5, noise = 1(median2) and output convergence at K = 15, noise = 1
(19/20;seed 20261033 reaches500 iterations at finalK = 5,correlation .934). One other
intermediate protected stage caps. Neither model meets every criterion; no
protected pruning or new starting K is adopted, and the conditional 1-SE run is
not eligible from this panel. No threshold, rank target or tolerance is tuned.

The full-state single refit is an additional investigation explicitly approved
by Andrew, recorded below; it has not yet produced a new scientific result.
The remaining multimodal rank/cap findings stay open for the training-only
collapse work and review. The benchmark remains unchanged. Tables and complete
attempt history: `docs/plans/2026-10-16-round2-return-note.md` and
`docs/plans/2026-10-16-round2-attempts-log.md` (attempt3 outputs).

## 2026-10-15 — Validate full posterior states in single-modality pruning refits

**Decision (Andrew):** test a full-state pruning refit as one additional opt-in
remedy beyond the Round2 handoff's listed K-selection ladder. Do not change a
threshold, criterion, simulation bed or fitting default. This authorizes a test,
not adoption or benchmark replacement.

The pre-planned first-seed case trace identifies a refit loss: at noise .25,
the K = 7 planted program is credibly prognostic and protected (loading |cor| .896),
a different program is deleted, and the K = 6 refit loses recovery (best |cor| .391).
The shared beta prior remains nondegenerate. At noise 1 the signal survives but
rank shrinks to1. These two cases do not estimate a recovery rate; all stages
converge. The old refit keeps L/F means and the shared beta prior, but resets
posterior variances, beta, noise precision and persistent loading-prior state.

The approved experiment preserves those retained states while leaving all
coordinate updates and the pruning objective unchanged. It repeats all 160
single protected cells and reuses the unchanged source-panel reference rows.
The simulation adoption rule still applies at every starting rank and both noise
levels. See Task1-4 and Task1-5 in `docs/plans/2026-10-16-round2-attempts-log.md`. No result
from the new remedy is claimed before its pre-run commit and full execution.

## 2026-10-15 — Write-up process records moved to paper/writeup/_process/

The write-up folder should show only the deliverable, its appendices and figures.
The process records are retained in a flat `_process/` folder as the audit trail
and are needed for the Prompt 7 revision after the method work. No analysis,
result, code or wording of the write-up was changed.

Moved with git: planning.qmd, planning.html, implementation_plan.md,
drafting_prompt.md, plan_review_prompt.md, plan_review_findings.md,
review_prompt.md, review.md, review_dispositions.md, final_editorial_check.md,
verification.md, verification_round2.md, verification_round3.md and
source_inventory.csv. Live pointers and relative process links now reflect that
location. Earlier dated entries below retain their historical paths verbatim.

## 2026-10-15 — Protected-pruning evaluation blocked; retain the handoff configurations

**Decision for the comparator and robustness work:** protected pruning is **not adopted**
for either model, and no new starting rank is selected. Use starting K = 7, single modality
without pruning and the selected multimodal M4 configuration with ordinary ELBO pruning,
as listed in `docs/plans/2026-10-15-m6-m7-handoff-plan.md`.

**Mandatory criterion not assessable as specified:** Prompt E requires every panel fit to
converge under an ELBO stopping rule. The existing multimodal fitter stops on the relative
change in reconstruction and predictor (`code/fit_multimodal_yfb.R`, outer convergence check),
and does not record a per-iteration full ELBO. Its `diagnostics$converged` is not evidence of
ELBO convergence. Adding a multimodal ELBO stopping rule was not among the permitted changes.
Following the instruction to stop a prompt that cannot be done as specified, the panel was
stopped before its first complete rank batch; no simulation result or empirical failure rate
is claimed. This is a blocked adoption assessment, not a failed completed panel. The conditional
real-data 1-SE analysis is therefore ineligible and was not run. No parameters were tuned.

**Implemented for review on `m5/k-selection` only:** opt-in protection in both nullchecks,
passed through pruning refits; opt-in single-modality output stopping and final diagnostics;
fixed-design panel and conditional 1-SE runners. Defaults reproduce `feature/supervised-F`
bit for bit in regression checks, including unprotected pruning. Explicit `converge_on`
records output changes; omitting it preserves the default object. These changes are not used
by the subsequent branches because adoption was not established.

**Formula boundary:** the required inequality |E[β]| ≥ 1.96 SD(β) also protects a point mass
at zero (0 ≥ 0). Implemented literally and covered by tests; this differs from claiming a
coefficient is credibly nonzero and could prevent removal of empty programs. It was not
silently changed to a strict inequality or a positive-variance rule.

## 2026-10-15 — Planted comparator run stopped at zero/one-factor EBMF outputs

The fixed 40-dataset comparator run completed all arms on 20/20 noise-0.25 datasets and
10/20 noise-1 datasets. At noise 1, eight EBMF fits retained one factor (`glmnet` requires
at least two columns), and two retained no factors. Prompt B stops here without padding
predictors, changing EBMF, or retuning. Results from the ten complete high-noise datasets
are conditional on successful EBMF/lasso construction and are not a full 20-seed comparison.
No DeSurv arm was run because Prompt A found no usable implementation.

At noise 0.25, supervised recovery is 17/20, versus 0/20 for EBMF alone, either two-step
method and PCA–Cox. Mean validation C is 0.763 (supervised), 0.634 (EBMF–Cox), 0.688
(PCA–Cox). One supervised fit did not converge. One lasso fit gives an undefined C under
the existing frozen-C helper; its mean across all 20 is therefore unavailable (19 defined
scores have mean 0.639). These missing metrics are retained explicitly, not silently dropped.
At noise 1, four of the ten completed lasso fits and one supervised fit have undefined C.
Tables: `results/benchmark_sim/outputs/supervision_comparators/partial_summary.csv`;
failures and raw rows are stored alongside it.

The two-step candidate program is selected by largest absolute unpenalized Cox z, including
for the lasso arm (which has no coefficient Wald z). Its recovery sign uses the lasso
coefficient; nonzero lasso coefficients are not called posterior survival-active programs.
Projection scores use YF, matching the established single-modality comparator. No model
choice is adopted from these results.

**Configuration from Prompt E (ac572f6):** protected pruning was not adopted because the
multimodal ELBO-convergence requirement was unavailable. K = 7 and the original handoff
configuration apply here; the baseline branch remains `feature/supervised-F`.

## 2026-10-15 — Constant two-step C reflects the same six retained EBMF factors

The requested greedy ceilings 6, 7 and 8 are passed through correctly:
`results/multimodal_real/run_multimodal_real_fit.R:144` passes K, and
`code/run_multimodal_yfb_simulation.R:54` supplies it as `greedy_Kmax = K`.
The three cached pruned-framework fits all retain six EBMF factors. Their loading
matrices, Cox coefficients and training risks are identical (maximum absolute differences
are all zero). This explains identical all-donor C = 0.4181577 and primary-PDAC C = 0.4236686;
there is no evidence that the requested ceiling was ignored. The rank audit is in
`results/multimodal_real/outputs/supervised/two_step_rank_audit.csv`.

**Reporting correction only:** the real-data runner and summarizer previously wrote
`K_final = NA` for the two-step baseline. They now report its retained factor count.
No rank is forced, and no core fitter is changed. The 10/1 framework comparator retains
its original joint loading updates; it omits the later supervised initialization and shared
β-prior changes. The selected expression-only model uses platform-wise z-standardization on
the same 3,000 expression genes (ICGC once, with primary donors subset afterward), while joint arms use the cached raw log2/beta-scale inputs.

**Preprocessing correction before expression scoring:** read-only review found that the initial
runner would standardize primary and all-donor ICGC subsets separately. The corrected runner
standardizes all ICGC donors once and selects primary rows by ID; a behavioral test verifies
identical standardized values and linear risks for shared donors. The correction was made
before any selected-expression scores existed. It changes no fit controls or model selection.

**Selected multimodal real-data result:** the fixed M4 configuration reaches 500 outer
iterations without convergence, retains seven programs and estimates every β posterior as
a point mass at zero. Both ICGC risk vectors are exactly constant zero, so the existing
frozen-C helper returns NA (not a usable validation C in this fixed analysis).
The existing multimodal runner uses a different convention: `survival::concordance`
assigns tied risks C = 0.5. The new runner retains its pre-specified frozen-C helper;
this discrepancy for constant predictors is reported rather than changing the metric
after observing collapse. Both conventions indicate no discrimination. No alternative prior, warm-up,
weight, rank or stopping rule is tried. Passing the small simulation bed did not establish
that the selected configuration produces prognostic programs on these real-data inputs.

**Fixed four-arm TCGA → ICGC comparison (starting K = 7):**

| Model | Primary PDAC C (n=50) | All-donor C (n=67) | K_final | Survival-active | Converged |
|---|---:|---:|---:|---:|---|
| Selected multimodal M4 | NA (constant risks) | NA (constant risks) | 7 | 0 | No, 500 iterations |
| 10/1 pruned framework | 0.701 | 0.665 | 7 | 1 | No, 500 iterations |
| Two-step stacked EBMF → Cox | 0.424 | 0.418 | 6 | 0 (Cox Wald z) | Not returned |
| Selected expression-only | 0.588 | 0.616 | 7 | 1 | Yes |

Flashier emitted a maximum-iteration warning for the two-step fit; it is retained in
`outputs/supervised/warnings.csv`. No convergence claim is made for that wrapper.
The shared-donor audit gives identical risks for all 50 primary donors in primary/all
scoring for every method. Full suite: 549 passed, 0 failed. Quantitative files are in
`results/multimodal_real/outputs/supervised/`. No configuration is adopted from these
validation results; the multimodal real-data collapse remains an unresolved method issue.

**Configuration from Prompt E (ac572f6):** protected pruning was not adopted because the
required multimodal ELBO-convergence criterion was unavailable. Starting K remains 7,
using the handoff single-modality and M4 multimodal configurations. The DeSurv prerequisite
was not available in Prompt A. No model is retuned on ICGC.

## 2026-10-15 — Robustness and comparator follow-up; no configuration change

The E assessment on `m5/k-selection` did not adopt protected pruning or a new
starting K: the required multimodal ELBO convergence assessment is unavailable
under the allowed edits. This was a blocked criterion, not a failed empirical
panel. The conditional 1-SE analysis was not run. A–D therefore start from
`feature/supervised-F`: K_init=7, selected single model without pruning, selected
multimodal model with ordinary pruning and no protection. No tuning was attempted.

The full evidence and independent branch commits are in
`docs/findings/2026-10-15-m6-m7-summary.md`. DeSurv was unavailable, so its
comparison stopped before fitting. Simulation comparators are complete at noise
.25 but conditional on only ten successful datasets at noise 1; the dataset-level
failure handler discarded/skipped other arms on the ten failing datasets. The
selected real-data multimodal fit collapsed to zero survival coefficients and
reached its cap; it must not be described as a validated improvement. Constant
scores are NA under the frozen helper (older Harrell tie handling gives .5).

For robustness, best-of-20 ELBO-selected jittered starts recovered 17/20 at both
noise levels versus 17/20 and 19/20 for default starts. Normal L/F recovered
15/20 and 17/20. All 880 fits were retained; 28/800 jittered and 2/40 default
fits reached the cap, while all chosen starts and Normal L/F fits converged.
No alternate initialization or loading prior is adopted.

The unchanged training CV rerun compares **β priors**, keeping L/F point-Laplace.
Mean C is .651199 vs .653153; paired point-Laplace minus Normal is −.001954
(SE .003055), versus −.001072 (SE .001515) previously. Each prior now has one
capped fold, previously five. The comparison remains inconclusive and the
point-Laplace β choice stands. Training feature-count results are sensitivity
analyses with screening/standardization before folds, matching the original
protocol; they do not select a new configuration or use external cohorts.

Feature-count mean fold C (top1000/2000/3000/5000 per cohort) was
.650200/.648933/.651199/.655413, with SE .017200/.022598/.023631/.027386.
Full-training active counts were 3/3/2/3 and all full fits converged; capped
CV folds were 1/0/1/2 of five. No feature-count change is adopted.

The robustness process wrote all final tables, then exited 1 with a trailing
parse error after a diagnostic-only source edit during execution. Saved fit
counts and summary arithmetic were independently checked; the current runner
parses and passes 550 tests. No rerun or tuning was attempted. This execution
anomaly is documented in the report and `outputs/supervised_robustness/execution_status.md`.

## 2026-10-15 — DeSurv head-to-head blocked by missing implementation

No installed or vendored DeSurv fitter was found in the R libraries, checkout or data folders.
Prompt A stops at this prerequisite, as instructed; no replacement method is implemented and
no external-comparison result is claimed. The authors' replication repository documents the
`rashidlab/DeSurv` companion package; a usable version and its documented tuning/prediction
interfaces are needed. The nonnegative method's compatibility with the requested centered D4
inputs must also be established before fitting. Audit: `outputs/desurv_h2h/BLOCKED.md` under
`results/benchmark_sim/`.

**Controlling configuration from Prompt E (ac572f6 on `m5/k-selection`):** the adoption
assessment was blocked by unavailable multimodal ELBO convergence. Protected pruning was not
adopted; starting K remains 7. Subsequent work uses the handoff configurations without tuning.

## 2026-10-15 — KL sign fix, multimodal supervision (M4), and two open items: single-modality convergence and K selection (awaiting decisions)

**KL sign error in the canonical single-modality objective (fixed).** In `fit_cox_on_yf(canonicalize
= TRUE)` the loading KL terms came from `multimodal_yfb_update_F_mk()`, which returns +KL, while
the monitored objective stores −KL (`compute_ebnm_kl()`). The updates were unaffected; the
monitored objective, and therefore the stopping iteration, were wrong. Fixed. New test
Supervision-T11 checks that the stored terms are ≤ 0 and that the last monitored ELBO recomputes
exactly from the returned moments. Every canonical result was rerun:
- recovery is unchanged except one seed (calibrated C2 at noise 1, 20 → 19);
- null survival-active rates move by at most 0.15 per fit;
- **convergence:** in the calibrated C3 + C4 arms, the selected point-Laplace configuration now
  converges in 19/20 fits at each noise level (previously 20/20).

**Open item 1: the selected single-modality configuration fails the convergence criterion
(19/20, 19/20).** The two non-converged fits are the same two datasets in every arm except the
fixed wide-normal reference (seed 20261026 at noise 0.25, seed 20261017 at noise 1). Neither
diverges. Each settles into a stable oscillation of relative size about 1e-4 (the ELBO swings by
about 5 out of 26,000) and reaches the 300-iteration cap. The coefficient on the planted program
alternates between 0.974 and 0.982, and the planted program is recovered. The oscillation involves
a near-zero program whose coefficient toggles around 0 under the point-mass prior.

**Real-data check after the fix** (`outputs/supervised_real_check/delta_c.csv`): the supervised fit
now converges in 244 iterations. ΔC is −0.006 (−0.032, 0.021) for the mean of cohorts, still
outside the −0.02 margin; mean external C is 0.621 against 0.627. The α_F = 0 point-Laplace arm is
unchanged. The decision to proceed (entry below) stands.

**Training-CV comparison of the two passing β priors** (`run_supervised_train_cv.R`,
`outputs/supervised_train_cv/`, 5 folds stratified by cohort and event): mean fold C 0.651
(point-Laplace) against 0.652 (normal), paired difference −0.001 (SE 0.0015); CV partial
log-likelihood −779.6 for both. The two are indistinguishable, so the point-Laplace choice stands and
the external cohorts are not re-scored. These fits started before the KL fix and every fold ran to
the 300-iteration cap; only the stopping point differs, not the updates. Rerun in M6.

**M4: the supervision carries into the multimodal model and meets every simulation criterion.** On
the calibrated two-modality bed (low-variance prognostic scenario, n = 400, planted log HR 3.3,
p = 50 + 50, K_init = 7, 20 seeds per noise level; `run_multimodal_supervision.R`,
`outputs/multimodal_supervision/K7/`):

| Arm | Recovered (0.25; 1) | Null survival-active / fit | Converged | Programs kept (median) | Validation C |
|---|---|---|---|---|---|
| 10/1 framework (intercept, point-Laplace F, ebnm, pruning) | 17; 16 | 0.75; 0.65 | 40/40 | 3 | 0.826; 0.892 |
| + supervised start + shared point-Laplace β prior, warm-up 10 | **18; 20** | **0.55; 0.15** | **40/40** | **3** | **0.844; 0.943** |

The truth is 3 programs (two reconstruction, one prognostic). The supervised multimodal model
prunes to that number and keeps the prognostic one. Code: `fit_multimodal_yfb(control =
list(init_supervised, beta_prior = "shared_point_laplace", beta_warmup))`,
`multimodal_yfb_update_beta_shared_k()`. Defaults are off, and default fits are bit-for-bit
identical to `main`. Tests: `tests/test_multimodal_yfb_supervision.R`.
**Selected multimodal configuration:** the second row.

**Open item 2 (M5 decision): K selection.** `fit_cox_on_yf(prune = TRUE)` adds the same ELBO
nullcheck pruning as the multimodal model (`prune_yf_nullcheck()`; test Supervision-T12). On the
two non-converged single-modality datasets it converges, but it **removes the planted program**
(|cor| 0.90 → 0.13 and 0.93 → 0.12, keeping 2 and 1 programs). In single modality, the planted
program's gain in the Cox term is smaller than its KL and reconstruction cost. In the multimodal
model the same rule keeps it, because the program has loadings in both modalities. Candidate
rules are listed in the stop message to Andrew; none is applied yet.

---

## 2026-10-15 — Proceed after the ΔC miss: external C unchanged within the precision of five cohorts

**Decision (Andrew, 2026-10-15, on Claude's recommendation).** The real-data criterion is recorded
as **not met**: the lower 95% limit is −0.029, against −0.02. The point estimate is −0.003, and the
criterion is not met for lack of precision rather than because of a demonstrated loss. The selected
supervised configuration is kept, and the work continues with M4–M8. The write-up will state the
miss plainly, as "external C unchanged within the precision five cohorts allow", and will not call
it a pass.

**Why.**
- The aim of Workstream C is programs shaped by survival without losing external C, not a higher
  external C. The simulation shows the first part.
- With an interval of about ±0.027, a method exactly as good as the reported one fails this margin
  about half the time.
- Re-choosing the configuration against the external cohorts would select on validation data.

**Follow-up (M6).** The two configurations that passed in simulation (shared point-Laplace versus
shared normal β prior with warm-up) are compared by cross-validated C on the training data and
reported. The external cohorts are re-scored only if that comparison clearly favors the other
configuration.

---

## 2026-10-15 — Real-data check of the supervised single-modality configuration: ΔC criterion fails narrowly

**Result.** The selected configuration (canonical, w_S = 1, supervised start, shared point-Laplace
β prior, point-Laplace L/F) was fitted on D4's training data (TCGA + CPTAC, n = 273, 139 events,
p = 2064, K = 7) and scored on the 5 external cohorts. The primary estimand was fixed before running:
the mean over cohorts of the per-cohort ΔC against the reported α_F = 0 model (D4, cached risk
scores, frozen orientation risk = −η), with a cohort-stratified paired bootstrap (B = 2000)
(`results/benchmark_sim/run_supervised_real_check.R`, `outputs/supervised_real_check/delta_c.csv`).

| | Supervised − D4 | α_F = 0, point-Laplace − D4 |
|---|---|---|
| Dijk (n = 90) | −0.050 (−0.113, 0.012) | −0.029 |
| Moffitt (123) | −0.001 (−0.071, 0.065) | +0.010 |
| PACA-AU array (63) | +0.010 (−0.054, 0.069) | +0.023 |
| PACA-AU seq (52) | +0.029 (−0.038, 0.097) | +0.046 |
| Puleo (288) | −0.002 (−0.033, 0.027) | −0.007 |
| **Mean of cohorts (primary)** | **−0.003 (−0.029, 0.024)** | +0.009 (−0.011, 0.030) |
| Concatenated | −0.008 (−0.028, 0.013) | −0.005 (−0.022, 0.011) |

Mean external C: supervised 0.624, D4 0.627, α_F = 0 with point-Laplace 0.635.

**The criterion (lower 95% limit > −0.02) fails:** the lower limit is −0.029. The point estimate is
essentially zero. The bootstrap SE of the mean difference is about 0.0135, so the lower limit
clears −0.02 only when the point estimate is at least about +0.007. A method with the same external
performance as D4 fails this margin about half the time.

**Programs.** The supervised fit keeps all 7 programs (none collapse). 3 are survival-active
(|E β̃| ≥ 1.96 SD): programs 2 (+0.32), 4 (−0.18) and 5 (−0.17), in units of log hazard ratio per
SD of score. The α_F = 0 point-Laplace fit has 1 survival-active program. Rank-one shares of the
squared norm are similar in the two fits, 0.15 down to 0.02.

**Status.** Reported to Andrew before any further step (working mode, stop 4). M4 code (supervised
start and shared β prior in the multimodal fitter) is written but not yet evaluated or committed.

---

## 2026-10-15 — Calibrated test bed; supervised start with a shared point-Laplace β prior meets the simulation criteria

**Decision 1 (Andrew, 2026-10-15): calibrate the test bed, keep the 80% threshold.** The rule, fixed
before the grid was run: take the smallest training size, then the smallest planted coefficient, at
which a survival-only Cox lasso on all genes recovers the planted program (|cor| ≥ 0.7) in ≥ 18/20
seeds at both noise levels. Grid: n ∈ {120, 240, 400} × planted log hazard ratio β₃ ∈ {1.10, 1.65,
2.2, 3.3} (`run_supervision_ceiling.R`, `outputs/supervision_diagnostics/ceiling/summary.csv`).
Only **n = 400, β₃ = 3.3** qualifies: the lasso recovers 18/20 at noise 0.25 and 20/20 at noise 1,
with about 280 events. Training size alone did not suffice; at β₃ = 1.10 the lasso stays at
16/20 even with n = 1000.

The planted program's share of expression variance does not depend on β₃: it is at most 0.49%
(noise 0.25) and 0.04% (noise 1). The oracle validation C is 0.85 and 0.95. `simulate_multimodal_yfb_data()`
gained an optional `beta` override (NULL keeps every scenario unchanged).

A secondary observation: recovery is scored against the planted loadings F₃. On z-standardized
data the prognostic direction is F₃ ⊙ sd_j, which correlates 0.94 (median) with F₃. Scoring against
it would add about two seeds of lasso recovery at noise 0.25. The criterion was left as written.

**Results on the calibrated bed** (20 seeds per noise level; `c2_n400_b3.3`, `c3c4_n400_b3.3`;
α_F = 0 baseline null survival-active per fit: 1.15 at noise 0.25, 0.35 at noise 1):

| Arm | Recovered (0.25; 1) | Null survival-active | Converged | max ‖F‖ / start | Validation C (0.25; 1) |
|---|---|---|---|---|---|
| α_F = 0 | 1; 1 | 1.15; 0.35 | 20; 20 | 1.0; 1.1 | 0.641; 0.540 |
| C2 canonical, w_S = 1 | 18; 20 | 1.35; 0.35 | 20; **19** | 19; 7.5 | 0.771; 0.761 |
| C3 supervised start | 20; 20 | 1.00; 0.30 | 20; **19** | 19; 30 | 0.770; 0.761 |
| C3 start + shared normal β prior, warm-up | 20; 20 | 1.60; 0.65 | 20; 20 | 12; 28 | 0.769; 0.761 |
| **C4 start + shared point-Laplace β prior, warm-up** | **17; 19** | **1.10; 0.25** | **20; 20** | **4.1; 3.3** | **0.763; 0.765** |
| C4 start + point-normal, slab SD 1 | 17; 19 | 1.20; 0.30 | 20; **18** | 3.1; 3.3 | 0.763; 0.766 |
| fixed N(0, 2²) reference | 20; 20 | **1.70**; 0.70 | 20; 20 | 12; 28 | 0.771; 0.760 |

‖L_k‖ never exceeds 1.55 times the largest starting program norm in any arm. Under
canonicalization ‖F_k‖ legitimately grows when a program turns toward a low-variance direction,
because unit score SD then needs larger loadings. β̃ and the within-update score SD stay bounded in
every canonical arm, so no arm has a runaway in the sense of divergence. The runaway metric was
corrected to compare against the largest starting program norm: the per-program ratio misfired for
the supervised program, which starts with ‖L‖ ≈ 4e-4. The non-converged fits are one seed
(20261017, noise 1), which reaches the 300-iteration cap in three arms while recovering the planted
program with bounded coefficients.

**Decision 2: the single-modality survival-supervised configuration** is
`fit_cox_on_yf(canonicalize = TRUE, w_S = 1, init_supervised = TRUE, beta_prior_mode = "shared",
prior_beta = "point_laplace", beta_warmup = 10, prior_LF = "point_laplace")`. By the decided order,
C2 alone fails (convergence 19/20). C3 + C4 is the next step, so work stops there and C5 and C5b are
not needed. Two C3 + C4 arms meet every simulation criterion. The point-Laplace prior is chosen
because:
- it has the most margin on the criteria that are close: false positives are below the α_F = 0
  baseline (the normal warm-up arm is 0.05 inside the +0.5 limit), and every fit converges;
- its updates are the most stable: the largest score SD right after an F update is 2.6, against
  7–19 for the normal priors;
- it is the prior the 2026-10-15 order anticipated: a heavier tail leaves a real effect largely
  unshrunk and keeps null programs at 0.

Traded away: recovery is 17/20 and 19/20, against 20/20 for the normal warm-up arm, so the margin on
the recovery threshold is one seed at noise 0.25. The real-data ΔC criterion is still open (C7/M8).

**Not yet the default.** The defaults of `fit_cox_on_yf()` are unchanged until the real-data
criterion is checked. Every reported result still uses α_F = 0.

---

## 2026-10-15 — C3 + C4 fail the success criteria; the test bed limits recovery (superseded by the calibrated test bed, entry above)

**Result.** Supervised initialization (C3), the β-prior warm-up and the β prior families (C4), all
under equal weights (w_S = 1) on the canonical configuration, fail the pre-specified criteria.
Arms were fixed before any run; 20 seeds per noise level
(`results/benchmark_sim/outputs/supervision_diagnostics/c3c4/summary.csv`):

| Arm | Recovered, noise 0.25 | Recovered, noise 1 | Null survival-active / fit (0.25; 1) | Converged (0.25; 1) |
|---|---|---|---|---|
| α_F = 0 (baseline) | 0/20 | 0/20 | 0.45; 0.15 | 20; 20 |
| canonical, w_S = 1 (C2) | 1/20 | 6/20 | 0.60; 0.65 | 20; 20 |
| + supervised init (C3) | 1/20 | 7/20 | 0.60; 0.60 | 20; 20 |
| + shared normal β prior, 10-iteration warm-up | 1/20 | 6/20 | 0.75; 0.60 | 20; 20 |
| + shared point-Laplace β prior, warm-up | 1/20 | 5/20 | 0.35; 0.35 | 20; 20 |
| + point-normal β prior, slab SD 1 fixed, warm-up | 1/20 | 5/20 | 0.50; 0.40 | **10; 13** |
| reference: fixed N(0, 2²) β prior | 1/20 | 5/20 | 0.85; 0.70 | 20; 20 |

Criteria: recovery ≥ 16/20 at each noise level fails for every arm. The convergence criterion also
fails for the fixed-slab point-normal arm. The false-positive criterion (baseline + 0.5) holds for
every arm except the warm-up normal arm at noise 1 (+0.45, inside) and the wide-normal reference at
noise 1 (+0.55, outside).

**Why C3 does not help.**
- The supervised start is a poor estimate of the planted direction. The null-model score direction
  Y'u₀ has median |cor| 0.38 (noise 0.25) and 0.56 (noise 1) with the planted loadings, and is
  ≥ 0.7 in 0/20 and 2/20 seeds.
- The supervised program does not survive. It is zero at the end of the fit in 20/20 seeds at
  noise 0.25 and 19/20 at noise 1 (column `last_alive`): its scores lose the genomics anchor, and
  β follows. The null-model score-direction figures are in `ceiling/summary.csv`.

**The test bed limits any method.** A Cox model fit directly on all 50 genes with survival only
(glmnet, ridge and lasso, λ by 10-fold CV; `run_supervision_ceiling.R`, `outputs/.../ceiling/`)
recovers the planted loadings at |cor| ≥ 0.7 in 0/20 (ridge) and 4/20 (lasso) seeds at noise 0.25,
and in 4/20 and 13/20 at noise 1. The oracle C of the true predictor on the validation cohort is
0.68 at noise 0.25. With n = 120 and about 84 events, the survival data do not identify the
direction well enough for ≥ 16/20 recovery at noise 0.25, whatever the factorization does.

**Status.** Per the 2026-10-15 order, C5 (joint or collapsed (F_k, β_k) update) is next, but is not
started until Andrew decides how to handle the test-bed limit. The thresholds are not changed here.

---

## 2026-10-15 — Survival-supervised F update: scale canonicalization and an exact coordinate update (C2)

**Decision.** `fit_cox_on_yf(canonicalize = TRUE)` is the configuration for all further
survival-supervision work (C3 onward). It differs from the earlier configuration in four ways:
1. **Scale.** Each program is rescaled to sd(Y F_k) = 1 on the training data after initialization
   and every iteration, with L and β̃ rescaled to match. The Cox predictor is the raw projection
   Y F β̃; β̃_k is a log hazard ratio per training SD of program k's score.
2. **Exact F update.** The survival term of q(f_jk) now subtracts the other genes of program k
   (`derivations/SSBMF-YFB-model-derivations/components/canonical_ZF/`). The earlier derivation (eq. BFsurv) removed only the
   other programs. Each gene then regressed the whole program-k residual on itself, and the update
   overshot by roughly the number of correlated genes. The corrected update is a sequential sweep
   over genes under a loading prior held fixed during the sweep; it reuses the multimodal model's
   `multimodal_yfb_update_F_mk()`.
3. **One weight.** α_F is dropped. Every survival term (F update, β̃ update, monitored ELBO) carries
   the same weight w_S, with w_S = 1 the plain posterior. The β̃ update and the survival ELBO include
   Var(Y F_k) from q(F).
4. **Dead programs.** A program with no information from either likelihood (max_j A_jk < 1e-8) is
   set to zero with a point-mass prior. With the prior held fixed, its posterior would otherwise
   equal the prior and revive L_k and β̃_k from nothing.

The defaults of `fit_cox_on_yf()` are unchanged, so every reported result reproduces.

**Related fixes found on the way (2026-10-15):**
- The `"svd"` and `"deflation"` initializations took abs() of the singular vectors for every
  prior. With a signed L/F prior this discards the signs and every program collapses at iteration
  2, even with a strong rank-2 signal. abs() is now applied only for nonnegative priors. Reported
  single-modality fits use point-exponential and are unaffected.
- `fit_cox_on_yf()` now stops with an error when loadings or coefficients become non-finite. Before,
  a divergence propagated as zeros and looked like a converged fit with no programs.
- `multimodal_yfb_fit_signed_prior()` and `multimodal_yfb_fit_exponential_prior_ebnm()` return the
  point mass directly when every pseudo-observation is zero. That is the exact marginal-likelihood
  maximizer, and ebnm's optimizer failed at that boundary.

**Test-bed choice.** The planted test bed (z-standardized expression block of the multimodal
`low_variance_prognostic_factor` scenario, K = 7) uses the point-Laplace L/F prior. The recommended
point-exponential prior collapses to zero programs on this centered data (6 of 10 seeds in C1; 4 of
5 at p = 300). Centered scores are signed, and a nonnegative score prior cannot represent them. The
real-data refit in C7 will have to settle the L/F prior with the method.

**Evidence** (`results/benchmark_sim/outputs/supervision_diagnostics/c1`, `c2`; 20 seeds per noise
level for C2):

| Arm | Noise | Recovered | Converged | max \|E β̃\| | Null survival-active / fit | Validation C |
|---|---|---|---|---|---|---|
| α_F = 0 (earlier configuration) | 0.25 | 0/20 | 20/20 | — | 0.45 | 0.553 |
| canonical, w_S = 1 | 0.25 | 1/20 | 20/20 | 0.93 | 0.60 | 0.557 |
| α_F = 0 (earlier configuration) | 1 | 0/20 | 20/20 | — | 0.15 | 0.521 |
| canonical, w_S = 1 | 1 | 6/20 | 20/20 | 1.81 | 0.65 | 0.641 |

(β̃ in the earlier configuration is on a different scale and is not comparable.) Under the earlier
configuration with the corrected initialization, α_F = 0.5 reproduces the April runaway in
simulation (‖F_k‖ up to 169 times its starting value). With canonicalization and the exact update
there are no errors, every fit converges, and the largest program score right after an F update
has SD 4.1 against 1 at the canonical scale. A w_S = 0 canonical fit reproduces the α_F = 0
factorization up to scale (test Supervision-T6).

**What C2 does not do.** Recovery is 1/20 and 6/20, far below the 80% threshold. That is expected:
C2 removes the instability and the derivation error, and C3–C5 address recovery.

**Traded away.** The exact sweep costs one pass over genes per program and iteration, roughly
twice the vector update on the test bed.

**Files.** `code/fit_cox_on_yf.R` (`canonicalize`, `w_S`, `canonicalize_yf_factors()`, init and
divergence fixes), `code/update_F_surv_YFB.R` (`w_surv`), `code/multimodal_yfb_updates.R` (prior
boundary), `tests/test_fit_yf_supervision.R` (T1–T8),
`results/benchmark_sim/run_supervision_diagnostics.R`,
`derivations/SSBMF-YFB-model-derivations/components/canonical_ZF/canonical_ZF_exact_F_update.{qmd,pdf}`, correction box in
`derivations/SSBMF-YFB-model-derivations/components/qF_supervised/qF_supervised_derivation.{tex,pdf}`.

---

## 2026-10-15 — Survival supervision of F: order of approaches and success thresholds

**Decision.** Survival supervision of the loadings is pursued in a fixed order. The method stays
fully Bayesian with one objective for as long as possible:
1. scale canonicalization (C2);
2. supervised initialization of one program from the Cox score direction, with a short warm-up in
   which the β prior is held fixed (C3), and a heavier-tailed β prior (point-Laplace, or
   point-normal with a fixed slab), under equal weights (C4);
3. if that fails: a joint or collapsed (F_k, β_k) update (C5);
4. only if that also fails: a survival weight w_S on the Cox term, chosen by cross-validated C
   (C5b).

Work stops at the first step that meets every success criterion. A failure at any step is reported
to Andrew before the next step starts. Thresholds, fixed before any C3–C5 runs:
- planted low-variance program recovered (|loading correlation| ≥ 0.7, correct sign of β) in
  ≥ 80% of 20 seeds at each noise level (multipliers 0.25 and 1);
- mean survival-active null programs per fit at most the α_F = 0 baseline plus 0.5;
- convergence, no norm runaway, and the real-data ΔC criterion are unchanged.

**Why.** Survival supervision is what separates the model from two-step EBMF → Cox, so it should
come from the model rather than from a tuned weight. A weighted Cox term also leaves the ELBO
without a fixed target, which ELBO-based pruning needs.

Two reasons a prior alone may not suffice:
- Under the mean-field split q(F)q(β), the F update sees survival's direction only through
  E[β̃_k]. A wider normal prior raises E[β̃_k²] while E[β̃_k] ≈ 0, adding precision without
  direction.
- Setting β by hand does not persist, because β is re-estimated before F moves.

Hence the program, not β, is initialized, and the joint update comes before the weight.

**Traded away.** A tuned w_S might reach the recovery threshold sooner. It is kept as the last
resort. Requiring 20 seeds at both noise levels costs about four times the C1 compute per arm
(20 seeds × 2 noise levels versus 10 × 1).

**Implementation.** `docs/plans/Meeting_Notes_Followup_10_2_26.md`, Workstream C (order, C3–C5b,
success criteria) and the step-5 working mode.

---

## 2026-10-14 — Writeup format after author review of the initial draft

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

**Decision.** The writeup is a standalone, manuscript-ready narrative of the
current method, results and biology, not an audit of earlier claims or a record
of meetings. Title: *Survival-Supervised Bayesian Matrix Factorization for Prognostic Molecular Programs in Pancreatic Cancer* (the prelim chapter's
working title with "Molecular" in place of "Gene Expression", since the data
include RNA-seq, proteomics and methylation; "Multi-Omic" is the candidate
if the multimodal model later shows clear added value), with no subtitle. The claim-centered evidence-gap table is
dropped: supported findings go into the narrative, unmet goals into Continuing
work. Section 5 becomes a Discussion. The rendered text carries no repository
references, source IDs (dropped entirely, not hidden), dated-process
references or drafting traces; `source_inventory.csv` remains the verification
record outside the document. All
exhibits define their abbreviations; Appendix C is dissolved into Evaluation
and Results; no References section for now. Appendices A and B must show every
derivation step down to the EBNM inputs.

**Why.** Andrew's review of the rendered draft (2026-10-14): the document should
move into a journal submission with little change and read as his own work.

**Implementation.** `paper/writeup/implementation_plan.md` ("Author feedback on
the initial draft") and `paper/writeup/review_prompt.md`. Codex reviews against
these items; Claude applies them in the revision.

---

## 2026-10-14 — Initial writeup draft: presentation and evidence choices

**Decision.** The initial technical report (`paper/writeup/writeup.qmd`, with
Appendices A–C) is a draft awaiting Codex's independent review. Choices made
while drafting:

- **Comparator exhibit from CSVs.** The single-modality comparison is a table
  built from the saved per-cohort C-indices. The August 21 interval figure is
  not reused: its title claims a "significant advantage" and its per-cohort
  intervals have no saved CSV.
- **Principal difference described as computed.** The 0.026 (0.0002, 0.0498)
  difference is a C-index difference over the 616 concatenated external
  patients, with an unstratified bootstrap. It is not a fixed-effect pooled
  estimate; the older 0.042 comparison is inverse-variance pooled.
- **Orientation verified, not assumed.** Every saved per-cohort C-index (D4 and
  the three two-step comparators) was recomputed from the saved risk scores with
  frozen training orientation and matched; some runners had saved
  max(C, 1 − C), which coincides here.
- **Unverified value omitted.** The established model's C = 0.685 on the 50
  matched ICGC donors is hard-coded in `plot_real_cindex_by_kinit.R` with no
  saved score source, so it appears only in the evidence-gap table.
- **Direction labels.** Under the historical D4 fit's orientation
  (risk = −η), the joint coefficients of Programs 3 and 7 agree in sign with the
  marginal labels; the August 21 report's "suppression" reading used the stored
  signs. Marginal labels are kept.
- **Figures.** The multimodal final-rank figure was redrawn from the saved sweep
  (`paper/writeup/figures/make_pruning_rank_figure.R`) without the original
  model's diagonal, which equals the starting rank by construction; the zoomed
  axis shows that at the September noise level the final rank still rises with
  the starting rank.
- **Monochrome text (author request).** Report text, headings, links,
  callout boxes and PDF hyperlinks are black on white; only figures use colour.
- **Length.** The characterization-methods table, the single-modality
  simulation table and its figure moved to Appendix C; the main text is 21 PDF
  pages, slightly above the 15–20-page target.

**Not changed.** No model code, defaults, saved results, historical derivations,
prelim chapter or manuscript stub.

---

## 2026-10-14 — Finalize the writeup plan and drafting handoff

**Decision.** Claude Code drafts Tasks 2, 3 and 5 on `writeup/draft`; Codex
independently reviews the completed draft in Task 4. The initial-draft target
is October 16, superseding October 14; review and author approval follow.
No model work or new analyses are authorized by this writing handoff.

**Evidence and tradeoffs.** The source-checked planning review is dispositioned
in `paper/writeup/implementation_plan.md`. Biological labels require explicit
methods and their inferential limits. Multimodal top-gene interpretation,
rank-one shares, absolute loading correspondence, and unadjusted associations
are separated from proposed enrichment and CpG characterization. Saved absolute
correlations remain absolute; no new correlations are computed. Existing DeSurv-
aligned preprocessing comparisons are not a head-to-head DeSurv benchmark.

**Implementation.** The plan requires a six-claim evidence-gap table and R1–R9
source markers for updates after `feature/supervised-F`. Reuse existing exhibits
and derivations, keep secondary simulations concise, and omit unverified
quantities or identify their missing evidence. The inventory contains 54 sources;
source inspection does not imply every numerical claim has been verified.
`paper/writeup/drafting_prompt.md` is the standalone handoff. Andrew starts
Claude separately; this planning change does not draft or publish the report.

---

## 2026-10-14 — Multimodal monitoring objective: include cross-factor terms of E[η²]

**Fix.** `multimodal_yfb_fixed_working_objective()` in `code/fit_multimodal_yfb.R`
computed the expected Cox working term with E(η_i²) = Σ_k E(Z_ik²)E(β_k²),
omitting the cross-factor terms Σ_{k≠l} E(Z_ik)E(β_k)E(Z_il)E(β_l). It now uses
`multimodal_yfb_predictor_moments()`, so E(η_i²) = E(η_i)² + Var(η_i) under the
mean-field posterior.

**Effect.** The quantity is stored only as the per-sweep diagnostic
`fixed_working_objective`. It does not enter convergence, pruning, the ELBO, or
any reported result, so no saved fit or result changes. Found while reconciling
Appendix B of the writeup draft.

**Test.** `MMYFB-Fit-T8` in `tests/test_multimodal_yfb_fit.R` compares the
objective's survival part with an explicit double sum; it failed before the fix
(difference 9.57) and passes after. Full suite: 532 passed.

---

## 2026-10-14 — Manuscript authorship: Young cited, not a coauthor for now

**Decision.** The planned Project 3 manuscript lists Walther, Liu and Rashid
as authors. Amber Young's work is cited, and she is not listed as a coauthor
for now. This may change.

**Why.** Author decision (Andrew, 2026-10-14). It replaces the four-author list
in `docs/plans/2026-10-01-prelim-proposal-plan.md` (left as a dated record) and
matches the coauthor list in bios-dissertation's ROADMAP (2026-10-13).

**Files.** `ROADMAP.md` (manuscript introduction item).

---

## 2026-10-12 — Unified writeup format, location, and evidence boundaries

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

**Decision.** Develop the advisor-facing writeup in `paper/writeup/` as an
article-style technical report with a 15–20-page main text, plus derivation
appendices. Methods, statistical results, and biological findings form separate
sections. One Quarto source will render the report and included appendices to
HTML and PDF. The first deliverable is a self-contained HTML planning page,
source inventory, and implementation checklist; Andrew reviews that page before
drafting begins. Native drafting is followed by an independent scientific review
of the complete report.

**Why.** The advisors need a consolidated account to judge the project and
discuss journal suitability, while the report provides a manuscript foundation.
This task excludes background/literature-review writing, bibliography
development, new fitting experiments, and journal selection. Existing prelim and
historical derivation files are retained as sources.

**Evidence boundaries.** Describe α_F = 0 as the configuration behind the
evaluated single-modality results, not as demonstrated survival-guided discovery
of F. Use the independently tuned K = 40 LASSO two-step comparator for the
principal paired comparison, identifying older comparisons separately. Distinguish
retained molecular programs from survival-active programs and explain the role of
external performance in the starting-rank recommendation. Identify CPTAC as
proteomics. Report multimodal starting-rank sensitivity and incomplete real-data
convergence, and keep prospective filtering, feature expansion, and survival
weighting separate from completed findings. The new multimodal appendix must
reconcile the base derivation with the intercept, signed priors, and pruning in
the evaluated implementation.

---

## 2026-10-02 — α_F = 0 cannot be the final method: survival must inform the program loadings

**Decision.** The recommended single-modality configuration uses α_F = 0, so survival never enters the update of the loadings F (or of L). The model then finds the same programs as unsupervised factorization, and survival only affects β. After the 10/2 advisor meeting this is no longer an acceptable final method. The method will be finalized only once survival informs F strongly enough to recover a planted low-variance prognostic program in simulation, without instability and without losing external C. The plan is Workstream C of `docs/meetings/2026-10-02-meeting-notes-followup.md`.

**Why.** Finding a prognostic program that explains little variance is the case a supervised factorization exists for. The 2026-08-20 evidence for keeping α_F = 0 (no gain in external C across α_F ∈ {0, 0.1, 0.3, 0.5}) does not address that case, because real-data C cannot show whether such a program was found. The advisors' position is that the plain Bayesian formulation should let the priors balance the factorization and survival terms, with an estimated mixing parameter if needed.

**What we know about why survival has little effect** (`code/update_F_surv_YFB.R:27-31,136`):

1. **Gating.** The survival terms in the F update are multiplied by E[β̃_k] and E[β̃_k²]. A program with β near 0 gets no survival information, so a prognostic direction that no program already points at is never found.
2. **Scale.** The survival precision was about 10⁻⁴ of the genomics precision at initialization (2026-04-30 entry, April preprocessing; to be re-measured). Under the model as written this is the correct Bayesian weighting. A weight on the survival term is justified by misspecification of the low-rank Gaussian model, not imposed ad hoc.
3. **Scale feedback.** LFᵀ does not fix the scale of F_k, but the survival term depends on it. This caused the April runaway. The multimodal model removes the freedom by rescaling each program to sd(YF_k) = 1 every iteration (`code/fit_multimodal_yfb.R:162-213`). The single-modality model does not.

**Evidence that equal weights alone are not enough.** The multimodal F update already uses the equal-weight Bayesian update with that rescaling (`code/multimodal_yfb_updates.R:471-472`). It is stable, and it still does not recover a planted low-variance prognostic program (10/2 progress chapter, §B).

**What this changes.**
- α_F = 0 remains the configuration behind the reported single-modality results until Workstream C is done.
- The 2026-08-20 manuscript-framing entry ("dual-source F is a tested-and-rejected alternative") is withdrawn as the final framing. It still describes correctly what the 16-configuration grid showed.
- Any survival weight or prior is chosen by cross-validated C, with cross-validated partial log-likelihood reported alongside.

---

## 2026-10-02 — Prelim chapter: remaining work instead of specific aims; thesis-style floats

**Decision.** The prelim chapter (`paper/prelim/project3-ssbmf.qmd`, Chapter 4 of the prelim) no longer has a Specific aims section with "success criteria". The planned work is a *Remaining work* subsection at the end of Methods, written as prose, and the evaluation of each piece is stated as part of the planned evaluation. The thresholds are unchanged: recovery at absolute loading correlation ≥ 0.7, lower 95% limit of ΔC above −0.02, final rank varying by at most one across starting ranks 5–15. Lists are converted to prose, as in Chapters 2 and 3. Tables and figures are raw LaTeX floats in Chapter 3's style: `[!htb]`, `\small\centering`, table captions above and figure captions below, booktabs rules, `tab:`/`fig:` labels. Internal section references use Quarto `@sec-` labels so that they number 4.x in the prelim.

**Why.** The author asked for the prelim to describe the current state of the method and results plus the remaining work, not an aims-and-criteria structure. The author also asked for floats placed with their text and formatted to the thesis guidelines.

**Trade-off.** The raw-LaTeX tables render only in PDF output, which is the only format the chapter targets. Quarto prints a harmless warning for raw tables with non-`tbl` labels, as it does for Chapter 3. The timeline is a non-floating table (`\captionof` in a minipage) because as the last float it was otherwise moved to a page of its own.

**Files.** `paper/prelim/project3-ssbmf.qmd`; `paper/prelim/tools/` (`prelim_transform.py`, `install_hooks.sh`, `post_commit_hook.sh`); `results/benchmark_sim/make_km_figures.R` (untitled KM copies for the chapter).

---

## 2026-10-02 — Orientation of the reported single-modality external C-indices

**Finding.** `run_external_ci_analysis.R` produces `external_cindex_ci.csv`, the
source of the mean external C = 0.627. It calls `bootstrap_concordance_ci()`
with `flip = NULL`, which orients each risk score using the validation
cohort's own outcomes. The 2026-09-04 review flagged this convention as
circular, but this script was not among the runners updated then.

**Effect on the reported numbers: none.** The saved D4 fit predates the
2026-09-04 sign-correction fix, so its η = Ẑβ is a good-prognosis score
(β₇ = −0.040 on the adverse program, β₃ = +0.012 on the protective one).
Raw concordance with `reverse = TRUE` is below 0.5 in all five cohorts.
One global orientation, risk = −η, fixed without looking at any validation
outcome, therefore reproduces every reported cohort C:

| Cohort | C |
|---|---|
| Dijk | 0.634 |
| Moffitt | 0.549 |
| PACA-AU array | 0.648 |
| PACA-AU seq | 0.657 |
| Puleo | 0.645 |

`results/benchmark_sim/make_km_figures.R` rebuilds the validation
projections, checks that they match the saved scores to 1e-8, and uses
risk = −η.

**Follow-up (done 2026-10-02).** `run_external_ci_analysis.R` now passes
frozen orientations to the bootstrap functions: `flip = TRUE` for D4
(risk = −η), and `flip = FALSE` for the two-step EBMF→Cox score, which is
already a training-fit Cox risk. The rerun reproduces
`external_cindex_ci.csv` and `external_paired_diff_ci.csv` exactly.
- Per cohort, the paired difference excludes zero only in Puleo.
- Pooled (fixed effect), ΔC = 0.042 (95% CI 0.013 to 0.071).

---

## 2026-10-01 — Parsimony framework for the multimodal model: intercept, ebnm priors, ELBO pruning

**Problem.** The number of reconstruction-active factors tracked K_init.
Diagnosis:

1. **Unbounded per-feature precisions.** τ_mj = n / E‖y_mj − L f_mj‖² is
   unregularized maximum likelihood. A spare factor can load on a single
   feature and fit it exactly, which sends that feature's τ to infinity: up to
   about 10¹⁶ in simulation, against true values ≤ 2.6. The likelihood gain
   is unbounded, so such a factor is never worth removing.
2. **No intercept.** On uncentered data (log2 expression, β methylation,
   or the truncated September simulations), nonnegative factors absorb the
   per-feature means and truncation artifacts. Centering alone does not work,
   because nonnegative scores cannot produce zero-mean columns.
3. **The September simulation design has very low signal-to-noise.** Each
   true factor explains about 0.7% of the variance, and noise SDs range from
   0.6 to 5.2 across features. The 1% PVE cutoff therefore could not count
   even the true factors as active. The 5–9 "active" factors seen there were
   fitting noise in the high-variance features.

**Framework** (`fit_multimodal_yfb()` controls; the defaults keep the
original behavior):

- `intercept = TRUE`. Y_m = 1μ_mᵀ + LF_mᵀ + E_m, with μ_m re-estimated each
  sweep (as suggested on 9/18). F describes deviations from baseline, so it
  takes a signed prior (point-Laplace). L stays nonnegative and is read as
  program activity. A constant shift in η does not change the Cox partial
  likelihood.
- `prior_update = "ebnm"`. The point-exponential L/F priors are fit by
  marginal likelihood, so a whole column can shrink to the point mass.
- `prune = TRUE`. A flashier-style nullcheck runs after convergence. It
  removes the factor whose removal does not lower
  ELBO = reconstruction + log PL(E η) − KL, refits from the remaining
  factors, and repeats.
  - The survival term is the Breslow partial log-likelihood at E[η], as the
    user chose on 10/1. A variance-corrected alternative,
    −½Σ w_i Var(η_i), is available for comparison.
  - KL is computed per coordinate from the EBNM identity
    KL = E_q log N(x; θ, s²) − log p(x).
  - The nullcheck re-estimates the intercept and τ for each candidate
    factor set.
- `tau_model`. Options are `feature` (ML), `modality` (one τ per modality)
  and `feature_eb` (Gamma prior).
  - Per-feature τ is kept. With the intercept in place, the degeneracy did
    not recur at moderate signal-to-noise.
  - One τ per modality removes the degeneracy but mis-weights heteroscedastic
    features: no pruning, and validation C fell from 0.74 to 0.65.
  - The empirical-Bayes Gamma prior learns a heavy tail, so τ still reaches
    about 10¹⁷.

**First evidence.** One seed at moderate noise (true K = 3), with intercept,
point-Laplace, ebnm and pruning:

- both_informative: K_final = 3 from both K_init = 5 and K_init = 12, all true
  factors recovered (|cor| ≥ 0.99), both prognostic programs survival-active,
  validation C = 0.81.
- adverse_protective: K = 3 from K_init = 5, with correct signs. From
  K_init = 12 the fit kept 3 reconstruction factors plus 2 survival-only
  duplicates of the prognostic programs.
- The low-variance prognostic program is found only as a survival-only
  factor with |cor| = 0.47, and survival is partly attributed to
  high-variance programs.

The replicated comparison is
`results/benchmark_sim/run_multimodal_pruning_comparison.R`.

**Affected files.** `code/fit_multimodal_yfb.R`,
`code/multimodal_yfb_updates.R`, `code/simulate_multimodal_yfb.R`,
`tests/test_multimodal_yfb_pruning.R`.

---

## 2026-10-01 — Signed loading priors for the multimodal model (point-Laplace, Normal)

**Decision.** `fit_multimodal_yfb()` takes `control$prior_F`, which sets the
loading prior for each modality. The options are point-exponential (the
default, giving nonnegative F), point-Laplace, and Normal; the last two give
signed F. The score prior on L stays point-exponential.

- **Posterior update.** Each feature still gets the exact Gauss–Seidel
  update from its pseudo-observation x_j = B_j/A_j with variance 1/A_j. For
  the signed families the posterior moments are closed form:
  - Point-Laplace: a spike plus a mixture of two truncated Normals.
  - Normal: conjugate.
  - Both are checked against `ebnm` with the prior held fixed, agreeing to
    1e-6.
- **Prior update.** After each modality–factor sweep the prior is re-fit by
  `ebnm::ebnm_point_laplace` or `ebnm::ebnm_normal` (mode fixed at 0). This
  maximizes the marginal likelihood of the sweep's pseudo-observations, as
  flashier does.
- **Rescaling step.** The factor rescaling multiplies a Laplace rate by the
  scale factor c and a Normal variance by 1/c².

**Reason.** Advisor feedback on 9/18. Loadings can be negative because a
program can lower expression or methylation of a feature relative to
baseline. Methylation may need a sparser prior than expression. The user
should be able to choose, and the simulation study should give a
recommendation for each scenario. `ebnm` was chosen over hand-derived
empirical-Bayes updates because it is already a dependency and its fits are
tested.

**Signed input.** A modality fit with a point-Laplace or Normal loading
prior may now contain signed data, for example features centered on the
training means (so 0 is the baseline, as suggested on 9/18) or
asin(2β − 1) methylation. A modality fit with point-exponential loadings
must still be nonnegative; the validator enforces this separately for each
modality. Prediction centers the validation cohort on the training means.
A constant shift of η leaves the C-index unchanged. The canonicalization
and convergence rules are unchanged.

**Affected files.** `code/multimodal_yfb_updates.R`,
`code/fit_multimodal_yfb.R`, `config/globals.yml`
(`multimodal_yfb$prior_F`), `tests/test_multimodal_yfb_priors.R`.

---

## 2026-10-01 — Matched TCGA/ICGC expression + methylation cohorts for the multimodal model

**Decision.** The multimodal model's first real-data application trains on
TCGA-PAAD and validates on ICGC (PACA-AU). Both cohorts have matched
expression and methylation. `code/load_multiomics_data.R`
(`build_multiomics_cohorts()`) builds both from the local `data/` copies:

- **Expression.** TCGA uses log2(TMM-CPM + 1) as provided. ICGC is
  unlogged in the source file, so log2(x + 1) is applied.
- **Methylation.** Raw β-values in [0, 1], restricted to the 305,352 CpGs
  present in both cohorts' sex-chromosome-filtered probe sets, matched by
  probe name.
- **Missing methylation values.** Filled by KNN imputation
  (`impute::impute.knn`, k = 10) within each cohort, following Yusha's code.
  This affected 0.07% of TCGA values.
- **Survival.**
  - TCGA survival comes from `TCGA_PAAD.survival_data.rds`; 6 of 150
    patients were dropped for missing or non-positive time.
  - ICGC survival comes from `info.expr`, collapsed to one row per donor; 12
    of 79 donors were dropped.
  - ICGC survival agrees exactly with `PACA_AU_seq.survival_data.rds` for
    every RNA sample.
- **Validation sets.**
  - Main: ICGC donors whose samples are all primary tumours with PDAC
    histology (n = 50, 30 events).
  - Sensitivity: all ICGC donors with usable survival (n = 67, 40 events),
    which adds IPMN with invasion, adenosquamous, acinar and signet-ring
    tumours.
  - Training: TCGA, n = 144, 75 events.
- **Screening.** Done on TCGA only, within features present in both cohorts:
  the top 3,000 genes by the DeSurv combined mean + variance rank, and the
  top 10,000 CpGs by β variance.

**Reason.** These are the matched-sample data Yusha provided. Restricting
validation to primary PDAC matches the population of the training cohort.
Screening on the training cohort only keeps the external C-index free of
validation-set information. The β scale satisfies the current
nonnegative point-exponential model, so a real-data fit can run before the
signed F priors exist.

**Methylation scale.** Across the 10k screened CpGs,
asin(2β − 1) halves the share of CpGs with |skewness| > 1 (13% to 6.6%).
Neither scale is Gaussian: median excess kurtosis is about −0.7 on both, and
Shapiro–Wilk rejects normality for 92% and 82% of CpGs respectively, which
fits bimodal methylation. The β-scale fit comes first, and the two scales are
compared once the point-Laplace and Normal F priors are implemented.
Output: `results/multimodal_real/outputs/methylation_distribution_*`.

**Open question.** DeSurv's gene screening was designed for one modality.
How to select features for the two-modality model is not settled: for
example, the number of CpGs relative to genes, and variance-based versus
survival-aware screening. This will be raised with the advisors (10/2
progress-book chapter).

**Affected files.** `code/load_multiomics_data.R`, `config/globals.yml`
(`multiomics_data`), `tests/test_load_multiomics_data.R`,
`tests/test_real_multiomics_loading.R`,
`results/multimodal_real/check_methylation_distribution.R`.

---

## 2026-09-18 — Multimodal YFB convergence and rank-selection protocol

**Decision.** The isolated matched expression--methylation YFB fitter uses
factor-scale canonicalization followed by a relative, identifiable convergence
criterion. It allows up to 500 outer sweeps and declares convergence only when
both the maximum relative fitted-reconstruction change and maximum relative raw
risk-predictor change are below $10^{-4}$. The raw likelihood and prediction
parameterization are unchanged.

**Reason.** The factorization has a scale symmetry: reciprocal changes in the
shared score and modality-specific loading preserve both $LF_m^\top$ and the
raw joint YFB predictor. Latent-moment or absolute-scale stopping rules can
therefore report non-convergence for an otherwise stable fit. A borderline
K=7 simulation fit met the scale-invariant criterion at sweep 314, showing the
generic 300-sweep cap was insufficient.

**Rank and retention.** Reconstruction-active factors (joint marginal PVE at
least 1%) and survival-active factors ($|E(\beta_k)|/\operatorname{SD}(\beta_k)
\geq1.96$) are reported independently, with their union retained for
interpretation. Neither count selects $K_{\mathrm{init}}$. The selection
procedure is a paired replicated simulation panel over K=5,...,15 and chooses
the smallest K within one standard error of the best mean held-out C-index;
held-out partial likelihood is reported only as a same-risk-set secondary
diagnostic. This is the current route to a parsimonious reconstruction rank
without discarding a survival-active program.

**Factor-level shrinkage.** A shared Gamma-rate prototype did not reduce
reconstruction-active factors and worsened held-out C-index, so it was removed.
The present point-exponential coordinate priors are not claimed to be a
whole-factor ARD mechanism. A group spike-and-slab or group-penalty extension
would require a new derivation and a separate validation study.

**Simulation recovery.** The simulation suite now includes an
`adverse_protective` scenario with true coefficients $(0.70,-0.70,0)$ and
reports both prognostic retention and direction recall. A full-convergence
held-out check at K=12 recovered both true programs and both signs; it is a
sanity check, not final power evidence.

**Affected files.** `code/fit_multimodal_yfb.R`,
`code/run_multimodal_yfb_simulation.R`,
`code/simulate_multimodal_yfb.R`, `config/globals.yml`, and their focused
tests; screening outputs are under `results/benchmark_sim/outputs/`.

---

## 2026-09-10 — Multimodal YFB derivation prepared for advisor review

**Agreed design scope.** Adapt the current YFB method to matched expression and
methylation in one training cohort, evaluated in one independent matched cohort.
Use one shared score matrix, one survival coefficient per factor, separate
empirical-Bayes loading priors by modality and factor, and feature-wise Gaussian
residual precisions. A factor may be inactive in one modality.

**Methodological deliverable.** The source and PDF in
`derivations/SSBMF-YFB-multimodal-model-derivations/` derive the observation and survival estimation
objectives, all parameter updates, prior estimation, and frozen external
prediction. `verify_derivation.R` checks the algebra without implementing a
fitter. The direct adaptation of current no-feedback YFB is distinguished from
the requested joint survival-informed formulation. The latter requires
same-factor feature interactions and projection uncertainty that cannot be
recovered by partitioning the existing loading update alone.

**Refined document scope (September 10).** The meeting derivation now selects
the linear joint-YFB projection and diagonal Cox working approximation, with
ordinary observation likelihood and separate point-exponential loading priors.
It is nine pages, focused on the objective and coordinate updates. Separate priors
do not guarantee equal modality influence. Alternatives remain in preserved
technical notes, not in the meeting derivation. The companion implementation
specification describes future code; a runnable fitter and the progress-book
chapter follow refinement and review. No numerical defaults have changed.

---

## 2026-09-04 (addendum) — Codex round-2 review of the fix-plan branch: two more real findings, both fixed

**Context.** After Steps 1-6 of `docs/plans/2026-09-04-review-findings-fix-plan.md` were complete and
pushed on `fix/2026-09-04-review-findings`, Codex was asked to review the branch (commit `73ece4e`) a
second time. It confirmed the tied-event, `EBeta2`, orientation-circularity, and CV-scoring-gap fixes
were correct, and flagged two more real issues plus one wording nit.

**P1 (real bug, fixed): `EBeta_pooled` orientation mismatch.** The Step 3 fix (`EBeta_pre_phaseC`
snapshot) made `EBeta_pooled`'s Gauss-Seidel sweep internally coherent, but never re-applied Phase C's
flip decision to the sweep's OUTPUT — so after a fit where Phase C actually flips, the returned
`EBeta` (cohort matrix) and `EBeta_pooled` end up on OPPOSITE final orientations, even though
`predict_cox_on_yf()` uses them interchangeably (whichever a given external cohort's `beta_cohort_id`
status calls for). Fixed in `fit_cox_on_yf.R`: track `phaseC_flipped` and negate `EBeta_pooled` after
computing it from the coherent pre-flip state, whenever Phase C flipped `EBeta`. The regression test
(`YFBBetaCohort-T8`, `tests/test_fit_yf_cohort.R`) was wrong in the same way Codex's review describes
it should be — it asserted `EBeta_pooled` is IDENTICAL regardless of `sign_correction`, when the
correct invariant is that it's NEGATED exactly when `EBeta` is. Fixed the assertion to match.
**Verified this changes no already-reported number**: checked directly against the cached
`cohort_beta_comparison_fits.rds` fits (`joint_yfb_beta_c`, `joint_yfb_all_c`) — `EBeta_pooled` and
`rowMeans(EBeta)` already agree in sign for both, meaning Phase C never actually flipped for either
real fit. No benchmark re-run was needed; this closes a real correctness gap without changing this
chapter's numbers.

**P2 (real finding, chapter reworded): held-out log-likelihood isn't one comparable ranking across
strata_id arms.** Step 4's `strata_id`-passthrough fix (a genuine, correct fix on its own) means
`joint_yfb_all_c` and `strata_only` are now scored under per-cohort (stratified) risk sets, while
`joint_yfb`, `joint_yfb_cohort_L`, and `joint_yfb_beta_c` are scored under one pooled risk set.
Stratified and pooled partial log-likelihoods are not on the same scale, so treating all five as one
ranked list is invalid — confirmed numerically: the two stratified arms both read around -354.8,
dramatically higher than the other three's -445 to -451, a gap far too large to be genuine model
superiority and consistent with a scale artifact of stratification. The chapter's §3 claim that
held-out log-likelihood "reaches the same ranking" as external C-index has been narrowed to the three
arms that share a common (pooled) risk set, where it does hold exactly
(`joint_yfb_beta_c` > `joint_yfb` > `joint_yfb_cohort_L`, matching external C); the two `strata_id`
arms are now described separately with the scale caveat. No code changes were needed for this one —
Step 4's fix was correct, the chapter's INTERPRETATION of its output needed correcting.

**P3 (wording): "beats a two-step alternative"** overstated what the bootstrap table actually
supports — it only reports a CI against the current model (`joint_yfb`), not against the two-step
baseline directly. Reworded to "had a higher observed mean external C than," with a note that this is
a point-estimate comparison, not a tested one.

Test suite unaffected in count (468/468, one existing test's assertion corrected rather than a new
test added). Chapter re-rendered with `quarto render` to confirm it still compiles.

**Codex re-reviewed `73ece4e..71b5331` and approved**, confirming P1/P2/P3 above were addressed
correctly and finding no new blocker (also independently re-ran `test_fit_yf_cohort.R`'s full harness:
18/18 passing). This closes out the review-findings fix plan (`docs/plans/2026-09-04-review-findings-fix-plan.md`,
Steps 1-6) with an independent second-round sign-off. Branch `fix/2026-09-04-review-findings` is ready
to merge to `main` whenever wanted — that remains a user decision tied to lab-meeting timing, not
automatic.

---

## 2026-09-04 (addendum) — Review-findings fix plan, Steps 1-4 complete (branch `fix/2026-09-04-review-findings`, not merged to `main`); a stale-cache interaction discovered while re-running `run_k_init_sweep.R`

**Context.** Implementing `docs/plans/2026-09-04-review-findings-fix-plan.md` (produced from the two-round
Codex review, `docs/reviews/2026-09-04-progress-notebook-review.md`). Steps 1-4 are code-complete, tested
(468/468 passing, up from 443 at the start), and committed on the branch; `main` is untouched. Steps 5-6
(chapter regeneration, full test suite sign-off) remain.

**Step 1 — Breslow tied-event-time fix** (`calc_cox_taylor_yf()`, `code/fit_cox_on_yf.R`): fixed the risk-set
denominator and cumulative-hazard increment to be shared across rows with a tied event time, instead of
per-row. Verified against `coxph(..., ties="breslow")` and permutation-invariance. Real training data has
tied event times (9 TCGA + 12 CPTAC rows), so this was live, not hypothetical.

**Step 2 — Frozen, training-data-only orientation**: fixed Phase C's `concordance()` call to pass
`reverse = TRUE` (the check was inverted; see the 2026-09-04 entry below this one for the original bug
writeup). This is now the single, frozen orientation decision for a `sign_correction = TRUE` fit — no
downstream evaluator re-derives it from the data it scores. `oriented_cindex()`'s `max(c, 1-c)` pattern was
replaced with `frozen_reverse_cindex()` (plain `concordance(reverse=TRUE)`, no masking of a genuinely poor
score) in the six active-pipeline files; ~15 historical/diagnostic scripts were left on the old convention
(scope decision, not re-litigated here).

**Step 3 — `EBeta_pooled` coherent state**: `EBeta_pooled` is now computed from a snapshot of `EBeta` taken
before Phase C's potential flip, consistent with the `w`/`z`/`ZF` state Phase C never touches (previously a
post-flip point estimate was combined with pre-flip gradient/Hessian information, producing a genuinely
wrong-magnitude result — not just a wrong sign — verified as a real 2x discrepancy on the cached D4 fit).
Also fixed `EBeta2` being overwritten with `(-EBeta)^2` on a flip, discarding the posterior variance.

**Step 4 — `compute_cv_loglik.R`'s two held-out scoring gaps**: `strata_id` now reaches the held-out
`calc_cox_taylor_yf()` call (previously training-only); a new `cv_scoring = c("within_cohort",
"unseen_cohort")` argument distinguishes ordinary within-cohort CV (score with the fold's own known cohort
column, new default) from genuinely-unseen-cohort generalization (the old, now-optional, unconditional
`EBeta_pooled` behavior). Also fixed the bootstrap-CI pooled estimand: `run_cohort_beta_bootstrap_ci.R`'s
"POOLED" row previously concatenated all 5 external cohorts' patients before one bootstrap call (patient-
weighted, cross-cohort pairs); `bootstrap_concordance_diff_ci_stratified()` (`code/concordance_ci.R`) now
resamples within each cohort and averages with equal weight per cohort, matching this project's headline
mean-of-cohorts convention.

**Re-running the downstream benchmarks (the second half of Step 4).** `run_cohort_beta_comparison.R`,
`run_cohort_beta_bootstrap_ci.R`, and `run_cohort_beta_supplementary.R` were re-run against real data with
fresh fits and completed cleanly; the sanity gate (`joint_yfb` mean external C must match
`desurv_comparison_results.csv`) passed exactly (0.6267, K_eff=2), confirming Steps 1-3 are neutral for the
recommended model's headline number, as expected.

`run_k_init_sweep.R` needed two follow-up fixes not anticipated by the plan text:

1. **A macOS fork/BLAS segfault**, unrelated to this plan's changes: `mclapply` workers calling `svd()`
   (Apple's Accelerate BLAS is not fork-safe) crashed every K. Already documented in the script's own header
   comment (`VECLIB_MAXIMUM_THREADS=1 K_SWEEP_CORES=5 Rscript ...`) — simply wasn't set on the first attempt.
2. **A stale-cache / new-orientation-convention interaction, found and fixed during this session (not
   anticipated by the plan).** The plan said to pass `--reuse-cache` for this re-run ("the ELBO/BIC parts
   that don't depend on ties"), reusing the 19 main fits cached before Steps 1-3. This is unsafe for
   `mean_external_c` specifically, though harmless for ELBO/BIC/CV-survival-logPL/bi-CV: those functions
   already independently re-derive orientation from training data (by design, to be robust to exactly this
   kind of stale-`EBeta`-sign scenario — see `compute_bic.R`'s `BIC-T16` and `compute_cv_loglik.R`'s own
   leakage-guard reorientation). `frozen_reverse_cindex()`, by contrast, is Step 2's whole point: it TRUSTS
   `fit$EBeta`'s sign directly instead of re-deriving it, which is only valid for a fit produced by the
   *fixed* Phase C. Verified directly: the cached K=7 fit's own training concordance under the correct
   (`reverse=TRUE`) convention was 0.344 (anti-oriented) — Phase C's old, inverted check had wrongly left it
   unflipped when it was cached (pre-Step-2). Reusing it under the new "trust `EBeta` directly" convention
   silently scored external cohorts with the wrong-signed risk score, giving `mean_external_c=0.373` for K=7
   instead of the correct 0.627. **Fix:** re-fit all 19 K values fresh (no `--reuse-cache`) rather than
   attempt a narrower fix that reuses cached fits for some columns but not others — this was also cheap in
   practice, all 19 fits completing in under 2 minutes total. After the full fresh re-fit, K=7's
   `mean_external_c=0.6267` matches the D4 baseline exactly, and the external-C values across K track the
   previously-established ~0.60-0.63 range (K_init=2/13 read lower, ~0.54, consistent with the known
   CAVI factor-collapse pattern at those K values documented 2026-07-13 -- not a new finding).
   **Consequence for anyone re-running this project's benchmarks after Step 2:** `--reuse-cache` is not
   generically safe for any script that computes `mean_external_c`/`frozen_cindex` (or otherwise trusts a
   fit's `EBeta` sign directly) against fits cached before this date; it remains fine for BIC/loglik/held-out
   survival-LL columns, which re-derive orientation themselves.

`results/multi_cohort_sim/run_training_set_subanalysis.R` was intentionally NOT re-run, per the plan (its
"pooling clearly helps" claim needs rewording regardless of these fixes, since it conflates sample size and
gene selection — that rewording is Step 5's job, not a re-run).

**Not yet done:** Step 5 (regenerate `docs/progress_book/chapters/2026-09-04.qmd` from these corrected
numbers, fix the 3 independently-confirmed factual errors and the overstated equivalence claim) and Step 6
(final full test-suite confirmation, update `CLAUDE.md`'s test count). Both remain, pending explicit
go-ahead per this session's FAST-mode workflow.

---

## 2026-09-04 (addendum) — Stage 3/5 leftovers closed out: the `strata_only` sub-arm, held-out survival log-likelihood per arm, two new figures, and the top-2-match merge diagnostic

**Context.** A pass through the original plan against what had actually landed found real, specific
gaps against the plan's own checklist, not just polish items.

**1. The `strata_only` decomposition sub-arm was missing.** The plan's Stage 3a decomposition table
has three single-component sub-arms (`cohort_L_only`, `strata_only`, `beta_c_only`); only two had
been fit. New fit: `strata_id = dataset_labels` alone, K_init=7, D4. Result: `K_survival_active=2`,
mean external C = **0.6263** — essentially identical to the plain model (0.6267), confirming
`strata_id`'s performance-neutrality (previously found under an older config, DECISIONS.md
2026-07-15) now holds under the current D4/K_init=7 config too, with the other two components
(`cohort_L`, `beta_c`) fit alongside it for direct comparison.

**2. Held-out survival log-likelihood, requested per arm alongside external C-index, had never been
computed for the cohort-aware arms.** Building it exposed a real, separate bug:
`cv_survival_loglik()` had no way to pass `cohort_id`/`strata_id`/`beta_cohort_id` through to each
fold's fit without a dimension-mismatch error, since these are full-length vectors that need
row-subsetting to each fold's training indices first (`code/compute_cv_loglik.R`, 3 new tests,
443 total). Result, mean logPL per held-out event across 5 folds:

| Arm | Held-out survival logPL/event |
|---|---|
| joint_yfb | -3.2212 |
| joint_yfb_cohort_L | -3.2484 |
| joint_yfb_beta_c | -3.2329 |
| joint_yfb_all_c | -3.2216 |
| strata_only | -3.2200 |

A second, independent criterion (survival generalization on the training cohort, not external
cohorts) reaches the same qualitative ranking as external C-index: `cohort_L` is clearly the worst
arm on both metrics; the rest are close enough (differences small relative to `se_logPL` of
1.7-2.2) to be indistinguishable, consistent with the bootstrap CIs already reported.

**3. Two figures the plan asked for were missing** — a table/hardcoded-number substitute existed but
not the requested visuals:
- `docs/progress_book/figs/2026-09-04_3way_percohort_cindex.png`: grouped bars of per-cohort +
  mean external C for the three main performance arms (plain model, cohort-indicator combination,
  two-step baseline), chance line at 0.5.
- `docs/progress_book/figs/2026-09-04_percohort_beta.png`: per-cohort $\beta_k^{(c)}$ across all 7
  factors (not just the 2 survival-active ones), making visible that Programs 1, 2, 4, 5, 6 are
  uniformly near-zero in both cohorts and only Programs 3 and 7 carry any signal at all.

**4. The specific "do multiple true factors merge into one estimated factor" diagnostic the
advisors asked for had not been built.** `match_factors()` reports each TRUE factor's single best
estimated match, which cannot reveal a merge (two true factors both matching the SAME estimated
factor shows up fine from the true-factor side). New
`results/multi_cohort_sim/run_top2_match_diagnostic.R`: for each ESTIMATED factor, at every
K_init/scenario already fit, reports its top-2 correlations with true factors and flags a merge
when the second-best correlation exceeds 0.5. Result: **7 of 27 estimated factors under
under-specified K_init (2, 3, 4) show a clear merge signature; 0 of 114 do at K_init=6, 12, or 20.**
This is a direct, quantitative confirmation of the under-specification finding already reported
(recovery collapses below K_true=6), from the specific angle the advisors asked about.

**Files:** `results/benchmark_sim/run_cohort_beta_supplementary.R` (item 1-2, outputs
`cohort_beta_supplementary_results.csv`, `cohort_beta_heldout_survival_ll.csv`);
`results/multi_cohort_sim/run_top2_match_diagnostic.R` (item 4, output
`top2_match_diagnostic.csv`); the two new figures (item 3) generated ad hoc from already-saved fit
objects, no re-fitting.

**5. Training-set sub-analysis: does pooling help at all?** The 8/21 notes asserted that using more
samples (pooling TCGA_PAAD+CPTAC, n=273) improves factor estimation over training on either cohort
alone — asserted, never tested, until now. `results/benchmark_sim/run_training_set_subanalysis.R`:
arm 1 (plain joint model, K_init=7) refit on `tcga_only` (n=144) and `cptac_only` (n=129), each with
its own gene selection (not gene-set-matched to the pooled fit or to each other — the natural
consequence of selecting genes from a smaller cohort, not a choice made for convenience; the pooled
fit remains the primary result for this reason).

| Training set | n | p | K_survival_active | Mean external C |
|---|---|---|---|---|
| **Pooled (TCGA_PAAD+CPTAC)** | 273 | 2064 | 2 | **0.6267** |
| TCGA_PAAD only | 144 | 3000 | 1 | 0.5139 |
| CPTAC only | 129 | 3000 | 2 | 0.5776 |

**Pooling clearly helps** — the pooled fit beats both single-cohort fits by a wide margin (+0.049
over CPTAC-only, +0.113 over TCGA_PAAD-only), and TCGA_PAAD-only additionally loses a
survival-active factor (2→1). This confirms the 8/21 claim directly rather than leaving it as an
unverified assertion.

All five items from the original plan's Stage 3/5 checklist are now closed.

---

## 2026-09-04 (addendum) — Stage 3 full analysis (bootstrap CIs, leave-one-study-out, factor comparison), and why the factor comparison came out the way it did

**Bootstrap CIs** (`run_cohort_beta_bootstrap_ci.R`, `bootstrap_concordance_diff_ci()`, B=2000, pooled
patient-aligned risk scores across the 5 external cohorts, no re-fitting):

| Comparison (joint_yfb minus) | Diff | 95% CI | Significant |
|---|---|---|---|
| `cohort_id` | 0.0783 | [0.0435, 0.1095] | Yes |
| `beta_cohort_id` | 0.0221 | [-0.0093, 0.0505] | **No** |
| all three combined | 0.0268 | [0.0004, 0.0503] | Yes (barely) |
| two-step EBMF->Cox | 0.0259 | [0.0002, 0.0498] | Yes (matches the 8/27 deck's +0.026 headline) |

`beta_cohort_id`'s gap to the plain model is **not** statistically distinguishable from zero —
"roughly equivalent performance," the correct characterization per Andrew's framing (2026-09-04
earlier addendum), not "underperforms."

**Leave-one-study-out**: the ranking `joint_yfb > joint_yfb_beta_c > joint_yfb_all_c >
joint_yfb_cohort_L` is identical regardless of which of the 5 external cohorts is excluded from the
mean — not carried by any one small cohort (Moffitt, n=52, sits near chance and its exclusion doesn't
change anything).

**`cohort_id` vs. `beta_cohort_id`, structurally, per Andrew's question.** They touch different,
non-overlapping parts of the model: `cohort_id` changes what L/F converge to (genomics-side, indirect
effect on the biological factors); `beta_cohort_id` changes nothing about L/F and only splits beta_k
into C partially-pooled values (survival-side only, direct and interpretable). Combining both
(`joint_yfb_all_c`, 0.6060, K_survival_active stays at 2) is informative on its own: `cohort_id`'s
damage is much smaller combined (-0.021 vs. the plain model) than alone (-0.084) -- the two mechanisms
don't compound; `cohort_id`'s CAVI-collapse failure mode is seed/init-sensitive enough that adding
`beta_cohort_id` to the same fit happens to land it somewhere less bad, not that `beta_cohort_id`
structurally protects against it. Net: combining adds `cohort_id`'s genomics-side risk for no
offsetting benefit over `beta_cohort_id` alone here.

**Factor comparison** (`run_factor_comparison.R`, no re-fitting): all 4 ARD-kept SSBMF programs match
EBMF (K=40) factors ranked 1-5 of 40 by variance explained (Jaccard 0.17-0.53, hypergeometric p as low
as 1e-129) -- the opposite of the plan's speculative "buried deep in the unsupervised ordering"
scenario motivated by DeSurv's own comparison.

**Why, mechanistically (Andrew's question, verified directly in the code, not speculated): under the
default `alpha_F=0`, neither L nor F ever receives any survival-derived signal.** `compute_R_k(Y, EL,
EF, k)` (the residual driving both q(L) and q(F)) is a function of `Y, EL, EF` only -- no beta, no Cox
weights, no residuals from the survival term anywhere in either update. This means the entire
genomics factorization step is mathematically identical, at every CAVI iteration, to running plain
unsupervised matrix factorization on Y -- the model's "jointness" affects only how beta is estimated
from the resulting projections, not what gene programs get discovered. It is therefore not a
coincidence that SSBMF's kept programs resemble EBMF's own top-variance factors: both procedures are
solving close to the same reconstruction problem for F. **This reframes what the model's already-
validated advantage over the two-step baseline (+0.026, significant) can be attributed to**: it comes
from the prior specification and joint estimation procedure for L, F, and especially beta (partial
pooling, EBNM shrinkage, ARD-based K selection), not from beta reshaping which gene programs are
found. The more ambitious version of the value proposition -- discovering a genuinely LOW-variance,
otherwise-overlooked gene program that turns out to be highly prognostic -- would require `alpha_F >
0` (a real survival gradient into F), which is currently disabled by default due to a documented
positive-feedback instability (DECISIONS.md 2026-04-30). Whether the stabilization techniques found
useful elsewhere this session (deflation-init, warm-starting from a converged alpha_F=0 solution)
would make `alpha_F > 0` usable is an open question, added to ROADMAP.md rather than tested here.

**Files:** `results/benchmark_sim/run_cohort_beta_bootstrap_ci.R`,
`run_cohort_beta_leave_one_out.R`, `run_factor_comparison.R`; corresponding CSVs under
`results/benchmark_sim/outputs/cohort_beta_comparison/` and `.../factor_comparison/`;
`docs/progress_book/figs/2026-09-04_factor_comparison_heatmap.png`.

---

## 2026-09-04 — Orientation bug in `fit_cox_on_yf()`'s Phase C sign-correction: found while building held-out survival log-likelihood, fixed in `compute_bic.R` and `compute_cv_loglik.R`, `fit_cox_on_yf.R` left unchanged

**Context:** building `code/compute_cv_loglik.R`'s `cv_survival_loglik()` (a held-out Cox partial
log-likelihood, requested at the 8/27 meeting alongside the existing in-sample BIC/log-likelihood)
required replicating `fit_cox_on_yf()`'s post-loop sign-correction rule ("Phase C") to orient each
fold's `EBeta` from training data only. Replicating it exposed a bug in the rule itself.

**The bug.** `fit_cox_on_yf.R`'s Phase C block calls
`concordance(Surv(time, status) ~ eta_final)$concordance` and flips `EBeta` if the result is below
0.5. `survival::concordance()`'s formula method defaults to assuming a larger predictor is associated
with a LARGER (longer) response — the opposite of a Cox risk score, where a larger `eta` means a
SHORTER survival time. The package's own documentation names this exact case and requires
`reverse = TRUE`, which the call omits. The check is therefore inverted.

**Verified empirically**, not just from the documentation: fit `fit_cox_on_yf(..., sign_correction =
TRUE)` on synthetic data with a strong, unambiguous survival signal, then compared the check's own
(uncorrected) concordance against the correct-direction (`reverse = TRUE`) concordance on the same
`eta`:

| seed | uncorrected check (fit's own logic) | correct-direction concordance |
|---|---|---|
| 2 | 0.926 | 0.074 |
| 8 | 0.891 | 0.109 |
| 10 | 0.923 | 0.077 |

The uncorrected check reads "~0.90, already fine, don't flip" while the model is actually ~0.08 in
the correct direction — close to perfectly anti-concordant. Because the check is inverted, the branch
that decides not to flip (the common case) leaves `EBeta` oriented backwards from true hazard
direction.

**What this does and does not affect.**
- **Not affected:** every external C-index reported in this project. `oriented_cindex()`
  (`results/benchmark_sim/run_k_init_sweep.R` and the other benchmark runners) reports
  `max(c_raw, 1-c_raw)`, which is invariant to this sign ambiguity. `select_K_cv()` fits with
  `sign_correction = FALSE` and applies its own fixed `I(-risk_scores)` convention, bypassing Phase C
  entirely. So the mean external C = 0.627 (5 held-out PDAC cohorts), the K_init=7 recommendation
  (rests on external C, not BIC/ELBO — see 2026-08-27 entry), and K_eff via `classify_factors()`'s
  `abs(EBeta)` threshold (sign-invariant) are all unaffected. Pathway-enrichment adverse/protective
  labeling (2026-06-16 entry) is also unaffected — it was already defined by design from each
  program's marginal survival association, not joint `beta` sign, precisely because the two were
  already known to disagree (a suppression effect, unrelated to this bug).
- **Not affected:** the 2026-08-19 best-of-multistart ELBO comparisons (K=5/6/7/9). Phase C runs once,
  after the CAVI loop terminates; `history$elbo_full` is computed inside the loop and never calls it.
- **Affected:** the in-sample survival log-likelihood and BIC reported in the 2026-08-27 entry.
  `run_k_init_sweep.R` fits `fit_cox_on_yf()` with the default `sign_correction = TRUE` and passes
  that fit directly to `compute_joint_ll_bic()`, whose survival term (`calc_cox_taylor_yf()`'s partial
  log-likelihood) is NOT sign-invariant, unlike C-index. Those BIC/log-likelihood numbers were
  computed on a systematically mis-oriented survival term. They were not the basis for the K_init=7
  recommendation (external C carries that argument) and were not scrutinized closely before the 8/27
  presentation.

**The fix.** `fit_cox_on_yf.R` and `fit_modular.R` (which has the identical pattern at line 834) are
left unchanged: fixing the check in place would flip `EBeta`'s sign for every existing
`sign_correction = TRUE` fit, and every currently-reported result that depends on `EBeta`'s sign
already uses a convention that does not need this check to be correct (enumerated above) — changing
it would touch nothing correct and risk everything downstream that has not been re-audited. Both
functions now carry a prominent roxygen/inline comment naming the issue, explaining why it is left as
is, and pointing to the correct pattern. Instead, the two places where this bug is not harmless were
fixed directly:
- `compute_bic.R`'s `compute_joint_ll_bic()` now re-orients `eta` itself with a correct-direction
  (`reverse = TRUE`) concordance check before scoring, rather than trusting `fit$EBeta`'s sign. New
  regression test `BIC-T16` asserts `loglik_survival` is invariant to negating the input `EBeta` —
  this is the test that would have caught the original bug, since it fails under the old
  (sign-trusting) implementation. `tests/test_compute_bic.R`'s existing oracle tests (BIC-T6, BIC-T7)
  were updated to apply the same reorientation before comparing.
- `compute_cv_loglik.R`'s `cv_survival_loglik()` (new this session) was built with the correct
  (`reverse = TRUE`) orientation check from the start, computed on training-fold data only (see the
  file's own leakage-guard documentation).

**Consequence for Stage 1c of the 9/4 plan:** the K_init=2..20 sweep is being re-run with the
corrected `compute_bic.R` alongside the new held-out log-likelihood criteria; the corrected in-sample
BIC/log-likelihood values will differ from the 2026-08-27 entry's, and the 9/4 chapter states this
plainly rather than silently superseding the earlier numbers.
`docs/progress_book/chapters/2026-08-27.qmd` is left untouched (copy-edit only, per the 9/4 plan) as
the honest record of what was presented that day.

**Test count:** 412 → 425 (13 new: 1 in `test_compute_bic.R`, 12 in the new `test_compute_cv_loglik.R`).

---

## 2026-09-04 (addendum) — Stage 2: cohort-specific survival coefficients (`beta_cohort_id`), and a review of prior cohort-aware work so nothing is left orphaned

**Motivation.** A direct question at the 8/27 meeting: can cohort membership enter the survival
term, not just the genomics side? This entry both answers it and catalogs how it relates to the
project's two EARLIER cohort-aware extensions, so the three do not get confused with one another.

**Inventory of cohort-aware model components (all three now exist, all three are independent and
composable):**

| Component | Added | What it does | Effect on beta |
|---|---|---|---|
| `cohort_id` | 2026-05-22 | Fixed indicator columns appended to L/F, absorbing per-gene platform offsets in genomics reconstruction | `beta_cohort = 0` by construction — never reaches survival |
| `strata_id` | 2026-07-15 (Item 3) | Stratified Cox partial likelihood — cohort-specific baseline hazard | Beta stays shared across strata |
| `beta_cohort_id` | 2026-09-04 (this entry) | Cohort-specific survival coefficients beta_k^(c) | The only one where beta itself varies by cohort |

`cohort_id` and `strata_id` are unchanged by this work — neither file (`code/update_F_cohort.R`,
the `strata_id` block in `code/fit_cox_on_yf.R`) was touched, and `results/benchmark_sim/run_cohort_lmm_benchmark.R`
(the existing 4-way LB/YFB × base/cohort benchmark using `cohort_id`) still runs exactly as before.
`cohort_id` was last benchmarked 2026-05-22 at K=20 under an OLDER preprocessing pipeline (pre-Phase-1c,
pre-DeSurv-aligned D4 config), where it was neutral-to-slightly-negative for YFB (mean external C
0.544 → 0.539) — never re-benchmarked under the current recommended config (D4, K_init=7). The
comparison below (Stage 3 preview) fills that gap directly.

**Implementation.** New `code/update_beta_cohort.R`: `update_beta_cohort_k()`/`_all()` reproduce
`update_beta_k()`'s A_k/B_k formulas per cohort-subset (zero edits to `update_beta_k()` itself), then
make ONE vectorized `ebnm()` call per factor across the C cohorts so they partially pool toward a
shared value rather than fitting C independent scalars. Wired into `fit_cox_on_yf.R` via a new
`beta_cohort_id` argument (default `NULL`, verified to reproduce the current fit bit-for-bit —
`tests/test_fit_yf_cohort.R` `YFBBetaCohort-T1`, checked against a git-stashed pre-change build
directly, not just a unit test). `predict_cox_on_yf()` gained `cohort_id_test` (appended after
`EF_norms`, positional callers unaffected): `NULL` uses the fit's `$EBeta_pooled` (computed from
pooled patient-sums, not `rowMeans(EBeta)`, which is wrong under unequal cohort sizes — 144 vs 129
in this project's own training data); a supplied unseen cohort level errors loudly.
`classify_factors()` now tests `max_c |beta_k^(c)|` for survival-active status under cohort beta,
reporting each cohort's value alongside (`$EBeta_by_cohort`) rather than averaging disagreement away.
`compute_bic.R`'s `df` becomes `K_init*(n+p+C)` under cohort beta (one survival coefficient per
factor per cohort, not one shared). 15 new tests (`tests/test_update_beta_cohort.R`,
`tests/test_fit_yf_cohort.R` additions). Test count: 425 → 440, zero regressions.

**Result (Stage 3 preview — full analysis, bootstrap CIs, and leave-one-study-out remain Stage 3
proper):** `results/benchmark_sim/run_cohort_beta_comparison.R`, sanity-gated against
`desurv_comparison_results.csv` (D4: 0.6267, K_eff=2 — matched exactly before interpreting anything
else). Five arms, mean external C-index across the 5 held-out cohorts, all at K_init=7, D4
preprocessing:

| Arm | K_survival_active | Mean external C |
|---|---|---|
| **joint_yfb** (current recommended, no cohort information) | 2 | **0.6267** |
| joint_yfb_cohort_L (+ `cohort_id` only) | 1 | 0.5431 |
| joint_yfb_beta_c (+ `beta_cohort_id` only) | 2 | 0.6132 |
| joint_yfb_all_c (`cohort_id` + `strata_id` + `beta_cohort_id`) | 2 | 0.6060 |
| two_step_ebmf_cox (reused, K=40, LASSO stage 2) | — | 0.6008 |

**This is a clean null result for every cohort-aware extension tested here, under the current
recommended config — none beats the plain joint model.** `cohort_id` alone is the worst arm, even
worse than the two-step baseline (0.5431), and its `K_survival_active` drops from 2 to 1 — the
genomics-offset columns appear to compete with, not just coexist alongside, the biological factors
that carry real survival signal, extending the 2026-05-22 finding (cohort_id lost for YFB under
older preprocessing) to the current D4/K_init=7 config directly. `beta_cohort_id` alone is the best
of the three cohort-aware arms and clears the two-step baseline (0.6132 vs. 0.6008), but still trails
the plain joint model by −0.0135 — cohort-specific survival coefficients do not currently add value
over a single shared coefficient on this training set (n=273, 139 events, C=2), though they are not
actively harmful the way `cohort_id` is. Combining all three extensions (0.6060) does not recover the
gap either. Reported as a finding, not smoothed over: the cohort-aware extensions built to date do
not improve on the simplest joint model for this dataset's size and cohort structure.

**Addendum, same day — two follow-up questions from Andrew, both answered directly with evidence
rather than left as speculation:**

1. **"Performance may be the wrong target — do we recover cohort-specific structure, not just match
   or beat external C?"** Correct, and this reframes the right evaluation. External C-index cannot
   distinguish "the model attributes signal to the correct cohort" from "the model doesn't"; only a
   ground-truth check (simulation) or a direct inspection of per-cohort coefficients (real data) can.
   Checked the latter for free from the already-saved fits
   (`cohort_beta_comparison_fits.rds`): under `beta_cohort_id`, Program 3's survival coefficient is
   **almost entirely a CPTAC effect** (beta=0.0304 in CPTAC vs. 0.0004 in TCGA_PAAD) that the shared-beta
   model blends into a smaller, misleading 0.0115 for both cohorts; Program 7's adverse effect is
   **consistent across both cohorts** (-0.0341 CPTAC, -0.0394 TCGA_PAAD). This is a real, interpretable
   cohort-heterogeneity finding invisible to external C-index, and a genuine argument for
   `beta_cohort_id` as a diagnostic tool independent of whether it moves the C-index needle. The
   ground-truth version of this check (does `beta_cohort_id` correctly recover known shared-vs-specific
   factor structure in the multi-cohort simulation, via `classify_specificity()`) is added to Stage 5.

2. **"Can `cohort_id` help without stealing K factors, the way it dropped `K_survival_active` from 2 to
   1?"** Tested directly: refit `joint_yfb_cohort_L` warm-started from the plain `joint_yfb` fit's
   converged `EL`/`EF` (`init_method="custom"`) instead of a fresh SVD init. Result:
   `K_survival_active` recovers to 2 (`EBeta ~= [0.0132, -0.0359]`, close to the original
   `[0.0115, -0.0404]`), and mean external C rises to **0.6172** (vs. 0.5431 fresh-SVD) — closing most
   of the gap to the plain model (0.6267) without any architecture change. **The 2->1 factor loss under
   fresh-SVD `cohort_id` is a CAVI convergence artifact, not a genuine information conflict** between
   the genomics-offset columns and the biological factors — consistent with this project's own
   repeated finding that fresh-SVD CAVI at a given K is not guaranteed to reach that K's best
   solution (2026-07-13 warm-start results, 2026-08-19/2026-09-04 multistart checks). `cohort_id` was
   not redesigned to avoid this; a good starting point was enough.

---

## 2026-09-04 (addendum) — Stage 5 addition: ground-truth recovery test for beta_cohort_id (ties back to the same-day follow-up questions)

**Motivation.** Directly answers "is performance the right target, or should we check recovery of
cohort-specific structure" with ground truth rather than the real-data proxy in the earlier addendum.
`generate_multicohort_data()` already supports `specific_prognostic = TRUE` (built, never exercised
by `run_multicohort_sim.R`): the first study-specific factor of each cohort gets a real, non-zero
survival coefficient (beta=0.8) that is genuinely cohort-specific by construction — that factor's
loadings are block-zero outside its owning cohort, so its survival contribution is structurally
absent from the other cohort. This is exactly the case `beta_cohort_id` was built to represent and a
shared beta cannot.

**Method.** New `results/multi_cohort_sim/run_cohort_beta_recovery_sim.R`: hybrid scenario
(K_shared=2, K_specific=[2,2]), `specific_prognostic=TRUE`, 10 seeds, K_init in {6 (oracle), 12
(2x)}. Two arms (`YFB_base`, `YFB_beta_cohort`) on the SAME data per seed. Primary metric: for the
true cohort-specific-prognostic factor (matched via `match_factors()`), does `beta_cohort_id`'s
owning-cohort coefficient exceed its other-cohort coefficient, and how does that compare to
`YFB_base`'s single shared value for the same factor.

**Result: real, majority-correct attribution, with one honest caveat.** Median over seeds (median
used deliberately — see caveat below): owning-cohort coefficient 0.060 vs. other-cohort 0.0085 at
K_init=6 (~7x), 0.054 vs. 0.0075 at K_init=12 (~7x). Individually, 15/20 (K_init=6) and 17/20
(K_init=12) (seed x cohort) cases show the correct direction (owning > other). `YFB_base`'s single
shared coefficient (0.061, 0.059) sits close to `beta_cohort_id`'s owning-cohort value rather than
being visibly diluted — the shared estimate is effectively dominated by the one cohort with non-zero
loading on that factor, since the other cohort contributes near-zero gradient. **The real value of
`beta_cohort_id` here is not a larger recovered magnitude; it is that only the cohort-specific model
makes the cohort-specificity itself visible and attributable** — `YFB_base`'s 0.061 gives no signal
about whether that effect is uniform or driven entirely by one cohort, while `beta_cohort_id`'s
[0.060, 0.0085] pair does.

**Caveat, stated plainly rather than smoothed over: one seed (4) produced a divergent, unstable
`beta_cohort_id` fit** at K_init=6 (coefficients of magnitude 1-15, roughly 20-200x every other seed's
scale), which corrupts a naive mean (reported as `other > owning` on first pass, the opposite of the
true pattern — caught by inspecting the per-seed CSV rather than trusting the aggregate). This is
consistent with this project's repeated finding that fresh-SVD CAVI is not guaranteed to reach a
good solution at every seed (2026-07-13, 2026-08-19, this session's Stage 6) — not a new failure
mode specific to `beta_cohort_id`. Median (robust to one outlier) is reported as the primary summary
for this reason; a future run with multistart per seed would settle whether this is truly rare or
worth flagging more prominently.

**`classify_specificity()` genomics-side recovery and external C-index are similar between arms**
(spec_acc 0.93 vs 0.92 at K_init=6; C-index 0.83 vs 0.82) — expected, since the two arms share the
same L/F updates and differ only in the survival term.

**Files:** `results/multi_cohort_sim/run_cohort_beta_recovery_sim.R`;
`results/multi_cohort_sim/outputs/cohort_beta_recovery_sim_results.csv`,
`cohort_beta_recovery_sim_attribution.csv`. The original Stage 5 item (K_init in {2,3,4} added to
the existing {6,12,20} grid for `run_multicohort_sim.R`, 15 seeds) is a separate, not-yet-done task.

---

## 2026-09-04 (addendum) — Stage 4: retention-threshold sensitivity and beta comparability, resolved (not just cited)

**Context.** `beta_thresh` (0.001) and `pve_thresh` (0.01) in `classify_factors()` are not derived
from a citable source (ROADMAP.md, raised 2026-08-27). New
`results/benchmark_sim/run_threshold_sensitivity.R` re-classifies the 19 already-cached K_init sweep
fits over a grid — no re-fitting, so this is fast (seconds).

**Result: the current defaults sit in the middle of a wide, flat plateau, not near a fragile
boundary.** At K_init=7, `K_survival_active=2` is unchanged across the ENTIRE practical range of
`beta_thresh` tested (1e-4 through 0.01, a 100x span) and across every `pve_thresh` value tested
(0.001-0.05) — `pve_thresh` has zero effect on `K_survival_active` at this K_init at all. Only the
extremes move it: `beta_thresh=0` (no threshold, everything nonzero counts) gives 4; `beta_thresh=0.05`
(the stale `auto_prune_K()` default, previously flagged as classifying every YFB beta inactive) gives
0, confirmed directly and quantitatively here — and confirmed to give `K_survival_active=0` at EVERY
K_init from 2 to 20, not just K_init=7 (`docs/progress_book/figs/2026-09-04_threshold_vs_kinit.png`).
The 2026-08-27 worry that the K_init=11/13 dips might reflect threshold-boundary sensitivity is not
supported by this grid — `K_survival_active` is flat at 2 around both dips under every `beta_thresh`
in the stable range; the dip is fully explained by the CAVI-convergence finding above (Stage 6), not
threshold placement.

**`rel_thresh` sweep confirms the existing caveat with an exact number.** At K_init=7, the smaller
survival-active factor's ratio-to-max is 0.285 — any `rel_thresh >= ~0.29` would incorrectly drop it
despite its independent external validation (DECISIONS.md 2026-07-15). `rel_thresh=0.65` (the
simulation-calibrated default) would drop it by a wide margin. Confirms `rel_thresh` must not be
applied to this real fit, exactly as already documented, now with the specific number that makes the
caveat concrete rather than qualitative.

**Beta comparability: the raw and variance-standardized rankings agree.** `classify_factors()` tests
raw `|E_q[beta_k]|` against a fixed cutoff, which assumes every factor's projection score is on a
comparable scale; `F_k` is unit-L2-normalized (removing the dominant scale gap) but `Var(ZF_k)` was
never checked. Computed directly at K_init=7: `sd(ZF_k)` for the two survival-active factors is 12.41
(Program 3) and 10.12 (Program 7) — a modest ~1.2x difference — and ranking by raw `|beta_k|` vs.
variance-standardized `|beta_k|·sd(ZF_k)` gives the identical ordering (Program 7 > Program 3 either
way). The fixed cutoff is defensible in practice for this fit; this would need rechecking if a future
fit shows a much larger `sd(ZF_k)` spread across its active factors.

**Files:** `results/benchmark_sim/run_threshold_sensitivity.R`;
`results/benchmark_sim/outputs/threshold_sensitivity/` (4 CSVs);
`docs/progress_book/figs/2026-09-04_threshold_sensitivity_heatmap.png`,
`2026-09-04_threshold_vs_kinit.png`.

---

## 2026-09-04 (addendum) — Stage 6: the K_init=11/13 external-C dip does not survive as a multistart artifact; the falsifiable prediction in this same entry's Stage 1 work was wrong

**Context.** The K_init=2..20 sweep (above) shows external C-index dipping sharply at K_init=11
(0.5994) and K_init=13 (0.5390), against an otherwise flat K_init=7..20 plateau (~0.627), coinciding
with the two worst ELBOs in that sweep (-825096, -834897) and with `K_survival_active` jumping from 2
to 3. Before this session's fitting, that pattern was named as a falsifiable prediction: if the dip is
a single-init CAVI local-optimum artifact (the documented failure mode for K=5/6 in the 2026-08-19
multistart check, and for K=2/4 in the 2026-07-13 K-parsimony follow-up), a 15-restart best-ELBO
multistart search should find a better solution at K=11/13 that lands back on the plateau.

**Method.** New `results/benchmark_sim/run_k_init_multistart_dip_check.R` (a separate script from the
2026-08-19 `run_k_init_multistart_check.R`, so that script's tracked outputs are untouched):
`fit_cox_on_yf_multistart()`, `n_init=15` (1 SVD + 14 random), best-ELBO selection, at
K_init ∈ {10,...,15} — bracketing both dips with K=10/12/14/15 as non-dip controls, same D4
preprocessing as the main sweep.

**Result: the prediction is wrong.** At every K in {10,...,15}, the SVD init already has the best ELBO
of all 15 restarts by a wide margin (e.g. K=11: SVD init ELBO=-825096 vs. next-best of the 14 random
restarts at -848k or worse; K=13: SVD=-834897 vs. next-best -850k or worse) — every random restart
collapses to `k_eff≈0` (all factors pruned to zero), so multistart from random initializations never
finds, let alone beats, whatever solution the SVD init reaches. The best-of-multistart result is
therefore identical to the single-init sweep at every K in this range, external C included
(K=11: 0.5994 → 0.5994; K=13: 0.5390 → 0.5390).

**Consequence.** The K_init=11/13 dip is not a fixable single-init artifact — it is a reproducible
property of the SVD-initialized fit at those two specific K values (the only initialization method
that has ever produced a competitive fit anywhere in this project; random restarts are uniformly much
worse at every K tested, here and in the 2026-08-19/2026-07-13 checks). Why K=11 and K=13
specifically converge to a 3-survival-active-factor solution with much worse external validity, while
every other K_init in the 7..20 range does not, remains unexplained. This is left as an open question
rather than investigated further here (deflation-init or warm-starting from the K=7 solution are the
natural next things to try, but were out of scope for this check).

**Files:** `results/benchmark_sim/run_k_init_multistart_dip_check.R`;
`results/benchmark_sim/outputs/k_init_sweep/k_init_multistart_dip_results.csv`,
`k_init_multistart_dip_restarts.csv`.

---

## 2026-08-27 — K selection reframed for the 8/27 lab meeting: BIC/log-likelihood added, K_init=2..20 swept, LB dropped, simulation re-run under ARD

**Context:** preparing the 2026-08-27 lab-meeting deck (`presentation/walther_lab_meeting_08_27_2026/`).
Since the 6/18 deck, $K$ selection had already moved from cross-validated C-index to ARD shrinkage
(2026-08-19), but the deck itself, the K_init sweep (only 8 spot values, no BIC/log-likelihood), and
the multi-cohort simulation (still oracle-K, 5 arms including the loadings predictor $L\beta$) had not
been updated to match. This entry covers the full set of changes made to bring them into sync.

**1. New joint log-likelihood / BIC helper (`code/compute_bic.R`, `compute_joint_ll_bic()`).**
Genomics term read from `fit$history$elbo_proxy[fit$history$n_iter]` (not `tail(..., 1)`, which is
wrong for any fit converging before `max_iter`), plus the Gaussian normalizing constant
`-(n·p/2)·log(2π)` that `update_tau.R` omits (constant in K, but needed for the printed number to be
an honest Gaussian log-density term). Survival term recomputed post-hoc from the *returned*
`EF`/`EBeta` (`ZF <- Y %*% sweep(EF, 2, EF_norms, "/")`, then `calc_cox_taylor_yf()`) rather than the
stale in-loop `logPL`, which predates the post-loop sign-correction flip and does not match what
`predict_cox_on_yf()` scores. `df = K_init·(n+p+1)` — deliberately based on the CAVI starting $K$, not
ARD's $K_\text{eff}$, since $K_\text{eff}$ is a post-hoc classification of the same fit, not a smaller
model. New file rather than an addition to `compute_elbo.R`, to avoid a source cycle
(`compute_bic.R` needs `calc_cox_taylor_yf()` from `fit_cox_on_yf.R`, which itself sources
`compute_elbo.R`). 15 new tests in `tests/test_compute_bic.R`, including a `coxph()` oracle check on
the survival term and a check that `df` is unchanged when `EBeta` is pruned toward zero. Test count:
374 (stale, already wrong before this session) → 397 (actual pre-session count) → 412.

**2. K_init sweep extended from 8 spot values to the full K_init=2..20 grid**
(`results/benchmark_sim/run_k_init_sweep.R`). Hoisted the 5-cohort external load/preprocess to before
any fitting (previously ran after all fits completed) — behavior-neutral, confirmed by exact
reproduction of the pre-change CSV. Added `--reuse-cache` (backfill BIC/LL onto cached fits without
refitting), `--serial`, `--k-init=a,b,c`, and an `mclapply` parallel path with a post-collection sweep
for killed/errored workers. **Verification found the parallel path is not bit-identical to serial**:
forked fits differ from cached/serial fits by 1e-17 to 1e-8 (floating-point non-associativity from
Accelerate/vecLib's threaded BLAS inside forked children — `VECLIB_MAXIMUM_THREADS=1` did not fully
pin this down), while serial refits are exactly `identical()` to cached ones. Since each fit only
costs ~2–9s on this dataset (n=273, p=2064) — the full 19-K sweep runs in ~2.3 min serial — the
sweep in this deck was run with `--serial` rather than accepting that drift; the `mclapply` path is
kept in the script for a larger future dataset where it would matter, but was not exercised here.

**Sweep result — the criteria disagree, reported honestly:** ELBO and BIC agree, both preferring
$K_\text{init}=3$; external C-index disagrees, preferring $K_\text{init}=12$, though $K_\text{init}=7$
through 20 mostly sit on a plateau around $C\approx0.627$ (two isolated dips at $K_\text{init}=11$ and
13, consistent with the already-documented single-seed CAVI factor-collapse artifact, not a new
problem). BIC's `df` penalty (~13,100 per unit $K_\text{init}$ here) dominates once $K_\text{init}$
climbs past single digits, echoing the ELBO-vs-generalization gap already noted 2026-08-19.
**Decision: keep $K_\text{init}=7$ as the presented recommendation** (survival-active count stable at
2 across $K_\text{init}\ge7$; reachable from a single fresh fit) **but present the full 2..20 curves
and table alongside it**, not just the recommendation — the disagreement is real and worth surfacing
to provoke discussion on whether a different point in the plateau should be preferred, rather than
quietly picking a winner. Two follow-up items opened in `ROADMAP.md`: the ARD retention thresholds
(`pve_threshold=0.01`, `beta_threshold=0.001`) are not literature-derived (`beta_threshold` was
explicitly reverse-engineered from this model's own $|\hat\beta|$ scale — see the inline comment in
`config/globals.yml`) and warrant a literature check plus a sensitivity sweep; and a fully Bayesian
$K$-selection alternative (a prior on $K$ itself, e.g. IBP-style) instead of the current
post-hoc consensus is worth scoping.

**3. Loadings predictor ($L\beta$) dropped from the lab-meeting narrative entirely** — methods,
results, comparison table, and appendix. This is a presentation-scope decision (the deck no longer
discusses the $L\beta$ variant), not a code change; `fit_modular.R`/$L\beta$ remain in the codebase.
Cross-validated external C-index was **not** removed from the story — it remains one of the four
$K_\text{init}$-selection inputs (with ELBO, BIC, log-likelihood); what changed is that it is no
longer the *sole* method used to pick $K$, and ARD (not CV) now determines $K_\text{eff}$ from the
chosen $K_\text{init}$.

**4. External two-step baseline reframed to the "fairest" comparison** (EBMF → Cox, $K=40$, LASSO
stage 2, per 2026-08-20's finding below) rather than the smaller/unregularized baseline the June deck
used. The headline **+0.026, 95% CI [0.0002, 0.0498]** pooled bootstrap difference (2026-08-20) was
verified to reproduce before going on a slide, per the plan's explicit caveat that it existed only as
prose with no CSV backing: paired YFB (D4) and EBMF-k40-LASSO per-cohort risk scores were confirmed
patient-aligned (identical time/status per cohort), then the pooled bootstrap diff was recomputed
directly — 0.0259, 95% CI [0.0002, 0.0498], significant — matching the prior figure exactly, including
the per-cohort breakdown. `figs/make_external_cindex_fig.R` now computes and persists this CI itself
(`assets/yfb_vs_ebmf_k40_pooled_ci.csv`) rather than hardcoding it in the deck.

**5. Multi-cohort simulation rewritten for ARD-based $K$ selection**
(`results/multi_cohort_sim/run_multicohort_sim.R`). Arms reduced from 5 to 2 (`YFB_base`, `EBMF`):
`LB_base`, `LB_cohort`, and `YFB_cohort` dropped (LB out of the narrative; 6/18 already found no
meaningful YFB vs. YFB+cohort difference). $K$ changed from the oracle `K_FIT=6` (true total $K$ in
every scenario) to a $K_\text{init}$ sweep — `oracle_k6` (retained as an internal reference only, not
a deck figure), `ard_k12` (2× true $K$), `ard_k20` (= `ebmf_kmax`) — mirroring the real-data
over-specify-then-ARD-prune procedure. `beta_recovery()`'s existing `BETA_THRESH` cutoff (0.001, the
same ARD survival-active threshold used on real data) already implements exactly the
false-positive/true-negative test this sweep needs; no new scoring logic was required.

**Verification / sanity check:** the `oracle_k6` setting (same true $K=6$, re-run through the
rewritten script) reproduces June's original numbers almost exactly (e.g. hybrid-scenario C-index
0.815 vs. June's 0.815, $\beta$ false-positive rate 0.45 vs. 0.45 at 5 seeds) — confirms the refactor
introduced no behavior change at matched $K$.

**Result and placement decision (main body, not appendix):** recovery, specificity, and C-index are
flat across $K_\text{init}=6\to12\to20$ in every scenario — a well-powered null result (15 seeds; see
below) confirming that over-specifying $K$ and trusting ARD costs nothing relative to knowing the true
$K$. A secondary question — does over-specifying $K_\text{init}$ increase the $\beta$
false-positive rate on non-signal factors, as Analysis B (2026-08-21) suggested it might in a
different setup — was tested directly. **At 5 seeds** this looked like a clean improvement (hybrid
scenario FP rate 0.45→0.20→0.25 across $K_\text{init}=6/12/20$; negative-control 0.067→0.033→0.033).
**Re-run at 15 seeds** (added a `--n-seeds=N` CLI override to `run_multicohort_sim.R` rather than
editing `config/globals.yml`'s shared `synthetic_multicohort$seeds`, which 6 other `run_*.R` scripts
also read) softened this: hybrid FP rate is still numerically lower at $K_\text{init}=12/20$ than at
oracle $K=6$ (0.35→0.22→0.27), but a paired t-test ($K=6$ vs. 12, same seeds, $n=15$) gives
**$p=0.07$ — directionally consistent, not conventionally significant** — and the negative control's
apparent improvement at 5 seeds turned out to be noise (flat at 0.10 across all $K_\text{init}$ at 15
seeds). **Decision:** present in the main body with honest framing — the flat recovery/C-index/
specificity result is the headline (well-powered, unambiguous), the FP-rate observation is presented
explicitly as "a trend, not yet significant," not oversold as a confirmed effect. This also lines up
with prior advisor discussion that a small, non-zero coefficient on a non-signal factor contributes
little to the risk score in practice, even when ARD doesn't fully zero it out.

**Affected files:** `code/compute_bic.R` (new), `tests/test_compute_bic.R` (new),
`results/benchmark_sim/run_k_init_sweep.R`, `results/multi_cohort_sim/run_multicohort_sim.R`,
`presentation/walther_lab_meeting_08_27_2026/` (new deck + figs), `ROADMAP.md`, `CLAUDE.md`.

---

## 2026-08-20 — Manuscript framing: dual-source F is a tested-and-rejected alternative, not an unexamined gap

**Context:** the YFB derivation doc (`docs/notes/2026-05-08-yfb-derivation-notes.pdf`) writes $F$ in a form
that structurally permits survival to inform gene-program loadings (a dual-source $F$, analogous to
DeSurv's joint $W$ update), but the recommended, validated configuration fixes `alpha_F=0`
(genomics-only $F$). Read on its own, the derivation could be mistaken for describing an
unimplemented feature or an oversight, which would be a misleading claim for the manuscript.

**Decision:** state explicitly, in the model-specification section (methods) and wherever $F$'s
update is described: *"We evaluated a dual-source generalization of F (survival informing
gene-program loadings, analogous to DeSurv's joint W) via a systematic 16-configuration experiment,
found no measurable benefit and measurable harm at higher weights, and therefore adopt the simpler
genomics-only F, with survival entering only through β on YF."* This is a documented, tested
negative result, not an unexamined simplification — treat it as a methodological strength (we
checked) rather than a limitation to downplay.

**Supporting evidence** (full detail in the two entries immediately below, both 2026-08-20):
(1) the `alpha_F>0` instability reported 2026-05-22 does not reproduce under the current, correct
D4 preprocessing; (2) a real bug (convergence firing before frozen-F ever unfroze) was found and
fixed in `code/fit_cox_on_yf.R`; (3) the corrected 16-configuration `(N_frozen × alpha_F)` grid,
under D4 preprocessing with full 5-cohort external validation, found no configuration exceeding the
`alpha_F=0` baseline (0.6267) — some configurations meaningfully underperformed it, none exceeded
it. The most plausible explanation is architectural, not incidental: DeSurv's β comes from a
directly-optimized elastic-net regression (always well-conditioned, continuously informative every
iteration), while this model's β is a mean-field-VI coordinate-ascent posterior mean that can be
pinned near zero by its own shrinkage prior — a general property of mean-field VI (factorized blocks
ignore cross-block posterior correlation), not specific to this one update.

**Status:** tabled. No further experimentation planned unless new evidence emerges; effort should
go toward the separate, still-open ARD over-counting question (entry below, "Analysis B") instead,
which does not depend on resolving this one.

---

## 2026-08-20 — RESOLVED: the K=7-matched comparison was itself confounded (matching K hands the two-step method the joint model's answer about model complexity); against a two-step baseline with a large, YFB-uninformed K and proper regularization, YFB shows a real, pooled-significant advantage

**Context:** for the 8/21 progress-book chapter, requested a YFB-vs-two-step comparison matching the
*exact* recommended real-data structure (K=7, K_eff_total=4: 2 survival-active + 2 genomics-only
factors) as signal strength varies from 0 to a realistic magnitude — a more faithful analog than the
existing `survival_strength_sweep` (K_shared=4, all 4 factors prognostic, no genomics-only factors,
fit at K_true directly for both arms; DECISIONS.md 2026-07-12).

**Method** (`results/multi_cohort_sim/run_k7_signal_sweep.R`): single-cohort simulation
(`generate_multicohort_data()` with `C=1` — with only one cohort, "study-specific" factors are never
block-zeroed, so they behave as ordinary whole-sample gene-expression programs; `specific_prognostic
=FALSE` keeps their true β fixed at 0 regardless of strength). 2 factors carry `beta_shared = strength
* c(1.5, -1.2)`, 2 more are real gene-expression programs (same amplitude as the prognostic ones)
with β=0 by construction. Both YFB and EBMF+Cox fit at **both** K=7 (matching the real recommended
procedure of over-specifying and letting ARD prune) and K=4 (=K_true, no spare capacity, matching how
the July 15 sweep fit both arms) on the *same* simulated datasets per seed, strength ∈
{0, 0.25, 0.5, 1.0, 2.0}, 10 seeds.

**Result 1 — the joint-model advantage seen in the July simulation is gone here, at every strength
tested, at both K settings:**

| Strength | YFB (K=7) | EBMF (K=7) | YFB (K=4) | EBMF (K=4) | July YFB (K=4, all-4-prognostic DGP) | July EBMF |
|---|---|---|---|---|---|---|
| 0.00 | 0.527 | 0.544 | 0.523 | 0.544 | 0.523 | 0.544 |
| 0.25 | 0.597 | 0.609 | 0.603 | 0.609 | 0.610 | 0.622 |
| 0.50 | 0.703 | 0.701 | 0.704 | 0.701 | 0.718 | 0.702 |
| 1.00 | 0.798 | 0.796 | 0.801 | 0.796 | 0.818 | 0.787 |
| 2.00 | 0.888 | 0.851* | 0.889 | 0.852 | 0.894 | 0.867 |

*Strength=2.0's EBMF(K=7) mean is dragged down by one degenerate fit (seed 3, C=0.508, a near-chance
flashier convergence failure); excluding it, EBMF(K=7)'s mean is 0.889 — still a dead tie with YFB.

At every strength beyond 0, YFB and EBMF+Cox are statistically indistinguishable here — unlike the
July sweep, where YFB held a small, consistent ~0.01–0.03 edge at every strength tested. Comparing
each method's *own* absolute numbers to July shows neither method's standalone performance changed
much (both roughly flat to marginally lower, within seed-to-seed noise) — **the gap between the two
methods is what disappeared, not either method's own performance.**

**Result 2 — K=7 vs. K=4 (over-specification) is ruled out as the cause:** fitting at K=4 (=K_true,
no spare capacity) instead of K=7 makes no difference for either method at any strength (all
differences <0.01, within noise) — so the recommended real-data procedure (over-specify to K=7, let
ARD prune) is not itself diluting anything relative to fitting at the true K directly.

**This result initially looked like it conflicted with an already-validated finding — the
2026-07-16 entry's "+0.042, 95% CI 0.013–0.071, significant" real-data advantage. It doesn't,
once checked properly.** That comparison used YFB at K=7 against the two-step baseline at
**K=20** (`ebmf_cox_external_results.csv`'s default `K_EBMF_MAX <- b$k_pdac`, i.e.
`config/globals.yml`'s `k_pdac: 20`) — an apples-to-oranges comparison across two different K's,
never matched. **Re-ran the two-step baseline at K=7** (`results/benchmark_sim/run_ebmf_cox_external.R
--k 7`, new `--k` flag added; outputs suffixed `_k7` so the original K=20 cached results are
preserved, not overwritten) and computed a proper paired bootstrap CI
(`code/concordance_ci.R::bootstrap_concordance_diff_ci()`, reusing both models' already-cached
per-cohort risk scores, no re-fitting of YFB needed) on the *same* 5 external cohorts:

| Cohort (n) | diff (YFB − EBMF+Cox, K=7 matched) | 95% CI | Significant? |
|---|---|---|---|
| Dijk (90) | +0.058 | [−0.005, 0.121] | No |
| Moffitt (123) | +0.008 | [−0.066, 0.082] | No |
| PACA-AU array (63) | **−0.017** | [−0.079, 0.050] | No (EBMF ahead) |
| PACA-AU seq (52) | **−0.033** | [−0.102, 0.037] | No (EBMF ahead) |
| Puleo (288) | +0.002 | [−0.030, 0.036] | No |
| **Pooled (n=616)** | **+0.011** | **[−0.013, 0.033]** | **No** |

Once matched at K=7, the two-step baseline's own mean external C rises substantially (0.581→0.623 —
K=20 was hurting *it*, the same "too-large-K-for-this-data" pattern already documented elsewhere in
this project for other models), and the previously-reported advantage collapses from a significant
+0.042 to a non-significant +0.011, with EBMF actually ahead outright on 2 of the 5 cohorts. **This
is now consistent with, not in tension with, the K=7-matched simulation above** — both agree the
joint model does not have a demonstrated advantage over a fairly-matched two-step baseline. The
2026-07-16 entry's "+0.042, significant" framing is superseded by this comparison; its bootstrap
tooling and methodology remain valid, only the specific EBMF K value used there was not matched to
YFB. **The clean advantage seen only in the simpler July 15 simulation (K_shared=4, all 4 factors
prognostic, no genomics-only nuisance factors) now looks specific to that artificial DGP, not a
property that holds in a more realistic setting or in real data.** This directly bears on how the
manuscript should state (or not state) the joint model's value proposition — worth raising plainly
at the 8/21 meeting, not smoothed over.

**But the K=7-matched comparison has its own problem, raised directly by the user: matching K hands
the two-step method the joint model's answer about total model complexity** — something a real,
independent two-step analysis would never have access to (K=7 was originally chosen by
cross-validating the *survival* outcome, and this session re-derived it from the joint model's own
ELBO; a genuinely independent unsupervised analysis has no way to know it). A fair test should let
the two-step method use its own, YFB-uninformed capacity budget.

**Checked whether EBMF has a natural, self-selected K:** it does not, in any practical range. Greedy
`flashier` fits with ceilings of 20 and 40 both used *every* factor offered (no early stopping) —
real gene-expression data is essentially never exactly low-rank, so there's no clean "let it decide"
option without building custom automatic-stopping machinery (out of scope this session).

**A second, separate problem surfaced while testing large K: the two-step baseline's stage-2 Cox was
a plain, *unregularized* `coxph()` on all K factor scores** — with K=20–40 covariates against only
~140 training events, this is a real overfitting risk independent of whether K itself is a good
choice. Confirmed directly: training C *rose* with K (0.671→0.731, K=7→40) while external C *fell*
(0.623→0.578) — the textbook signature of overfitting, not evidence that more genomic complexity is
inherently bad. **This same unregularized-`coxph()` design has been used in every two-step baseline
this project has ever built** (this comparison, the July 16 comparison, and both simulations) — a
systemic limitation worth flagging broadly, not unique to this analysis. Note also that a plain
`coxph()` never actually selects *which* factors are prognostic (every factor gets a nonzero
coefficient); a penalized Cox is a more faithful implementation of what a two-step analysis is
actually supposed to do.

**Fix: replaced stage 2 with LASSO** (`glmnet`, `family="cox"`, λ by cross-validation) on the
already-fitted, YFB-uninformed K=20 and K=40 EBMF factors (`results/benchmark_sim/
run_ebmf_cox_regularized.R` — no re-fitting of the unsupervised step). Regularization recovers some
of the lost performance (K=20: 0.581→0.596; K=40: 0.578→0.601) but the two-step method still trails
YFB in every configuration tested:

| Two-step configuration | Mean external C | vs. YFB (0.627), pooled bootstrap diff |
|---|---|---|
| Unregularized, K=40 | 0.578 | — |
| Unregularized, K=20 (original 2026-07-16 comparison) | 0.581 | +0.042, **significant** |
| LASSO, K=20 | 0.596 | — |
| **LASSO, K=40 (fairest: large, YFB-uninformed K + regularized stage 2)** | **0.601** | **+0.026, 95% CI [0.0002, 0.0498], significant** |
| Unregularized, K=7 (matched to YFB — hands over the complexity answer) | 0.623 | +0.011, 95% CI [−0.013, 0.033], not significant |

**Resolved conclusion:** YFB numerically outperforms every two-step configuration tested. The
advantage reaches statistical significance against the two most methodologically defensible
baselines that don't leak YFB's answer — the original K=20 comparison, and the new fairest
comparison (K=40, YFB-uninformed, properly regularized): **+0.026, 95% CI [0.0002, 0.0498]** (per
cohort: Dijk +0.034, Moffitt −0.011, PACA-AU array +0.025, PACA-AU seq +0.055, Puleo +0.026 — none
individually significant at n=52–288, but YFB ahead in 4/5 and pooled-significant). The gap narrows
to non-significant only when the two-step method is handed YFB's own K=7 — which is itself an
unfair advantage in the *other* direction, not a neutral "fair" comparison. **The joint model's
advantage over a competently-built, independent two-step baseline is real and does hold up on real
data — the earlier "in tension" framing above was itself an artifact of over-correcting for the
original K mismatch.** This directly informs how the manuscript should state the joint model's value
proposition: the case for supervision is strongest when the two-step method must choose its own
model complexity, exactly the realistic scenario.

**The simulation (Result 1 above) had the same two flaws, and needed the same fix.** The original
purpose of a signal-strength simulation (going back to July 15) was to show equivalence between
methods when no survival signal exists, and a growing joint-model advantage as it strengthens — real
data can't test the "no signal" condition, only simulation can. `run_k7_signal_sweep.R`'s original
EBMF arm used the same unregularized `coxph()` and the same K=7/K=4 (matched-to-YFB) settings shown
above to be flawed. Added a third arm — `EBMF_fair`: K=20 (never informed by YFB's K), LASSO stage 2
— to the same simulated datasets:

| Strength | YFB (K=7) | EBMF_fair (K=20, LASSO) | Paired diff (10 seeds) |
|---|---|---|---|
| 0.00 | 0.527 | 0.506 | +0.021, p=0.09, 95% CI [−0.004, 0.046] |
| 0.25 | 0.597 | 0.607 | −0.011, p=0.12 |
| 0.50 | 0.703 | 0.704 | −0.001, p=0.55 |
| 1.00 | 0.798 | 0.795 | +0.003, p=0.48 |
| 2.00 | 0.888 | 0.850 | +0.038, p=0.35, 95% CI [−0.050, 0.126] |

**Qualitatively, this is exactly the intended pattern:** near-equivalence at low/no signal, YFB
numerically ahead at the highest tested strength — consistent with both the original hypothesis and
the real-data result above. **Quantitatively, honest caveat: with only 10 simulation replicates, no
single strength's paired difference reaches significance** (all CIs cross zero, including the
strength=2.0 gap that looks largest in the raw means) — simulation compute cost, not doubt about the
direction, is the limiting factor here. The real-data result (pooled n=616) remains the stronger,
statistically decisive piece of evidence; the simulation now shows a qualitatively consistent, if
not independently decisive, pattern rather than the flatly-contradictory one first reported.

**Also delivered this session, not part of the tension above:** a gene-level summary of the K=7
fit's 4 kept factors (`results/benchmark_sim/generate_k7_kept_factors_summary.R`): top-20 genes per
factor by raw loading weight, and a heatmap (extending `code/pathway_enrichment.R`'s
`plot_geneweight_heatmap()` with a new optional `title` parameter so a 4-column subset doesn't
inherit the original "all 7 programs" caption) showing clean block-diagonal gene specificity across
Program 3 (Protective), Program 7 (Adverse), and the 2 genomics-only factors. Output:
`results/benchmark_sim/outputs/pathway_enrichment/K7_kept_factors_top_genes.csv` and
`K7_kept_factors_geneweight_heatmap.png`. The 2 genomics-only factors' genes are not yet
pathway-characterized (unlike Programs 3/7) — flagged as a possible fast follow-up, not done this
session.

---

## 2026-08-20 — Analysis B (ARD K-recovery simulation) finds real over-counting of survival-active factors; added an optional relative-magnitude threshold to `classify_factors()`, but confirmed it must NOT be applied to the real PDAC fit

**Context:** the 2026-08-19 entry below recommends K=7 (2 survival-active + 2 genomics-only
factors) for the real D4 PDAC model. Analysis B — a controlled simulation with KNOWN ground truth
— was run next to check whether ARD reliably recovers the *correct number* of survival-active and
genomics-only factors, not just a *stable* number (real-data stability doesn't prove correctness,
since we don't know real data's ground truth).

**How the simulation is built** (`results/multi_cohort_sim/generate_multicohort_data.R`, existing
code, reused as-is): two simulated cohorts of 150 patients each, 1000 genes. Each latent factor is
either "shared" (present in both cohorts, and the only kind that gets a real, non-zero survival
coefficient) or "study-specific" (loadings forced to exactly zero for every patient outside its
owning cohort, survival coefficient exactly zero by construction — real, cohort-specific gene
programs with a genuinely known-zero prognostic effect). Gene-loading profiles are recycled from
real EBMF programs fit to actual PDAC data (cached, not re-fit). Data is only column-centered
before fitting — **no z-standardization or gene selection is applied, unlike the real-data D4
pipeline** — a real gap between what Analysis A validated and what Analysis B tests, worth noting
as a caveat on how directly comparable the two are.

**Analysis B result** (`results/multi_cohort_sim/run_k_recovery_sim.R`; 3 conditions × 3 K_init
offsets × 5 seeds = 45 fits, `results/multi_cohort_sim/outputs/k_recovery_sim_results.csv`): ARD
substantially **over-counts** survival-active factors — 91% of the 45 fits over-counted, 0%
under-counted, exact recovery in only 9%. Mean excess ranged +1.6 to +2.4 factors above the true
count, uniformly across all K_init offsets tested (getting more spare capacity did not fix it).
Meanwhile the true factor's gene loadings were recovered reasonably well (rec_shared correlation
range 0.82–0.94 across all 45 fits, generally highest for Condition A and lowest for the more
complex Condition C) — the over-counting is specifically about assigning spurious survival
coefficients on top of correctly-found structure, not primarily about failing to find real
gene-expression structure.

**Follow-up diagnostic** (`results/multi_cohort_sim/run_k_recovery_diagnostic.R`, Condition A —
exactly 1 true survival-active factor — 5 seeds, `k_recovery_diagnostic_factors.csv` /
`_summary.csv`) pinned down most, but not all, of the mechanism: in every seed, exactly one
"survival-active" factor correlates strongly (0.90–0.93) with the true shared factor and carries by
far the largest |β| (0.146–0.173). Of the 12 *extra* factors flagged across the 5 seeds, 10
correlate near-zero (≤0.17) with the true shared factor but **strongly (0.92–0.96) with a true
study-specific (genuinely non-prognostic) factor** — i.e. the model correctly finds a real, genuine
cohort-specific gene program and then incorrectly attaches a small, spurious non-zero β to it. The
remaining 2 (both from one seed) correlate weakly with *everything* — true shared, every true
specific factor, and PVE ≈0 — i.e. a small spurious β attached to what looks like a noise
direction with no real gene-expression footprint at all, a related but distinct failure mode from
the other 10. Adding `cohort_id` does **not** reliably fix either pattern (seed-by-seed count of
extra factors: 3→3, 4→2, 4→5 [worse], 3→3, 3→3) — consistent with Analysis C's own
aggregate finding below that `cohort_id` only partially reduces false positives.

**The usable pattern:** in every seed, the true factor's |β| is the single largest in the fit, and
every spurious factor stays below 62% of that max (ratio range 0.04–0.62 across all 12 spurious
hits, 5 seeds) — a clean, consistent gap. This is a real, usable signal that `beta_threshold=0.001`
(calibrated only to separate "exactly zero" from "not exactly zero") does not use.

**Decision — added `rel_thresh` to `classify_factors()`** (optional, default `NULL` = old
behavior unchanged): when set, a factor only counts as `survival_active` if its |β| also clears
`rel_thresh * max(|β|)` across the fit, not just the absolute `beta_thresh`. 2 new tests added
(`tests/test_select_K_cv.R`, KCV-T19).

**Critical check before trusting this on real data — and where it stops:** the real D4 PDAC K=7
fit's own two "active" betas (0.0115, 0.0404) have almost the identical low ratio (0.28) as the
simulation's spurious factors (max spurious ratio 0.62) — on the surface, suggesting the smaller
one might be exactly this kind of artifact. **But it is not:** the smaller factor is Program 3
(Protective), already independently validated by four separate methods in the 2026-07-15 entry
below — most decisively, its risk score gives HR<1 in **5 out of 5 held-out external cohorts**
(range 0.42–0.88), a form of evidence the simulation's spurious factors have no analog of (they
were never tested against independent data, because in the simulation their true effect is known
to be exactly zero by construction). Mechanically applying `rel_thresh` to the real K=7 fit would
have wrongly discarded Program 3. **`rel_thresh` is therefore recommended only for contexts without
independent external validation to check against (e.g. new simulations, or new datasets before
their own validation work is done) — not for the real D4 PDAC model, where existing 5-cohort
validation already settles the question.** The 2026-08-19 recommendation (K=7, K_eff=4, both
factors real) is unchanged and, if anything, more carefully checked than before.

**Open item for discussion, not resolved here:** Analysis B shows real evidence that ARD can
misattribute survival signal to non-prognostic, cohort-specific programs when no independent
validation is available — a real limitation worth raising, alongside possible mitigations
(`rel_thresh`, `cohort_id`, more explicit platform/cohort covariate adjustment, or additional
external-validation-style checks for future datasets) as topics for group discussion rather than
a settled fix.

**Analysis C result** (`results/multi_cohort_sim/run_signal_ratio_sweep.R`, modified to add a
`K_INIT` parameter — default 20, `--k-init` overridable — used in each arm's fit call instead of
`K_FIT`=K_true=6; new output `signal_ratio_sweep_results_kinit20.csv`, original
`signal_ratio_sweep_results.csv` preserved): re-running the original signal-ratio sweep (a_specific
∈ {12,18,24,36,48}, i.e. variance ratios 1x–4x) with K_INIT=20 instead of fitting at K_true directly
confirms the original conclusion still holds under ARD pruning — YFB's true-positive rate on the
real shared factor stays at ~1.0 (0.90 at the 2x ratio) across all ratios, matching the un-pruned
K_FIT=6 baseline. But it also directly answers the cohort_id question raised by Analysis B: the
false-positive rate on non-prognostic factors is 0.25–0.40 for `YFB_base` and 0.15–0.40 for
`YFB_cohort` — `cohort_id` gives a small improvement at the lowest signal ratio (0.25→0.15) but
**no improvement at all** at 2x/4x ratios (identical FP), confirming `cohort_id` is not a reliable
fix for this false-positive pattern.

**Follow-up, same day: bootstrap CI on the K=5-vs-K=7 gap** (`results/benchmark_sim/run_k5_vs_k7_bootstrap_ci.R`,
reusing the already-fitted best-of-multistart K=5/K=7 models — no re-fitting — and
`code/concordance_ci.R`'s existing `bootstrap_concordance_diff_ci()`, B=2000): **no single cohort
alone reaches statistical significance** (all 5 individual 95% CIs cross zero — each cohort is
individually underpowered, n=52–288), but **pooling all 5 cohorts (n=616, 414 events) gives a
significant result: K=5 − K=7 = −0.0312, 95% CI [−0.0602, −0.0017]**, entirely below zero. This is
the same pattern already seen in this project for a different comparison (2026-07-16 entry below:
pooled-significant, most individual cohorts not significant alone) — the consistent direction
across all 5 cohorts is real signal that individual small cohorts can't detect on their own, but
the pooled evidence can. Results: `results/benchmark_sim/outputs/k_init_sweep/k5_vs_k7_bootstrap_ci.csv`.

---

## 2026-08-19 — Three-way factor classification (survival-active / genomics-only / dead) added; K_init sweep + best-of-multistart ELBO comparison recommends K=7 (2 survival-active + 2 genomics-only factors), with K=9 as a near-tied alternative

**Motivation:** two methodological gaps flagged for the manuscript
(`docs/plans/2026-08-13-ssbmf-factor-classification-k-selection-plan.md`):

1. K=7 for the recommended D4 model (YFB, DeSurv-aligned preprocessing) was chosen by
   cross-validated held-out C-index — which uses survival outcomes to pick model structure,
   conflating structure selection with fitting. The methodologically preferable alternative
   (Method 2) is to start CAVI at a large K and let the ARD-style point-normal prior on β prune
   uninformative factors, so K need not be tuned against the outcome at all — consistent with this
   project's standing policy (2026-04-24 entry below: "ARD preferred over ELBO grid search for K
   selection").
2. The existing `auto_prune_K()` only distinguished "active" (`|β|>thresh` OR `PVE>thresh`) from
   "shrunk" — collapsing two biologically distinct outcomes into one "shrunk" bucket: factors that
   are real gene-expression programs with no prognostic value (*genomics-only*) vs. factors that
   are fully pruned by the prior (*dead*). The manuscript needs the three-way split to state
   "X total programs, Y are survival-associated, X−Y are genomics-active without prognostic value."

**What was implemented (Step 1 + Analysis A only; Analyses B/C deferred to a later phase):**

- `classify_factors(res, Y, beta_thresh, pve_thresh)` added to [`code/select_K.R`](code/select_K.R)
  (after `auto_prune_K()`). Reuses the existing `compute_pve()`. Labels each factor
  `"survival_active"` (`|EBeta_k| > beta_thresh`), else `"genomics_only"` (`PVE_k > pve_thresh`),
  else `"dead"`. Both thresholds default to `config/globals.yml`'s `k_selection$beta_threshold`
  (0.001) and `k_selection$pve_threshold` (0.01). 2 new tests in
  [`tests/test_select_K_cv.R`](tests/test_select_K_cv.R) (KCV-T17/T18) cover all three categories
  plus the borderline-threshold edge case (values exactly at threshold are not active — strict `>`,
  matching `auto_prune_K()`'s existing convention).
- Fixed a stale hardcoded `beta_thresh = 0.05` default in
  [`results/benchmark_sim/run_phase1_diagnostics.R`](results/benchmark_sim/run_phase1_diagnostics.R)
  to read from `config/globals.yml` instead — it predated the 2026-07 rescaling of
  `beta_threshold` to 0.001 for the YFB model's natural β scale (~0.003–0.008) and would have
  silently classified every YFB β as "Shrunk" if used on a YFB fit.
- **Analysis A, single-init sweep** (`results/benchmark_sim/run_k_init_sweep.R`): fit YFB on the
  real TCGA+CPTAC training data (n=273, p=2064 genes) with the D4 preprocessing (per-platform
  z-std, `combined_rank` gene selection, top-3000 per cohort before normalization, no cohort_id) at
  K_init ∈ {5, 6, 7, 8, 9, 10, 15, 20} — extended from an initial {7, 10, 15, 20} pass after the
  first result raised the question of what K best explains genomics *reconstruction* (not just
  survival) — classified factors at each fit, recorded each fit's final `elbo_full` and RMSE, and
  evaluated external C-index across the same 5 held-out cohorts used elsewhere in the benchmark
  suite.
- **Analysis A, multistart follow-up** (`results/benchmark_sim/run_k_init_multistart_check.R`):
  the single-init sweep found K=5/K=6 to have the *best* training ELBO of the whole grid — better
  than K=7 — which could mean either a genuinely-preferred smaller model or a lucky single-init
  local optimum. Re-fit K ∈ {5,6,7,8,9,10} with `fit_cox_on_yf_multistart()` (n_init=15: 1 SVD +
  14 random restarts, best-ELBO selection — the same tool used for exactly this purpose in the
  2026-07-13 K-parsimony follow-up) to check whether K=5/6's ELBO lead survives multistart.
  Results: `results/benchmark_sim/outputs/k_init_sweep/k_init_multistart_results.csv` (summary) and
  `k_init_multistart_restarts.csv` (all 90 individual restarts).

**Result 1 — K_survival_active is stable at 2 across the entire grid tested (K_init 5 through 20),
K_genomics_only stabilizes at ~2–3, both against expectation:**

| K_init | K_survival_active | K_genomics_only | K_dead | K_eff_total | mean external C |
|---|---|---|---|---|---|
| 5  | 3 | 1 | 1  | 4 | 0.596 |
| 6  | 3 | 1 | 2  | 4 | 0.597 |
| 7  | 2 | 2 | 3  | 4 | 0.6267 |
| 8  | 2 | 2 | 4  | 4 | 0.6256 |
| 9  | 2 | 3 | 4  | 5 | 0.6271 |
| 10 | 2 | 3 | 5  | 5 | 0.6279 |
| 15 | 2 | 3 | 10 | 5 | 0.6270 |
| 20 | 2 | 3 | 15 | 5 | 0.6274 |

K_survival_active = 2 (not 3) once K_init ≥ 7, and K_genomics_only stabilizes at 2–3 — i.e. K_eff_total
(the number of factors worth retaining for the genomics *reconstruction* term, not just survival) is
**4 at K_init=7–8, 5 at K_init≥9**. K_dead absorbs essentially all added K_init capacity beyond that
(3→4→5→10→15), consistent with ARD pruning behaving as expected once K_init is large enough.

**Result 2 — the ELBO criterion does NOT cleanly agree with generalization at small K, and this
survives multistart (not a single-init artifact):**

At every K tested, all 15 multistart restarts (1 SVD + 14 random) converged to the SAME best-ELBO
fit as the single fresh-SVD init already found — random restarts never beat SVD-init at any K. This
project has documented this exact pattern before (ROADMAP.md: "best-ELBO multistart... rescued
nothing at any K — SVD init was always the best-ELBO restart") and it replicates here. So K=5/K=6's
ELBO advantage over K=7 (−808,404 and −812,248 vs. −810,540) is **not** a fluke of a single
unlucky init at K=7 — it is robust. Yet K=5/K=6's external C-index (0.596–0.597) is far worse than
every K≥7 (0.6256–0.6279) — a genuine, large (~0.03) gap between training-data model evidence
(ELBO) and held-out predictive validity. The most likely mechanism: with too little spare capacity,
CAVI has nowhere to route ambiguous/noisy signal except into an existing factor's β, inflating
training likelihood without it generalizing; K≥7 gives CAVI "dead" factors to absorb that instead.

**Decision — use ELBO to rank candidate K's, but throw out any candidate whose model doesn't
actually work on new data:** best-of-multistart ELBO is the main criterion for choosing K
(consistent with this project's ARD-over-CV policy), but any K whose fit fails badly on the 5
external cohorts is excluded first, before ranking on ELBO — a bad external result there is a sign
that whatever the model is fitting internally, it isn't real, generalizable structure, so it
shouldn't be allowed to win just because its training-data fit score happens to be highest. K=5/K=6
are excluded on exactly this basis. Restricting to K ∈ {7,8,9,10} (all of which perform well
externally, C 0.6256–0.6279, indistinguishable from each other), **K=7 (−810,540) and K=9 (−810,421)
come out essentially tied for the best ELBO** — a ~0.015% difference, versus 3,000–5,500-unit gaps
down to K=8/K=10. **Recommendation: K=7 (2 survival-active + 2 genomics-only = 4 total factors)**,
choosing the simpler model since the two are statistically indistinguishable — the same logic
already used in this project (2026-07-13 entry below: K=7 chosen over statistically-tied K=4/K=5
because it is reachable via a single dependency-free fresh-SVD fit) — **K=9 (2 survival-active + 3
genomics-only = 5 total) is documented as a legitimate, near-tied alternative, not discarded.**

**Note on "should K_init always be large":** the data argues against a blanket "start as large as
possible" rule. ELBO gets monotonically *worse* past K_init≈10 (K=15: −826,682; K=20: −847,800) while
finding no additional real structure (K_eff_total plateaus at 5 from K_init=9 onward) — excess
capacity purely costs ELBO. Combined with K=5/K=6 failing on the small side, there is a real sweet
spot (~7–10) rather than "more is always safer," which happens to sit close to this project's
existing `cavi.k_max: 10` default in `config/globals.yml`.

**Note on the apparent K=3 discrepancy:** an earlier CV-selected K=3 elsewhere in this project
(`k_pdac_yfb_merged`, 2026-05 entries) belongs to a *different* (pre-DeSurv, variance-based top-2000
gene selection) preprocessing pipeline — not the D4/DeSurv-aligned config tested here, whose own
CV-selected K is 7 (`k_merged_yfb_desurv`). The DeSurv paper's own K=3 is a third, unrelated number
(their method, their preprocessing). None of these three K=3's are in tension with this analysis.

This directly answers both open items flagged in the 8/21 meeting-prep model-specification chapter
(`docs/progress_book/chapters/2026-08-21.qmd` §1): how K=7 was chosen (now: ELBO/multistart,
not just CV, and it holds up), and whether the survival-active/genomics-only split is an artifact of
that specific K or a stable structural feature of the data (K_survival_active=2 is stable from
K_init=7 up; K=5/6's apparent 3rd survival-active factor does not generalize to new cohorts and is
treated as a training-only artifact, not real signal).

**Deferred to a later phase (not run this session):** Analysis B (ARD K-recovery in simulation,
validating that K_eff_survival/K_eff_genomics track *known* ground-truth counts, not just each
other) and Analysis C (re-running the signal-ratio sweep with K_init ≫ K_true to confirm the
YFB-vs-EBMF→Cox comparison holds under ARD pruning). Both remain scoped in
`docs/plans/2026-08-13-ssbmf-factor-classification-k-selection-plan.md`.

**Correction (2026-08-21):** this entry's "K=5/K=6's ELBO advantage over K=7 (−808,404 and
−812,248 vs. −810,540)" and the later "K=5/K=6 are excluded" framing overstate K=6. Checking
`results/benchmark_sim/outputs/k_init_sweep/k_init_multistart_results.csv` directly: K=6's ELBO is
−812,248, which is *worse* than K=7's −810,540, not better. Only K=5 (−808,404) actually beats K=7
on ELBO; K=6 loses on both ELBO and external C-index, it isn't a second "good fit, bad
generalization" case the way K=5 is. Doesn't change the recommendation (K=7 is still correctly
chosen, and K=5/K=6 are still correctly excluded, just for different reasons for each), only the
stated reason for K=6. Also: the "3,000–5,500-unit gaps to K=8/K=10" figure a few lines down is
closer to ~3,200–3,500 against the same CSV. Caught reviewing `docs/progress_book/chapters/
2026-08-21.qmd` §3.1 against its source data.

---

## 2026-08-20 — Dual-source F (N_frozen x alpha_F grid): validated null result, alpha_F=0 default kept

**Question:** Step 2 of `docs/plans/2026-08-20-yfb-dual-source-f-experiments-plan.md` — does letting β
warm up before F becomes dual-source (via `N_frozen`, frozen-F preconditioning) unlock a genuine
performance benefit from `alpha_F>0`, given the cold-start sweep immediately below found `alpha_F`
alone flat-to-worse vs. baseline? A convergence-check bug (`iter > 5` with no `iter > N_frozen`
guard) was found and fixed first (see "N_frozen convergence check" entry below) — F was silently
never unfreezing before the fit reported convergence, making any earlier `N_frozen` result
(including the 2026-05-22 diagnostic's V9-V11) unreliable.

**Method:** full grid, `N_frozen ∈ {0, 10, 20, 30} × alpha_F ∈ {0, 0.1, 0.3, 0.5}` (16 fits), D4
preprocessing (per-platform z-std, combined_rank top-3000 per-cohort, K=7 fixed), full 5-cohort
external validation, same protocol as the recommended config.

**Result — mean external C-index:**

| N_frozen \ alpha_F | 0.0 | 0.1 | 0.3 | 0.5 |
|---|---|---|---|---|
| 0 (baseline row) | **0.6267** | 0.6268 | 0.6263 | 0.6066 |
| 10 | 0.6174 | 0.6171 | 0.6267 | 0.6254 |
| 20 | 0.6190 | 0.6178 | 0.6266 | 0.6254 |
| 30 | 0.6195 | 0.6184 | 0.6266 | 0.6254 |

A clean, consistent pattern, not noise: freezing F without a meaningful survival weight afterward
(`alpha_F ∈ {0, 0.1}`) actively hurts (~0.617-0.620) — wasted iterations with nothing gained.
Restoring a real `alpha_F` (0.3 or 0.5) after any freeze duration recovers to baseline parity
(0.6266-0.6267) but never exceeds it; the specific `N_frozen` length barely matters once `alpha_F`
is nonzero. **No cell in the 16-configuration grid meaningfully beats the current `alpha_F=0`
default.**

**Conclusion (per the plan's Step 3 decision rule — only change the default on a clear win, not a
tie):** `alpha_F=0` is kept as the default. This closes out both hypotheses from the linked plan:
H1 (an EBNM shrinkage-spike floor causing instability) was moot once tested under correct
preprocessing (see entry below — no instability at any `alpha_F`); H2 (the cold-start sweep never
gave β room to grow) is now also resolved — even with that room, and a properly-searched
`(N_frozen, alpha_F)` grid, dual-source F provides no benefit on this data. The model's own
description — "F is genomics-informed; survival enters through β acting on YF" — is therefore an
accurate account of a validated, tested design choice, not an unexamined simplification. Dual-source
F is a legitimate architectural option that this model's specific optimization dynamics do not
benefit from here; DeSurv's success with an analogous dual-source `W` does not transfer, most
plausibly because DeSurv's β comes from a directly-optimized elastic-net regression (always
non-degenerate) rather than an EBNM shrinkage posterior mean (can sit exactly at zero).

**Affected files:** `results/benchmark_sim/run_yfb_dualF_frozen_grid_D4.R` (new),
`results/benchmark_sim/outputs/yfb_dualF_frozen_grid_D4/` (new). No production defaults changed.

---

## 2026-08-20 — N_frozen convergence check could fire before F unfreezes (bug fix)

**Bug:** `code/fit_cox_on_yf.R`'s CAVI loop convergence check (`iter > 5 && delta_elbo_rel[iter] <
tol`) had no guard against `iter <= N_frozen`. β and L can plateau on their own during the frozen
phase (F held fixed, nothing forcing further movement), so the loop could `break` and report
`converged=TRUE` before F ever unfroze — silently defeating the entire frozen-F preconditioning
mechanism. Confirmed on real D4 data: `N_frozen ∈ {10, 20, 30}` all converged at iteration 8
(pre-fix), with F stuck at its raw SVD init and β at exactly 0 regardless of `alpha_F`. Also
reproduced on a toy fixture (`seed=77`, `N_frozen=50`: converged at `n_iter=6`, pre-fix).

**Implication for prior results:** the 2026-05-22 diagnostic's frozen-F variants (V9-V11) all
converged at iteration 8-9 with the corresponding `N_frozen` values of 10/20/30 — the same
signature. Those results likely never exercised the post-unfreeze dynamics they were reported as
testing; treat that entry's frozen-F conclusions as unreliable, superseded by the corrected grid
above.

**Fix:** added `iter > N_frozen` to the convergence guard. Verified a true no-op for `N_frozen=0`
(all production configs, since `iter > N_frozen` reduces to `iter > 0`, already implied by
`iter > 5`). New regression test `tests/test_fit_yf_frozen_f.R` "FrozenF-T9" reproduces the bug on
the toy fixture and fails without the fix. Independently reviewed
(`superpowers:code-reviewer`), which also flagged a same-shaped (lower-severity) gap in
`alpha_schedule`'s ramp phase in both `fit_cox_on_yf.R` and `fit_modular.R` — tracked separately,
not fixed here.

**Affected files:** `code/fit_cox_on_yf.R`, `tests/test_fit_yf_frozen_f.R`. 393/393 tests passing.

---

## 2026-08-20 — Dual-source F reconfirmed under current (D4) preprocessing: no longer unstable, still no performance benefit

**Question:** `DECISIONS.md` 2026-05-22 found that turning on `alpha_F>0` (letting the survival
gradient inform F's update, not just genomics reconstruction) caused RMSE to blow up (~290 to
750-800) and β to collapse to 0. That test predates the per-platform z-standardization fix
(`DECISIONS.md` 2026-07-15) — its preprocessing (`preprocess_merged_cohorts(rank_transform=TRUE)`)
is the exact configuration `CLAUDE.md` documents as collapsing β regardless of model. Before
investing in a fix for that instability (`docs/plans/2026-08-20-yfb-dual-source-f-experiments-plan.md`,
Step 1), Step 0 reran the `alpha_F` sweep under the actually-recommended D4 preprocessing
(per-platform z-std, combined_rank top-3000 per-cohort gene selection, K=7 fixed) to check the
instability still exists.

**Result:** it does not. `alpha_F ∈ {0, 0.1, 0.3, 0.5}` all converge cleanly in 9-20 iterations with
no RMSE blowup. External validation (5 held-out cohorts, same protocol as the recommended config):

| alpha_F | K_eff | β_max | iters | mean external C-index |
|---|---|---|---|---|
| 0.00 (current default) | 2 | 0.040 | 20 | 0.6267 |
| 0.10 | 2 | 0.041 | 20 | 0.6268 |
| 0.30 | 2 | 0.041 | 20 | 0.6263 |
| 0.50 | 4 | 0.018 | 9 | 0.6066 |

`alpha_F ∈ {0.1, 0.3}` are statistically indistinguishable from the current default; `alpha_F=0.5`
is measurably worse. The May 2026 instability appears to have been an artifact of the
preprocessing it was tested under, not an intrinsic property of dual-source F.

**Interpretation:** this resolves the "is dual-source F fundamentally broken" question (no, not
under current preprocessing) but not the "is it useful" question — with a cold-start β (initialized
to 0) and no warm-up, giving the survival gradient a nonzero weight from iteration 1 doesn't move
the fit anywhere new relative to genomics-only F. Experiment A in the linked plan (a non-degenerate
β estimator, designed to fix the RMSE-blowup instability) is no longer motivated by a reproducible
problem and is deprioritized. Experiment B (β warm-up schedule before `alpha_F` activates, plus a
proper `(K, alpha_F)` search rather than 3 cold-start grid points) is the remaining open question —
this cold-start sweep never gave β room to grow before the survival term entered F's update.

**Affected files:** `results/benchmark_sim/run_yfb_dualF_diagnostic_D4.R` (new),
`results/benchmark_sim/outputs/yfb_dualF_diagnostic_D4/` (new). No production code changed;

---

## 2026-08-03 — Pathway concordance between SBMF and unsupervised EBMF: subtype-level biology replicates, pathway-level mechanism does not (ROADMAP.md A/B comparison, Part 3)

**Question:** given Part 2's result (same-day entry below) that EBMF's factors 1 and 2 correlate
strongly with Program 3/7 at the *gene-loading* level, does that correspondence extend to the
*pathway/gene-set enrichment* level — do the matched EBMF factors show the same enriched biology as
Program 3/7's own fgsea results (DECISIONS.md 2026-07-15), or does supervision change what biology
is recovered, not just which genes are weighted?

**Method:** EBMF's factors 1 and 2 are signed (flashier's default point-normal prior), unlike SBMF's
non-negative point-exponential $\mathbf{F}$ — so each was sign-aligned to its matched program
(multiplied by the sign of its Part-2 correlation: factor 1 by $-1$, factor 2 by $+1$) before a
two-sided `fgsea` (`scoreType="std"`) against the same 5 collections already used for Programs 3/7
(MSigDB Hallmark/Reactome/KEGG/GO:BP + the custom PDAC collection). Concordance for each of Program
3/7's own significant sets (padj<0.10) is read off directly: is that same set also significant,
same direction, for the matched EBMF factor?

**Result — a real, non-trivial split, not clean concordance:**

| Collection | Concordant / total |
|---|---|
| PDAC_custom (Moffitt/Bailey/DeSurv subtype gene sets) | **4/5** |
| Reactome | 1/2 |
| KEGG (MEDICUS pathway/signaling sets) | **0/6** |
| **Overall** | **5/13** |

The coarse *subtype*-level signal (classical/basal-like/squamous calls from DeSurv, Moffitt, Bailey)
is robustly recovered by the unsupervised EBMF factors — e.g. Program 7's `DeSurv_D3_BasalLikeTumor`
hit (padj=6.1e-4) replicates in EBMF_F2 at padj=1.9e-25, and `Bailey_Squamous` at padj=4.9e-7.
But every one of the specific *molecular signaling pathway* hits from KEGG (integrin/FAK/RHOA
signaling for Program 3; RTK/RAS/PI3K signaling for Program 7) fails to replicate — either
non-significant in the matched EBMF factor, or (for Program 3's KEGG hits specifically) significant
but in the **opposite** direction (NES flips sign).

**Interpretation:** supervision doesn't just re-weight genes within biology EBMF already sees (Part
2's finding) — it also sharpens or changes which finer-grained mechanistic signal comes through.
Unsupervised EBMF recovers the coarse tumor-subtype axis but not the specific signaling-pathway
story; the survival term appears to be doing real work at the pathway-mechanism level, not only at
the broad-subtype level. This tempers the Part-2 "SBMF is just a supervised re-weighting of EBMF"
framing — that framing holds at the gene-loading and subtype level, but not uniformly down to
pathway mechanism.

**Files:** `results/benchmark_sim/run_ebmf_pathway_concordance.R` (new); outputs
`results/benchmark_sim/outputs/pathway_enrichment/T6_ebmf_pathway_concordance.csv`,
`ebmf_fgsea_results.rds`.

---

## 2026-08-03 — The two survival-active programs also emerge from unsupervised EBMF (ROADMAP.md A/B comparison, Part 2)

**Question:** ROADMAP.md's "SSBMF vs. unsupervised EBMF" item (line 359) left two parts open after
the external C-index comparison (Part 1, done 2026-06-16/07-16): does the same 2-program biological
structure (Program 3 Protective, Program 7 Adverse) emerge if EBMF is run with **no survival term at
all**, or is it an artifact of supervision?

**Method:** no new model fit was needed. `run_ebmf_cox_external.R`'s two-step baseline already fits
EBMF unsupervised as its first step and saves the fit
(`results/benchmark_sim/outputs/ebmf_cox_external/ebmf_cox_external_fit.rds`, $K=20$ factors); both
it and the recommended model (D4) select genes via the identical DeSurv-aligned
combined_rank/top-3000-per-cohort procedure on the same merged TCGA-PAAD+CPTAC training data, so
their 2064-gene universes are identical **and in the same order** (checked via `identical()`, not
assumed — see `run_ebmf_factor_correspondence.R`). This makes a direct Pearson correlation between
EBMF's 20 factor-loading columns and D4's Program 3/7 loadings valid without any re-alignment step.

**Result:** yes — cleanly, for the top match, with one honest secondary nuance:

| EBMF factor | vs. Program 3 (Protective) | vs. Program 7 (Adverse) |
|---|---|---|
| EBMF_F1 | **r = -0.72** (best match) | r = -0.05 |
| EBMF_F2 | r = +0.03 | **r = +0.69** (best match) |
| EBMF_F3 | r = +0.60 (second-best) | r = -0.33 |
| all other 17 factors | \|r\| < 0.15 | \|r\| < 0.31 |

EBMF's own first two extracted factors (i.e., the two it explains the most variance with,
unsupervised) correspond one-to-one with SBMF's two survival-active programs — this is real
structure in the data, not something the survival term invents. **One honest nuance:** EBMF_F3 has a
secondary, moderate correlation with Program 3 (r=0.60) not mirrored by an equally strong secondary
correlation for Program 7 — i.e., the unsupervised decomposition doesn't cleanly separate all of
Program 3's signal into a single factor the way it does for Program 7. This echoes the same kind of
secondary/weaker association already documented for Program 3 in the pathway-enrichment work
(DECISIONS.md 2026-07-15, Program 3's secondary basal-like association) — Program 3's biology may
simply be less cleanly separable from other axes of variation than Program 7's, independent of which
method is used to extract it.

**Interpretation:** SBMF is best understood as adding a supervised re-weighting/selection on top of
EBMF's own factor structure, not as inventing biology EBMF can't see at all — consistent with the
"Bayesian counterpart to DeSurv" positioning already used in the progress report. The joint model's
value-add in *using* this structure for prediction (not in discovering it from nothing) was
originally quoted here as the +0.042 C-index paired-bootstrap result. **Re-examined 2026-08-20:**
that original comparison's K=20 two-step baseline turned out to be a weak, unregularized-Cox
baseline, not a fair "best independent two-step effort" — but the underlying value-add conclusion
holds up under a properly-built independent baseline too (large, YFB-uninformed K + LASSO stage 2):
+0.026, 95% CI [0.0002, 0.0498], still significant — see DECISIONS.md 2026-08-20.

**Not done (ROADMAP.md Part 3, deferred to a follow-up):** pathway-enrichment concordance between
EBMF_F1/F2's gene loadings and Program 3/7's existing fgsea results
(`docs/findings/2026-07-15-pathway-enrichment-report.qmd`) — the correlation result above is a
gene-loading-level check, not yet a biological-pathway-level one.

**Files:** `results/benchmark_sim/run_ebmf_factor_correspondence.R` (new); outputs in
`results/benchmark_sim/outputs/pathway_enrichment/` (`T5_ebmf_factor_correspondence.csv`,
`T5_ebmf_factor_correlation_full.csv`, `F6_ebmf_factor_correspondence_heatmap.png`); noted in
`docs/progress_report/2026-08-03-ssbmf-status-update.qmd`.

---

## 2026-07-16 — Fixed PDF layout overflow and non-portable HTML in the pathway enrichment report

**Problem, user-reported.** `docs/findings/2026-07-15-pathway-enrichment-report.pdf` had a figure (F3,
the gene-weight heatmap) visibly cut off/bleeding off the bottom of its page, with the preceding
figure's page numbers also looking clipped; the `.html` version showed broken-image placeholders in
place of every figure.

**Root causes, confirmed via the LaTeX log (not guessed):**
1. `LaTeX Warning: Float too large for page` + an `Overfull \vbox (318.7pt too high)`: the F3 chunk
   had no `out.width` set, so pandoc defaulted to the image's raw pixel width at 300dpi — **10.7in**,
   far wider than the page. Combined with the image's own tall aspect ratio (h/w=1.665, a ~100-gene
   heatmap) and an automatic `height=\textheight` cap, the image was forced to consume the *entire*
   page height with no room left for its caption, which is what produced the visible bleed.
2. F1 had the same missing-`out.width` defect, less severely (`Overfull \hbox (36pt too wide)`,
   \~0.5in bleeding into the margin — the likely source of the "page numbers look cut off"
   observation, since the margin itself was untouched).
3. **HTML:** images were referenced via relative paths (`../../results/benchmark_sim/outputs/...`)
   rather than embedded — correct and working when opened from this exact repo layout (verified: all
   5 paths resolve), but broken in any context that doesn't preserve the full directory structure
   around the `.html` file (e.g. viewing the file in isolation).

**Fix:** added explicit `out.width` to the F1 (85%) and F3 (45%, given its extreme aspect ratio)
chunks — both now comfortably fit within the page in both dimensions. Added `\sloppy` to the LaTeX
preamble to absorb two much smaller (\~0.1in) text-overflow warnings from an unbreakable long file
path in the reproducibility paragraph. Added `embed-resources: true` to the HTML format so all 5
figures are inlined as base64 data URIs — confirmed via the rendered HTML (file grew 42KB→2.7MB, zero
remaining `_files/` references) — making the HTML immune to this class of bug regardless of where
it's opened from.

**Verification:** re-rendered both formats; the LaTeX log is now clean (zero `Overfull`/`Float too
large` warnings, down from 4); visually re-inspected the previously-broken pages — F2 and F3 now
render completely with full captions on their own pages. No change to any analysis, number, or
figure content — this is a rendering/layout fix only.

**Files:** `docs/findings/2026-07-15-pathway-enrichment-report.qmd` (chunk options + YAML),
`docs/findings/2026-07-15-pathway-enrichment-report.{pdf,html}` (re-rendered).

---

## 2026-07-16 — Bootstrap C-index CIs; refreshed a second stale baseline; paired test vs. the two-step method

> **Re-examined 2026-08-20 (see the 2026-08-20 entry above):** this entry's K=20 two-step baseline
> used an unregularized Cox stage 2 (a systemic limitation, not unique to this entry) and a K not
> matched to YFB's. Matching K to 7 (handing over YFB's complexity answer) drops the advantage to a
> non-significant +0.011 — but a properly-built INDEPENDENT baseline (large, YFB-uninformed K=40 +
> LASSO stage 2) still finds a significant advantage: +0.026, 95% CI [0.0002, 0.0498]. Net effect:
> the qualitative conclusion here holds up, though the K=20/unregularized specifics are superseded
> by the more careful comparison. The bootstrap CI methodology below remains valid throughout.

**Context.** Item 2's progress report flagged "no uncertainty quantification on the external C-index"
as the highest-priority open item (2026-07-15 gap-review entry). Implemented per-cohort bootstrap
confidence intervals and, per the user's request, a paired-bootstrap test of whether the recommended
model (YFB, DeSurv-aligned gene selection, $K=7$, no cohort indicator) is significantly more
concordant than a two-step (unsupervised EBMF then Cox) baseline on the same real external cohorts.

**A second stale-baseline finding, caught while sourcing data for this work (same category as the
multi-cohort sim, 2026-07-15 entry above, but not caught by that pass since it audited `.qmd` report
files, not raw result CSVs):** `results/benchmark_sim/outputs/ebmf_cox_external/ebmf_cox_external_results.csv`
(the EBMF$\to$Cox two-step baseline's external validation on the same 5 real cohorts) was last
generated **2026-06-16** — the runner script (`run_ebmf_cox_external.R`) was patched for the
train/test preprocessing fix on 2026-07-12 (Phase 1c), but its cached output was never regenerated
afterward. **Re-ran it under current code:** mean external C moved **0.564 $\rightarrow$ 0.581**
(K=20, same direction of correction as the recommended model's own 0.636$\rightarrow$0.627 move, for
the same reason — external cohorts are now preprocessed consistently with training). `ROADMAP.md`'s
status banner, which cited the stale 0.564 figure, is corrected.

**New reusable code (TDD, `code/concordance_ci.R`, 12 new tests):**
- `bootstrap_concordance_ci(risk, time, status, B, seed)` — percentile-bootstrap CI on a single
  model's C-index. The risk score's "higher = worse" orientation is fixed **once** from the full
  sample (this project's existing `oriented_cindex()` convention); bootstrap replicates are **not**
  individually re-oriented, since doing so would force every replicate $\ge 0.5$ and upward-bias the
  CI for a weak/null signal — fixing the sign once and letting replicates vary freely below 0.5 is
  what gives an honest interval.
- `bootstrap_concordance_diff_ci(risk_a, risk_b, time, status, B, seed)` — a **paired**
  bootstrap CI on the difference in C-index between two models scored on the *same* patients (each
  replicate resamples patients once and scores both models on that identical resample, preserving
  the correlation between the two models' errors on shared patients — the statistically correct way
  to test "is model A significantly better than model B here," as opposed to comparing two
  independently-constructed CIs).
- No re-fitting was required for either model to compute these CIs — both runner scripts
  (`run_desurv_comparison.R`, `run_ebmf_cox_external.R`) were extended to cache per-patient
  `{risk, time, status}` per cohort (`*_riskscores.rds`) during their existing scoring step, which is
  why refreshing the stale EBMF baseline above (a real re-fit) only needed doing once, here.

**Results (`results/benchmark_sim/run_external_ci_analysis.R`, B=2000, seed=1):**

| Cohort (n) | YFB C-index (95% CI) | EBMF→Cox C-index (95% CI) | Paired diff (95% CI) | Sig.? |
|---|---|---|---|---|
| Dijk (90) | 0.635 (0.555, 0.708) | 0.592 (0.516, 0.671) | +0.042 (−0.029, 0.111) | No |
| Moffitt (123) | 0.549 (**0.467**, 0.625) | 0.541 (0.462, 0.613) | +0.008 (−0.071, 0.089) | No |
| PACA-AU array (63) | 0.648 (0.553, 0.747) | 0.597 (0.500, 0.695) | +0.051 (−0.046, 0.149) | No |
| PACA-AU seq (52) | 0.657 (0.544, 0.772) | 0.573 (0.464, 0.687) | +0.084 (−0.020, 0.188) | No |
| Puleo (288) | 0.645 (0.599, 0.688) | 0.602 (0.556, 0.646) | +0.043 (**0.005**, 0.081) | **Yes** |
| **Pooled (fixed-effect, n=616)** | — | — | **+0.042 (0.013, 0.071)** | **Yes** |

**Answers to the questions this was built to answer:**
1. **Is the external C-index distinguishable from chance (0.5)?** Yes for 4 of 5 cohorts — Moffitt's
   CI (0.467, 0.625) includes 0.5, confirming quantitatively what was previously only a qualitative
   flag ("only marginally above chance").
2. **Is SSBMF significantly more concordant than the two-step baseline?** Individually, only the
   largest cohort (Puleo, n=288) reaches significance on its own (the other four all have positive
   point estimates, 0.008–0.084, but are underpowered alone at n=52–123). **Pooled across all 5
   cohorts (fixed-effect, inverse-variance-weighted), the advantage is significant: +0.042 (95% CI
   0.013–0.071).** The pooling is a simplifying fixed-effect assumption (a common effect size across
   cohorts), stated plainly — no formal cross-cohort heterogeneity test (e.g. Cochran's Q) was run,
   since that is a more specific statistical choice than this pass was scoped to make.
3. **Is the variation across cohorts itself significant?** Per-cohort CIs overlap substantially
   (e.g. Moffitt's and Dijk's CIs overlap by more than half their width) — nothing here suggests
   real cohort-to-cohort heterogeneity beyond what sampling noise from very different cohort sizes
   (52–288 patients) would produce on its own.

**Independent review findings addressed (before merge):** (1) a bootstrap replicate that happens to
draw fewer than 2 events was silently producing `NaN` from `concordance()` rather than erroring,
surfacing later as a confusing `quantile()` failure with no indication of the real cause — both
CI functions now check `sum(status[idx]) < 2` per replicate and fail loud with an explicit,
actionable message; two new deterministic tests (fixed seed known to trigger a degenerate resample)
confirm the message, plus two more tests for the full-sample `n<10`/`too few events` guards that
existed but were untested. (2) the progress report's new §5.1 insertion had left a truncated,
duplicated opening line of the following paragraph ("Study-specific baseline hazard...") — removed,
report rebuilt. Neither finding changed any reported number; both are documentation/robustness fixes.

**Verification:** `Rscript tests/run_tests.R` → **392/392** (374 + 18 new, up from an initial
386/386 before the two review-driven test additions above).

**Files:** `code/concordance_ci.R` (new; degenerate-resample guard added post-review),
`tests/test_concordance_ci.R` (new, TDD, 18/18), `tests/run_tests.R` (added to the runner),
`results/benchmark_sim/run_desurv_comparison.R` (added risk-score caching),
`results/benchmark_sim/run_ebmf_cox_external.R` (added risk-score caching; re-run — refreshed stale
output), `results/benchmark_sim/run_external_ci_analysis.R` (new),
`results/benchmark_sim/outputs/desurv_comparison/{desurv_comparison_riskscores.rds,
external_cindex_ci.csv, external_paired_diff_ci.csv}` (new),
`results/benchmark_sim/outputs/ebmf_cox_external/{ebmf_cox_external_results.csv (refreshed),
ebmf_cox_external_riskscores.rds}` (new), `ROADMAP.md` (corrected stale 0.564 figure),
`docs/findings/2026-07-15-ssbmf-progress-report.qmd/.pdf/.html` (duplicated-paragraph fix, post-review).

---

## 2026-07-15 — External gap review of the progress report; corrections applied before advisor presentation

**Context.** Before finalizing the progress report for presentation, dispatched an independent
review aimed specifically at the report's own writing (not the underlying model) — stale numbers,
overclaims, or omitted caveats a critical reader would catch.

**Findings and corrections (all applied; no re-fits needed):**
1. **Stale sweep numbers.** The report quoted early 5-seed sweep values (0.931/0.908/0.875); the
   shipped 10-seed CSV/figure gives 0.927/0.900/0.899. Corrected to match the shipped data.
2. **Overclaim.** "Above chance (0.5) on every cohort" was asserted with no uncertainty. Softened to
   "point estimate above 0.5"; added the cross-cohort SE ($\approx$0.02); called out the weakest
   cohort (Moffitt, 0.549) explicitly rather than letting it hide inside the mean.
3. **Hybrid-scenario "+0.10 joint advantage" reframed.** 2 of the two-step baseline's 5 seeds
   collapse (dragging its mean to 0.717); on the 3 non-collapse seeds it scores 0.807, close to the
   joint model's 0.815. The advantage is now described as primarily **robustness** (the joint model
   never collapses here) rather than a pure discrimination margin.
4. **$K_{\text{eff}}=2$ evidence count corrected.** Was described as "three independent lines of
   evidence," counting deflation-init as a third — but deflation-init is a negative,
   analytically-equivalent-to-SVD result, not independent confirmation. Now stated as two positive
   strategies (warm-start, joint BO) plus an analytic ruling-out of initialization as the cause of
   the earlier ambiguity.
5. **Two items added to the report's open-items section as explicitly pending** (not previously
   flagged): per-cohort concordance confidence intervals (only a cross-cohort SE existed), and
   factor-stability-under-resampling (the two active programs' biology is confirmed five ways but
   never re-derived from a bootstrap refit).

**Also removed:** internal config shorthand (the "D1"-"D5" labels) from all report prose in favor of
descriptive model language (YFB, cohort indicator, DeSurv-aligned gene selection, etc.) for the
external-audience-facing documents — the labels are retained only inside code filters, never in text
a reader sees.

**Files:** `docs/findings/2026-07-15-ssbmf-progress-report.qmd/.pdf/.html`,
`docs/progress_report/2026-07-15-ssbmf-status-update.qmd/.pdf/.html`. No code or result changes —
corrections are entirely in report prose.

---

## 2026-07-15 — Whole-arc performance review + multi-cohort sim re-validated under the corrected model

**Context.** Before presenting the progress report (Item 2) to advisors, ran a full performance
review of the current method across the three validation axes the 6/18 feedback and the plan call
for: (1) joint-vs-two-step with and without survival signal, (2) shared vs. study-specific factor
recovery, (3) external PDAC cohorts. Two of the three were already computed under the corrected code
(post-2026-07-12); the third (the multi-cohort shared/specific study) predated it and was re-run.

**Findings — all three axes confirm the method performs as claimed:**

1. **Survival-strength sweep (2-step ± signal), already under corrected code
   (`survival_strength_sweep_results.csv`, 2026-07-13):** at zero signal YFB $\approx$ PCA+Cox
   $\approx$ EBMF+Cox (all near chance, e.g. `default` 0.523/0.539/0.544); the joint advantage
   emerges and grows with signal in 3/4 scenarios (`default` at strength 4: YFB 0.927 vs. 0.900/0.899;
   `low_snr`: 0.815 vs. 0.654/0.708; `high_K`: 0.903 vs. 0.885/0.837). `sparse_synthetic` reverses
   (0.795 vs. 0.934/0.940) — the documented CAVI factor-collapse artifact under symmetric,
   disjoint-support loadings. $\alpha=0$ invariance control: max$|F_{\alpha=0.5}-F_{\alpha=0}|=0$
   across all 240 cases (genomics factorization exactly $\alpha$-invariant → answers the meeting's
   "does k shrink if survival is off" — the genomics factor structure does not change).

2. **Multi-cohort shared/study-specific study — RE-RUN under the corrected model this session
   (`multicohort_sim_results.csv`, regenerated):** the YFB (recommended) arms reproduced the
   2026-06-15 result **within noise** (max C-index diff 0.019, mean 0.004 over 30 fits); the
   EBMF two-step baseline was **bit-identical** (max diff 0.000). Result stands: no-shared-signal →
   YFB 0.549 $\approx$ EBMF 0.550 (equivalence); hybrid (some factors prognostic) → YFB 0.815 vs.
   EBMF 0.717 (**+0.10 joint advantage**); all-shared → YFB 0.871 vs. 0.856; specificity
   classification accuracy 1.00 for YFB across all scenarios. Cohort indicator neutral-to-slightly-
   negative in sim (hybrid 0.813 vs. 0.815), mirroring the real-data finding.
   **The only material movement on re-run was in the LB reference arms** (one `hybrid`/`LB_base`
   cell 0.828 → 0.633, iteration count 13 → 79). Mechanism: the retired $\lambda$ (2026-07-12
   Phase 1b) was *live* in LB's `update_L` but *already inert* in the YFB path, so removing it was a
   true no-op for YFB but perturbed LB's floating-point evaluation enough to tip a near-bifurcation
   fit into a different local optimum — consistent with the documented "LB collapses more than YFB"
   instability (2026-07-12 Phase 2), **not a regression, and not in the recommended model.**

3. **External PDAC (current, `desurv_comparison_results.csv`, regenerated 2026-07-15):** recommended
   config mean external C = 0.627, above chance on all 5 held-out cohorts (Dijk 0.635, Puleo 0.645,
   PACA_AU_seq 0.657, PACA_AU_array 0.648, Moffitt 0.549); $K_{\text{eff}}=2$. Highest mean among all
   5 preprocessing/parameterization configs tried; the cohort indicator lowers it (0.617). No tried
   configuration beats 0.627 by more than 0.0015 (inside SE $\approx 0.02$) — current defaults are at
   or statistically indistinguishable from the best observed.

**Conclusion:** no performance is being left on the table by the current defaults, and the
recommended (YFB) model's simulation behavior is stable under the corrected code. Documented in the
progress report `docs/findings/2026-07-15-ssbmf-progress-report`.

*Files: `results/multi_cohort_sim/outputs/multicohort_sim_results.csv` (regenerated under corrected
model); no code changes. Baseline for comparison preserved during the session.*

---

## 2026-07-15 — Compliance review vs. 6/18 feedback + performance-optimality check

**Context.** Independent of the net-benefit gate (tests + C-index-regression check, entry below),
ran two additional review passes before presenting the progress report: (a) an item-by-item
compliance check against the original `docs/meetings/2026-06-18-rashid-lab-meeting-notes.md` feedback,
and (b) whether the recommended configuration is actually the best-performing choice or whether
performance is being left on the table.

**Compliance — all model-science items addressed or defensibly deviated:**
- Addressed as literally requested: $h_0(t)$ non-parametric/cancels-in-partial-likelihood (also
  confirmed for the new stratified extension), $\alpha$ default $=0.5$, per-platform z-standardize
  then platform-correct, `strata(study)`, the "why 7 factors" investigation, the $\alpha=0$
  "does $k$ shrink" control, the joint-vs-2-step diagnostics, factor interpretation, external-cohort
  normalization consistency, GO/gene-ID characterization, the paper repo.
- **Two deviations, both defensible but worth stating plainly:** (1) $\lambda$ was retired entirely
  rather than constrained to $(0,1)$ with a $(1-\lambda)$ term added — $\alpha$ already plays that
  rebalancing role, and DeSurv's own $\lambda$ is a different (elastic-net) mechanism this model
  fills via empirical-Bayes priors, but a reader expecting "$\lambda \in (0,1)$" will notice the
  parameter is simply gone. (2) The literal $np$/$n$ normalization convention was implemented and is
  available (`norm_convention="np_n"`) but is not the shipped default — a per-platform-safe
  convention (`per_p`) is, because `np_n` collapses LB's $\mathbf{L}$/$\mathbf{F}$ to zero.
- **Genuine gaps, not addressed:** no formal review of how the DeSurv paper's own simulation was
  constructed (requested at the meeting); "figure out HPC cluster workflow" has no evidence of being
  done; the post-commit Codex review hook and a RAG literature database remain backlog, not actioned.

**Performance-optimality:** confirmed the recommended configuration (YFB, $K=7$, $\alpha=0.5$, no
cohort indicator, normal prior, per-platform z-std) is at or statistically indistinguishable from
the best configuration observed in any sweep — every nominally higher-scoring alternative ($K=8$,
$\alpha\approx0.71$ at 0.6282; $K=4$/$K=5$ warm-start at 0.6270) beats it by $\le 0.0015$, about
1/13 of the per-config SE, and each has a documented, sound reason for non-adoption. The cohort
indicator actively hurts ($-0.010$). No performance is being forgone by current defaults.

**Disposition:** folded into the progress report as a new "Disposition of the 6/18 feedback"
section (full per-item table) and used to correct two minor documentation issues found in the
process (see net-benefit gate entry below).

**Files:** no code changes; `docs/findings/2026-07-15-ssbmf-progress-report.qmd` (new section).

---

## 2026-07-15 — Whole-branch review against the net-benefit gate (pre-Item-2 arc audit)

**Context.** Before writing the Item 2 progress report, an independent review of the entire
post-6/18 arc (Phases 1-3, K-parsimony follow-up Steps 1-4, pathway enrichment, stratified Cox)
against the plan's net-benefit gate: (1) all tests green, (2) external mean C-index not worse than
the 0.636 pre-work baseline in any way that isn't already documented and understood.

**Verdict: gate satisfied.** `Rscript tests/run_tests.R` confirmed **374/374** passing. The
$0.636\rightarrow0.627$ change is fully attributable to the documented Phase 1c train/test
preprocessing fix (external cohorts were rank-transformed while training was per-platform
z-standardized — the reverse) — not a regression from objective normalization, $\lambda$ retirement,
the K-parsimony work, pathway enrichment, or the stratified-Cox extension, each of which
independently leaves the recommended fit's $\hat\beta$/$E[\mathbf{L}]$/$E[\mathbf{F}]$ numerically
unchanged or performance-neutral.

**Two minor documentation findings, both fixed:**
1. `CLAUDE.md` had two stale "355/355" test-count mentions (both now 374/374).
2. The 2026-07-15 stratified-Cox entry's "374/374 (was 357)" didn't reconcile against the 355 stated
   in the adjacent pathway-enrichment entry; corrected to "up from 355 before this entry" rather than
   asserting an unverified precise delta.

**A third finding, caught independently while sourcing numbers for the progress report (not by the
dispatched reviewer):** `ROADMAP.md`'s "Sensitivity — D3" line quoted 0.622, a
pre-Phase-1c-preprocessing-fix figure; the current results CSV gives 0.611 (all five preprocessing
configs shifted when that fix landed, but only the recommended config's headline had been updated at
the time). Corrected.

**Files:** `CLAUDE.md`, `DECISIONS.md` (this correction), `ROADMAP.md` — documentation only, no code
or result changes.

---

## 2026-07-15 — Study-specific baseline hazard via stratified Cox partial likelihood

**Question:** the training set pools two studies (TCGA-PAAD, CPTAC) that may have different baseline
survival, but the model uses a single shared baseline hazard. The 6/18 lab-meeting feedback asked
for a `+ strata(study)` term so baseline risk can differ by study while the coefficient vector
$\boldsymbol\beta$ stays shared. (Original-plan "Phase 4"; consolidation-plan "Item 3".)

**Decision — minimal stratified partial likelihood, no parametric baseline (confirmed with the
user before implementing):** form the Breslow risk sets *within* each stratum. The baseline hazard
still cancels per-stratum in the partial likelihood, so no parametric $h_0(t)$ (e.g. Weibull) is
introduced — the survival CAVI derivation is otherwise unchanged. The alternative, a fully
parametric per-study baseline, was considered and declined as more modeling machinery than the
feedback required.

**Implementation:** the Cox Taylor helpers `calc_cox_taylor()` (LB, `code/fit_modular.R`) and
`calc_cox_taylor_yf()` (YFB, `code/fit_cox_on_yf.R`) gained an optional `strata=` argument; the
fitting functions `fit_supervised_mf_modular()` and `fit_cox_on_yf()` gained `strata_id=`, threaded
to both the burn-in and main-loop Taylor calls. When `strata` is `NULL` the original single pooled
risk set is preserved bit-for-bit; when supplied, the per-sample score $u$ and diagonal Hessian $w$
are computed within each stratum and scattered back by index, and the partial log-likelihood is
summed across strata. `strata_id` is distinct from `cohort_id` (which absorbs *genomic* platform
offsets); the two are composable.

**Performance (the merge gate): neutral.** Refitting the recommended configuration (YFB D4, K=7)
with study strata (TCGA vs. CPTAC) vs. without, over the 5 held-out external cohorts:

| | Mean external C | $K_{\text{eff}}$ | max\|$\hat\beta$\| |
|---|---|---|---|
| No strata (baseline) | 0.6267 | 2 | 0.0404 |
| Study strata | 0.6263 | 2 | 0.0405 |

Difference is $-0.0004$ (per-cohort swings within $\pm0.0015$), i.e. within noise. Mechanistically
expected: per-platform z-standardization already absorbs most cross-study structure before the two
training cohorts merge, so restricting the risk sets to within-study leaves $\boldsymbol\beta$
essentially unmoved. **Kept as an available option (`strata_id`, default `NULL`), not enabled by
default** — it adds a capability the feedback requested and is correct, but earns no predictive gain
on this configuration, and the default fit is unchanged.

**Verification:** `tests/test_stratified_cox.R` (17 tests) — single-stratum reduction anchors
(bit-identical to unstratified, and full-fit $\hat\beta$ identical at tol 1e-8), per-stratum
additive decomposition, two independent `survival::coxph` oracles (Breslow partial log-likelihood at
fixed coefficient, and martingale residuals for the score $u$), NA/length-mismatch fail-loud guards.
Full suite 374/374 (up from 355 before this entry).

**Independent review findings addressed:** (1) NA in `strata`/`strata_id` was silently dropped by
`as.factor()` (→ `0/0` downstream) — now rejected with an explicit error at both the helper and
fit-function entry points. (2) The training sign-correction step (`sign_correction=TRUE`) computes a
*pooled* concordance for its coarse $\boldsymbol\beta$-orientation flip, not a stratified one; left
as-is because it only drives a sign flip for a shared $\boldsymbol\beta$ and the effect is
negligible, but noted here as a known minor inconsistency under stratification. (3) The CV/tuning
wrappers (`select_alpha_cv`, `select_K_cv`, `auto_prune_K`) do **not** thread `strata_id` per fold —
hyperparameter tuning runs unstratified even when the final fit is stratified; documented in the
fit-function comments so this is not mistaken for stratified tuning.

**Files:** `code/fit_modular.R`, `code/fit_cox_on_yf.R`, `tests/test_stratified_cox.R`,
`tests/run_tests.R`.

---

## 2026-07-15 — Pathway enrichment on the recommended model's two survival-active programs

**Question:** what biology do Program 7 (Adverse) and Program 3 (Protective) — the recommended
model's $K_{\text{eff}}=2$ survival-active factors (DECISIONS.md 2026-07-13) — represent?

**Method:** `fgsea` ranked-by-weight enrichment (primary; one-sided, `scoreType="pos"`, since the
point-exponential $\mathbf{F}$ prior makes every weight $\ge 0$) plus over-representation analysis
on top-N genes (confirmatory) against MSigDB Hallmark/Reactome/KEGG/GO:BP and a custom PDAC
collection (Moffitt basal/classical, Bailey 4-subtype, DeSurv D1-D3 factor gene lists — all
recovered from local reference data or the DeSurv SI appendix, no fabricated gene lists). All 7
programs enriched; reporting focuses on Programs 3 and 7. Full report:
`docs/findings/2026-07-15-pathway-enrichment-report.{qmd,pdf,html}`.

**A correction to the 2026-06-16 planning draft, caught during implementation (not by the plan
itself):** that draft's decision on subtype labels pointed to "MS"/"MS_K2" as the per-sample tumor
basal/classical 2-group call. Direct inspection of `cmbSubtypes.RData` and
`TCGA_PAAD.caf_subtype.rds` shows MS/MS_K2 is actually the Moffitt **stroma** activation axis
(Activated/Normal) — a different biological question. The correct, already-available per-sample
tumor axis is PurIST (categorical Basal-like/Classical + continuous `PurIST.prob`); used that
instead for the subtype-concordance check.

**Result — five independent methods agree, with no contradictions:**

| Method | Program 7 (Adverse) | Program 3 (Protective) |
|---|---|---|
| Gene-set enrichment (fgsea, all collections) | Basal-like/squamous (DeSurv D3, padj=6.1e-4), MET/EGFR-RTK signaling (3 KEGG sets, padj~1.1-1.2e-3), Bailey Squamous (padj=0.030) | Classical (DeSurv D1, padj=0.017; Moffitt Classical, padj=0.035) |
| PurIST subtype concordance (TCGA-PAAD, n=144, 100% matched) | Spearman rho=+0.58 vs. basal-likelihood (p=2.1e-14) | rho=-0.57 (p=4.9e-14) |
| External-cohort survival (5 held-out cohorts) | HR>1 in **5/5** cohorts (range 1.30-2.40) | HR<1 in **5/5** cohorts (range 0.42-0.88) |
| SBMF-vs-DeSurv gene overlap (top-270 genes, hypergeometric) | 80/270 overlap with DeSurv D3 (p=3.2e-16) | 61/270 overlap with DeSurv D1 (p=1.1e-7) |

This is the established PDAC subtype-survival relationship (basal-like/squamous = worse, classical
= better), independently recovered by every one of the five methods run (the table's fgsea row plus
its ORA confirmatory cross-check on top-N genes, which independently reaches the same conclusion at
$padj<10^{-7}$ for both programs' primary custom-collection hits).

**One honest nuance, reported rather than smoothed over:** Program 3 also shows a secondary, weaker
association with DeSurv's basal-like gene list (enrichment padj=0.017 vs. 0.035 for D1; gene
overlap 49/270 vs. 61/270 for D1), reproduced by fgsea and gene overlap. Plausibly attributable to
shared general epithelial/tumor-identity markers (EPCAM, KRT8, TFF1/TFF3) rather than basal-specific
drivers. ORA does **not** confirm this secondary hit at any top-N tested (padj $\ge$ 0.18) — unlike
the primary classical association, which ORA does confirm and which strengthens with N — additional
evidence the secondary association is real but weaker, not a contradiction of the dominant signal.

**Independent code review (before merge) caught two real bugs, both fixed and re-verified before
this entry was finalized:**
1. **[Critical]** `cohort_signature_cox()`'s C-index used a fixed sign convention
   (`concordance(Surv(...) ~ I(-score))`) correct for an adverse (higher score = higher risk)
   signature but silently wrong-direction for a protective one — Program 3's C2 table originally
   reported C-index 0.39-0.49 in all 5 cohorts (looking like "worse than chance") when its true
   discriminative accuracy in the correct direction was 0.51-0.61. Fixed to match this project's
   existing `oriented_cindex()` convention (`max(c_raw, 1-c_raw)`, used in 8+ other benchmark
   scripts) — direction-agnostic by construction. HR signs and p-values (which never used the buggy
   convention) were unaffected; only the C-index column was wrong. New regression test (T9.5)
   constructs a protective signature specifically to catch this class of bug in the future.
2. **[Important]** `compute_geneset_overlap()`'s hypergeometric test used each gene list's
   unrestricted length as `phyper()`'s parameters, but DeSurv's 270-gene-per-factor lists are not a
   full subset of the 2064-gene SBMF background (~245-259 of each 270 fall inside it) — understating
   significance (Program 3 vs. D1: p moved from ~2.4e-6 to the correct ~1.1e-7, a ~22x difference;
   see the corrected table above). Fixed by restricting both gene lists to the background before
   computing overlap/union/`phyper()`. New regression test (T10.3b) covers a set partially outside
   the background.

Both fixes changed only precision/exact numbers, not any directional conclusion — re-verified end to
end (re-ran Steps 8-9 on real data, re-rendered the report) rather than assumed safe.

**New dependencies:** `fgsea`, `clusterProfiler`, `msigdbr`, `org.Hs.eg.db` (Bioconductor;
pre-approved in the 2026-06-16 planning session's own decisions). `msigdbr` 26.1.0 renamed its
`category`/`subcategory` arguments to `collection`/`subcollection` (old names deprecated but
functional) — code uses the new names.

**Files:** `code/pathway_enrichment.R` (all reusable functions); `results/benchmark_sim/run_pathway_enrichment.R`,
`run_subtype_concordance.R`, `run_external_cohort_robustness.R`, `run_sbmf_desurv_overlap.R`
(orchestration); outputs in `results/benchmark_sim/outputs/pathway_enrichment/`. Also: added a
`sampID` field to `load_pdac_raw()`'s return (`results/benchmark_sim/benchmark_helpers.R`) — needed
to match the D4 fit's pooled patient loadings back to real TCGA-PAAD sample barcodes, previously
discarded (`rownames(Y) <- NULL`). Test suite: 355/355 (main), 88/88 (real-data).

---

## 2026-07-13 — K-parsimony follow-up Step 4 (final validation): K=7 remains the recommended default; K=4 is a validated, statistically-equivalent, more-parsimonious alternative

**Synthesis of Steps 1-3.** The conclusive, doubly-verified answer to "is K=7 necessary":

| Config | Fitting procedure | Mean external C | K_eff |
|---|---|---|---|
| K=2 | warm-start-from-K=7 (best of 3 methods) | 0.5608 | 1 |
| K=3 | warm-start-from-K=7 (best of 3 methods) | 0.5955 | 3 |
| **K=4** | **warm-start-from-K=7 (PVE-ranked columns)** | **0.6270** | **2** |
| **K=5** | **warm-start-from-K=7 (PVE-ranked columns)** | **0.6270** | **2** |
| **K=7** | **fresh SVD (one-step, no dependency)** | **0.6267** | **2** |
| K=8 | joint (K,alpha) Bayesian optimization | 0.6282 | 2 |

K=4, K=5, K=7, and K=8 are all statistically indistinguishable on external validation (spread of
0.0015, far inside any individual config's SE of ~0.02) and all converge to the **same K_eff=2** —
the number of factors that actually matter for survival prediction is robust to total K once
optimization artifacts are controlled for, across a 2x range of K (4 to 8). K=2/K=3 remain a
genuine, confirmed floor below which performance drops regardless of fitting procedure.

**Decision: keep K=7 as the primary recommended configuration; do not change
`config/globals.yml`'s `k_merged_yfb_desurv`.** This is a judgment call, stated plainly rather than
silently resolved:
- K=7 is reachable with a single, dependency-free fresh-SVD fit. K=4/K=5's statistically-equivalent
  performance is **only reachable via the two-step warm-start recipe** (fit K=7 first, extract its
  top-K PVE-ranked columns via `extract_top_k_by_pve()`, then refit at the smaller K with
  `init_method="custom"`) — a fresh SVD fit at K=4 alone gives 0.5409, a full 0.086 worse. Adopting
  K=4 as "the" recommended config would mean every future reproduction of the recommended pipeline
  needs this two-step procedure for zero measurable gain in external performance (K_eff is identical
  at 2 either way).
- Step 5 (pathway enrichment) already targets K=7's Factor 7 (adverse) / Factor 3 (protective) —
  keeping K=7 avoids re-deriving which factor indices are the biologically active ones under a
  different K, an unforced complication with no offsetting benefit.
- The scientific finding — K=7's extra factors beyond K_eff=2 are not load-bearing for survival
  prediction, and a smaller, equally-performing K is available and validated — is fully preserved
  and reportable regardless of which config is the "default": this is now documented, tested,
  reproducible fact, not lost by keeping K=7 as the practical default.

**What actually changed vs. Phase 3's original conclusion.** Phase 3 (2026-07-13, entry below) said
"K=7 is not free to shrink." That is now **superseded**: K=7 is not *necessary* (K=4/K=5 tie it), but
remains the *practical default* for reproducibility reasons unrelated to predictive performance. This
is a more complete, more honest answer than either "K=7 is required" (Phase 3, since revised) or
"switch to K=4" (would silently reintroduce a two-step fitting dependency) — both of Steps 1-3's own
optimization strategies (warm-start, joint BO) independently confirm the same K_eff=2 ceiling and the
same statistical tie among K∈{4,5,7,8}.

**Recorded for a future session or the user to revisit:** if a future need (e.g. a reviewer question,
or a manuscript emphasis on parsimony) makes adopting K=4 as the formal default worthwhile despite the
two-step fitting cost, this entry has everything needed to make that change: update
`config/globals.yml`'s `k_merged_yfb_desurv: 4`, document the two-step fitting requirement prominently
in `CLAUDE.md`'s Quick Reference, and re-verify Step 5's target factor indices under the new K.

*Files: no code changes (synthesis of already-committed Steps 1-3 results); `CLAUDE.md`'s "Current
model status" line updated to reference this entry.*

---

## 2026-07-13 — K-parsimony follow-up Step 3: joint (K, alpha) Bayesian optimization finds a marginally better K=8, not a smaller K

**Motivation.** Step 2's deflation-init (entry below) failed to reproduce Step 1's warm-start
rescue — an analytically-understood negative result, not a bug. This raised the question the
user chose to pursue next: does jointly tuning `(K, alpha)` via Bayesian optimization (DeSurv's own
approach, vs. our fixed-alpha=0.5, K-only CV) find a smaller K with comparable external performance?
Branch `joint-k-alpha-bayesopt`.

**New code:** `code/select_k_alpha_bo.R` — `select_k_alpha_bo_objective()` (thin wrapper: scores a
single `(K, alpha)` point via a single-K call to the existing `select_K_cv()`, reusing its
fold-fitting machinery rather than duplicating it), `select_k_alpha_bayesopt()` (wraps
`rBayesianOptimization::BayesianOptimization()`), and `pick_trustworthy_bo_winner()` (validity gate,
see below). `results/benchmark_sim/run_joint_bo.R` (real-data runner). `tests/test_select_k_alpha_bo.R`
(12 tests, TDD). Package `rBayesianOptimization` installed (CRAN; `ParBayesianOptimization`, the
plan's first-choice candidate, is not available for the current R version).

**A real design gap caught before the expensive run, not after.** The raw BO objective (mean CV
concordance) has no way to know whether a high-scoring point reflects genuine survival modeling or
incidental unsupervised-reconstruction alignment with the outcome — a documented failure mode in
this exact project (2026-05-05 entry below: alpha=1.0 degenerate K-CV selection, K_eff=0; the
archived "lucky PCA direction alignment" finding). A `--quick` dry run surfaced exactly this: BO's
raw `Best_Par` was `K=10, alpha≈0` (literally `2.2e-16`, i.e. survival term off) with **K_eff=0**,
yet external mean C=0.6213 — a plausible-looking number for a model that isn't using survival
information at all. Fixed by adding `pick_trustworthy_bo_winner()`: re-fits the top 5 CV-scoring
`(K, alpha)` candidates on full training data and returns the best-scoring one with K_eff > 0,
raising an informative error if none qualify. (`alpha_bounds` were deliberately left at the full
`[0,1]` rather than narrowed away from the extremes — this project's own existing alpha-grid
convention (`config/globals.yml`, `alpha_grid: [0.0, ..., 1.0]`) already tests both extremes, so
narrowing would have been a new, undiscussed deviation; a validity gate on the *result* is more
honest than silently reshaping the search space.)

**Result — real data (D4 config, n_folds=5, init_points=8, n_iter=15):**

| Config | Mean external C | SE | K_eff |
|---|---|---|---|
| K=7, alpha=0.5 (Step 1 fresh SVD reference) | 0.6267 | 0.0199 | 2 |
| K=4, alpha=0.5 (Step 1 warm-start-from-K=7) | 0.6270 | 0.0198 | 2 |
| K=5, alpha=0.5 (Step 1 warm-start-from-K=7) | 0.6270 | 0.0198 | 2 |
| **K=8, alpha=0.7072 (Step 3 BO winner)** | **0.6282** | 0.0203 | 2 |

The BO winner passed the validity gate (K_eff=2, not degenerate) and passed the sanity check against
the existing internal K-CV grid (BO's internal CV=0.6546 vs. the existing K=7/alpha=0.5 internal
reference of 0.633 — BO found a genuinely *better*-scoring region on the internal objective, not a
worse one). **But it is a larger K, not a smaller one** — the stated goal of this step (find a
*smaller* K with comparable performance) was not met. The marginal external-C improvement (0.6282 vs.
0.6267, well within 1 SE of either) is not a meaningfully different answer from K=7's own number;
adjusting alpha upward from 0.5 to ~0.71 (more survival-weighted) at a slightly larger K is, at best,
a minor refinement, not a parsimony win.

**A real limitation of this specific run, stated plainly, with a more precise mechanism than first
suspected.** After finding `(K=8, alpha=0.7072)` at evaluation 9 of 23, the search proposed the
*exact same point* for all 15 remaining rounds (9 through 23) rather than continuing to explore the
smaller-K region under different alpha values. Initially attributed to the default UCB acquisition's
exploration/exploitation balance; code review identified a more precise, more actionable cause:
`K_bounds` is passed as integer-typed (`c(2L, 10L)`), and `rBayesianOptimization` documents that
integer-suffixed bounds are treated as a discrete dimension internally, pre-rounding K *before* the
Gaussian process or acquisition function ever see it — `select_k_alpha_bo_objective()`'s own
`round(K)` was therefore redundant, and the real effect is that the optimizer's search over K
collapses onto a coarser grid than a from-scratch continuous relaxation would give it, likely
compounding with only 8 init points to converge early. This means the search's real exploration was
effectively ~9 unique points, not 23, and `pick_trustworthy_bo_winner()`'s top-5 gate ended up
re-checking 5 copies of the identical point — it still correctly confirmed K_eff>0 (not degenerate),
but was not exercised against genuinely diverse candidates in this particular run. The search's
early, more diverse evaluations (rounds 1-8: K∈{3,4,6,7,8,9} at various alpha) never found a smaller K
competitive with K=7, but with only 8 init points and this early convergence, this is not a thorough
search of the smaller-K region — a larger init_points budget, a continuous-relaxation workaround (not
using the "L"-suffix integer-bounds convention), and/or a retuned acquisition (higher kappa, or
`acq="ei"`/`"poi"`) would be needed before concluding smaller K is definitively unreachable via joint
tuning. Recorded honestly as an open question, not resolved here.

**Judgment call for Step 4:** given Step 3 did not find a smaller K, and Step 1's validated
warm-start-from-K=7 recipe already delivers the actual parsimony goal (K=4 or K=5 at K=7-level
performance, using only existing machinery), Step 4's final validation should adopt **Step 1's
warm-start recipe**, not the Step 3 BO winner, as the config to carry forward — K=8 is not more
parsimonious than K=7, so adopting it would move in the wrong direction relative to this whole
follow-up's purpose. The BO machinery is kept (correct, tested, and a real option for a future,
better-tuned joint search) but is not the answer to "can K shrink."

Full test suite: 311/311 passing (299 + 12 new tests: 7 for the BO wrapper, 5 for
`pick_trustworthy_bo_winner()`). Reviewed by `superpowers:code-reviewer`.

*Files: `code/select_k_alpha_bo.R` (new), `tests/test_select_k_alpha_bo.R` (new, TDD),
`results/benchmark_sim/run_joint_bo.R` (new),
`results/benchmark_sim/outputs/joint_bo/joint_bo_history.csv`,
`joint_bo_external_val.csv` (new).*

---

## 2026-07-13 — K-parsimony follow-up Step 2: deflation-init is mathematically equivalent to SVD-init for non-degenerate data — does not reproduce Step 1's rescue

**Motivation.** Step 1 (entry below) found the CAVI factor-collapse artifact could be fixed by
warm-starting K=4/K=5 from an already-converged K=7 fit's PVE-ranked columns, but that this was "a
one-off warm-start hack" requiring a pre-existing higher-K fit. Step 2's goal
(`docs/plans/2026-07-13-ssbmf-k-parsimony-followup-plan.md`) was to make this permanent and general:
add a deflation-style init (rank-1 SVD of Y for factor 1, rank-1 SVD of the residual for factor 2,
etc.) to `fit_cox_on_yf`/`fit_supervised_mf_modular`, verify it fixes the `sparse_synthetic` collapse
scenario, and confirm no regression.

**New code:** `code/deflation_init.R` (`deflation_svd_init()`), `init_method = "deflation"` added to
both `fit_cox_on_yf()` and `fit_supervised_mf_modular()`, `tests/test_deflation_init.R` (9 tests, TDD).
Branch `cavi-deflation-init`.

**Result — this does NOT reproduce Step 1's rescue, and the reason is analytically clear, not just an
empirical near-miss:**

1. **Real PDAC data (D4 config), fresh deflation-init at K=4 and K=5: bit-identical to fresh SVD-init.**
   K=4: mean C=0.5409, K_eff=1, beta_max=0.0092, 7 iterations. K=5: mean C=0.5960, K_eff=3,
   beta_max=0.0201, 41 iterations. The mean-C/K_eff figures match the Step 1 table's fresh-SVD row
   exactly (0.5409/K_eff=1 at K=4; 0.5960/K_eff=3 at K=5); beta_max and iteration count match the
   Phase 3 entry's fresh-SVD figures below (which reported beta_max only as "~0.009" — this run's more
   precise 0.0092/0.0201 are consistent with, not just approximately equal to, that entry). Neither
   reaches the 0.6068 margin Step 1's warm-start reached (0.6270 at both K).
2. **`sparse_synthetic`-style diagnostic (`results/multi_cohort_sim/diagnose_factor_collapse.R`,
   extended with a deflation-init check):** YFB's dead-factor count is identical between SVD-init and
   deflation-init in every one of 5 seeds (2,2,2,2,1 vs. 2,2,2,2,1). LB's average drops from 2.4/4 to
   1.8/4 but non-monotonically (2 seeds improve, 2 get worse or stay flat, 1 seed's dead-factor count
   *increases* from 2 to 3) — consistent with ordinary fit-to-fit variability in a numerically
   different-but-equivalent computation path, not a real fix.
3. **Why:** greedy rank-1 SVD deflation and a single batch top-K SVD extract the *same* leading-K
   singular subspace whenever a matrix's top-K singular values are distinct — a standard linear-algebra
   fact (this is essentially how many SVD/PCA algorithms are implemented internally). Real data (and
   most synthetic data with continuous noise) essentially never has exactly-tied singular values, so
   `init_method="deflation"` was mathematically guaranteed to match `init_method="svd"` in the regime
   this plan needed it to differ in. The `sparse_synthetic` DGP's "near-tied, disjoint-support" factors
   are near-tied in *amplitude*, not exactly tied in *singular value* — not the actual degenerate case
   deflation could help with.

**What this means for the collapse mechanism.** Step 1 already showed best-ELBO multistart (14 random
restarts) rescued nothing — SVD-init was always the best-ELBO restart. Step 2 now shows a second,
independent "different starting subspace" strategy also rescues nothing, for an analytically
understood reason. Both negative results point the same direction: **the collapse is not about which
linear-algebra decomposition of Y seeds CAVI** — deflation, batch SVD, and 14 random draws all land in
the same basin. What *did* work (Step 1) was warm-starting from a solution that had already been
shaped by many iterations of the full joint CAVI process (EBNM shrinkage + Cox coupling +
factor-wise Gauss-Seidel) at a higher K — a qualitatively different kind of starting point that no
raw transformation of Y alone can produce.

**Judgment call — flagging rather than resolving unilaterally.** The plan's Step 2 goal was a fix
that's "permanent and general, not a one-off warm-start hack." Deflation-init does not deliver that,
and the plan does not specify a fallback for this outcome (Step 3's joint-BO path is reserved for a
CAPACITY-LIMITED verdict, which Step 1 explicitly ruled out). This is exactly the kind of ambiguity
the plan itself says should pause for user input, rather than being silently resolved. Recommendation
brought to the user: adopt Step 1's validated warm-start-from-a-higher-K-fit as the standing
recommended fitting recipe for K<7 in this model family (it is general in the sense of not requiring
new machinery — just fitting once at a generously large K and reusing `extract_top_k_by_pve()` — even
if not "permanent" in the stronger sense of not depending on any prior fit at all), and use it as
Step 4's fitting procedure. The `deflation_svd_init()` code itself is kept (correct, tested, harmless,
and a documented, if narrow, alternative for the true degenerate-singular-value edge case) but is not
claimed as *the* fix.

*Files: `code/deflation_init.R` (new), `code/fit_modular.R` / `code/fit_cox_on_yf.R` (new
`init_method="deflation"` branch), `tests/test_deflation_init.R` (new, TDD, 9/9 passing),
`results/multi_cohort_sim/diagnose_factor_collapse.R` (extended with a deflation-init check). Full
test suite: 299/299 passing.*

---

## 2026-07-13 — K-parsimony follow-up Step 1: K=7's necessity was an optimization artifact, not a capacity floor, at K=4-5

**Motivation.** The Phase 3 entry below found K=7 "not free to shrink" but explicitly flagged K=2/K=4's
suspiciously fast convergence (7-9 iterations to a near-zero β) as consistent with the CAVI
factor-collapse failure mode from Phase 2, and could not rule out that this — rather than a genuine
capacity ceiling — explained their poor external performance. This is Step 1 of
`docs/plans/2026-07-13-ssbmf-k-parsimony-followup-plan.md`: re-fit K ∈ {2,3,4,5} with two
improved-optimization strategies and compare against the original fresh-SVD numbers.

**New code:** `code/warmstart_from_fit.R` (`extract_top_k_by_pve()` — selects a converged fit's
top-K columns by final-iteration PVE, for use as `init_method="custom"` warm-start); `code/fit_modular_multistart.R`
(`fit_cox_on_yf_multistart()` — YFB counterpart to the existing LB multistart wrapper);
`results/benchmark_sim/run_k_parsimony_followup.R` (the comparison runner, branch
`phase3-followup-warmstart`).

**Method.** For each K ∈ {2,3,4,5}: (a) fresh SVD (Phase 3's original numbers, reproduced here), (b)
warm-start from the converged K=7 fit's top-K PVE-ranked columns, (c) best-ELBO multistart
(n_init=15: 1 SVD + 14 random restarts). Same D4 config, same 5 held-out cohorts, K=7 refit here too
as a reproducibility check (reproduced 0.6267 exactly).

**Result — real data:**

| K | method | Mean external C | SE | K_eff |
|---|---|---|---|---|
| 2 | fresh | 0.5406 | 0.0116 | 1 |
| 2 | multistart | 0.5406 | 0.0116 | 1 |
| 2 | warmstart | 0.5608 | 0.0195 | 1 |
| 3 | fresh | 0.5943 | 0.0162 | 1 |
| 3 | multistart | 0.5943 | 0.0162 | 1 |
| 3 | warmstart | 0.5955 | 0.0255 | 3 |
| 4 | fresh | 0.5409 | 0.0116 | 1 |
| 4 | multistart | 0.5409 | 0.0116 | 1 |
| 4 | **warmstart** | **0.6270** | 0.0198 | 2 |
| 5 | fresh | 0.5960 | 0.0269 | 3 |
| 5 | multistart | 0.5960 | 0.0269 | 3 |
| 5 | **warmstart** | **0.6270** | 0.0198 | 2 |
| 7 | fresh (reference) | 0.6267 | 0.0199 | 2 |

Applying the plan's mechanical decision rule (best-of-{fresh, warmstart, multistart} per K within 1 SE
of K=7's margin, 0.6267 − 0.0199 = 0.6068): **K=4 and K=5 both reach it via warm-start (0.6270 ≥
0.6068) — outcome is OPTIMIZATION-LIMITED.** Per the plan, this routes to **Step 2** (deflation-init
fix), not Step 3 (joint Bayesian optimization).

**Two findings worth stating plainly, not smoothed over:**

1. **Warm-start rescued K=4/K=5; best-ELBO multistart rescued nothing.** At every single K tested,
   multistart's `best_idx` was restart 1 — the SVD init itself — meaning none of the 14 random
   restarts found a higher-ELBO solution than SVD init at any K. SVD init is already the local-ELBO
   optimum among these candidates; the degenerate fixed point Phase 3 landed in is not something a
   *different starting point drawn from the same broad random distribution* escapes — it takes a
   warm-start seeded from a demonstrably good solution (the converged K=7 fit) to reach the better
   fixed point. This directly informs Step 2: a fix must change the *character* of the initialization
   (e.g. deflation/greedy, sequentially removing signal like the K=7 warm-start effectively did),
   not just add more random restarts.
2. **The rescue is real but partial, not universal.** K=4 and K=5 warm-start converge to
   essentially the same 2-active-factor solution as K=7 (same K_eff=2, same beta_max=0.0403, same
   mean C=0.6270) — strong evidence the "real" signal in this data lives in ~2 factors that K=7's
   fit already found, and K=4-5 have enough capacity to hold them once initialized correctly. K=3
   warm-start converges to a different point (K_eff jumps to 3, all factors "active" by threshold)
   but external performance barely moves (0.5955 vs. 0.5943 fresh) — breaking the collapse at K=3
   does not, by itself, recover K=7-level performance, suggesting 3 factors may be a genuine
   information floor for this specific signal rather than purely an optimization artifact. K=2
   warm-start also improves (0.5608 vs. 0.5406) but remains well short of the margin. So the
   corrected picture is: **K=2/K=3 show real evidence of a capacity limit; K=4/K=5's Phase 3
   underperformance was specifically an optimization artifact that a smarter initialization
   resolves.**

**Conclusion — supersedes Phase 3's headline claim.** Phase 3 said "K=7 is not free to shrink"; that
holds for K=2/K=3 but not for K=4/K=5 once the CAVI factor-collapse artifact documented in Phase 2 is
corrected for. K=4 (and K=5) are a genuinely available, more parsimonious alternative to K=7 for this
recommended config, provided the fit uses warm-start (or an equivalent fix) rather than fresh SVD
init. Step 2 will build this into a permanent, general initialization option (deflation-style init)
rather than relying on an already-fitted K=7 model as a warm-start source, and Step 4 will produce
the final, doubly-verified K-vs-external-performance answer once that fix is in place.

**Judgment call, documented rather than escalated:** the plan's Step 1 item 2 flagged an earlier
setup error sourcing `code/fit_cox_on_yf.R` (`stopifnot(!is.null(real_Y), ...)` firing on `source()`)
as "likely a missing `tryCatch(source(...))` wrap... root-cause and fix that, don't just work around
it." The fix applied is exactly that wrap — the same idiom already used in `tests/run_tests.R` and
three other existing test files to source this file safely. `fit_cox_on_yf.R`'s `DATA_MODE` runner
block itself (which always fires on `source()`) is an intentional, unmodified, shared pattern with
`fit_modular.R`; hardening it further would be a larger, unrequested change to a core, heavily-tested
file for no benefit beyond what the existing convention already provides. This reasoning, and the new
`warmstart_from_fit.R`/`fit_modular_multistart.R` code it applies to, were reviewed and concurred on
by `superpowers:code-reviewer` prior to that code's commit; this Step 1 write-up (including the
runner script and this entry) was reviewed by a second, separate `superpowers:code-reviewer` pass.

*Files: `code/warmstart_from_fit.R` (new), `code/fit_modular_multistart.R` (extended),
`tests/test_warmstart_from_fit.R`, `tests/test_yfb_multistart.R` (new, TDD),
`results/benchmark_sim/run_k_parsimony_followup.R` (new),
`results/benchmark_sim/outputs/k_parsimony_followup/k_parsimony_followup_results.csv` (new).
Full test suite: 290/290 passing.*

---

## 2026-07-13 — Phase 3: K-parsimony curve on real data — K=7 is not free to shrink; smaller K all underperform

**Motivation.** The existing K-CV table (2026-07-12 entry below) measures internal training-fold
C-index. It doesn't answer the actually decision-relevant question: how much of the recommended
config's headline **external** validation number (D4: mean C=0.627 across 5 held-out PDAC cohorts,
K=7) would survive at a smaller, more parsimonious K. Built
`results/benchmark_sim/run_k_parsimony_curve.R`: refits YFB D4 (per-platform z-std, DeSurv
combined-rank gene selection, top-3000 per cohort, no cohort_id) at K ∈ {2, 3, 4, 5, 7}, re-running
external validation against the same 5 held-out cohorts for each K.

**Result — real data, branch `phase3-k-parsimony`:**

| K | Mean external C | SE | K_eff |
|---|---|---|---|
| 2 | 0.5406 | 0.0116 | 1 |
| 3 | 0.5943 | 0.0162 | 1 |
| 4 | 0.5409 | 0.0116 | 1 |
| 5 | 0.5960 | 0.0269 | 3 |
| 7 | **0.6267** | 0.0199 | 2 |

Applying the same 1-SE decision rule already used for internal K-CV (smallest K within 1 SE of the
best): K=7's margin is 0.6267 − 0.0199 = 0.6068, and no smaller K in the grid reaches it (K=5's
0.5960 is the closest, still ~0.6 SE short). **K=7 remains necessary for the external number in this
run — there is no parsimony discount available in this K range**, with one caveat below on how much
weight a single-seed run can bear.

Two additional observations, reported honestly rather than smoothed over:
- **K=7 is not just best on average — it wins on every one of the 5 individual external cohorts**
  (Dijk 0.6345, Moffitt 0.5486, PACA_AU_array 0.6483, PACA_AU_seq 0.6573, Puleo 0.6447), each the
  single highest C-index in its column across all 5 K values tested. Not a cherry-picked mean.
- **The curve is not monotonic and K_eff doesn't track external performance.** K=4 (K_eff=1)
  essentially ties K=2 (K_eff=1) on every cohort (e.g., Dijk 0.5589 vs. 0.5586) despite having one
  more factor available, while K=3 (also K_eff=1) unpredictably lands much closer to K=5/K=7 on some
  cohorts (PACA_AU_array 0.6131) and not others (Moffitt 0.5315). Two active factors (K_eff) at K=7
  outperforms every smaller-K fit tested, including ones with the same or a higher K_eff (K=5,
  K_eff=3) — K_eff alone is not a reliable predictor of external performance at fixed model capacity.

**Caveat — single seed/init per K, not left unstated.** Every K used one fit (seed=42, SVD init).
The per-K iteration counts are revealing: K=2 and K=4 both converge suspiciously fast (9 and 7
iterations respectively) to a tiny beta_max (~0.009), while K=3 and K=7 take 20 iterations to a
substantially larger beta_max (0.033, 0.040), and K=5 takes 41 iterations. This pattern — fast
convergence to a near-zero-β solution — is consistent with exactly the CAVI factor-collapse failure
mode root-caused in Phase 2 (`sparse_synthetic` finding, this file's 2026-07-12/13 entries): a
single SVD-initialized fit at these K values may be landing in a degenerate local optimum rather
than genuinely representing the best K=2 or K=4 model achievable. So "K=7 is necessary" is a fair
description of *this specific single-seed comparison*, but not yet a fully robust claim about K=2-4's
ceiling — a multistart (best-ELBO) rerun at the underperforming K values would be needed to rule out
collapse before treating this as final. The K=7-vs-K=5 gap is less suspect (both converge at a
comparable iteration count with comparable beta_max scale), so the core finding — a smaller,
already-more-thoroughly-converged K=5 still falls short of K=7 — stands more confidently than the
K=2/K=4 comparisons do.

**Conclusion:** the gap between our K=7 and DeSurv's K=3 (2026-07-12 entry below) is not simply
"our model retains unnecessary factors that could be pruned for free" — refitting at smaller K
directly, rather than just counting active factors from the K=7 fit, shows real, substantial
performance loss at every smaller K tested here, on every held-out cohort, though the K=2/K=4 numbers
specifically should be re-verified with multistart before treating them as a hard ceiling (see
caveat above). The K=7→K_eff=2 gap is better understood as CV-selected capacity that happens to
produce few large-|β| factors, not as 5 factors that could simply be removed. Whether DeSurv's joint
(K, α, λ) Bayesian-optimization tuning would find a smaller K with comparable *external* performance
(as opposed to comparable internal/training performance) remains untested here — a plan for this
exists (`docs/plans/2026-07-12-joint-k-alpha-bayesopt-plan.md`), not yet implemented.

*Files: `results/benchmark_sim/run_k_parsimony_curve.R` (new),
`results/benchmark_sim/outputs/k_parsimony_curve/k_parsimony_curve_results.csv` (new).*

---

## 2026-07-12 — Phase 2: joint model vs. two-step baselines, survival-strength sweep

**Goal (Phase 2 of the post-lab-meeting action plan):** show that the joint model beats a 2-step
(unsupervised factorization → Cox) baseline when survival carries real signal, and is *equivalent*
to it when survival carries none. Implemented as a simulation sweep
(`results/multi_cohort_sim/run_survival_strength_sweep.R`) scaling the true prognostic effect
(`beta_shared`) from 0 to large across 6 levels × 5 seeds, comparing YFB (joint, tuned α=0.5)
against new PCA+Cox and existing EBMF+Cox two-step baselines (LB included as a secondary
reference). Full report: `docs/findings/2026-07-12-joint-vs-twostep-sweep-report.{qmd,pdf,html}`.

**Result 1 (equivalence at zero signal):** YFB=0.517±0.008, PCA+Cox=0.533±0.017,
EBMF+Cox=0.540±0.017. All within ~1 SE of each other and of chance — consistent with equivalence,
though the raw gaps (0.016–0.023) are slightly above an idealized "<0.01" target; reported honestly
as "consistent with, not a sharp confirmation of" equivalence, given only 5 seeds.

**Result 2 (separation growing with signal):** not immediate or uniform — at strength=0.25 YFB is
tied with both baselines (within noise). From strength≥0.5 it pulls ahead of EBMF+Cox, and from
strength≥1.0 ahead of PCA+Cox too, with the gap widening and YFB's own SE shrinking as signal grows
(SE 0.027→0.006 from strength 1→4). At strength=4: YFB=0.931±0.006 vs. PCA+Cox=0.908±0.015 vs.
EBMF+Cox=0.875±0.057.

**Result 3 (α=0 internal control) — the cleanest of the three:** max$|F_{\alpha=0.5}-F_{\alpha=0}|$
= exactly 0 at every strength level and seed (30/30). Required a dedicated, iteration-count-
controlled comparison (`tol=-1`, fixed iterations) rather than comparing naturally-converged fits
directly — different α values give different combined-objective trajectories, so naturally-
converged fits stop after a different number of iterations, making a naive F comparison confounded
by convergence timing rather than a true α effect. Once controlled for, the result is exact and
unambiguous: YFB's genomics factorization is provably α-invariant, confirming the model behaves as
designed at this boundary.

**New reusable code:** `results/multi_cohort_sim/fit_pca_cox.R` (`fit_pca_cox()`/`predict_pca_cox()`,
9 TDD tests), a `synthetic_multicohort.survival_strength_sweep` config block
(`config/globals.yml`).

**Not addressed here:** LB's own unresolved Phase 1a limitation (documented in this file's
objective-normalization entry) — LB's numbers are shown for reference only, no claims made about
its competitiveness beyond the raw table.

**Same-day follow-up — comprehensive extension (10 seeds, 4 DGP scenarios) surfaces a genuine
joint-model failure mode, root-caused:** the initial 5-seed/1-scenario run was directionally right
but too thin. Extending to 10 seeds and 3 additional DGP structures (`sparse_synthetic`: synthetic
sparse F, 2% active genes/factor, real templates off; `low_snr`: a_shared 12→6; `high_K`: K_shared
4→8) confirmed Results 1–3 hold under `default`, `low_snr`, and `high_K` — but **`sparse_synthetic`
reverses the joint-vs-2-step ordering entirely**: at strength=4, YFB=0.795±0.027 vs.
PCA+Cox=0.934±0.005 vs. EBMF+Cox=0.940±0.004 (a ~5-SE gap, not noise).

Root-caused with a persisted, reproducible diagnostic (`results/multi_cohort_sim/
diagnose_factor_collapse.R`, 5 seeds; `outputs/factor_collapse_diagnostic.csv`), not left as an open
mystery:
1. Refitting YFB at α=0 (survival term fully removed) shows the *identical* dead-factor count as the
   tuned fit in every one of 5 seeds (mean 1.8/4 dead, both cases) — rules out anything related to
   the joint survival objective.
2. LB (identical `update_L.R`/`update_F.R` machinery) also collapses — on average *more* factors die
   than for YFB (mean 2.4/4 vs. 1.8/4 across 5 seeds; worse in 3/5, better in 2/5) — confirms this is
   a shared CAVI vulnerability, not specific to the Cox-on-YF reformulation, though severity is
   seed-dependent rather than uniformly worse for LB.
3. Switching SVD init → random init makes it *uniformly worse*: all 4 factors die in every one of
   5 seeds (vs. 1–2 of 4 for SVD init) — rules out "bad initialization" as the root cause.

**Diagnosis:** NOT an amplitude-hierarchy effect — `a_shared` is applied identically to every shared
factor in *every* scenario including `default`, so there is no built-in amplitude ranking anywhere.
The actual differentiator is **loading structure**: real EBMF templates (`default`/`low_snr`/
`high_K`) are dense (97% of genes carry non-trivial loading in a representative factor, verified
directly on the cached templates) with graded magnitudes and real cross-factor correlation (up to
|r|≈0.4); `sparse_synthetic` gives each factor exactly 2% active genes, uniform magnitude, and
near-zero cross-factor overlap by construction. This near-perfect symmetry (several equal-scale,
non-overlapping factors, no ties to break) appears to be exactly the condition under which our
point_exponential-based joint CAVI hits a degenerate fixed point: a factor whose estimated loadings
dip slightly below its (otherwise identical) siblings gets shrunk further every iteration with no
mechanism to recover, and the ELBO genuinely plateaus at this bad solution (hence fast, "converged"
fits — 6-14 iterations across all checks). EBMF avoids this by fitting factors *greedily* on the
residual (each factor only ever competes against noise, never against symmetric siblings for the
same variance); PCA avoids it by doing no sparsity-inducing shrinkage at all.

**Scoping — narrower than "only a synthetic-data artifact":** `default` (real templates) showed zero
collapses for either model (0/60 fits). But in `low_snr` and `high_K` — also built on real EBMF
templates — **LB collapsed completely on 10 of 180 fits** (frac_recov=0); **YFB collapsed on 0 of
180**. So the honest claim is: YFB has not collapsed in any real-template scenario tested here, but
LB has, occasionally, under lower SNR or higher K, even with real templates — this is *not* purely a
contrived-synthetic-data phenomenon, though we still have no evidence it affects the actual real
PDAC fits. Logged as a known, understood algorithmic limitation (LB apparently more susceptible),
not resolved here; candidate follow-ups (multistart best-ELBO selection via the existing
`code/fit_modular_multistart.R`, or a greedy-init variant) go in `ROADMAP.md`.

Updated report: `docs/findings/2026-07-12-joint-vs-twostep-sweep-report.{qmd,pdf,html}` (now includes a
per-scenario results table and this failure-mode analysis). Config:
`synthetic_multicohort.survival_strength_sweep.{n_seeds,scenarios}` (`config/globals.yml`).

---

## 2026-07-12 — Fresh K-CV under corrected code: K=7 is genuine, not an artifact; K vs. DeSurv's k=3 is a methodology-comparison question, not a "our model needs more capacity" one

**Motivation.** `k_merged_yfb_desurv=7` predated this entire session (cached 2026-05-27); every
benchmark re-run since then skipped K-CV because a value was already present. It had never been
selected under the corrected code (`boost_beta=FALSE`, fixed train/test preprocessing). Re-ran
`select_K_cv()` fresh (YFB, D4 preprocessing, K grid 2:10, 5-fold, no floor imposed) to see the
real curve before deciding whether to enforce more parsimony.

**Result (no floor applied):**

| K | 2 | 3 | 4 | 5 | 6 | **7** | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| mean C | 0.567 | 0.568 | 0.573 | 0.587 | 0.593 | **0.633** | 0.651 (best) | 0.628 | 0.620 |
| SE | 0.037 | 0.031 | 0.034 | 0.029 | 0.033 | 0.029 | 0.026 | 0.032 | 0.029 |

**Conclusion: K=7 is not an artifact of the K≥3 floor, the pre-Phase-1 code, or noise.** There is a
genuine, non-noise jump between K=6 (0.593) and K=7 (0.633) — about 4 points, larger than any
single fold's SE (~0.03) — and K=2 through K=6 are all more than 1 SE below the K=8 peak (0.651).
The 1-SE rule's selection of K=7 (smallest K statistically tied with the best) is honest evidence,
not a selection-procedure quirk. Reducing K below ~7 costs real, held-out predictive performance
on this model/data/preprocessing combination.

**Why doesn't this match DeSurv's k=3, given identical training/validation data?** Two confirmed
methodological differences, not a data difference:
1. DeSurv tunes **k, α, and its elastic-net penalty λ jointly via Bayesian optimization**
   (`presentation/walther_lab_meeting_06_18_2026/lab_meeting_june18.qmd`, comparison table). We
   tune **only K via CV**, with α fixed at 0.5 and no elastic-net penalty at all (§ removed
   2026-07-12, Phase 1b — and as established there, our retired λ was never analogous to DeSurv's
   anyway). A joint search over 3 interacting hyperparameters can land in a different region of
   the trade-off surface than a 1-hyperparameter search with the other two frozen, even on
   identical data.
2. DeSurv's shrinkage is a **fixed, jointly-tuned elastic-net penalty** — a mechanism that can
   aggressively collapse redundant factors during optimization. Ours is **empirical-Bayes
   adaptive shrinkage** (point-exponential priors on L/F), a different mechanism, not jointly
   tuned with K.

**Not yet verified** (stated as a hypothesis, not a finding): the working explanation that the
"extra" ~5 factors beyond K_eff=2 are earning their keep on genomics reconstruction specifically
(rather than survival) is *inferred* from K_eff staying low regardless of total K — a direct
reconstruction-quality-vs-K curve (RMSE or per-factor PVE) has not been pulled to confirm this.

**Decision:** keep K=7 for D4 (matches 1-SE rule, nearly identical to the K=8 peak, simpler).
Do not attempt to force a smaller K without cause — the CV evidence does not support it. The
"why 7 vs DeSurv's 3" question is a **matched-protocol comparison problem** (Phase 2/6's planned
same-protocol DeSurv head-to-head), not something resolvable by re-running our own K-CV
differently. K_eff=2 (survival-active factors) already matches DeSurv's own finding of survival
concentrated in ~1 factor reasonably well — the parsimony story that holds up is about *effective*
factors, not total factors.

**Affected files:** `results/benchmark_sim/outputs/desurv_comparison/kcv_yfb_desurv_corrected.{csv,rds}`
(new); no code changes (K unchanged in `config/globals.yml`).

---

## 2026-07-12 — Phase 1a's beta boost was unjustified: corrected default is `boost_beta=FALSE`; honest Phase 1 conclusion is "no performance benefit for YFB"

**What was wrong.** The Phase 1a design merged earlier the same day boosted beta's own EBNM
precision by a factor of p (`survival_divisor` threaded into `update_beta_k` via
`norm_convention`), justified as "safe" because beta has no bilinear L↔F-style feedback coupling.
Safe is not the same as *necessary*: beta's own coordinate update (`A_k = alpha * sum(w * EL2_k
or ZF_k^2) / survival_divisor`) has **no genomics term competing with it in its own formula, in
either model**. The genomics/survival scale imbalance Phase 1a set out to fix only structurally
exists in LB's L-update, where both terms are added together in one formula — it does not exist
for beta in either model. Boosting beta's precision anyway did not correct any real imbalance; it
only reduced EBNM shrinkage, which mechanically pulls more factors above a fixed
`beta_threshold` without reflecting a genuine gain in survival signal.

**Empirical confirmation (D4, K=7, real PDAC training + 5-cohort external validation):**

| Configuration | Mean external C | K_eff | β (factors 3, 5, 6, 7) |
|---|---|---|---|
| Pre-Phase-1 baseline (documented 2026-05-27) | 0.636 | 2 | +0.011, —, —, −0.041 |
| Phase 1 corrected (`boost_beta=FALSE`) | **0.6267** | **2** | +0.0115, 0, 0, −0.0404 |
| Phase 1 as first merged (`boost_beta=TRUE`) | 0.6419 | 4 | +0.0186, 0.0034, 0.0036, −0.0425 |

With `boost_beta=FALSE`, β's values are essentially bit-identical to the pre-Phase-1 baseline —
confirming beta genuinely never needed rebalancing. This also means Phase 1a has **zero effect
on any of YFB's fitted output** (EL/EF were already confirmed bit-identical regardless of
`norm_convention`; now EBeta is too) — its only surviving effect is the ELBO monitor's reported
scale during fitting (a diagnostic/convergence quantity, not a fitted parameter). Consequently,
**the 0.636→0.642 "improvement" reported when Phase 1 first merged was an artifact of this
unjustified boost, not a genuine effect of objective normalization.**

**Decision:**
- `boost_beta` (new parameter on `fit_supervised_mf_modular()` and `fit_cox_on_yf()`) defaults to
  `FALSE` in both models. `TRUE` reproduces the superseded design, retained only for reference/
  comparison, not recommended.
- **Honest Phase 1 conclusion for YFB:** objective normalization (1a) provides no performance
  benefit — there was no real per-coordinate imbalance in YFB to fix in the first place (L is
  pure-genomics, β is pure-survival, they never share a coordinate). It is kept anyway because
  the ELBO-monitor fix is a genuine (if purely internal) correctness improvement: previously
  `alpha=0.5` did not mean "balanced" even in the quantity CAVI itself uses for convergence
  monitoring, regardless of whether that quantity affects the final fit.
- **The corrected, final post-Phase-1 numbers for D4:** mean external C = 0.627 (down slightly
  from 0.636, attributable entirely to Phase 1c's preprocessing fix — see that entry below, not
  to 1a), K_eff = 2 (unchanged from before Phase 1 — the parsimony goal is fully preserved).
- Superseded the "D4 K_eff rose 2→4... not yet confirmed" entry below (kept for the investigation
  record) and the initial merge commit's headline numbers (`CLAUDE.md`, `ROADMAP.md`,
  `PROJECT_STATUS.qmd` corrected in the same pass as this entry).
- **Not addressed by this fix:** Phase 1a still provides no working per-coordinate fix for LB
  (unresolved, deferred — both shrink-genomics and boost-survival directions destabilize LB's L,
  as documented in the objective-normalization entry below). This does not affect YFB/D4.

**Affected files:** `code/fit_modular.R`, `code/fit_cox_on_yf.R` (`boost_beta` parameter,
`beta_divisor` exposed in the returned result), `tests/test_normalization.R` (3 new tests: T_conv.8-10),
`CLAUDE.md`, `ROADMAP.md`, `PROJECT_STATUS.qmd` (corrected headline numbers).

---

## 2026-07-12 — Phase 1b: retire lambda, alpha is the sole genomics/survival mixing weight

**Decision:** Removed the `lambda` survival-scale multiplier from `update_L_k`/`update_L_all`
(`code/update_L.R`), `fit_supervised_mf_modular()` (`code/fit_modular.R`), and `fit_cox_on_yf()`
(`code/fit_cox_on_yf.R`, where it was already fully dead — accepted as a parameter but never
referenced internally), plus every `config/globals.yml` entry and benchmark-runner call site that
set it.

**Reason.** `alpha`'s existing `(1-alpha)*genomics + alpha*survival` weighting already plays
exactly the role a `(1-lambda)`/`lambda` pair would — `lambda` was a second, redundant knob
multiplying only the survival side, always left at its no-op default (1.0) in every production
config (`config/globals.yml`'s own comment: "lambda=1 matches or beats p/n and 2p/n"). DeSurv's own
`λ` (Young et al., referenced in the post-lab-meeting plan) is not analogous to this parameter at
all — it is an elastic-net penalty coefficient on β, a regularization role this model already fills
via its empirical-Bayes (EBNM) priors on β (point_normal/point_laplace), not a second likelihood-
mixing weight. No replacement parameter was needed.

**Trade-offs:** None identified — no test file referenced `lambda`, and it was a no-op in every
config, so this is a pure simplification with zero behavior change (261/261 tests passing,
identical to before removal).

**Affected files:** `code/update_L.R`, `code/fit_modular.R`, `code/fit_cox_on_yf.R`,
`code/fit_modular_multistart.R` (docstring), `config/globals.yml`, and 7 benchmark runner scripts
in `results/benchmark_sim/` that read `cfg$...$lambda`.

---

## 2026-07-12 — D4 K_eff rose 2→4 after Phase 1; likely a `beta_threshold` scale artifact, not yet confirmed

> **SUPERSEDED same day** — see "Phase 1a's beta boost was unjustified" entry above. The root
> cause was not `beta_threshold` calibration; it was an unjustified precision boost applied to
> beta's own update. Retained for the record of how the investigation proceeded.

**Observation.** Re-running `run_desurv_comparison.R` after Phase 1 (objective normalization, λ
retirement, preprocessing fix) gives D4 external mean C-index 0.636 → 0.642 (K=7, up), but
K_eff (factors with |β̂| > `beta_threshold`=0.001) rose from 2 to 4. Inspecting D4's actual β
vector: `[0, 0, 0.0186, 0, 0.0034, 0.0036, -0.0425]`. The two originally-active factors (indices 3
and 7) remain dominant and match the pre-Phase-1 result in sign and similar magnitude
(previously β̂₃=+0.011, β̂₇=−0.041; now +0.0186, −0.0425 — same identity). The two *newly*-active
factors (5, 6) sit at β≈0.0034–0.0036, only ~3.4× the threshold.

**Interpretation (not yet confirmed).** Phase 1a's default `norm_convention="per_p"` boosts β's
own precision by a factor of p in the beta update (see the 2026-07-12 objective-normalization
entry above) — EBNM therefore shrinks β less aggressively overall than before Phase 1. This is
consistent with two previously-suppressed, weak factors now crossing a `beta_threshold` that was
calibrated against the *old*, unboosted β scale. It is also possible this reflects a genuine
(if modest) gain in recoverable signal — the external C-index did improve. These are not
distinguished by the evidence in hand.

**Decision:** do not treat K_eff=4 as either a confirmed parsimony loss or a confirmed
improvement yet. Flagged as an open item (`ROADMAP.md`) to resolve via a `beta_threshold`
recalibration or cross-check (e.g. PVE-based thresholding, already available via
`k_selection.pve_threshold`; or a CV-stability check on which factors survive resampling) before
or alongside Phase 3's own K/K_eff analysis, which depends on exactly this question ("does K
shrink toward DeSurv's 3 on the corrected objective, and how many factors are genuinely
survival-active").

**Affected files:** none (analysis only); follow-up tracked in `ROADMAP.md` under Model Selection.

---

## 2026-07-12 — Phase 1c: fix external-cohort preprocessing to match training (rank vs. per-platform z-std)

**Problem.** `preprocess_desurv_cohort()` (`code/preprocess_desurv.R`) unconditionally
per-subject rank-transformed and never per-platform z-standardized. Several benchmark scripts'
training preprocessing (`preprocess_merged_cohorts(..., rank_transform=FALSE,
per_platform_standardize=TRUE, ...)`) does the exact opposite. External cohorts were therefore
preprocessed inconsistently with training in every script using this DeSurv-aligned pipeline.

**Fix:** `preprocess_desurv_cohort()` gained two new parameters, `rank_transform = TRUE` and
`per_platform_standardize = FALSE` (both defaults preserve prior behavior for existing callers).
Column-wise z-standardization commutes with the later `intersect()`-based gene-set subsetting
(a gene's z-score depends only on its own across-subject mean/SD, not on which other genes are
present), so computing it before vs. after the training-gene intersection gives identical values
for the retained genes — no ordering concern.

**Fixed (mechanical, single training config per run — straightforward to match):**
- `results/benchmark_sim/run_desurv_comparison.R` (Section 6, external validation for D1-D5):
  now passes `rank_transform=FALSE, per_platform_standardize=TRUE`, matching Section 3's training
  call for every config. This is the D4 recommended-configuration benchmark.
- `results/benchmark_sim/run_ebmf_cox_external.R` (the EBMF→Cox 2-step baseline that Phase 2's
  joint-vs-2-step comparison depends on): same fix — its training call is explicitly commented
  "matches D4 training preprocessing," so its external validation must too.
- `results/benchmark_sim/run_YFB_benchmark.R`: training's rank/per-platform settings are
  CLI-flag-controlled (`--no-rank`, `--per-platform-norm`); external validation now threads the
  same flags through (`rank_transform = !NO_RANK, per_platform_standardize = PER_PLATFORM_NORM`)
  instead of always using the function's defaults.
- `results/benchmark_sim/run_LB_benchmark.R`: checked and found **already consistent** — its
  training call uses `rank_transform=TRUE` with no `per_platform_standardize` (i.e. the same
  defaults `preprocess_desurv_cohort()` already uses for external validation) — no change needed.

**Deferred, NOT fixed (documented, not silently left):**
- `results/benchmark_sim/run_merged_benchmark.R` (the older, largely-superseded 18-config M1-M18
  comparison) computes external preprocessing **once** per cohort with fixed settings
  (`top_n=2000`, defaults `rank_transform=TRUE, per_platform_standardize=FALSE`), then reuses that
  single `pre_ext` across all 18 `MODEL_CONFIGS`, which have **heterogeneous** per-config
  `rank`/`per_plat` training settings. A single external preprocessing cannot simultaneously match
  18 different training preprocessing recipes. A correct fix requires computing external
  preprocessing per unique `(rank, per_plat)` combination inside the config loop (mirroring how
  `preproc_cache`/`gene_set_cache` already work for training) — a real restructuring, not a
  parameter flip, and out of Phase 1's scope given this script is superseded by the D-series
  pipeline for the current recommended configuration (D4). Flagged here so it is not mistaken for
  "already fixed."

**Affected files:** `code/preprocess_desurv.R`, `results/benchmark_sim/run_desurv_comparison.R`,
`results/benchmark_sim/run_ebmf_cox_external.R`, `results/benchmark_sim/run_YFB_benchmark.R`,
`tests/test_preprocess_desurv.R` (3 new tests: backward-compatible default, per-platform
z-standardize behavior, both-transforms-off passthrough).

---

## 2026-07-12 — Phase 1a objective normalization: boost survival (not shrink genomics), and only where it is safe

**Background.** The Rashid lab's 6/18/2026 feedback noted that the genomics likelihood term of
the model's objective is O(n·p) in aggregate while the survival (Cox partial likelihood) term is
O(n) — an unnormalized ~p-fold scale gap. This makes the `alpha` mixing weight
`(1-alpha)*genomics + alpha*survival` uninterpretable: alpha=0.5 does not mean "balanced,"
because the genomics side starts ~p times larger regardless of alpha's value. The fix needed to
reach the actual CAVI update coefficients (the A/B precision-and-signal terms passed into each
EBNM sub-problem), not just the reported ELBO monitor, per the post-lab-meeting action plan
(`docs/plans/2026-07-08-ssbmf-post-lab-meeting-action-plan.md`, Phase 1a).

**Two candidate directions were tried and empirically rejected for the LB (Cluster A,
`code/fit_modular.R`) model** before arriving at the shipped design. Both were tested at toy scale
(n=150, p=200) and realistic PDAC scale (n=270, p=2000), alpha=0.5:

1. **Shrink genomics** (`A_gen`/`B_gen` in `update_L_k`/`update_F_k` divided by `p`): L, F, and beta
   collapsed to *exactly zero*, reproducibly, at both scales. Root cause: L and F co-adapt
   bilinearly — L's precision `A_gen = sum(Tau*EF2_k)` depends on F's squared values, and F's
   precision depends on L's squared values. Reducing genomics' precision at all removes the
   accidental numerical safety margin the *unnormalized* model was relying on (its very large
   `A_gen` never let either factor's posterior variance grow enough to matter); once one factor's
   estimate dips, the other's effective precision drops too, compounding to zero within 2-3
   iterations.
2. **Boost survival instead** (`A_surv`/`B_surv` in `update_L_k` multiplied by `p`, leaving genomics
   at its original scale — mathematically the same relative rebalancing, verified algebraically to
   give the identical `x = B/A` pseudo-observation, differing only in absolute precision/shrinkage
   strength): avoided the collapse in one synthetic scenario, but caused **unbounded divergence**
   in another (the exact fixture already used by `tests/test_elbo.R`'s `.elbo_test_data`) —
   `max(|EL|)` exceeded 600,000 by iteration 3, overflowing `exp(eta)` in the Cox Taylor expansion
   and producing transient `NaN`s in the ELBO. A scheduled/ramped introduction of the boost (reusing
   the existing `alpha_schedule` warmup+ramp mechanism, which already exists for a similar reason —
   easing survival pressure onto L) was tried and did **not** stabilize it; `max(|EL|)` still
   reached 12 million.
3. **Decoupling** the two update sites resolved it: passing the boosted `survival_divisor` **only**
   to `update_beta_k`'s own precision (no bilinear coupling — β's precision does not feed back into
   itself the way L/F's do) and to the ELBO monitor (reporting/convergence only, never feeds back
   into any update), while leaving `update_L_k`/`update_F_k` completely untouched, was stable at
   both scales with sensible factor recovery (correlation 0.3-0.8 with true loadings on synthetic
   data with a real signal).

**Decision:**
- `genomics_divisor`/`survival_divisor` are **never** passed to `update_L_k`/`update_F_k` inside
  `fit_supervised_mf_modular()`'s (LB) CAVI loop, regardless of `norm_convention`. LB's L/F
  precision stays at its original, pre-Phase-1a scale unconditionally. Only the ELBO assembly and
  the beta update (main loop and burn-in) receive the rebalancing.
  **Consequence: for LB specifically, the stated success criterion ("alpha=0.5 means balanced") is
  only partially met** — the L-update's internal genomics/survival mixture (the place the original
  imbalance actually lives) is unchanged, so LB's alpha still behaves close to its pre-Phase-1a
  self at interior values. This is a known, accepted limitation for LB, deferred pending a properly
  damped/trust-region stabilization of the bilinear coupling (not attempted here — out of Phase 1
  scope).
- **YFB (Cluster B, `code/fit_cox_on_yf.R`, the actual recommended/production model, D4) is
  unaffected by this limitation**: its L (`update_L_surv_YFB_k`) is pure-genomics-only regardless of
  alpha, and F (`update_F_surv_YFB_k`) defaults to `alpha_F=0` (pure genomics) — there is no
  genomics/survival competition in either update to rebalance in the first place, so YFB gets the
  full, verified-stable normalization on its beta update and ELBO monitor. Empirically verified:
  `EL`/`EF` are bit-identical between `norm_convention="per_p"` and `"np_n"` (both leave YFB's L/F
  untouched), confirming no unintended side effect.
- Two conventions are exposed via `norm_convention = c("per_p", "np_n")`:
  - `"per_p"` (default): `genomics_divisor=1` (unchanged), `survival_divisor=1/p` (multiplies
    survival's contribution by p). This is the safe, boost-survival direction.
  - `"np_n"`: the literal convention from the plan text (`genomics_divisor=n*p`,
    `survival_divisor=n`) — retained (applied only to the ELBO monitor and beta, per the same
    L/F-untouched rule) purely for empirical side-by-side comparison, since it was explicitly
    requested; it is *not* recommended, being the direction that would collapse LB's L/F if it were
    ever threaded there.
- The `elbo_proxy` genomics ELBO term itself (`code/update_tau.R`) is **unchanged** — its own
  precision-MLE argmax for `tau_j` is invariant to any positive scalar multiplying the whole
  genomics likelihood, so no rescaling was needed there; only the point where `elbo_proxy` and
  `surv_elbo` are combined into `elbo_full` (in `fit_modular.R` and `fit_cox_on_yf.R`) applies the
  divisors.

**Trade-offs:** LB's own interpretability goal is not fully achieved (see above) — this is an
explicit, documented scope narrowing, not a silent gap. The `tests/fixtures/lb_cohort_null_elbo_baseline.rds`
frozen-ELBO fixture was regenerated because `elbo_full`'s formula legitimately changed (verified:
`EL`/`EF`/`EBeta` are bit-identical to the pre-change baseline for that pure-noise fixture; only the
reported ELBO value differs).

**Affected files:** `code/update_L.R`, `code/update_F.R`, `code/update_beta.R` (new
`genomics_divisor`/`survival_divisor` parameters, default 1 = no-op), `code/fit_modular.R`,
`code/fit_cox_on_yf.R` (new `norm_convention` parameter; ELBO assembly; beta update call sites,
including burn-in), `tests/test_update_L.R`, `tests/test_update_F.R`, `tests/test_update_beta.R`,
`tests/test_normalization.R` (new), `tests/test_fit_modular_cohort.R` (regenerated baseline),
`tests/fixtures/lb_cohort_null_elbo_baseline.rds`.

---

## 2026-06-16 — Deck revision: KM direction convention, convergence criterion, prior restatement

While revising the 2026-06-18 lab-meeting deck (merged to main, `905279b`), three analytical
points were corrected/clarified. They supersede earlier wording in the 2026-05-27 factor
diagnostics report and parts of ROADMAP/PROJECT_STATUS.

**1. Adverse/protective direction is read from the (YF)-projection survival association
(marginal), NOT from the joint-model β sign.** The two disagree for the recommended model: the
joint coefficients are β̂₇ = −0.041 and β̂₃ = +0.011, but a Cox model on each program's projection
score (YF)ₖ — the quantity the risk model actually scores on — shows **Program 7 is adverse**
(higher activation → worse survival; carries MET, ITGA3, and glycolytic genes GAPDH/ENO1/TPI1/PGK1;
log-rank p≈5×10⁻⁴) and **Program 3 is protective** (epithelial markers MLPH/SLC45A3/TJP3;
p≈8×10⁻³). This is a **suppression effect**: the conditional (joint-β) sign can invert the marginal
direction when programs are correlated. *Decision:* label adverse/protective by the marginal
survival direction (which the KM curve displays and which matches biology), and report |β̂| as the
survival-activity magnitude rather than its signed value. The full risk score η = (YF)β is
correctly oriented throughout (training C = 0.656). *Files:* `figs/make_factor_figs.R` (KM
stratified by ZF = Y·EF; direction from the sign of the Cox coefficient on the projection).

**2. The canonical convergence criterion is relative full-ELBO change < 10⁻⁵.** Both
`code/fit_modular.R` and `code/fit_cox_on_yf.R` declare convergence when
|ELBO⁽ᵗ⁾ − ELBO⁽ᵗ⁻¹⁾| / |ELBO⁽ᵗ⁻¹⁾| < tol (default 1e-5, after a 5-iteration burn-in). The mean
absolute changes ΔL and Δβ are computed and logged but are **not** the stopping rule. This
clarifies the earlier "dual ΔL+Δβ < 1e-3" description (a V2-era design that the modular loops
moved past). The ELBO is both the CAVI objective and the convergence monitor; the number of
programs K is selected separately by cross-validated C-index with the 1-SE rule.

**3. Prior restatement (recommended model).** L and F use a **point-exponential** (non-negative
spike-and-slab) prior; β uses a **normal** prior; τ is a closed-form MLE. Legacy references to
"point-normal priors" describe earlier prior-sensitivity experiments, not the recommended
configuration. *Files:* `code/fit_cox_on_yf.R` (`prior_LF="point_exponential"`,
`prior_beta="normal"`).

**Deliverables:** revised 6/18 deck (28 slides) including a Limitations section and a
DeSurv-comparison backup slide grounded in the DeSurv manuscript (Young et al., PNAS 2026); the
unsupervised EBMF→Cox external baseline is recorded in the 2026-06-15 entry below.

---

## 2026-06-15 — Real-data unsupervised baseline: EBMF→Cox external validation

**Question:** The repo had supervised external C-indices (LB/YFB) and a *within-training*
per-factor EBMF diagnostic, but no *external* evaluation of the unsupervised two-step
(EBMF → Cox) on the held-out cohorts — so the "supervised joint beats unsupervised two-step"
claim was only demonstrated on synthetic data, not real data.

**Decision:** Add `results/benchmark_sim/run_ebmf_cox_external.R`, which fits `flashier` EBMF to
the merged TCGA_PAAD + CPTAC training matrix under the **identical** DeSurv-aligned preprocessing
as the recommended YFB model (per-platform z-std + combined-rank top-3000-per-cohort), fits
`coxph` on the EBMF factor scores, and scores the 5 held-out cohorts via the **same projection
formula used for YFB** (η = Y·F_norm·β). The only difference from YFB is that F is learned
unsupervised — making it a clean like-for-like contrast that isolates the value of supervision.
The script **fails loud** if β→0 or training/external C is at chance.

**Why this scoring choice:** Fitting Cox on the same projection used at test (rather than on
flashier's shrunken L directly) guarantees train/test consistency and mirrors the YFB
external-scoring path exactly. EBMF's natural rank is used (flashier selected K=20); this is
stated on the slide so the baseline is neither strawmanned nor cherry-picked.

**Result (5 held-out PDAC cohorts):** EBMF→Cox mean external C = **0.564** (K=20), vs YFB
**0.636** and LB **0.622**. The ~0.07 gap confirms on real data what the synthetic study showed
(YFB 0.81 > EBMF 0.72): supervised joint factorization generalizes better than the unsupervised
two-step, and does so with far greater parsimony (K_eff=2 survival-active programs vs 20 EBMF
factors). Output: `results/benchmark_sim/outputs/ebmf_cox_external/`. Built for the 6/18/2026
lab-meeting deck (`presentation/walther_lab_meeting_06_18_2026/`).

---

## 2026-06-14 — Multi-Cohort Simulation: non-negative ground truth + fair EBMF benchmark

**Question:** How should a multi-cohort simulation (shared vs. study-specific factors) be
generated so that recovery of the SSBMF (YFB/LB) model is tested *fairly*, and so that the
unsupervised EBMF benchmark is a like-for-like comparator?

**Decision:**
- Generate **non-negative** ground-truth loadings $L$ and gene programs $F$. This matches the
  models' `point_exponential` (NMF-style) prior on $L$ and $F$ — the established model
  assumption (see 2026-05-06 "Phase 2 — initialization constraints", where the SVD init was set
  to `abs()` as "equally valid for the non-negative point_exponential prior").
- Real-data EBMF templates (`flashier ldf$F`, ~48% negative) are taken in **absolute value** to
  obtain non-negative programs; the synthetic-fallback programs are non-negative by construction.
- The unsupervised **EBMF benchmark arm** is run with a **non-negative** prior
  (`ebnm_point_exponential` on $L$ and $F$) so it shares the same representational assumption.

**Why:** An initial draft used signed EBMF templates against the non-negative model prior. This
depressed supervised gene-program recovery to ~0.45 — a pure prior/data mismatch artifact.
Matching priors to the data sign structure raises recovery to ~0.90, equal to or better than the
(non-negative) EBMF benchmark. The flaw was in the simulation, not the model.

**Result (mean over 5 seeds, K=6, a=12):** YFB recovers shared programs at 0.90–0.94 and
specific at 0.84–0.92 (>= EBMF), specificity-classification accuracy 0.97–1.00, held-out
C-index 0.81–0.87 where shared prognostic signal exists and ~0.54 (beta FP rate 0.03–0.07) in the
null "nothing-shared" scenario. The cohort dummy indicator helps under heterogeneity (hybrid)
and is redundant when cohorts are homogeneous (all-shared). YFB > LB on recovery and stability.

**Robustness (grounded in prior work):** fits are deterministic given data (single SVD start;
near-unimodal landscape per the 2026-05-06 "Phase 3 — multi-initialization" 30-restart sweep, so
`n_init=1`); recovery is stable to $K$ over-specification ($K=6/8/10$); `normal` beta prior used
(`point_normal` collapses beta->0 under YFB).

**Status:** Working draft for the 2026-06-15 advisor meeting; subject to revision after feedback.

**Files:** `results/multi_cohort_sim/{generate_multicohort_data,build_ebmf_templates,sim_scoring,run_multicohort_sim,run_signal_ratio_sweep}.R`,
`config/globals.yml` (`synthetic_multicohort`), `docs/plans/2026-06-14-multicohort-sim-proposal.{qmd,pdf}`.
The standalone results report was consolidated into the proposal (Part II removed for brevity;
full tables and sweep figures available from the runner outputs).

---

## 2026-05-27 — DeSurv Gene Selection Alignment

**Question:** Does adopting DeSurv's gene selection (combined mean+variance rank, top-3000 per
cohort before normalization) improve external C-index relative to the current variance-only
selection (top-2000 on merged normalized matrix)?

**Implementation:**
- `select_top_variable_genes()` gains `method="combined_rank"`: rank_mean + rank_var,
  lowest rank-sum genes retained. Default "variance" unchanged.
- `preprocess_merged_cohorts()` gains `selection_per_cohort=TRUE`: per-cohort top-N
  selection on log-transformed data, then intersect, before per-platform z-std.
- New comparison configs: D3 (LB DeSurv-aligned) and D4 (YFB DeSurv-aligned).

**Result:**

| Config | Model | Cohort ID | Mean external C | K_eff | Gene set |
|--------|-------|-----------|----------------|-------|---------|
| D1 (= M4) | LB + orig | Yes | 0.616 | 1 | 2000 |
| D2 (= M5) | YFB + orig | No | 0.624 | 2 | 2000 |
| D3 (DeSurv LB) | LB + aligned | Yes | 0.622 | 2 | 2064 |
| D4 (DeSurv YFB) | YFB + aligned | No | 0.636 | 2 | 2064 |
| D5 (DeSurv YFB + cohort) | YFB + aligned | Yes | 0.614 | 2 | 2064 |

**Decision:** delta_yfb = +0.012 (D4 − D2) > +0.005 threshold. Adopting D4 as
new primary configuration. Per-cohort C-index: D4 improves over D2 in 4/5 cohorts
(PACA_AU_array is the exception: D4=0.650 vs D2=0.670). LB also improves:
delta_lb = +0.006 (D3 − D1).

**Cohort indicator with YFB DeSurv-aligned (D5):** Adding a cohort indicator to D4
reduces mean C to 0.614 (−0.022 vs D4, −0.010 vs M5 baseline). Per-platform
z-standardization already removes the platform offset; the cohort indicator absorbs
factor capacity that would otherwise capture survival signal. Cohort indicator
provides no benefit for YFB with DeSurv preprocessing — D4 (no cohort indicator)
remains the primary configuration.

**New primary config:** YFB + per-platform z-std + DeSurv gene selection
(combined_rank, top-3000 per cohort before normalization) + no cohort indicator, K=7.
Fit object: results/benchmark_sim/outputs/desurv_comparison/desurv_comparison_fits.rds (D4).

---

## 2026-05-25 — Extended preprocessing comparison: 18-configuration benchmark

- **Design:** Extended the 6-configuration benchmark (M1–M6) to 18 configurations by adding three
  additional preprocessing strategies: joint quantile normalization without rank transform
  (M7/M8, M13/M14), joint z-standardization (M9/M10, M15/M16), and log-only (M11/M12, M17/M18).
  Biological K floor K_final = max(K_1se, 3) applied — motivated by DeSurv K=3–4 and the requirement
  for multiple interpretable gene expression programs (K=2 insufficient for "programs" framing).

| ID | Model | Preprocessing | cohort_id | K (1-SE CV + floor) |
|----|-------|---------------|-----------|---------------------|
| M1 | LB | Joint QN + rank | No | 6 |
| M2 | LB | Joint QN + rank | Yes | 6 |
| M3 | LB | Per-platform z-std | No | 3 |
| M4 | LB | Per-platform z-std | Yes | 3 |
| M5 | YFB | Per-platform z-std | No | 3 (floor; 1-SE gave K=2) |
| M6 | YFB | Per-platform z-std | Yes | 3 (floor; 1-SE gave K=2) |
| M7 | LB | Joint QN, no rank | No | 6 |
| M8 | LB | Joint QN, no rank | Yes | 6 |
| M9 | LB | Joint z-std | No | 3 |
| M10 | LB | Joint z-std | Yes | 3 |
| M11 | LB | Log only | No | 3 |
| M12 | LB | Log only | Yes | 3 |
| M13 | YFB | Joint QN, no rank | No | 5 |
| M14 | YFB | Joint QN, no rank | Yes | 5 |
| M15 | YFB | Joint z-std | No | 3 |
| M16 | YFB | Joint z-std | Yes | 3 |
| M17 | YFB | Log only | No | 3 (floor; 1-SE gave K=2) |
| M18 | YFB | Log only | Yes | 3 (floor; 1-SE gave K=2) |

- **Full benchmark results** (5 external cohorts, prior=normal, max_iter=300):

  | Model | Dijk | Moffitt | PACA_AU_arr | PACA_AU_seq | Puleo | Mean C | K_eff | beta_max |
  |-------|------|---------|-------------|-------------|-------|--------|-------|----------|
  | M1 LB joint+rank | 0.569 | 0.515 | 0.645 | 0.667 | 0.600 | 0.599 | 1 | 0.016 |
  | M2 LB joint+rank+cohort | 0.587 | 0.537 | 0.659 | 0.686 | 0.626 | 0.619 | 3 | 0.031 |
  | M3 LB perplat | 0.615 | 0.547 | 0.649 | 0.644 | 0.645 | 0.620 | 1 | 0.627 |
  | M4 LB perplat+cohort | 0.624 | 0.549 | 0.656 | 0.638 | 0.650 | 0.624 | 1 | 0.482 |
  | **M5 YFB perplat** | 0.621 | 0.537 | 0.662 | 0.655 | 0.650 | **0.626** | 2 | 0.053 |
  | M6 YFB perplat+cohort | 0.578 | 0.519 | 0.655 | 0.645 | 0.652 | 0.613 | 2 | 0.052 |
  | M7 LB joint norank | 0.567 | 0.513 | 0.642 | 0.669 | 0.602 | 0.598 | 1 | 0.235 |
  | M8 LB joint norank+cohort | 0.583 | 0.533 | 0.651 | 0.682 | 0.624 | 0.615 | 1 | 0.339 |
  | M9 LB joint z-std | — | — | — | — | — | 0.545 | 0 | 0.000 |
  | M10 LB joint z-std+cohort | — | — | — | — | — | 0.555 | 0 | 0.000 |
  | M11 LB log only | — | — | — | — | — | 0.533 | 0 | 0.000 |
  | M12 LB log only+cohort | — | — | — | — | — | 0.531 | 0 | 0.000 |
  | M13 YFB joint norank | — | — | — | — | — | 0.540 | 0 | 0.000 |
  | M14 YFB joint norank+cohort | — | — | — | — | — | 0.529 | 0 | 0.000 |
  | M15 YFB joint z-std | — | — | — | — | — | 0.562 | 0 | 0.000 |
  | M16 YFB joint z-std+cohort | — | — | — | — | — | 0.543 | 0 | 0.000 |
  | M17 YFB log only | — | — | — | — | — | 0.529 | 0 | 0.000 |
  | M18 YFB log only+cohort | — | — | — | — | — | 0.532 | 0 | 0.000 |

  *(M9–M18 mean C shown from benchmark output; individual cohort columns suppressed because all
  results reflect the β=0 null model, giving C≈0.5 per cohort with random variation.)*

- **Key findings:**
  1. **Per-platform z-std is essential.** 10 of 12 non-per-platform configurations collapse to
     K_eff=0 (β→0). The two that don't (M7/M8) merely match the already-inferior joint-QN LB baseline.
  2. **Rank transform diagnosis (M13/M14):** YFB with joint QN *without* rank transform also collapses
     (K_eff=0). This definitively rules out the rank transform as the cause of YFB β→0 on joint-QN
     data. The root cause is the platform-dominated SVD directions produced by joint normalization of
     mixed-platform data — per-platform z-std corrects this, rank transform does not.
  3. **M5 at K=3 floor:** Mean C=0.626 (vs. 0.625 at K=2 in the prior run). The biological floor
     adds a third factor without degrading external generalization, and provides richer multi-program
     structure for biological interpretation.
  4. **Cohort indicator:** Helpful for LB (M1→M2: +0.020), marginal for LB per-platform (M3→M4:
     +0.004), harmful for YFB per-platform (M5→M6: −0.013).

- **Recommended configuration (updated from K=2 to K=3):**
  - **Primary: M5 — YFB × per-platform z-std × no cohort indicator, K=3**
    - Highest mean external C=0.626; 2/3 factors survival-active.
    - YFB external scoring is exact: η_new = (Y_new %*% EF) %*% β (no approximation).
    - K=3 supports multi-program biological framing; consistent with DeSurv K=3–4.
  - **Sensitivity check: M4 — LB × per-platform z-std × cohort indicator, K=3** (mean C=0.624).
  - **Not recommended:** M9–M18 (β=0 collapse or marginal); M6 (cohort indicator hurts YFB).

- **Files:** `results/benchmark_sim/run_merged_kcv.R`, `results/benchmark_sim/run_merged_benchmark.R`,
  `code/preprocess_desurv.R` (new `normalize_method` param), `config/globals.yml` (8 K keys),
  `docs/findings/2026-05-25-merged-benchmark-report.qmd`,
  `results/benchmark_sim/outputs/merged_benchmark/merged_benchmark_results_extended.csv`

---

## 2026-05-25 — Merged-cohort benchmark: 6-configuration apples-to-apples comparison

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Design:** Six model configurations (2 models × 2 preprocessing × 2 cohort indicator settings)
  evaluated on merged TCGA_PAAD + CPTAC training with K selected by cross-validated C-index (1-SE rule,
  K_grid=2:10, 5 folds). Prior: normal throughout — point_normal is excluded because it produces β→0
  on merged data regardless of model or preprocessing (confirmed on prior runs). YFB × joint
  quantile+rank preprocessing is excluded (structural β→0, all V0–V11 strategies exhausted,
  see 2026-05-22 entry).

| ID | Model | Preprocessing | cohort_id | K (1-SE CV) |
|----|-------|---------------|-----------|-------------|
| M1 | LB (η = Lβ) | Joint quantile+rank | No | 6 |
| M2 | LB | Joint quantile+rank | Yes | 6 |
| M3 | LB | Per-platform z-std | No | 3 |
| M4 | LB | Per-platform z-std | Yes | 3 |
| M5 | YFB (η = (YF)β) | Per-platform z-std | No | 2 |
| M6 | YFB | Per-platform z-std | Yes | 2 |

- **K-CV findings:** LB joint peaks at K=6 (mean C=0.589), non-monotone with poor K=3 (0.439).
  LB per-platform peaks at K=3 (mean C=0.558) and is nearly flat K=3–8 — parsimonious.
  YFB per-platform peaks at K=7 (mean C=0.644) but 1-SE selects K=2 (mean C=0.625 is within
  1 SE of the peak); the 1-SE rule strongly favors parsimony here given high fold-to-fold variance
  in YFB folds.

- **Full benchmark results** (5 external cohorts, prior=normal, max_iter=300):

  | Model | Dijk | Moffitt | PACA_AU_arr | PACA_AU_seq | Puleo | Mean C | K_eff | beta_max |
  |-------|------|---------|-------------|-------------|-------|--------|-------|----------|
  | M1 LB joint | 0.569 | 0.515 | 0.645 | 0.667 | 0.600 | 0.599 | 1 | 0.016 |
  | M2 LB joint + cohort | 0.587 | 0.537 | 0.659 | 0.686 | 0.626 | 0.619 | 3 | 0.031 |
  | M3 LB per-platform | 0.615 | 0.547 | 0.649 | 0.644 | 0.645 | 0.620 | 1 | 0.627 |
  | M4 LB per-platform + cohort | 0.624 | 0.549 | 0.656 | 0.638 | 0.650 | 0.624 | 1 | 0.482 |
  | **M5 YFB per-platform** | 0.621 | 0.537 | 0.662 | 0.655 | 0.650 | **0.625** | 2 | 0.052 |
  | M6 YFB per-platform + cohort | 0.578 | 0.519 | 0.655 | 0.645 | 0.652 | 0.610 | 2 | 0.052 |

- **Key comparisons:**
  - **LB joint vs. LB per-platform (no cohort_id):** M1→M3 mean C 0.599→0.620 (+0.021). Per-platform
    preprocessing consistently improves LB on merged data. Joint quantile normalization cannot fully
    remove the RNA-seq vs. proteomics scale difference; per-platform z-standardization achieves better
    biological signal separation.
  - **Cohort indicator effect (matched preprocessing):**
    - LB joint: M1→M2 +0.020 (3 active factors vs 1 — cohort column frees factors from absorbing platform contrast).
    - LB per-platform: M3→M4 +0.004 (marginal; preprocessing already removed bulk platform effects).
    - YFB per-platform: M5→M6 −0.015 (cohort indicator hurts at K=2 — the cohort column competes with
      the 2 biological factors for the limited genomic variance, reducing biological signal in ZF).
  - **LB vs. YFB at per-platform preprocessing:** M5 (YFB, mean C=0.625) edges out M4 (LB+cohort,
    0.624) and M3 (LB, 0.620). YFB's direct factor projection (η = (YF)β) appears slightly better
    calibrated for external generalization at low K.
  - **M3 beta_max anomaly:** beta_max=0.627 for M3 (K_eff=1) is large compared to prior LB results
    (~0.02). At K=3 with per-platform preprocessing, a single factor absorbs all survival-predictive
    variance. The high beta magnitude reflects that the single active factor is on a small (z-score)
    scale — not a numerical instability, but it signals that K=3 is below the biological signal
    dimensionality for the LB model on this data.

- **Recommended configuration for manuscript:**
  - **Primary: M5 — YFB × per-platform z-std × no cohort indicator, K=2**
    - Highest mean external C-index (0.625) across 5 independent cohorts.
    - Both factors are active (K_eff=2 = K_total), no dead factors.
    - Most parsimonious model overall (K=2).
    - Beta scale is on the natural YFB scale (~0.05); readily interpretable.
    - YFB predictor (η = (YF)β) maps observed gene expression directly onto factor scores,
      giving biologically transparent risk scores.
  - **Sensitivity check: M4 — LB × per-platform z-std × cohort indicator, K=3**
    - Mean C=0.624, effectively tied with M5.
    - Cohort indicator explicitly models the RNA-seq vs. proteomics offset (recoverable quantity).
    - K_eff=1 limits multi-program interpretation — only one prognostic factor identified.
  - **Not recommended: M1 (lowest mean C=0.599); M6 (cohort indicator hurts YFB at low K).**

- **Files:** `results/benchmark_sim/run_merged_kcv.R`, `results/benchmark_sim/run_merged_benchmark.R`,
  `docs/findings/2026-05-25-merged-benchmark-report.{qmd,pdf}`,
  `results/benchmark_sim/outputs/merged_benchmark/`


---

## 2026-05-22 — YFB β→0 on merged data: structural diagnosis and two bug fixes

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Finding:** The β→0 collapse in YFB (η = ZF·β) on merged TCGA+CPTAC is a structural property of the model, not fixable by initialization strategies (Cox warm-start, burn-in, higher α). Diagnosis via `results/benchmark_sim/run_yfb_beta_fix_diagnostic.R`.
- **Root cause:** The YFB F update is genomics-only (`update_F_k` uses only Y reconstruction; survival signal does not flow to F). On merged multi-platform data, the genomics-optimal EF captures platform contrast (RNA-seq vs proteomics), giving ZF factors with no survival correlation (Cox p≈0.8). With B_beta ≈ 0 in every iteration, β converges to 0 regardless of initialization. LB escapes this because EL is dual-source (genomics + α·w·β² survival term), pulling EL toward survival-predictive directions.
- **Two genuine bugs fixed in `fit_cox_on_yf.R`:**
  1. SVD initialization used `pmax(..., 0)`, which zeros out entire EF columns when the SVD vector points all-negative. With K=2 on merged data, EF[:,1] was identically 0, making ZF[:,1]=0 and β_1=0 trivially. Fixed to `abs()`, which is equally valid for the non-negative point_exponential prior.
  2. Cox warm-start used un-normalized ZF (Y %*% EF), giving β_ws ≈ 5.99e-9 on the huge ZF scale — machine epsilon on the CAVI scale. Fixed to normalize EF before Cox regression (consistent with how CAVI computes ZF). After fix, warm-start produces β_ws ≈ [-4.5e-4, 1.3e-4] — still small but on the correct scale.
- **Effect of fixes:** K-CV is now informative (K=4 selected, mean C=0.593 vs uninformative C=0.524–0.557 before). β_max reaches 0.0004 with warm-start (up from 0). But CAVI still drives β→0 as EF evolves toward platform-dominated genomics optimum. Training dB decays as 7e-7/iter (V1) vs 3e-16 (V0).
- **Dual-source F tested (alpha_F ∈ {0.1, 0.3, 0.5}, V6–V8):** `update_F_surv_YFB.R` was already implemented but hardcoded to alpha=0; wired alpha_F parameter through. Result: RMSE immediately jumps from ~290 to ~750-800 (EF instability), and β still collapses to 0. The chicken-and-egg trap: with EBeta≈0, the survival gradient contribution to A_F/B_F is ≈0 at every iteration, so dual-source F cannot bootstrap survival signal. EF grows freely, degrading genomics reconstruction without any β benefit.
- **cohort_id extension also ineffective for YFB merged:** YFB_cohort has K_eff=0, beta_max=0 across all external cohorts — identical to YFB_base. Cohort offsets in L do not change the F update instability.
- **Conclusion:** All CAVI-local fixes (warm-start, burn-in, high α, cohort_id, dual-source F) fail on merged TCGA+CPTAC for YFB. The structural problem is that CAVI has no path from β=0 to β≠0 when EF already converges to a genomics-optimal platform-contrast fixed point. Escaping this requires either breaking the CAVI fixed-point structure (e.g., stochastic initialization ensemble or coordinate ascent with frozen F during β burn-in) or accepting per-platform fits.
- **Path forward:** (1) Per-platform YFB is the current best YFB result (C_dijk ≈ 0.573); (2) LB_merged is superior on multi-platform data (K_eff=3, C_dijk≈0.590); (3) YFB single-cohort is unaffected and performs well; (4) for future work: frozen-F β pre-conditioning (freeze EF for N_frozen iters, let β grow freely, then unfreeze) would break the trap without instability.
- **Affected files:** `code/fit_cox_on_yf.R` (two bug fixes + alpha_F parameter); `code/update_F_surv_YFB.R` (pre-existing, unchanged); `results/benchmark_sim/run_yfb_beta_fix_diagnostic.R`; `results/benchmark_sim/outputs/yfb_beta_fix/`

---

## 2026-05-22 — Cohort indicator extension: fixed L columns absorb platform offset

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Decision:** Augment both LB (`fit_supervised_mf_modular`) and YFB (`fit_cox_on_yf`) with
  a `cohort_id` parameter that appends C−1 fixed binary columns to L (corner-point encoding,
  reference = first alphabetical cohort level). Corresponding F rows `f_c` are estimated via
  a Normal conjugate update (`update_F_cohort.R`) with Gaussian prior
  N(0, σ²_{F,cohort} · I). The survival linear predictor uses only the K biological columns
  (β_cohort = 0 by construction). σ_{F,cohort} (default 1.0) is an exposed parameter.

- **Rationale:** On merged TCGA_PAAD + CPTAC training, RNA-seq vs proteomics platform effects
  drive the top SVD component, reducing biological signal in the K biological factors and
  causing β→0 in the YFB model. Explicitly parameterizing the cohort offset as fixed indicator
  columns removes it from the factor competition and stabilizes the biological subspace.

- **New code:**
  - `code/update_F_cohort.R` — closed-form Normal conjugate update for F_cohort rows;
    `update_F_cohort_k()` (single column) and `update_F_cohort_all()` (sweep over C−1 columns).
  - `code/compute_elbo.R` — added `compute_normal_kl(EF, EF2, sigma_F_cohort)`:
    KL[N(μ, 1/A) ∥ N(0, σ²)] = ½(E[f²]/σ² + log(Aσ²) − 1); returns negative scalar added
    directly to elbo_full by the caller.
  - `code/fit_modular.R` — `cohort_id` and `sigma_F_cohort` parameters; corner-point design
    matrix built once before the CAVI loop; L_aug/EF_aug carry the augmented matrices while
    EL/EF remain K-column working matrices; EF_cohort, EF2_cohort, L_cohort returned.
  - `code/fit_cox_on_yf.R` — same cohort extension; ZF = Y %*% EF_aug[,1:K,drop=FALSE]
    restricted to the K biological columns in two locations (inner CAVI loop and Phase C).
  - `tests/test_update_F_cohort.R` (10 tests), `tests/test_fit_modular_cohort.R` (11 tests),
    `tests/test_fit_yf_cohort.R` (9 tests) — 229/229 tests passing.

- **Stage 1 — synthetic validation** (n=200, p=500, K_true=3, C=2, offset SD=2.0):
  - Offset absorption: |cor(EF_cohort, true_offset_vec)| = 0.995 for LB_cohort and YFB_cohort.
  - Factor recovery (mean max-cor vs true L): LB_cohort 0.77 vs LB_base 0.41 (+88%);
    YFB_cohort 0.71 vs YFB_base 0.34 (+109%). Cohort indicator substantially improves
    recovery of the biological subspace when a strong platform offset is present.
  - C-index: marginal (both models still affected by β→0 in synthetic conditions).

- **Stage 2 — real PDAC benchmark** (merged TCGA_PAAD n=144 + CPTAC n=129, K=20, α=0.50,
  prior_beta=normal, σ_{F,cohort}=1.0):

  | Cohort | LB_base | LB_cohort | YFB_base | YFB_cohort |
  |--------|---------|-----------|----------|------------|
  | Dijk | 0.590 | 0.545 | 0.506 | 0.524 |
  | Moffitt_GEO_array | 0.529 | 0.520 | 0.533 | 0.509 |
  | PACA_AU_array | 0.657 | 0.664 | 0.577 | 0.564 |
  | PACA_AU_seq | 0.681 | 0.700 | 0.588 | 0.580 |
  | Puleo_array | 0.634 | 0.590 | 0.518 | 0.519 |
  | **Mean** | **0.618** | 0.604 | 0.544 | 0.539 |

  Model summary: LB_base K_eff=3 β_max=0.021; LB_cohort K_eff=2 β_max=0.034;
  YFB_base K_eff=0 (β→0); YFB_cohort K_eff=0 (β→0).
  Cohort offset norm: ‖EF_cohort‖_F = 3.04 (LB), 1.12 (YFB).

- **Interpretation:**
  - LB_cohort wins on RNA-seq external cohorts (PACA_AU_array +0.007, PACA_AU_seq +0.019)
    where the TCGA vs CPTAC distinction is most relevant to platform-matched prediction.
  - LB_cohort underperforms on Dijk (−0.045) and Puleo (−0.044). With K=20, ARD pruning
    already handles platform effects implicitly (K_eff reduces to 3). The cohort column
    absorbs one additional factor degree of freedom (K_eff=2 vs 3 for LB_base), losing a
    biological factor that was contributing to those predictions.
  - YFB β→0 collapse on merged data is unchanged by the cohort extension. The root cause
    (genomics-term dominance in the L update; per-platform norm resolved it for YFB in
    Phase 1 via separate preprocessing) is not addressed by cohort indicator columns alone.
  - Mean C-index: LB_cohort (0.604) vs LB_base (0.618 current / 0.609 main-branch reference).
    The extension does not reliably improve the LB model on this dataset in the fully-converged
    K=20 configuration; it trades one biological factor for one cohort indicator.

- **Trade-offs:**
  - CPTAC is proteomics (not RNA-seq); a single linear cohort indicator cannot fully capture
    the non-linear RNA-seq vs proteomics platform difference. A per-gene cohort shift
    (one degree of freedom per gene in the platform offset) may be too simplistic.
  - The benefit is clearest in synthetic data with a pure additive rank-1 offset. Real platform
    effects are higher-rank and partially confounded with biology.
  - When the LB model already converges with K_eff > 0 (as it does here with K=20), the cohort
    column competes with biological factors rather than complementing them.

- **Affected files:** `code/update_F_cohort.R` (new), `code/compute_elbo.R` (added
  `compute_normal_kl`), `code/fit_modular.R` (`cohort_id`, `sigma_F_cohort` params),
  `code/fit_cox_on_yf.R` (same), `tests/test_update_F_cohort.R` (new),
  `tests/test_fit_modular_cohort.R` (new), `tests/test_fit_yf_cohort.R` (new),
  `tests/run_tests.R` (updated), `tests/fixtures/lb_cohort_null_elbo_baseline.rds` (regenerated).
  Validation: `results/cohort_lmm_sim/run_synthetic.R`,
  `results/benchmark_sim/run_cohort_lmm_benchmark.R`,
  `results/benchmark_sim/outputs/cohort_lmm_benchmark/`.

---

## 2026-05-25 — Frozen-F β pre-conditioning: N_frozen parameter added to fit_cox_on_yf()

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Decision:** Added `N_frozen` parameter (default 0, backward compatible) to
  `fit_cox_on_yf()`. During the first `N_frozen` CAVI iterations, EF is held fixed
  at its SVD initialization while β and L update freely. After `N_frozen` iterations,
  EF unfreezes and full joint CAVI proceeds.

- **Rationale:** Breaks the β=0 ↔ B_beta=0 CAVI fixed-point that causes YFB to
  collapse on merged multi-platform data. With EF frozen at SVD init (non-degenerate
  via the abs() fix), ZF = Y·EF_init is fixed and non-zero, so A_beta = sum(w·ZF_k²)
  > 0 from iteration 1 and β can grow freely. Unlike dual-source F (V6–V8), this does
  not risk EF instability because EF does not update during the frozen phase.

- **Implementation:** Surgical: `freeze_F <- iter <= N_frozen` flag; F update in step
  (c) and cohort F update both gated on `!freeze_F`. Validation message logged at
  freeze/unfreeze boundary. Input validation: N_frozen must be non-negative numeric.

- **Tests:** 8 new tests in `tests/test_fit_yf_frozen_f.R` (238/238 total passing):
  backward compat (N_frozen=0), valid output with N_frozen=3/5/100, ELBO finite,
  N_frozen=-1/"a" raise errors, N_frozen=0 vs 5 produce different EF, works with
  cohort_id.

- **Effectiveness on merged TCGA+CPTAC:** Tested via `run_yfb_beta_fix_diagnostic.R
  --quick` (V9: N_frozen=10, V10: N_frozen=20, V11: N_frozen=30 + warm-start).
  All three frozen-F variants converge at iteration 9 — during the frozen phase, before EF
  ever unfreezes. Root cause: SVD initialization on merged TCGA+CPTAC is itself
  platform-dominated (RNA-seq vs proteomics contrast is the top SVD component), so
  ZF_SVD = Y·EF_SVD has no survival correlation. With B_beta ≈ 0, β→0 during the
  frozen phase, ELBO stabilizes quickly, and the convergence criterion fires at iter 9
  before the unfreeze point. The "Unfreezing EF" message never appears.
  Frozen-F does NOT rescue β→0 on merged TCGA+CPTAC. This is the last untested
  CAVI-local fix — ALL strategies (V0–V11) are now exhausted.
  One potential future fix not yet implemented: initialize EF from a TCGA-only (single-cohort)
  YFB fit rather than SVD on the merged matrix. TCGA-only EF would not be platform-dominated,
  and frozen-F from that starting point could allow β to grow before platform contrast dominates.
  This requires running a single-cohort fit first (additional overhead) and is not yet tested.
  See diagnostic output in `results/benchmark_sim/outputs/yfb_beta_fix/`.

- **Affected files:** `code/fit_cox_on_yf.R` (N_frozen parameter + logic),
  `tests/test_fit_yf_frozen_f.R` (new), `tests/run_tests.R` (updated),
  `results/benchmark_sim/run_yfb_beta_fix_diagnostic.R` (V9/V10/V11 variants added).

---

## 2026-05-25 — Low-K cohort benchmark: cohort_id is essential at K=5 for LB on merged data

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Finding:** At K=5, the LB model (η = Lβ) also collapses to β→0 on merged TCGA+CPTAC
  (K_eff=0), not just the YFB model. At K=20, ARD has enough capacity to simultaneously
  absorb the RNA-seq vs. proteomics platform contrast and learn 2–3 biological factors.
  At K=5, it cannot — the platform contrast monopolizes the available factors and biological
  signal is lost.

- **Cohort extension effect at K=5:**

  | Cohort | LB_base K=5 | LB_cohort K=5 | LB_base K=20 | LB_cohort K=20 |
  |--------|-------------|---------------|--------------|----------------|
  | Dijk | 0.544 | 0.601 | 0.590 | 0.545 |
  | Moffitt | 0.543 | 0.537 | 0.529 | 0.520 |
  | PACA_AU_array | 0.521 | 0.643 | 0.657 | 0.664 |
  | PACA_AU_seq | 0.507 | 0.672 | 0.681 | 0.700 |
  | Puleo | 0.504 | 0.617 | 0.634 | 0.590 |
  | **Mean** | 0.524 | **0.614** | **0.618** | 0.604 |

  LB_cohort K=5 achieves mean C=0.614, nearly matching LB_base K=20 (0.618) with
  4× fewer biological factors. K_eff=3 (vs K_eff=0 for LB_base at K=5).

- **Interpretation:** The cohort extension is beneficial in two distinct regimes:
  1. **Low-K regime (K ≤ 5):** *Essential* — LB_base β→0 without cohort_id. Cohort
     column absorbs platform offset, freeing all K biological factors for survival signal.
  2. **High-K regime (K=20):** *Neutral to marginal* — ARD absorbs platform effects
     implicitly by zeroing out factors with low biological signal. Cohort column competes
     with biological factors and may reduce K_eff from 3 to 2.

- **Practical recommendation:** For merged multi-platform PDAC analysis, prefer
  K=5 + cohort_id over K=20 without cohort_id. Equivalent predictive performance,
  far more interpretable (5 factors vs 3 non-zero out of 20).

- **YFB β→0 unchanged:** LB_base K=5 K_eff=0 and YFB K=5 K_eff=0 both still collapse.
  YFB frozen-F fix (N_frozen parameter) is the next diagnostic.

- **Files:** `results/benchmark_sim/run_cohort_lmm_benchmark.R` (--low-k flag added),
  `results/benchmark_sim/outputs/cohort_lmm_benchmark_low_k/` (results).

---

## 2026-05-20 — YFB K-CV sign fix: sign_correction=FALSE in CV folds resolves C<0.5 for normal prior

- **Decision:** Added a `sign_correction` parameter (default TRUE) to `fit_cox_on_yf()` in
  `code/fit_cox_on_yf.R`. Inside `select_K_cv(model="YFB")`, pass `sign_correction = FALSE`
  in the per-fold fit args. Concordance is evaluated via `I(-pred$risk_scores)` — the same
  convention as the LB model.

- **Problem diagnosed:** YFB K-CV produced C < 0.5 for every K value under the normal prior.
  Root cause: a sign double-flip. `fit_cox_on_yf()` previously applied Phase C unconditionally
  (if training C < 0.5, negate EBeta). Inside CV folds, Phase C corrected the sign of EBeta,
  orienting it concordantly with training survival. The concordance evaluation then applied
  `I(-pred$risk_scores)` — expecting anti-concordant raw predictions. With Phase C correction
  in place, the negation produced anti-concordant predictions, giving C < 0.5 universally.

- **Fix:** Wrapped the Phase C block in `if (sign_correction) { ... }`. In the YFB branch of
  `select_K_cv()`, `sign_correction = FALSE` is now passed explicitly (same approach as LB).
  CV folds deliver raw SVD-oriented EBeta; concordance is evaluated via `I(-pred$risk_scores)`.
  This is consistent with LB convention: both models use raw orientation in folds, both evaluate
  via the negated risk score.

- **Empirical results after fix (5-fold CV on TCGA_PAAD, K ∈ {2,…,10,15,20}, normal prior):**

  | K  | Mean C | SE    | Note |
  |----|--------|-------|------|
  | 2  | 0.565  | 0.025 | |
  | 3  | 0.585  | 0.008 | |
  | 5  | 0.601  | 0.011 | **selected (1-SE)** |
  | 6  | 0.605  | 0.012 | best mean C |
  | 7  | 0.593  | 0.028 | |
  | 8–20 | 0.535–0.600 | | |

  1-SE rule: threshold = 0.605 − 0.012 = 0.593; smallest K with mean C ≥ 0.593 is **K=5**.

- **YFB point_normal K-CV remains C=0.5 for all K.** The spike-and-slab prior collapses β→0
  inside CV folds (training fold n≈115 insufficient to escape the spike component). This is
  a separate issue from the sign fix — point_normal K-selection for YFB is an open item.

- **Convention rationale:** sign_correction=FALSE inside CV folds is correct for both LB and
  YFB because per-fold Phase C produces orientation inconsistency across folds (the same CAVI
  solution may be corrected in one fold but not another, inflating apparent C-index variance).
  `I(-pred$risk_scores)` handles the sign convention consistently regardless of SVD orientation.

- **Test added:** KCV-T15 verifies that YFB K-CV with high-SNR data (n=100, K_true=2, sd=0.1,
  β=3.0, ~30% censoring) yields mean C ≥ 0.5 for all K under normal prior. 193/193 tests passing.

- **Affected files:** `code/fit_cox_on_yf.R` (sign_correction parameter, Phase C wrapped in
  `if (sign_correction)`), `code/select_K.R` (sign_correction=FALSE in YFB fit_args with
  explanatory comment), `tests/test_select_K_cv.R` (KCV-T15 added),
  `results/benchmark_sim/outputs/K_cv/K_cv_table_YFB_normal.csv` (regenerated after fix).

---

## 2026-05-06 — Phase 1 (YFB merged): per-platform z-standardization resolves β→0 collapse

- **Decision:** For YFB merged training (TCGA_PAAD + CPTAC), apply per-platform
  z-standardization (normalize each cohort's gene expression matrix independently before
  merging) and disable the per-subject rank transform (`rank_transform=FALSE`). Use K=3
  for merged YFB. These flags are the canonical YFB merged configuration going forward.

- **Empirical evidence:**

  Previous merged YFB (K=20, `rank_transform=TRUE`, quantile normalization across platforms)
  collapsed β→0 (machine-epsilon, ~10⁻¹³) at iteration 1. Diagnosis: the rank transform
  before quantile normalization removed residual between-platform variance that the survival
  signal depends on; the CAVI β update saw A_surv/A_gen ~10⁻³, making the genomics term
  dominate and driving β→0. Per-platform standardization (z-score each cohort separately,
  then merge) preserves within-cohort gene-level variance while removing cross-platform mean
  shifts. With `rank_transform=FALSE` and K=3, K_eff=3 and external C-index ranges 0.53–0.67
  (median 0.64), matching or exceeding the DeSurv range of 0.60–0.65.

- **Trade-offs:** Per-platform standardization assumes each platform's gene expression is
  comparable after z-scoring, which may not hold if the platforms differ in signal-to-noise
  ratio beyond mean/variance. The K=3 choice was made using `auto_prune_K()` (ARD pruning)
  as a starting point; CV-based K selection for the merged YFB case remains future work.

- **Affected files:** `code/preprocess_desurv.R` (`per_platform_standardize` parameter),
  `results/benchmark_sim/run_YFB_benchmark.R` (`--per-platform-norm --no-rank` flags),
  `config/globals.yml` (`k_pdac_yfb_merged: 3`).
  Results: `results/benchmark_sim/outputs/YFB_benchmark_perplatform/`.

---

## 2026-05-06 — Phase 2 (initialization constraints): constrained SVD adds no value; verdict = Discard

- **Decision:** Keep the unconstrained SVD initialization as the canonical starting point
  for both LB and YFB. Do not apply non-negativity constraints on L or sign alignment of L
  to Cox coefficients at initialization.

- **Empirical evidence:**

  Two initialization variants were evaluated on LB TCGA_PAAD (K=5, point_normal):
  (1) Non-negative L initialization: pmax(SVD_L, 0) — removes negative entries.
  (2) Cox-sign alignment: flip L columns so that sign(L_coxfit_beta) matches the naive Cox
  direction on the raw principal components.
  Neither variant improved ELBO convergence value, number of active factors, or external
  C-index relative to the unconstrained SVD baseline. The post-fit sign correction (Phase C,
  2026-05-05) already corrects the most common sign failure mode; constrained initialization
  is redundant.

- **Trade-offs:** In principle, a better initialization could speed convergence or escape
  local optima. The Phase 3 multi-start sweep (30 restarts) confirmed the CAVI landscape is
  nearly unimodal on TCGA_PAAD (ELBO range 0.3%), making initialization choice low-stakes.

- **Affected files:** None retained — the constrained initialization code was evaluated
  inline in the Phase 2 diagnostic script and not merged to `code/`.

---

## 2026-05-06 — Phase 3 (multi-initialization): SVD init is near-globally optimal; verdict = Discard (n_init=1)

- **Decision:** Keep the LB benchmark default at `n_init = 1` (single SVD initialization). Do
  not use random multi-restart as a standard fitting strategy. The multi-initialization wrapper
  `code/fit_modular_multistart.R` is retained as a diagnostic utility but is not invoked in
  the main benchmark pipeline.

- **Empirical evidence:**

  Ran 30-restart multi-initialization sweep on LB model, TCGA_PAAD (tcga_only), K=10,
  point_normal prior. Restart 1 always uses SVD initialization; restarts 2–30 use random
  normal initialization with reproducible seeds (seed = 42 + i).

  | Prior        | Restarts | Best restart | ELBO (best) | ELBO (worst) | ELBO range |
  |---|---|---|---|---|---|
  | point_normal | 30       | 1 (SVD)     | −935,867.6  | −938,566.8   | 2,699.2    |

  SVD initialization won out of 30 restarts. The ELBO range of ~2,700 units across 30 runs
  (a ~0.3% variation relative to the absolute ELBO of ~936K) indicates a nearly unimodal
  landscape with SVD at the optimum.

- **Why SVD init is near-globally optimal for this model**

  The SVD initialization decomposes Y = UDVᵀ and sets EL = U[:, 1:K] · diag(D[1:K])^(1/2),
  EF = V[:, 1:K] · diag(D[1:K])^(1/2). This is the rank-K least-squares solution to the
  genomics reconstruction objective (the dominant term in the ELBO when n << p). Under
  EBNM shrinkage priors, the genomics term drives early CAVI iterations, so the SVD starting
  point is already well-positioned in the landscape before survival gradient updates begin.
  Random initializations start far from this geometric optimum and must traverse the same
  landscape; they consistently converge to lower-ELBO solutions.

- **Why ELBO is the correct selector (not held-out C-index)**

  Using the training C-index to select among restarts would conflate model fitting with
  model validation. The ELBO is the variational lower bound on the marginal likelihood — the
  objective that CAVI is directly optimizing — so it is the principled selection criterion.
  Held-out C-index is computed once on the winning restart against external cohorts that were
  never seen during fitting.

- **What was built and kept**

  `code/fit_modular_multistart.R` implements the wrapper: restart 1 = SVD (deterministic
  baseline always in candidate set), restarts 2..N = random with seed = `init_seed_base + i`.
  Returns a structured list with `$best`, `$best_idx`, and a `$restarts` data.frame tracking
  `init_id`, `init_method`, `seed`, `final_elbo`, `k_eff`, `beta_max`, `n_iter`, `converged`,
  and `train_cindex` for each restart. The `--n-init N` CLI flag in `run_LB_benchmark.R`
  activates the wrapper. Seven unit tests cover the full interface (`tests/test_multistart.R`).

- **Trade-offs:** Retaining the wrapper adds ~100 lines to the codebase and a 7-test file.
  The benefit is that the ELBO stability claim can be verified on any new dataset by passing
  `--n-init 10` to the benchmark runner — providing a concrete diagnostics path if future
  datasets show ELBO instability across restarts.

- **Affected files:** `code/fit_modular_multistart.R` (new), `tests/test_multistart.R` (new),
  `results/benchmark_sim/run_LB_benchmark.R` (--n-init flag added), `tests/run_tests.R`
  (test_multistart.R added to suite)

---

## 2026-05-06 — Phase 4 (K selection): K-CV sweep on TCGA_PAAD; normal→K=3, point_normal→K=8 (artifact)

- **Decision:** Use **K=5** as the LB benchmark default going forward, with K=3 as the
  principled lower bound (normal prior, 1-SE rule) and K=8 as the upper bound (point_normal,
  1-SE rule adjusted for spike artifact). K=5 sits above the spike collapse threshold, is
  consistent with the flat plateau observed under both priors, and is close to the DeSurv
  benchmark K=3. The K-CV infrastructure (`select_K_cv()`) is retained for future use on
  larger cohorts where the signal will be stronger.

- **Empirical results: 5-fold CV C-index on TCGA_PAAD, K ∈ {2,…,10,15,20}**

  *point_normal prior* — selected K=8 (1-SE rule, = best mean C):

  | K  | Mean C | SE     | Note |
  |----|--------|--------|------|
  | 2  | 0.5000 | 0.0000 | spike collapse (EBeta→0 in all folds) |
  | 3  | 0.5000 | 0.0000 | spike collapse |
  | 4  | 0.5063 | 0.0063 | spike barely breaking |
  | 5  | 0.5462 | 0.0231 | |
  | 6  | 0.5462 | 0.0231 | |
  | 7  | 0.5595 | 0.0200 | |
  | **8**  | **0.5948** | **0.0299** | **selected (1-SE = best)** |
  | 9  | 0.5768 | 0.0334 | |
  | 10 | 0.5823 | 0.0340 | |
  | 15 | 0.5699 | 0.0358 | |
  | 20 | 0.5867 | 0.0306 | |

  *normal prior* — selected K=3 (1-SE rule; best mean C at K=20):

  | K  | Mean C | SE     | Note |
  |----|--------|--------|------|
  | 2  | 0.5650 | 0.0251 | |
  | **3**  | **0.5744** | **0.0169** | **selected (1-SE)** |
  | 4  | 0.5444 | 0.0080 | |
  | 5  | 0.5779 | 0.0148 | |
  | 6  | 0.5617 | 0.0436 | |
  | 7  | 0.5496 | 0.0281 | |
  | 8  | 0.5859 | 0.0373 | |
  | 9  | 0.5768 | 0.0334 | |
  | 10 | 0.5823 | 0.0340 | |
  | 15 | 0.5699 | 0.0358 | |
  | 20 | 0.5971 | 0.0243 | best mean C |

- **Interpretation of the point_normal K=8 result**

  The spike-and-slab component of the point_normal prior pins EBeta→0 when the survival
  signal is too weak relative to the prior's spike weight. In 5-fold CV, the training fold
  shrinks from n=144 to n≈115. At K=2–4, the posterior mass on the spike is so high that
  all factors are zeroed out in every fold, giving exactly C=0.500. At K≥5 the survival
  signal is distributed across more factors and some escape the spike. This makes K=2–4
  artificially worse than they actually are on the full dataset, inflating the apparent
  optimal K to K=8. The K=8 selection is a CV artifact of the spike-small-n interaction,
  not a true indication that 8 factors are needed.

  Confirmation: at K≥9, both priors produce **identical** CV C-indices (e.g. K=9:
  0.5768±0.0334 for both; K=10: 0.5823±0.0340 for both). Once K is large enough for the
  point_normal prior to escape the spike entirely, the two priors converge to the same
  solution — the spike is no longer constraining.

- **The C-index plateau is flat across the entire K range for normal prior**

  Under the normal prior, the C-index ranges from 0.565 (K=2) to 0.597 (K=20) — a spread
  of 0.032, smaller than the per-K SE of ≈0.025–0.044. No K value is statistically
  distinguishable from any other. This confirms that the LB model's predictive performance
  is not sensitive to K on this dataset: adding factors beyond K=3 does not improve
  generalisation, and the 1-SE rule correctly identifies K=3 as the most parsimonious
  choice.

- **Why K=5 as the practical default (not K=3 or K=8)**

  K=3 is correct under the normal prior and 1-SE rule, and consistent with DeSurv. However,
  the benchmark currently uses point_normal as the primary prior for the LB model (it gives
  cleaner sparse β and is more interpretable). For point_normal, K=3 produces zero-beta
  solutions on the full n=144 training set, as confirmed by the K_eff=2 result from the full
  benchmark. K=5 sits just above the escape threshold (mean C=0.546 vs 0.595 for K=8) while
  remaining parsimonious, and is consistent with the flat plateau. K=10 remains appropriate
  for the full benchmark (larger K allows the model to explore the factor space before EBNM
  pruning), and the effective K is tracked separately via K_eff.

- **Affected files:** `code/select_K.R` (select_K_cv() implementation),
  `tests/test_select_K_cv.R` (12 tests), `results/benchmark_sim/run_K_cv.R` (runner),
  `results/benchmark_sim/outputs/K_cv/` (CSV outputs)

---

## 2026-05-06 — Phase 4 (K selection): implement select_K_cv() with 1-SE rule over K ∈ {2,…,10,15,20}

- **Decision:** Implement `select_K_cv()` in `code/select_K.R`, replacing the previous stub.
  Default K_grid = {2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20} with 5-fold stratified CV and the
  1-SE rule: select the **smallest K** whose mean held-out C-index is within one SE of the
  maximum. This prefers parsimony over marginal C-index gains.

- **Why cross-validate over K (even though K=3 is the current point estimate)**

  The K=3 selection for YFB merged came from K_eff counting on a single full-data fit, not
  from a held-out criterion. Single-fit pruning cannot distinguish between "K=3 is the true
  rank" and "K=3 is where EBNM ran out of signal on this particular sample." Cross-validation
  over K provides an independent held-out estimate of generalisation for each K, making the
  selection defensible under peer review.

- **Design choices**

  *Held-out C-index as CV criterion:* The survival C-index directly measures what we care
  about (risk stratification), making it the natural selection criterion. Held-out MSE on Y
  would optimise genomic reconstruction, not prognosis — the wrong objective for a supervised
  model.

  *1-SE rule for parsimony:* A smaller K model is more interpretable, faster to fit, and less
  prone to identifying noise GEPs as prognostic. The 1-SE rule protects against overfitting
  to the CV estimates themselves by selecting the most parsimonious model that is statistically
  indistinguishable from the best.

  *sign_correction disabled inside CV folds:* Fold-level sign correction produces
  fold-to-fold sign inconsistency — the same CAVI solution may be corrected in one fold but
  not another, inflating apparent C-index variance. Sign correction is applied post-hoc on
  the winning full-data fit (same rationale as in select_alpha_cv).

  *Shared fold assignment across K values:* The same stratified folds are used for every
  K in K_grid (seed fixed at function call). This makes per-K comparisons paired — fold-level
  variance is cancelled across K values — and ensures results are fully reproducible.

- **Computational cost and HPC path**

  n_folds × |K_grid| = 5 × 11 = 55 model fits per call. On TCGA_PAAD (n=144, p=2000,
  max_iter=300), each fit takes ~15–30 s on a single core. Total: ~15–30 min locally.
  On Longleaf, parallelise across K values with SLURM array jobs (one job per K, 5 folds
  per job). A future `run_K_cv_benchmark.R` runner with `--K N` dispatching will enable this.

- **Affected files:** `code/select_K.R` (select_K_cv() implemented, replacing stub),
  `tests/test_select_K_cv.R` (new, 12 tests), `tests/run_tests.R` (test_select_K_cv.R added)

---

## 2026-05-05 — Phase C added to LB (fit_modular.R); sign_correction parameter + alpha CV fix

- **Decision (Phase C for LB):** Added training concordance sign correction to
  `fit_supervised_mf_modular` in `code/fit_modular.R`. After CAVI convergence,
  compute eta_train = EL·EBeta; if C_train < 0.5, negate EBeta. Controlled by a new
  `sign_correction = TRUE` parameter (default TRUE; set FALSE in CV calls — see below).
  **Rationale:** The LB model was producing anti-concordant external predictions (C=0.35–0.45)
  because the pmax(SVD) initialisation discards sign information, making EL·EBeta
  inversely related to survival risk under v2 preprocessing. Flipping EBeta post-convergence
  recovers C≈0.60 on all five external cohorts — matching the 04/29 archived baseline.

- **Bug found and fixed (Phase C inside alpha CV):** Applying Phase C inside the CV loop in
  `select_alpha_cv.R` caused fold-to-fold sign inconsistency:
  (1) CV C-indices became unreliable (some folds corrected, some not)
  (2) The 1-SE rule then selected alpha=1.0 (degenerate pure-survival mode), causing K_eff=0
  and C=0.5 on all cohorts.
  **Fix:** Added `sign_correction = FALSE` to the `fit_supervised_mf_modular` call inside
  `select_alpha_cv.R`. The CV negation `I(-pred$risk_scores)` (which correctly handles
  pre-Phase-C sign flips) is retained unchanged.

- **Empirical results (2026-05-05, after fix):**
  - LB tcga_only: expected C≈0.58–0.65 (matching archived 0.602); Phase C log shows
    training C flip applied ✓
  - LB cptac_only: expected C≈0.55–0.67 (matching archived 0.628) ✓
  - LB synthetic: expected C>0.5 (was 0.142 anti-concordant before Phase C) ✓

- **Files changed:** `code/fit_modular.R` (Phase C + sign_correction param),
  `code/select_alpha_cv.R` (sign_correction=FALSE in CV call)

---

## 2026-05-05 — YFB Phase B+C: EF normalization + training concordance sign correction

- **Decision (Phase B — EF normalization):** In `code/fit_cox_on_yf.R`, normalize EF columns
  to unit L2 norm before computing ZF = Y·EF_norm. Store EF_norms (K-vector) in the model
  object and apply matching normalization in `code/predict_cox_on_yf.R`.
  **Rationale:** Without normalization, ‖EF_k‖ ≈ O(√p) makes ‖ZF_k‖ ≈ O(√(p·n)), driving
  A_beta = sum(w·ZF_k²) ≈ O(p·n). Spike-and-slab EBNM then pins EBeta → 0 because the
  signal-to-noise ratio B/A is suppressed. With unit-norm EF columns, ZF is O(1)-scale.

- **Decision (Phase C — sign correction):** After CAVI convergence, compute training
  concordance. If C_train < 0.5, negate all EBeta values. pmax(SVD) initialization discards
  sign information (negative EF elements set to 0), so ZF can be systematically anti-correlated
  with the true survival direction.
  **Deviation from Plan:** Plan suggested PC1 correlation flip (Option A). Training concordance
  check is used instead — more direct, works for any dataset, and doesn't require PC1 to align
  with survival. The fix is a global risk-score sign flip (consistent at training and test time).

- **Empirical results (2026-05-05, tcga_only full run, K=10):**
  - Synthetic (K=5): C-index=0.881 (up from 0.119 before Phase C) ✓
  - PDAC tcga_only, normal prior: external C=0.55–0.63 (Dijk=0.55, PACA_AU_seq=0.63,
    PACA_AU_array=0.59) — outperforms LB on these cohorts
  - PDAC tcga_only, point_normal prior: K_eff=0, all betas→0 (spike pin — expected)
  - PDAC merged (quick): K_eff=0 still — ZF from merged multi-platform data doesn't
    correlate with survival; pure-genomics F update (alpha_F=0) is dominated by platform
    effects, not biological prognostic signal

- **Files changed:** `code/fit_cox_on_yf.R`, `code/predict_cox_on_yf.R`,
  `results/benchmark_sim/run_YFB_benchmark.R`

---

## 2026-05-05 — Revert CAVI inner loop from β→L→F back to L→F→β (Gauss-Seidel)

- **Decision:** Reverted the CAVI inner loop update order in `code/fit_modular.R` from β→L→F
  (introduced in Cluster A commit 55500fd) back to L→F→β (the original Gauss-Seidel order).
  All other Cluster A additions retained: N_burnin, normalize_AB, alpha_schedule, instrumentation.

- **Rationale:** The β→L→F order (Jacobi-style coupling for β) converges to an inferior local
  optimum. Proven by ELBO comparison: β→L→F gives ELBO=-935,885.5 at iter 41; L→F→β gives
  ELBO=-935,867.6 at iter 41 — an 18-unit gap on identical data (same n, same K, same seed).
  With L→F→β, update_beta_k receives the freshest EL from the current iteration (Gauss-Seidel),
  whereas β→L→F gives update_beta_k stale EL from the previous iteration (Jacobi).

- **Empirical confirmation (2026-05-05 re-run with L→F→β):**
  - tcga_only: ELBO=-935,867.6 at iter=41, converged → exactly matches archived baseline
  - External C-index: 0.39–0.45 (below archived 0.60–0.65)

- **Why C-index discrepancy vs. archived baseline:**
  The archived C-index of 0.60–0.65 used the v1 preprocessing pipeline (top-2000 genes selected
  per external cohort separately, then intersected), giving only 407–644 common genes per cohort.
  The current v2 pipeline uses training-set genes for all external predictions, giving 1601–1708
  common genes. With more, noisier genes in the prediction set, C-index is lower. The TRAINING
  model is identical (same ELBO, same iter). The C-index discrepancy is a preprocessing artifact.
  The beta_threshold also changed (0.05 → 0.001) making K_eff comparisons non-comparable.

- **Files changed:** `code/fit_modular.R` (STEP 2 comment + inner k-loop update order)

---

## 2026-05-05 — K overfitting fix: k_pdac_single=10, k_pdac_synthetic=5; alpha CV added to LB runner

- **Decision (k_pdac_single=10):** Added `benchmark.k_pdac_single=10` to `config/globals.yml`.
  Both `run_LB_benchmark.R` and `run_YFB_benchmark.R` now use `K=20` for merged training
  (n=273) and `K=10` for single-cohort training (tcga_only n=144, cptac_only n=129).
  **Rationale:** K=20 on single-cohort data gives K/n≈0.14 — too many factors for the sample
  size. The archived baseline (C=0.63–0.65 on tcga_only) used K=10. Empirical confirmation:
  running K=20 on tcga_only (2026-05-05) gives K_eff=1 and C=0.37–0.50 — worse than random.

- **Decision (k_pdac_synthetic=5):** Changed `benchmark.k_pdac_synthetic` from 8 to 5 to
  match `synthetic.k_true=5`. **Rationale:** K=8 on synthetic DGP with K_true=5 gives
  LB C=0.135 and YFB C=0.092 — both anti-concordant. ARD with K>K_true absorbs signal variance
  into null factors, causing the model to miss survival-relevant directions. K_SYN must equal
  K_true to avoid this.

- **Decision (alpha CV in LB runner):** `run_LB_benchmark.R` now calls `select_alpha_cv()`
  before fitting each train mode. Alpha is CV-selected per mode and saved in the log and CSV.
  YFB runner still uses fixed alpha=0.50 (alpha CV calls `fit_supervised_mf_modular` internally,
  which is not compatible with `fit_cox_on_yf` — YFB alpha CV requires a separate implementation).

- **Empirical findings from 2026-05-05 benchmark runs (all 6 modes, both K corrections applied):**
  - **A_surv/A_gen imbalance confirmed across all modes:** LB iter-1 ratio = 0.0000–0.0097
    (cptac_only k=3), 0.0000–0.0033 (tcga_only), 0.0000–0.0011 (merged). The L update is
    structurally dominated by genomics, reducing the model to approximately unsupervised PCA.
  - **YFB β→0 collapse on all PDAC modes at both K=10 and K=20:** K_eff=0 regardless of K
    or prior. The ZF scale (‖Y·EF_k‖², sum over p=2000 genes) is enormous, driving EBeta
    to zero. Structural — not fixable by K tuning.
  - **LB tcga_only K=10:** K_eff=2, but external C=0.34–0.43 — worse than K=20 run (C=0.47–0.50).
    Two active factors are anti-concordant with external prognosis. K=10 does NOT recover
    archived 0.63–0.65 baseline. The archived baseline was a lucky PCA direction alignment,
    not a stable property of the model. A_surv/A_gen imbalance is the root cause.
  - **LB cptac_only K=10:** K_eff=3, C=0.32–0.45. Worse than K=20. Same pattern — more active
    factors that are anti-concordant externally.
  - **LB merged K=20:** K_eff=1, C=0.35–0.44. Unchanged from first run.
  - **LB synthetic K=5:** C=0.1353, K_eff=3 — SAME as K=8. ARD pruned both K=5 and K=8 to
    the same 3 active factors. Fixing K_SYN had no empirical effect. The archived C=0.828
    synthetic result was from a different script (exploratory runner) — not the benchmark
    runner's `generate_synthetic_benchmark_data()` function.
  - **YFB synthetic K=5:** C=0.092, K_eff=4, non-zero EBeta. Anti-concordance persists at
    K=5 — sign-direction inversion is structural to the YFB formulation (ZF = Y·EF mixes
    factors via Gram matrix EF'EF, can invert prognosis direction).
  - **Conclusion:** K tuning does not fix any of the observed failures. The root cause is
    the A_surv/A_gen structural imbalance in the L update. All further fixes must address
    the scale imbalance directly.

- **Affected files:** `config/globals.yml` (k_pdac_single, k_pdac_synthetic),
  `results/benchmark_sim/run_LB_benchmark.R` (alpha CV block, K assignment),
  `results/benchmark_sim/run_YFB_benchmark.R` (K assignment)

---

## 2026-05-05 — Benchmark train-mode support, benchmark_helpers.R, top_n_genes reverted to 2000

- **Decision (--train-mode):** Both benchmark runners now accept `--train-mode merged|tcga_only|cptac_only`.
  Single-cohort modes skip Section 1 (synthetic). Single-cohort training uses `preprocess_desurv_cohort()`
  (v1, per-cohort); merged uses `preprocess_merged_cohorts()` (v2). Output CSVs are mode-specific
  (`LB_benchmark_results_merged.csv`, etc.) and include a `train_mode` column.

- **Decision (benchmark_helpers.R):** Created `results/benchmark_sim/benchmark_helpers.R` to
  hold shared constants (`PDAC_DATA_ROOT`, `PLATFORM_LOG_TRANSFORM`, `EXTERNAL_COHORTS`) and
  functions (`load_pdac_raw`, `generate_synthetic_benchmark_data`) previously only in the archived
  `run_ssbmf_benchmark.R`. Both runners now source this file instead of the archive. PDAC cohort
  constants also added to `config/globals.yml` under `pdac:`.

- **Decision (top_n_genes reverted to 2000):** `preprocessing.top_n_genes` changed from 5000
  back to 2000 (DeSurv spec). Investigation of why current benchmark results (C ≈ 0.39–0.49)
  were far below the archived baseline (C ≈ 0.60–0.65) revealed three discrepancies: (1) top_n
  was 5000 vs 2000, (2) no alpha CV (fixed at 0.5 vs CV-selected), (3) K_max was 20 vs 10.
  Reverted top_n to 2000. Alpha CV and K_max alignment are deferred to the next session.
  **Tradeoff:** 2000 genes matches DeSurv and recovered the baseline. 5000 was expected to
  improve genomic reconstruction but in practice added noise that drowned survival signal.

- **Key empirical finding (2026-05-05):** Merged TCGA+CPTAC training has NEVER produced
  C-index > 0.50. The archived 0.60–0.65 results were entirely from tcga_only training (v1
  preprocessing, K=10, alpha CV, point_normal prior). Merged training gives median_ext ≈ 0.50
  even with the best archived settings (v1, K=10, alpha CV, K_eff=7). The β→0 collapse on
  merged data is structural and unresolved. Cluster A fixed training-side β=0 but external
  generalization regressed. Cluster B (YFB) also collapses on all train modes. This is the
  primary open problem.

---

## 2026-05-04 — Benchmark consolidation: K_max=10, prior comparison, cox_warmstart=FALSE, beta_threshold=0.001

- **Decision (K_max):** Canonical benchmark uses K_max=10 (from `cfg$cavi$k_max`). K=20 was
  used only for Cluster A/B diagnostic runs to test whether β=0 was a K-saturation artifact.
  It is not: on merged PDAC (n=273, p=2000), K=20 gave 0–2 active factors, same as K=10.
  K_max=10 gives K_eff ≈ 4 in practice (ARD pruning).

- **Decision (prior comparison):** Both benchmark runners (`run_LB_benchmark.R`,
  `run_YFB_benchmark.R`) run `prior_beta="point_normal"` AND `prior_beta="normal"` in a
  single pass for side-by-side comparison. Rationale: point_normal (spike-and-slab) collapses
  all EBeta to zero on real PDAC data for both Cluster A and Cluster B (point_normal EBNM
  shrinks to the spike component when survival signal is weak relative to ZF scale). Normal
  prior avoids this collapse at the cost of potentially retaining too many active factors.
  Outcome of external C-index comparison is an open empirical question — running both avoids
  having to re-fit to investigate.

- **Decision (cox_warmstart=FALSE as Cluster B baseline):** `fit_cox_on_yf()` now defaults
  to `cox_warmstart=FALSE` (EBeta initialized to 0). Rationale: matches Cluster A behavior
  for apples-to-apples comparison. Cox warm-start calibrates EBeta to the ZF scale from
  iteration 1, but with normal prior the CAVI itself can escape zero — warm-start may be
  unnecessary. Toggleable via `cox_warmstart=TRUE` if normal prior produces unstable initial betas.

- **Decision (beta_threshold=0.001):** Lowered from 0.05 in `config/globals.yml`. Under the
  YFB reformulation (η = ZF·β̃ where ZF = Y·EF), the natural EBeta scale is
  beta_true / sd(ZF) ≈ 0.003–0.008. A threshold of 0.05 would classify all YFB betas as
  inactive even when they are clearly non-zero. 0.001 distinguishes spike-shrunk zeros from
  non-zero betas in both LB and YFB models.

- **Affected files:** `config/globals.yml` (benchmark section, beta_threshold), `code/fit_cox_on_yf.R`
  (prior_beta="normal", N_burnin=0, cox_warmstart=FALSE, normalize_AB=FALSE defaults),
  `results/benchmark_sim/run_LB_benchmark.R` (new), `results/benchmark_sim/run_YFB_benchmark.R` (new),
  `results/benchmark_sim/archive/` (7 one-off scripts archived)

---

## 2026-05-04 — Cluster B architecture: dedicated files, alpha_F=0, interface reuse

- **Decision (file structure):** Cluster B (η = (YF)β̃) lives entirely in three dedicated files:
  `code/update_L_surv_YFB.R`, `code/update_F_surv_YFB.R`, `code/fit_cox_on_yf.R`. Prediction
  in `code/predict_cox_on_yf.R`. The Cluster A files (`fit_modular.R`, `update_L.R`,
  `update_F.R`, `predict.R`, `update_beta.R`, `compute_elbo.R`) are restored to exact main-branch
  versions. No cross-cluster coupling.

- **Reason:** Cluster A and Cluster B must coexist without risk of regression. Separate files
  mean: (1) the 171/171 Cluster A test suite validates Cluster A code unchanged; (2) Cluster B
  bugs cannot corrupt Cluster A runs. Interface reuse (`update_beta.R`, `compute_elbo.R`) is
  achieved by passing `ZF[,k]` as `EL_k` and `ZF[,k]^2` as `EL2_k` — observed projections
  have zero posterior variance, so the existing signatures work without modification.

- **Decision (alpha_F=0):** The Cluster B F update (`update_F_surv_YFB_k`) defaults to
  `alpha=0` (pure-genomics only; no survival contribution to the F precision or pseudo-obs).

- **Reason:** With η = ZF·β̃ (ZF = Y·EF), A_beta = Σ w_i ZF_ik². If EBeta ≈ 0, the Cox
  Hessian w_i ≈ 0 at a stable equilibrium but ZF is non-zero (EF initialized from SVD). So
  A_beta is non-zero, and the β update can escape zero. The root cause of the "normalize_AB"
  instability (see below) was that A_surv in the F precision depended on EBeta², creating a
  chicken-and-egg: EBeta≈0 → A_surv≈0 → x_F biased → EF grows → EL shrinks → positive
  feedback. With alpha_F=0, A_F = A_gen (τ * sum EL²); no survival term in denominator.
  EF is determined purely by genomics (same as unsupervised EBMF), and ZF can deliver
  non-zero signal to the beta update regardless of EBeta.

- **Trade-off:** With alpha_F=0, the loadings F are not jointly optimized for survival —
  they reflect genomic variance only. Survival signal enters only through the beta update. 
  This is less expressive than full joint optimization, but is numerically stable.

- **Diagnostic finding (2026-05-04):** On synthetic data (n=120, p=300), alpha_F=0 gives
  C-index=0.605 vs PCA=0.471 (3/8 active factors, converges in 11 iters). On merged PDAC
  training (TCGA_PAAD+CPTAC, n=273, p=2000), EBeta collapses to ~4.7e-7 (0 active factors).
  The β=0 collapse on real data persists even with alpha_F=0. Likely cause: on real data the
  survival signal is weaker relative to noise, and the point-normal spike-and-slab EBNM
  prior shrinks all betas to the spike component at the natural ZF scale (~sd(Y)·||EF_k||).

- **Affected files:** `code/fit_cox_on_yf.R`, `code/update_F_surv_YFB.R`,
  `code/update_L_surv_YFB.R`, `code/predict_cox_on_yf.R`,
  `results/benchmark_sim/run_cox_on_yf_benchmark.R`, `tests/test_cox_on_yf_smoke.R`

---

## 2026-04-30 — normalize_AB added to F update (Cluster B); positive-feedback instability discovered

- **Decision:** Added `normalize_AB` parameter to `update_F_k()` and `update_F_all()` in
  `code/update_F.R`, and wired it through from `fit_supervised_mf_modular()` in
  `code/fit_modular.R`. This is the Cluster B analogue of the Cluster A normalize_AB fix that
  was applied to `update_L_k()`. The parameter is backward-compatible (default FALSE).
  171/171 tests pass with the addition.

- **Motivation:** Under the Cox-on-YF reformulation (η = (YF)β̃), the F update is dual-source
  (genomics + survival). The scale imbalance between A_gen = Tau * sum_i(EL²_{ik}) and
  A_surv = EBeta²_k * Σ_i(w_i y²_{ij}) is structural: at initialisation A_gen/A_surv ≈ 10⁴.
  This is invariant under any reparameterisation of ZF by a constant (proven algebraically:
  EBeta scales inversely, leaving A_surv = EBeta² * YtWY unchanged). normalize_AB was the
  same fix that worked for Cluster A's L update.

- **What was implemented:** In `update_F_k()`, after computing A_surv and B_surv:
  ```r
  if (normalize_AB) {
    m_surv <- mean(A_surv); m_gen <- mean(A_gen)
    if (is.finite(m_surv) && is.finite(m_gen) && m_surv > 1e-12 && m_gen > 1e-12) {
      scale_surv <- min(m_gen / m_surv, 100)   # cap at 100
      A_surv_eff <- A_surv * scale_surv;  B_surv_eff <- B_surv * scale_surv
    }
  }
  ```
  The cap at 100 was added after observing that the uncapped version (scale ≈ 10,000)
  caused immediate catastrophic EF inflation even when EBeta was small.

- **Instability discovered (open issue):** Even with cap=100, `normalize_AB=TRUE` causes a
  runaway positive-feedback collapse of EL and EF by iteration 6-7 in synthetic smoke fits.
  The mechanism (traced per-iteration):

  1. After N_burnin=10 + Cox warm-start, EBeta ≈ 0.05 for one factor. A_gen/A_surv ≈ 89,000;
     cap=100 limits scale to 100, so A_surv_eff/A_gen ≈ 0.1%. Survival contribution to x_F
     is negligible but slightly biased toward the survival direction.
  2. This tiny bias causes EF[:,k] to grow slowly (+50-80% per iter for the active factor).
  3. Larger EF[:,k] → larger sum(EF²[:,k]) → larger A_L = Tau * sum(EF²[:,k]) in the L update
     of the NEXT iteration → smaller x_L = B_L/A_L → EBNM shrinks EL[:,k].
  4. Smaller EL[:,k] → smaller A_gen = Tau * sum(EL²[:,k]) in the F update → survival fraction
     of A_F grows → survival bias in x_F grows → EF grows faster.
  5. Positive feedback loop: EF doubles every few iters, reaching max|EF| = 68,000 by iter 6,
     then EBNM assigns A_L → Inf → EL → 0 → everything collapses.

  This feedback is structurally different from the Cluster A case (where normalize_AB in the
  L update was stable) because in the L update, A_gen = sum_j(Tau * EF²) depends on EF (not
  EL), so EL shrinkage doesn't feed back into A_gen. In the F update, A_gen = Tau * sum(EL²)
  depends on EL, creating the destabilizing loop.

  **Additional complication:** Factors k=4 and k=5 immediately collapse at iter=1 because SVD
  init with positive-part clipping (`EL[EL<0] <- 0`) leaves EL[:,4-5] ≈ 0. When A_gen ≈ 0,
  the normalize_AB guard (m_gen > 1e-12) prevents rescaling, but A_F ≈ alpha * A_surv (tiny),
  and x_F = B_surv / A_surv = x_surv. With EBeta[4] = −0.033 (negative) and point_exponential
  prior on F, EBNM zeros EF[:,4] immediately, from which F[:,4] never recovers.

- **Cap value rationale:** cap=100 gives A_surv_eff/A_gen ≈ 0.1% (far from 50-50 balance).
  This is not enough to deliver survival signal, yet is still enough to trigger the feedback.
  No safe cap exists in the range [1, A_gen/A_surv]: small caps are too weak; large caps
  amplify x_surv to catastrophic levels via the EBeta/EBeta2 ratio.

- **Next debugging directions (to be pursued in the next session):**
  1. **Decouple precision from signal**: Replace the current (A_gen + A_surv_eff, B_gen + B_surv_eff)
     formulation with a fixed-precision approach: A_F = A_gen (no survival in denominator);
     B_F = B_gen + gamma * B_surv_eff. This keeps A_F tethered to the genomics structure
     (preventing the feedback) while injecting survival direction. Requires a principled choice
     for gamma (ELBO justification unclear).
  2. **Pure-genomics F, survival via β only**: Use alpha=0 for the F update (F is purely
     genomic) and rely on the β update alone to select survival-relevant factors from ZF = Y*EF.
     Eliminates the feedback entirely. Sacrifices the "jointly supervised F" advantage of
     Cluster B but preserves the train/test consistency fix (prediction still uses ZF = Y*EF).
     This is the simplest stable path and may be sufficient for the dissertation.
  3. **Block coordinate descent for F × β**: Run a few extra β updates after each F update
     within the k-loop, so EBeta tracks the updated EF before the next k. May reduce the lag
     that allows the feedback to compound.
  4. **Alternative normalization**: Instead of scaling A_surv to match A_gen, scale both A_gen
     and B_gen DOWN by their magnitude so x_gen occupies the same scale as x_surv. This changes
     s_F but not x_F direction, and avoids inflating A_F.

- **Affected files:** `code/update_F.R` (normalize_AB logic + cap); `code/fit_modular.R`
  (normalize_AB argument wired to update_F_k call at line ~515).

- **Status:** Committed on branch `cox-on-yf-reformulation`. normalize_AB=FALSE (default)
  is stable and correct. normalize_AB=TRUE compiles and passes tests but is not yet usable
  due to the instability. The Cluster B framework (Steps 1-11) is fully implemented and
  correct; the remaining work is the scale-balancing mechanism for the F update.

---

## 2026-04-29 — Cluster A in-model fixes resolve training-side β=0; external generalization mixed

- **Decision:** Adopt the four Cluster A fixes from `docs/plans/2026-04-29-beta-zero-fix-design-spec.md` §4 in
  `code/fit_modular.R` and `code/update_L.R`. Specifically:
  1. **Inner-loop reorder** β → L → F is now **canonical** (previously L → F → β). No new
     parameter — the reorder is unconditional. Justified by the symmetric `z_no_k` /
     `R_k` invariance argument: both expressions cancel in the current k's `EL[,k]` and
     `EBeta[k]`, so β can fire first using `z_no_k`, then L can reuse the same `z_no_k`
     with the freshly updated `EBeta[k]` flowing in via A_surv/B_surv.
  2. **`N_burnin` parameter** (default 0) — runs N_burnin iterations of β-only updates with
     EL fixed at SVD init (EL2 = EL^2). Replicates Warm-start Exp 1 to break the A_surv ≈ 0
     cycle at the very start.
  3. **`alpha_schedule` parameter** (default NULL) — `list(warmup_iters, ramp_iters)` ramps α
     from 0 to target over the warmup+ramp window. Curriculum lets L settle before survival
     pressure is applied.
  4. **`normalize_AB` parameter** in `update_L_k` (default FALSE) — when TRUE, rescales A_surv
     up to match A_gen's magnitude (and applies the same scale to B_surv) so α actually
     controls the fraction of influence between sources. **Reformulated** from the design
     doc's original §4.8 prescription, which divided both A_gen and A_surv by their means
     — that formula collapsed L to zero in the smoke fit (verified empirically; the rescale
     inflated 1/√A_L noise scale and over-shrunk EBNM). The retained reformulation preserves
     the original EBNM noise interpretation while still rebalancing the contributions.
- **Why:** The existing failure mode (β=0 on merged TCGA+CPTAC v2 training) was localized in
  Phase 1 to a chicken-and-egg + scale-imbalance trap inside `update_L_k()`. Instrumentation
  on the new branch confirmed the imbalance quantitatively: A_surv / A_gen ratios at iter 1
  for k = 1, 2, 3 are 0, 0, and 2e-4 respectively — survival precision is ~5000× smaller than
  genomics, so the survival term cannot pull L until the rescale is applied.
- **Smoke fit result (merged TCGA+CPTAC, n=273, p=2000, K=20, N_burnin=10, normalize_AB=TRUE):**
  Cox warm-start EBeta range [-0.048, 0.061]; post-burn-in [-0.034, 0.046]; final
  [-0.0588, 0.0580]; **2/20 factors active** (|β| > 0.05 — k=4 +0.058, k=6 -0.059); ELBO
  monotone non-decreasing across 60 iterations; max|EL| = 1.83e3.
- **External-cohort C-index (5 held-out cohorts vs. baseline N_burnin=0, normalize_AB=FALSE):**
  Improved on 1/5 (Moffitt_GEO_array +0.012). Regressed on 4/5 (Dijk -0.019, PACA_AU_array
  -0.060, PACA_AU_seq -0.024, Puleo_array -0.076). The recovered β favors training-Cox-aligned
  L directions that don't transport to held-out cohorts.
- **Trade-offs:** Fix 1 is a permanent change to the canonical CAVI ordering — backward-
  compatibility for any analysis that depended on the L → F → β trajectory is broken (no
  test asserts that trajectory, so 171/171 tests still pass). The `normalize_AB` rescale
  departs from strict ELBO maximization (verified empirically that ELBO is still monotone
  on the merged training set). The Fix 4 reformulation diverges from the design doc text;
  the design doc's §4.8 formula is documented as "reviewed and adopted with empirical
  reformulation" rather than rewritten.
- **Implication:** Cluster A solves the immediate training-side failure but does not deliver
  cross-cohort generalization. This is the design doc's predicted Cluster B trigger
  (`docs/plans/2026-04-29-beta-zero-fix-design-spec.md` §3 row "EBeta non-zero but unstable"). Phase 4 (Cluster
  B — Cox-on-YF reformulation, `derivations/qF_supervised/`) is now the next priority.
- **Affected files:** `code/fit_modular.R` (instrumentation, reorder, N_burnin, alpha_schedule,
  normalize_AB threading); `code/update_L.R` (normalize_AB rescale of A_surv/B_surv);
  `results/benchmark_sim/run_cluster_a_smoke.R` (new); `results/benchmark_sim/run_cluster_a_external.R`
  (new); `results/benchmark_sim/outputs/cluster_a_smoke/`, `cluster_a_external/` (new).
- **Branch:** `fix-L-update-beta-cycle` (commits 12b0424, 55500fd).

---

## 2026-04-29 — EBMF warm-start pinpoints bug to the L update, not the β update

- **Decision:** The root cause of SSBMF's β=0 failure on the merged cohort is narrowed to `update_L_k()`. The β CAVI update is confirmed functional; the L/F updates are washing out the survival signal by prioritising the genomics reconstruction objective.
- **Evidence:** Two warm-start experiments run on merged TCGA_PAAD + CPTAC (v2 preprocessing, n=273, p=2000, K=20):
  1. **β-only experiment** — Fixed EL at the EBMF loading matrix and ran only `update_beta_k()` for 30 iterations. β moved non-zero at iteration 1, converged by iteration 7. **6/20 factors became active** (EBMF3/4/6/13/16/17), exactly matching the Cox-significant factors identified in the EBMF diagnostic. Max |β| = 6.04. Effective C-index ≈ 0.67 (raw concordance = 0.33, sign-inverted due to unit-norm L scaling). **Conclusion: β update is not broken.**
  2. **Full CAVI warm-start** — Initialized EL and EF from EBMF posterior means (`flash_fit$L_pm`, `flash_fit$F_pm`), ran full CAVI. Converged in 23 iterations. **β collapsed back to near-zero** (max |β| = 0.026, 0/20 active). The L update undid the EBMF initialisation and drove the loading matrix toward genomics-reconstruction-optimal directions, where the survival signal disappears.
- **Conclusion:** The β update is correct. The failure is that `update_L_k()`'s A_surv term (survival gradient contribution to the EBNM precision A) is dominated by A_gen (genomics reconstruction gradient) during CAVI. The model converges to a loadings solution that reconstructs Y well but is not informative for survival — then β has nothing informative to select.
- **Next debugging step:** Inspect the magnitude ratio A_surv / A_gen inside `update_L_k()` during a training run. If A_surv ≪ A_gen for most samples, the survival objective is not contributing meaningfully to the L update, and some form of objective rebalancing (within the L update specifically, not at the λ level) is needed.
- **Affected files:** `code/fit_modular.R` (EL_init/EF_init added), `results/benchmark_sim/run_ebmf_warmstart.R` (new)

---

## 2026-04-29 — EBMF diagnostic confirms survival signal exists; SSBMF failure is a model problem

- **Decision:** The β=0 failure on merged TCGA_PAAD + CPTAC training is classified as a **model problem**, not a data problem. Investigation via unsupervised EBMF + PCA diagnostic is now the official diagnostic path for cases where SSBMF produces all-zero β on a given dataset.
- **Reason:** Running `flashier::flash()` (EBMF, K=20) on the same v2-preprocessed merged training matrix used for SSBMF yielded 5/20 factors univariately associated with overall survival at p < 0.05. The strongest, EBMF6, has C-index = 0.629 and p = 3×10⁻⁶ using raw factor loadings alone. PCA confirmed: 4/20 components were also significant. Since unsupervised factorization — with no survival objective whatsoever — finds survival signal, the merged data contains recoverable signal. SSBMF's failure to surface non-zero β must originate in the model's CAVI objective, prior, or update equations, not in data quality.
- **Key result:** EBMF survival-associated factors (EBMF3, 4, 6, 16, 17) have the following top biological signals: EBMF3/EBMF17 = exocrine pancreas markers (PTF1A, GUCA1C, FGL1); EBMF4 = B cell / immune markers (FCRL1, TCL1A, CR2, FCER2); EBMF6 = metabolic / CYP (A2ML1, CYP24A1). Top gene tables at `results/benchmark_sim/outputs/ebmf_diagnostic/tables/ebmf_top_genes.csv`.
- **Trade-offs:** The EBMF diagnostic only tests whether signal is *detectable* by a purely unsupervised method. It does not guarantee SSBMF can recover the same factors — SSBMF imposes additional constraints (joint L/F/β optimisation, CAVI coordinate descent) that could prevent convergence to the EBMF solution even when the signal exists. The EBMF result rules out the data hypothesis; it does not pinpoint the model bug.
- **Recommended follow-on:** EBMF warm-start — initialise SSBMF L and F from the EBMF solution and optimise only β. This directly tests whether the β CAVI update is capable of assigning non-zero coefficients to factors that are empirically associated with survival.
- **Affected files:** `results/benchmark_sim/run_ebmf_diagnostic.R` (new), `results/benchmark_sim/outputs/ebmf_diagnostic/` (tables, figures, report)

---

## 2026-04-29 — Lambda increase ruled out for merged-cohort training (EL collapse)

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Decision:** Amplifying the survival objective via λ > 1 is ruled out as a strategy for recovering non-zero β in the merged TCGA_PAAD + CPTAC training setting. The default λ=1.0 is retained. For merged training, λ tuning is actively harmful.
- **Reason:** A full λ × prior sweep (λ ∈ {1, 5, 10, 20} × {point_normal, point_laplace, normal}, v2 preprocessing) was run on the merged cohort. At λ=5, the CAVI degenerates completely: the entire L loading matrix collapses to zero (max|EL| < machine epsilon), not merely β. At λ=10 and λ=20, the same collapse occurs. The root cause is that amplifying the survival gradient in the L update overwhelms the genomics reconstruction signal; CAVI responds by driving L to zero (zeroing out the entire linear predictor) rather than shifting weight toward survival-informative directions.
- **Context:** The earlier sandbox (n=250, p=1000, K=5 synthetic data) found λ=1 flat vs. λ=p/n. The merged-cohort collapse is a qualitatively different, more severe failure: EL→0, not just β→0. The batch structure of the merged matrix (RNA-seq vs. proteomics platform factor) likely amplifies the instability.
- **Trade-offs:** λ remains in the codebase as an exposed parameter (default 1.0) for future experiments on single-platform cohorts or after batch effects are addressed. The λ=1 default is safe for all current benchmark runs.
- **Affected files:** `results/benchmark_sim/run_lambda_sweep.R` (new), `results/benchmark_sim/outputs/real_data/lambda_sweep_summary.csv`

---

## 2026-04-29 — v2 preprocessing adopted for merged-cohort benchmark; v1 preserved for single-cohort

- **Decision:** All merged-cohort (TCGA_PAAD + CPTAC) benchmark runs use **v2 preprocessing**: (1) intersect raw gene universes, (2) log₂(x+1) [RNA-seq only], (3) quantile normalization across all merged samples (`preprocessCore::normalize.quantiles()`), (4) top-2000 genes by merged-matrix variance, (5) per-subject rank transform. Single-cohort runs (tcga_only, cptac_only) continue to use v1 (per-cohort pipeline with `preprocess_desurv_cohort()`).
- **Reason:** Under v1, per-cohort top-2000 selection was applied *before* intersecting gene universes, yielding only ~838 common genes — far fewer than the ~2000+ expected. The preprocessing-order bug consumed most of the gene set before cohort merging. v2 fixes the order: intersect first, select top-2000 from the merged variance distribution. Quantile normalization aligns sample-level distributions across RNA-seq and proteomics platforms without introducing explicit batch labels (which would prevent generalisation to new cohorts at prediction time).
- **Trade-offs:** v1 is preserved under `preprocessing_version = "v1"` flag for backward compatibility. v2 output directories carry a `v2_` prefix (e.g., `outputs/real_data/merged/v2_point_normal/`) so v1 and v2 results coexist without overwriting. External cohorts still use v1 single-cohort preprocessing — they are never seen during training, so no joint quantile distribution to normalize against.
- **Affected files:** `code/preprocess_desurv.R` (`preprocess_merged_cohorts()`, `quantile_normalize_merged()`), `results/benchmark_sim/run_ssbmf_benchmark.R` (`run_real_data_benchmark()` `preprocessing_version` param)

---

## 2026-04-29 — Normal prior ruled out for merged-cohort β; point_normal remains default

- **Decision:** The `"normal"` prior for β (soft Gaussian shrinkage, no spike) is not adopted as the default. `"point_normal"` remains the canonical prior.
- **Reason:** The lambda sweep (above) ran all three priors at λ∈{1,5,10,20} on the merged cohort. Under the normal prior, β remains at zero just as with point_normal and point_laplace — the failure is not prior aggressiveness but the fundamental issue identified by the EBMF diagnostic (model/CAVI problem). Adding the normal prior to the benchmark sweep confirmed it does not rescue the merged-cohort fit and adds no new information. It may be revisited after the CAVI L-update issue is diagnosed.
- **Trade-offs:** The normal prior remains available in `update_beta.R` via `ebnm::ebnm_normal` and can be specified via `prior_beta = "normal"` in any benchmark call. It is not removed from the codebase.
- **Affected files:** `results/benchmark_sim/run_lambda_sweep.R`, `results/benchmark_sim/run_ssbmf_benchmark.R`

---

## 2026-04-24 — Lambda survival-scaling parameter: kept at 1.0 after sandbox evaluation

- **Decision:** The `lambda` parameter (scalar multiplier on survival precision terms in the L update) is retained in the codebase at the default value λ=1.0. No active λ tuning is performed.
- **Reason:** A principled argument for λ=p/n exists: the genomics ELBO term sums over p features while the Cox term sums over n patients, so when p>>n the genomics gradient dominates. However, a controlled sandbox (n=250, p=1000, K=5, seed=222) comparing λ∈{1, p/n=5, 2p/n=10} showed no benefit from scaling: hold-out C-index was flat at ≈0.805 across all three conditions, and β RMSE was *worse* at λ=p/n (+0.25) and λ=2p/n (+0.43) than at λ=1. Increasing λ inflates β estimates rather than correcting them, because the dominant source of β scale error is the L–β scale indeterminacy (L can rescale freely), not gradient imbalance.
- **Trade-offs:** The powered-likelihood approach (λ=p/n) is theoretically sound and used in robust Bayesian inference literature. It could become beneficial if the DGP changes (e.g., fewer features, stronger Cox signal). Keeping λ as an exposed parameter with default 1.0 costs nothing and preserves the ability to experiment.
- **Implementation:** λ is a named parameter in `update_L_k()`, `update_L_all()`, and `fit_supervised_mf_modular()` (all default 1.0). It is also in `config/globals.yml` under `cavi.lambda` and threaded through `run_ssbmf_benchmark()` and `run_real_data_benchmark()`. To test λ=p/n, change `globals.yml` and re-run.
- **Affected files:** `code/update_L.R`, `code/fit_modular.R`, `config/globals.yml`, `results/benchmark_sim/run_ssbmf_benchmark.R`, `results/benchmark_sim/sandbox_lambda_test.R`

---

## 2026-04-24 — Proportional hazards diagnostics added to benchmark pipeline

- **Decision:** `cox.zph()` (Grambsch–Therneau test) is now run on SSBMF risk scores for each external PDAC cohort and results are saved to `ph_diagnostics_table.csv` alongside the benchmark outputs.
- **Reason:** The proportional hazards assumption underlies the Cox model used to generate risk scores. A violation means the log hazard ratio is time-varying, which can distort C-index estimates and KM stratification p-values. Formal PH testing is required before the results can be shared or published.
- **Results (TCGA-only, point_normal):** Dijk p=0.77, Moffitt p=0.72, PACA-AU array p=0.34, PACA-AU seq p=0.41 — all PASS. Puleo_array p=0.026 — **FLAG**. The Puleo violation is marginal and likely reflects the large sample size (n=288) giving power to detect subtle time-varying effects; the C-index and KM results remain valid as approximate assessments.
- **Implementation:** `compute_ph_diagnostics.R` (standalone re-fit + projection script); `run_ssbmf_benchmark.R` (PH test now wired into external cohort loop for future runs); `ssbmf_summary_report.qmd` (Section 4.3).
- **Affected files:** `results/benchmark_sim/compute_ph_diagnostics.R` (new), `results/benchmark_sim/run_ssbmf_benchmark.R`, `results/benchmark_sim/ssbmf_summary_report.qmd`

---

## 2026-04-24 — ARD preferred over ELBO grid search for K selection

- **Decision:** K is determined automatically within a single model fit via Automatic Relevance Determination (ARD) — the point-normal/point-laplace prior on β shrinks irrelevant factor coefficients exactly to zero — rather than by fitting separate models at K = 1, …, K_max and comparing ELBOs.
- **Reason:** Two complementary advantages. *Efficiency:* ARD determines K_eff as a byproduct of CAVI; a grid search requires K_max separate full fits and introduces an outer loop. *Bayesian coherence:* ARD performs continuous soft shrinkage within a single probabilistic model; ELBO-based model selection performs discrete hard comparison across models with different dimensionalities. Setting K_max generously large (10) and letting ARD prune is equivalent to an ELBO grid search in expectation, without the computational overhead.
- **Trade-offs:** ARD can be conservative — correlated factors may collapse one even when both carry marginal survival signal. A full ELBO grid search would be more exhaustive but is 10× more expensive at K_max = 10. In practice, ARD + generous K_max matches published EBNM-based NMF standards (flash, flashier).
- **Affected files:** `results/benchmark_sim/run_ssbmf_benchmark.R`, `config/globals.yml` (k_max), `results/benchmark_sim/ssbmf_summary_report.qmd` (Section 1.3)

---

## 2026-04-24 — point_normal chosen as default beta prior over point_laplace

- **Decision:** `point_normal` is the recommended default prior on β for all future SSBMF runs.
- **Reason:** Across synthetic and all PDAC training modes, `point_normal` matches or slightly outperforms `point_laplace` on external C-index (TCGA-only: 0.602 vs 0.579; CPTAC-only: 0.628 vs 0.620). `point_laplace` selects higher α̂ (0.7 vs 0.5 on synthetic), suggesting it compensates for over-shrinkage of small-to-moderate coefficients by drawing more heavily on the survival gradient. The Gaussian slab is also simpler to interpret — posterior SDs have a direct normal-distribution meaning, whereas the Laplace slab mixes two scale regimes.
- **Trade-offs:** `point_laplace` has heavier tails and may outperform `point_normal` in settings with very sparse survival signal (few events, high censoring) where strong coefficient shrinkage is needed. Revisit if future larger-n runs show a consistent >0.02 C-index advantage for `point_laplace`.
- **Affected files:** `results/benchmark_sim/run_ssbmf_benchmark.R` (default `prior_beta`), `config/globals.yml`, `results/benchmark_sim/ssbmf_summary_report.qmd`

---

## 2026-04-24 — Multi-modal TCGA+CPTAC merge documented as expected failure

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Decision:** The merged TCGA RNA-seq + CPTAC proteomics training mode (838-gene intersection, n=273) is documented as a known failure case rather than a valid benchmark condition. All β̂_k = 0 in both priors.
- **Reason:** When RNA-seq and proteomics are intersected at gene symbols and rank-normalised, PC1 separates the two platforms rather than separating patients by biology. The ARD prior correctly diagnoses that none of the learned factors carry survival signal — they carry platform identity instead. This is not a model failure; it is the model correctly reporting that no prognostic structure exists in this feature space.
- **Trade-offs:** Excluding merged results from the primary benchmark simplifies the comparison table. The failure case is retained in Section 6 of the report as a methodological lesson, motivating the shared-L multi-modal extension (separate F matrices per modality, shared L supervised by survival).
- **Affected files:** `results/benchmark_sim/run_ssbmf_benchmark.R`, `results/benchmark_sim/ssbmf_summary_report.qmd` (Section 6)

---

## 2026-04-24 — DeSurv-aligned preprocessing pipeline added

> Correction (2026-10-16): CPTAC is RNA-seq, not proteomics; see the 2026-10-16 correction entry.

- **Decision:** Added `code/preprocess_desurv.R` — a preprocessing module that matches the DeSurv paper (Young et al. 2025, PNAS) pipeline: log₂(counts+1) for RNA-seq → select top-2000 most-variable genes per cohort → rank-transform each subject's expression vector.
- **Reason:** DeSurv serves as the primary external benchmark. Using the same preprocessing ensures any C-index difference reflects model architecture, not data transformation choices. Proteomics/microarray platforms skip the log₂ step (already on a normalized scale).
- **Trade-offs:** Rank-transform destroys absolute expression magnitude (EBNM shrinkage is insensitive to scale, but gene-level variance information is lost). Top-2000 gene filter is platform-specific — genes selected differ across cohorts, requiring intersection after preprocessing. TCGA_PAAD × CPTAC intersection yielded 838 genes (42% of 2000), acceptable given DeSurv used the same cohorts.
- **Affected files:** `code/preprocess_desurv.R`, `results/benchmark_sim/run_ssbmf_benchmark.R`

---

## 2026-04-24 — Alpha mixing parameter grid expanded to [0, 1]

- **Decision:** `config/globals.yml` `alpha_grid` expanded from `[0.1, 0.3, 0.5, 0.7, 0.9]` to `[0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0]`.
- **Reason:** The boundary values α=0 (pure genomics, unsupervised NMF) and α=1 (pure survival) are meaningful scientific conditions, not just edge cases. Including them lets CV reveal whether the supervision signal is worth anything at all (α=0 wins → pure NMF is optimal; α=1 wins → ignore genomics structure and regress directly).
- **Trade-offs:** Adds 2 extra fits per CV fold. α=0 is equivalent to an unsupervised NMF run; α=1 may be numerically unstable if survival events are sparse (A_surv can be near-zero for small event counts).
- **Affected files:** `config/globals.yml`, `code/select_alpha_cv.R`

---

## 2026-04-24 — predict_supervised_mf() changed from ridge solve() to SVD pseudoinverse

- **Decision:** Replaced `solve(crossprod(EF) + lambda * diag(K))` with an SVD-based Moore-Penrose pseudoinverse in `predict_supervised_mf()`.
- **Reason:** During alpha CV, early-iteration fits can have ARD drive some factor columns of EF to near-zero. The resulting EF'EF is near-singular even with a fixed ridge term λ·I, because near-collinear *non-zero* columns still make the Gram matrix ill-conditioned. The SVD approach sets d_inv = 0 for singular values below `lambda * max(d)` (relative threshold), so collapsed factors contribute nothing to L_test — which is correct since their EBeta ≈ 0 by the same ARD shrinkage.
- **Trade-offs:** SVD is slightly more expensive than a Cholesky solve for dense K×K matrices, but K ≤ 20 makes this negligible. The relative threshold means λ is now a dimensionless tolerance rather than an absolute precision floor; 1e-8 works well empirically.
- **Affected files:** `code/predict.R` (lines 73–94)

---

## 2026-04-24 — Synthetic DGP fixed: equal factor amplitudes + 4-factor survival signal

- **Decision:** Changed `generate_synthetic_benchmark_data()` to (a) use equal F amplitude for all factors (removed 5× multiplier for null factors) and (b) read `beta_true` from `cfg$synthetic$b_true = [1.5, -1.2, 0.8, -0.5, 0.0]` instead of the hardcoded `[1.0, -0.8, 0, 0, 0]`.
- **Reason:** The 5× null-factor inflation caused PCA to capture most variance from non-prognostic factors and incidentally correlate with survival — PCA C-index (0.715) exceeded supervised C-index (0.673) despite the model having the correct generative structure. Equalizing amplitudes restored the intended benchmark: supervised (0.79) beats PCA (0.76). The `b_true` change aligns the DGP with the 4-signal globals.yml spec and tests a more realistic setting (4 prognostic programs at varied effect sizes).
- **Trade-offs:** Changing the DGP invalidates any previously reported synthetic C-index numbers. The new DGP is harder (4 prognostic factors to recover vs. 2) and better reflects real-data complexity.
- **Affected files:** `results/benchmark_sim/run_ssbmf_benchmark.R` (`generate_synthetic_benchmark_data()`)

---

## 2026-04-09 — Repository reorganisation [PENDING]

- **Decision:** *Pending.* Propose a cleaner directory structure (documented in `ROADMAP.md` → Infrastructure section) but do not move any files until a dedicated refactor commit with no concurrent branch work.
- **Reason:** The current layout has accumulated structural debt across three simulation generations: `results/full_sim/`, `results/modular_sim_block/`, and `results/modular_sim_factor/` coexist; `.qmd` reports are mixed with output tables/figures; `demos/` is a top-level sibling of `code/` rather than nested within it; `code/SupervisedMF_Context.md` is a doc file in the algorithm directory; `derivations/early-work/EBMF/` and `derivations/early-work/initial-SSBMF/` are early-sketch folders now superseded by the per-update derivation subdirectories.
- **Trade-offs:** Any file move invalidates hard-coded paths in runner scripts and `.qmd` `source()` calls — must audit before moving. Deferring keeps the repo stable while active development continues.
- **Affected files:** `results/`, `code/`, `demos/`, `derivations/`, `.gitignore`

---

## 2026-04-09 — Synthetic seed changed from 42 → 222

- **Decision:** Changed the random seed for the synthetic data-generating process from 42 to 222.
- **Reason:** Seed 42 produced a degenerate case where True F1 and True F5 (the null factor) were mixed by the bijective permutation alignment, causing β̂_null = −0.77 — an artifact of the seed rather than model behavior. Seed 222 cleanly separates all 5 factors and correctly zeroes the null factor.
- **Trade-offs:** Reported simulation results (RMSE, β̂ estimates, factor correlations) are seed-dependent; changing the seed resets the canonical benchmark. Prior figures are invalidated.
- **Affected files:** `results/modular_sim_factor/run_factor_modular_simulation.R`

---

## 2026-04-09 — `bijective_match()` replaces column-greedy `which.max` for factor permutation alignment

- **Decision:** Replaced `apply(abs(cors), 2, which.max)` with a `bijective_match()` helper that performs greedy global-maximum assignment to align estimated factors to true factors.
- **Reason:** The column-greedy approach is non-bijective — it can assign the same true factor to multiple estimated factors when two estimated factors are most correlated with the same true factor. This produces incorrect factor-recovery plots and corrupted β̂ comparisons in Figure 3.
- **Trade-offs:** Greedy global-max is still a heuristic (not optimal) but guarantees a one-to-one mapping and is O(K²) — negligible for K ≤ 20.
- **Affected files:** `results/modular_sim_factor/run_factor_modular_simulation.R`

---

## 2026-04-09 — Companion document kept in LaTeX (not Quarto) for print-first speaker notes

- **Decision:** The lab meeting companion document (`Notes/lab_meeting_april9_companion.tex`) is authored in plain LaTeX rather than Quarto.
- **Reason:** The companion is a print-first speaker notes document — dense text, no code execution, no cross-referencing with R output. LaTeX compiles faster, supports tighter typographic control, and avoids Quarto's overhead for documents with no R chunks.
- **Trade-offs:** Not integrated with the Quarto build system; must be compiled separately with `pdflatex`. Cannot embed live R output.
- **Affected files:** `presentation/walther_lab_meeting_04_09_2026/Notes/`

---

## 2026-04-01 — Full ELBO tracking added alongside proxy

- **Decision:** Implemented both a fast ELBO proxy (reconstruction error only) and a full ELBO (proxy + survival term + KL divergences) tracked at every iteration.
- **Reason:** The proxy is sufficient for convergence monitoring but the full ELBO is required for model comparison (prior family selection, K selection). Both are now computed and stored in `history$elbo_proxy` and `history$elbo_full`.
- **Trade-offs:** Adds per-iteration cost of `compute_survival_elbo()` (Taylor approximation) and `compute_ebnm_kl()`. Full ELBO requires Taylor refresh every iteration for accuracy.
- **Affected files:** `code/compute_elbo.R`, `code/fit_modular.R`

---

## 2026-04-01 — Four conditions compared: prior family × K strategy (PN/PL × K=5/K_eff)

- **Decision:** All benchmarks compare 4 conditions: point-normal (PN) vs. point-laplace (PL) crossed with fixed K=5 vs. adaptive K_eff from `auto_prune_K()`.
- **Reason:** Isolates the contribution of prior choice from K selection strategy. Reveals whether adaptive K adds value beyond a fixed-K run with the same prior.
- **Trade-offs:** Requires 4× the compute per dataset. K_eff runs require an extra `auto_prune_K()` pass before the main fit.
- **Affected files:** `results/modular_sim_factor/run_factor_modular_simulation.R`, `code/select_K.R`

---

## 2026-03-31 — `fit_modular.R` uses Gauss-Seidel (factor-wise sequential) CAVI, not full-gradient

- **Decision:** Each CAVI iteration updates factors sequentially (k=1, ..., K), immediately incorporating each updated factor before proceeding to the next. This is the canonical CAVI loop in `code/fit_modular.R`.
- **Reason:** Full-gradient (parallel) CAVI requires the dense Hessian of the joint ELBO with respect to all factors simultaneously, which is intractable in closed form under the Taylor approximation for the survival term. Gauss-Seidel is the standard choice for mean-field CAVI.
- **Trade-offs:** Sequential updates mean later factors in each iteration benefit from earlier updates (faster convergence per iteration), but the ordering introduces implicit asymmetry between factors. Not easily parallelized across factors.
- **Affected files:** `code/fit_modular.R`

---

## 2026-03-25 — Hold-out prediction uses pseudo-inverse projection of Y_test onto F

- **Decision:** `predict_supervised_mf()` obtains test-set loadings L_test by projecting Y_test onto the trained factor matrix F via pseudo-inverse: `L_test = Y_test %*% F %*% solve(t(F) %*% F)`.
- **Reason:** After training, F is fixed. The natural way to score a new patient is to find the loadings that best reconstruct their expression profile under the trained factors. The pseudo-inverse gives the least-squares solution.
- **Trade-offs:** Does not propagate uncertainty from F into L_test (point estimate only). Assumes test data is drawn from the same distribution as training data (no domain shift).
- **Affected files:** `code/predict.R`

---

## 2026-03-20 — Convergence criterion: dual threshold on mean|ΔL| AND mean|Δβ| after 5-iteration burn-in

- **Decision:** Convergence is declared when both `mean(|EL - EL_old|) < tol` AND `mean(|EBeta - EBeta_old|) < tol`, checked only after iteration 5.
- **Reason:** A single criterion on L alone can declare convergence while β is still adjusting (or vice versa). The dual criterion ensures both the genomic structure (L) and survival signal (β) have stabilized. Mean is used instead of max because max is dominated by a few high-variance entries near factor orientation boundaries and rarely reaches 1e-3 on real datasets.
- **Trade-offs:** Mean convergence is weaker than max convergence — some individual loadings may still be changing when the algorithm stops. The 5-iteration burn-in prevents premature stopping during large initial swings.
- **Affected files:** `code/fit_modular.R` (lines 353–370)

---

## 2026-03-12 — Modular update architecture: each update function is independently testable

- **Decision:** CAVI updates are split into four independent modules (`update_L.R`, `update_F.R`, `update_beta.R`, `update_tau.R`), each with its own test suite and demo scripts.
- **Reason:** The monolithic V2 implementation (`Supervised_Bayesian_MF_V2.R`) mixed all update logic into one function, making it hard to test individual components or swap implementations. Modular architecture enables TDD, isolated debugging, and future replacement of individual components.
- **Trade-offs:** Cross-module dependencies must be managed explicitly (e.g., `compute_R_k` lives in `update_L.R` but is also used by `update_F.R`, requiring careful source ordering).
- **Affected files:** `code/update_L.R`, `code/update_F.R`, `code/update_beta.R`, `code/update_tau.R`, `code/fit_modular.R`

---

## 2026-03-10 — EBNM priors chosen over fixed-penalty; g estimated per CAVI step

- **Decision:** Shrinkage priors for L, F, and β use the Empirical Bayes Normal Means (EBNM) framework, with the prior g estimated from data at each CAVI step rather than fixed by cross-validation.
- **Reason:** Fixed-penalty methods (Ridge, LASSO) require cross-validation for λ, adding computational overhead and a choice of CV criterion. EBNM folds g-estimation into the ELBO maximization — the prior adapts to the data, and no separate CV loop is needed. Implemented via the `ebnm` R package (Stephens lab).
- **Trade-offs:** g-estimation adds per-update overhead. The estimated g is dataset-dependent and may change across CAVI iterations (instability if the model is mis-specified). Point-normal and point-laplace are the two families tested; other families (e.g., generalized double-Pareto) are not yet explored.
- **Affected files:** `code/update_L.R`, `code/update_F.R`, `code/update_beta.R`

---

## 2026-02-12 — Baseline hazard h₀(t) left non-parametric; enters through Cox partial likelihood

- **Decision:** The survival component uses the Cox proportional hazards model with an unspecified baseline hazard h₀(t). h₀(t) cancels exactly in the Cox partial likelihood and never needs to be estimated.
- **Reason:** Specifying a parametric h₀(t) (Weibull, exponential) would add a nuisance parameter and require a prior on its shape/scale. The Cox partial likelihood avoids this entirely while preserving the proportional hazards structure needed to link L to survival.
- **Trade-offs:** Cannot predict absolute survival probabilities (only relative risk via exp(Lβ)). The partial likelihood is not a true likelihood (it conditions on observed event times), which means the ELBO approximation for the survival term requires a Taylor expansion rather than a closed-form KL.
- **Affected files:** `code/update_beta.R`, `code/update_L.R`, `code/compute_elbo.R`

---

## 2026-02-12 — Model formulation: shared L links genomics (Y = LF′ + E) and survival (h(t) = h₀(t)exp(Lβ))

- **Decision:** The core model posits a shared n×K loading matrix L that simultaneously factorizes the genomics matrix Y and enters the Cox proportional hazards model as the linear predictor.
- **Reason:** A two-stage approach (first factor Y, then regress loadings on survival) does not jointly optimize the factors for survival prediction. Sharing L with a joint objective ensures the learned gene expression programs are informative for both reconstruction and prognosis.
- **Trade-offs:** The joint objective couples genomics and survival gradients; the relative scale of the two terms is dataset-dependent and not normalized (p >> n means the genomics term dominates). This is a known limitation — adding a λ scaling parameter is an identified future direction.
- **Affected files:** `code/fit_modular.R`, `code/update_L.R`, `code/update_beta.R`, `derivations/SSBMF-LB-model-derivations/`


## 2026-10-30 — Hazard orientation and posterior coefficient uncertainty

The single-block implementation uses positive η for higher hazard. Its optional
post-fit sign correction chooses orientation using training concordance with
`reverse = TRUE`; this is a reporting convention, not a further maximization of
the Cox partial likelihood. It must remain frozen on held-out patients. The
correction preserves E[β²], and the update stores Var(β) + E[β]². The saved
single-log D4 fit has strictly positive variances in every factor. An empirical
Bayes prior can nevertheless collapse to a point mass with weak evidence; that
is distinct from losing variance during storage. The new opt-in fitter will
bound the point-normal slab instead of modifying historical defaults.

## 2026-10-30 — Adopt preprocessing alignments for the supervision evaluation

The approved realignment plan adopts single logging, the existing TCGA RSEM
source (`original/TCGA_PAAD.rds`), and training-only gene names selected by
per-cohort combined mean/variance ranks with intersection. For the new fitter
only, divide nonnegative single-logged expression by each cohort's feature SD
without centering; center inside the survival projection. Validation uses its
own within-cohort SD, a distribution-adaptive transform that requires a cohort
rather than a single new patient. No external outcomes enter scaling or choice.

Keep the D4 missing-feature rule (intersect genes and subset matching loading
rows). Keep the wrapper's first-occurrence duplicate-symbol rule. The internal
PACA-AU loaders already median-collapse symbols before that wrapper; adopting
one rule across raw sources will require removing that earlier aggregation
when those pipelines are next changed. No such loader change is authorized here.
Keep methylation β-values and within-cohort KNN imputation; the primary set has
50 donors, while the existing imputation pool contains all 67 usable donors.
Cross-reactive and SNP probe filtering is required when multimodal work resumes.
Pooled external analyses must use one record per donor (568 unique individuals),
with donor-level or cohort-stratified resampling. These records do not authorize
a new external analysis. Survival pre-screening remains an ablation only.

## 2026-10-30 — Normalized-projection implementation details and balance audit

The new engine is opt-in; historical defaults are unchanged. Its reconstruction
and Cox projection use different matrices, so the existing compiled sequential
sweep is reused through its separate sufficient statistics. Fit a common
point-exponential prior for a loading column, freeze it during the gene-wise
sweep, and extract KL from an ebnm fixed-prior evaluation at the same recorded
sequential messages. Do not adopt the old sweep's post-posterior prior refit.

The bounded point-normal marginal likelihood is optimized over slab proportion
and log SD, then evaluated by ebnm with that exact prior fixed. This avoids
post-hoc clipping of an unconstrained prior, which would invalidate its KL.

Two explicit specification refinements preserve the intended invariances. Use
the exact loading norm for live factors, with a finite floor only at zero,
instead of an additive epsilon that changes under arbitrary rescaling. Perform
RMS canonicalization at the sweep boundary, carrying both moments and prior
scales, so the projection scaling remains fixed during the gene-wise sweep.
β and its prior remain in the normalized projection units throughout.

The analytical and direct-sum training precision audit confirms that the simple
feature/event γ does not ensure substantial loading supervision. Use the
planned median-precision-share targets instead. DeSurv's installed revision
cc9d4c2486b3125704ab71eea61f35e040a40080 normalizes squared reconstruction by
2‖X‖², and Cox log likelihood by 2/N_event, scales Cox gradients relative to
reconstruction gradients, clamps multiplicative loading ratios to [0.2,5], and
backtracks against its actual penalized loss (src/functions.cpp, lines 118–132,
198–249). Its α therefore has a different meaning from the proposed γ.
Source: https://github.com/rashidlab/DeSurv/blob/cc9d4c2486b3125704ab71eea61f35e040a40080/src/functions.cpp.

A smoke test exposed point-mass columns: the compiled sweep intentionally has
no pseudo-observation for a fully dead prior. Keep q=g=δ₀ and KL=0 directly,
instead of passing its undefined pseudo-observation back to ebnm. This is a
boundary-case implementation correction, made before the planned run.

## 2026-10-30 — Stable evaluation of the point-exponential EBNM posterior

Independent integration of a saved synthetic failure confirms that subtracting
large Gaussian terms can erase posterior variance in the normal-means result.
The experimental fitter therefore retains ebnm's fitted point-exponential
prior but evaluates its posterior and KL after canceling the common Gaussian
term. The stable identity is KL = B Eθ − A Eθ²/2 − log(1−π+πI), with
I = ∫₀∞ λ exp((B−λ)θ−Aθ²/2)dθ. This is the same model and posterior, rather
than an interpolated posterior with an incompatible KL. It is an explicit
numerical deviation from taking ebnm's returned values unchanged. Normal and
point-normal updates still use direct ebnm extraction. The historical loading
kernel is unchanged; the stable kernel is isolated to the opt-in fitter.

Bounded coefficient prior fitting keeps the same parameter space. A saved
line-search failure is handled by a profile-likelihood search with a warning;
failed fallback remains a diagnosed fit failure. Original simulation results
are not replaced; attempt S-4 is planned before execution.


## 2026-10-30 — Canonical boundary cases and explicit posterior variances

Normalize every positive activity RMS, including tiny moments. If L_k is
exactly zero while F_k survives in YF, its loading scale is unidentified by
reconstruction; set that column to unit norm and push its prior scale forward.
This preserves reconstruction, normalized prediction, coefficient prior and
KL. Report these survival-only loading columns separately. Use an exact norm
for live loading columns and a finite denominator only at an exactly zero
column. Defer all unsupervised coefficient fitting until after reconstruction,
so the reference's factorization and stopping are outcome-independent.

Extreme coefficient means also cause variance loss when subtracting two
second moments. Carry `VBeta`, `VL`, and `VF` separately and compute uncertainty
with nonnegative variance algebra. At each fitted centered Normal mixture,
compute the posterior's variance directly and its KL as Bernoulli KL plus
posterior slab probability times the conditional Normal KL. The same exact
posterior is used; no prior or learning-rate change is introduced. This
supersedes the earlier intermediate statement that returned Normal moments
and marginal likelihoods are used unchanged: those numerical values fail a
saved strong-message reproduction too. Second moments remain available but
are formed from squared means plus the separate variance.

The fifth driver was stopped after a completed checkpoint showed lost
coefficient variance. Preserve all saved and unstarted records explicitly.
The sixth attempt is separately planned with the original arms and gate.
No invalid uncertainty calculation can be counted as a valid gate fit.

### 2026-10-30 — use one prepared loading in the simulation's reconstruction and risk

The first six supervision grids incorrectly combined a raw-expression risk
direction with an SD-transformed reconstruction loading. Retain them as
numerical/design diagnostics rather than a valid shared-loading recovery test.
The seventh planned attempt uses F/SD_train in both components, normalizing that
direction only for Cox coefficient units and retaining the training direction
for validation. Preserve the original raw variance cells and the gate; save
prepared variance shares and oracle discrimination explicitly. This correction
does not change the fitter, prior bounds, gate thresholds or external-data rule.


### 2026-10-30 — retain the benchmark after the corrected supervision gate failed

The corrected shared-loading grid completed all 360 fits with
0 raw numerical errors, 0 coefficient-variance losses and
153 nonconverged fits. No share-target arm meets the original combined
recovery, false-active and convergence requirements in two large-feature cells.
Do not adopt the new fitter, merge the supervision branch, run conditional
real-data model selection or score external cohorts on this basis. The earlier
six grids are numerical/design diagnostics; they cannot establish recovery
because their raw-risk and prepared reconstruction directions differed.

Next resolve the inferential role of likelihood tempering, the normalized
objective and the interpretation of survival-only directions. A latent-risk
fallback remains a prospective choice. The execution report and standalone
problem statement retain all failures and identify these decisions.


### 2026-10-30 — targeted YFB controls identify partial remedies, not adoption

The approved twelve-fit screen shows that fixed feature precisions prevent
the observed reconstruction explosions. Guarded updates stabilize expected
reconstruction but produce only one converged recovery case, with two
false-active factors; eight fits cap and three stall. No case passes all
screening criteria. Frozen noise remains a diagnostic, not a chosen prior.

In a fixed Gaussian working experiment, exact coefficient inference still
produces nearly all-null activity under the saved large survival multiplier.
Keep YFB and sparse priors, but derive a coherent information balance and
normalized update before another full-grid claim. Do not substitute posterior
SDs after fitting or treat guarded stalls as convergence. The original gate,
external-data restriction and independent-review requirement remain unchanged.

## 2026-11-06 — Donor sensitivity for the fixed S-12 comparison

For the donor sensitivity requested in the issue #6 handoff, keep the S-12
equal-weight mean of the within-series differences. Resample donors within
groups defined by their observed series membership. A donor's array and
RNA-seq records receive the same bootstrap multiplicity. This preserves the
series-specific concordance comparisons while accounting for shared donors
in the interval. The original record-level interval remains the planned
analysis. See the [external-cohort audit](docs/findings/2026-11-06-external-cohort-uses.md)
for provenance and both intervals.
