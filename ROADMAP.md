# multiomicsGEP — Research Roadmap

**After the prelim (2026-11-19).** The written prelim is finished (Chapter 4 review
complete 2026-11-15). Priorities in order (DECISIONS.md, 2026-11-19):

- [x] Share-targeted survival weight and fixed β-prior studies (2026-11-13 to 14). Neither
  is adopted, and w_S = 1 stays (DECISIONS.md, 2026-11-14).
- [x] Near-threshold simulation at K = 5 with four survival-signal settings (2026-11-19,
  [registration and results](docs/plans/2026-11-19-near-threshold-k5-rerun-plan.md)).
  Closed. The supervised fit's C gain and loading change grow with the survival signal,
  and in the real-data-like setting it matches the two-step fit. Kept as a descriptive
  figure; nothing adopted. The real-data-like setting is the test bed for the fix below.
- [x] Screen eight proposed supervision fixes in a paired rank-five simulation.
  None recovered the 0.05% program under realistic survival in 30 datasets.
  See the [candidate report](docs/findings/2026-11-28-survival-supervision-screen-findings.md)
  for convergence, loading recovery and prediction results.
- [x] Audit recovery threshold sensitivity and run an exploratory fixed-arm PDAC
  comparison through training cross-validation and external scoring. See the
  [rendered candidate report](docs/findings/2026-11-28-survival-supervision-evaluation-report.html).
- [x] Score the prelim configuration with survival restricted to the leading
  expression directions in the five external PDAC cohorts. It changed Program 5
  in training and gave lower external concordance than two-step EBMF.
  [Findings](docs/findings/2026-12-07-omega-exhibits-findings.md)
- [ ] **Survival supervision strong enough to change the loadings.** A revised
  method must recover weak prognostic loadings at realistic survival signal
  and meet the false-activity and convergence criteria before training CV.
- [ ] Vary the survival weight between 1 and 2 (the cross-validation grid jumped from 1 to 2)
  to see whether a modest upweight changes the loadings or improves concordance.
- [ ] **M-modality extension**, after supervision has a direction: balance expression and
  methylation without cutting both to small feature counts
  ([balance ideas](docs/notes/2026-11-13-multimodal-balance-ideas-notes.md)).
- [ ] Results migration under the [rebuild design](docs/plans/2026-11-11-results-rebuild-design.md):
  needs approval of the proposed script roles and of how much to migrate.

**Week of 2026-11-09.** The [week plan](docs/plans/2026-11-09-week-plan.md) fixed the
working single-modality model from training data alone. External cohorts are for
validation scoring only (DECISIONS.md, 2026-11-09). The model is YFB with point-Laplace L
and F, per-program Normal β, per-cohort z-scores on 2,218 genes, pooled training data,
`w_S = 1` and K = 5 (PROJECT_STATUS.qmd, Current priorities).

- [x] A. L and F priors: point-Laplace stays, including after the cohort-mean follow-up.
- [x] B. β prior: per-program Normal stays at K = 7 and K = 5.
- [x] C. Methylation alone at K = 5: no methylation-only program, descriptive.
- [x] D. Feature-group fitter, two-modality simulation reruns and descriptive matched-TCGA
  comparison. No joint model is adopted. The real-data comparison is not validated by simulation.
- [x] E. LB against YFB: YFB stays.
- [x] F. Training-CV redo: the 2,218-gene screen and per-cohort z-score stay, K = 5 adopted.
- [x] G. Results-rebuild design and local pilot.
- [x] External scoring of the K = 5 working model (within E).
- [x] November 13 progress-book chapter, writeup version and prelim Chapter 4 update,
  including independent numerical review and the tested full-prelim rebuild.

**Next priorities (after 2026-11-12).** Reordered on 2026-11-19 by the list at the top of this file. The stratified fit and the items below follow the supervision work.

- [ ] **Fit stratified by cohort.** Fit the working model with cohort strata in the Cox
  term, so each cohort keeps its own baseline hazard, and compare it with the pooled fit
  in training CV. This week's tasks were pooled by decision (DECISIONS.md, 2026-11-12).
- [x] **β prior caveat for C.** C was run with Normal β before B finished. B kept Normal β,
  so C needs no rerun.
- [x] **Two-modality simulation and matched-TCGA comparison.** The empty-block and
  informative-scenario reruns are complete. Separate priors show no general advantage.
  The descriptive joint fits predict less well than expression alone. Further modality
  balance and joint prediction work remain open.
- [x] **Methylation characterization and expression convergence.** Cross-count program
  tracking, promoter mapping and independent review are complete. The eight capped
  expression fits in the methylation study converged with a 1,000-sweep limit. Report
  10,000 CpGs for prediction and the first joint fit, and 100,000 for the clearest
  methylation-specific factor. Enhancer mapping remains future work.
- [ ] **Dead-program rule that does not depend on scale.** The floors that mark a program
  dead act on standardized scores. Under cohort strata a program that mainly separates the
  cohorts has a small within-cohort SD, is rescaled by a large factor and may not be marked
  dead (DECISIONS.md, 2026-11-06). Settle this before the stratified fit.
- [ ] **False-activity criterion in the near-threshold cell.** In B the working Normal prior
  itself averages 3.0 false-active programs per fit in the S-14 cell (limit 1), as do both
  sparse priors. Decide whether the limit applies there or the cell needs its own
  criterion before the next prior comparison.
- [x] **Program classification at K = 5.** The active set is {2, 4, 5}, and only Program 2
  meets the main-program rule. Programs 3 and 4 remain close to the survival-activity threshold.

- [ ] **Reorganize PROJECT_STATUS.qmd, DECISIONS.md and ROADMAP.md.**
  Requested by Andrew on 2026-11-11, deferred beyond the current housekeeping.
  Plan a substantial cleanup so current state, active priorities and dated
  decisions are easy to find. Remove duplication, identify superseded entries
  and improve navigation while preserving historical evidence and links.

**Candidates retained from the Gemini usefulness review (2026-11-10).**
The [idea table and short list](docs/findings/2026-11-10-gemini-advice-findings.md)
record source checks and prior tests. These are follow-up candidates, not adopted
methods or additional arms in this week's fixed A/B comparisons.

- [ ] If the PE comparison reveals prior-step convergence failures, derive a
  point-exponential fixed-q prior update with KL evaluated against the stored
  posterior. The current fixed-q option supports point-Laplace only.
- [ ] For loading-growth instability, distinguish fixed training-only τ from
  bounded adaptive τ. Retain the October 30 fixed-noise evidence and require a
  new registration before evaluating a changed precision model.
- [ ] Derive genomics tempering with Cox weight one and explicit weights on
  every KL term. Resolve the factor n between the two specifications and
  compare its target with the tested survival-block objective before fitting.
- [ ] If β collapse persists after B, derive a regularized nonzero Normal prior
  variance with the hyperprior included in the objective and its scale stated.
  Correct the inverse-Gamma MAP formula before evaluation. If A documents an
  initialization failure, separately register paired positive/negative Cox-score
  starts with identical starts across comparator arms.

For task D, retain rescaling tests for all held priors, joint covariance and KL,
and assess modality precision and score contributions before choosing weights.
The existing multi-cohort τ item includes cohort-indexed reconstruction updates
and heterogeneous-noise tests. The biology follow-up includes CpG annotation
release, promoter/enhancer mapping rules and cross-modality program comparisons.

**Prelim Chapter 4 Introduction (2026-11-11).** Rewritten as a journal-paper introduction: Background & Motivation (literature, gap, question) and Aims & Contributions (aims, current and planned contributions, outline). No results, dates or literature-review callbacks. Old text and follow-ups for the body revamp are in `paper/prelim/notes/trimmed-material-2026-11.md`.

**Prelim Chapter 4 review (2026-11-15).** Round-5 writing and committee reviews, the full derivation appendix (C.2) and an independent check of the edits are applied ([session plan](docs/plans/2026-11-14-chapter4-review-session-plan.md); DECISIONS 2026-11-15). Future Work now lists extensions beyond the current aims. Oral-prelim questions are in `presentation/prelim-slides/prelim-qa-prep.md`. Chapter 71 pp standalone, 69 pp in the synced draft. Interval coverage is named as an open problem only, not planned work.

**Prelim Chapter 4 (2026-11-06).**

- [x] Revise the chapter around the survival-weighted YFB fit. The
  [revamp checklist](docs/plans/2026-11-05-chapter4-revamp-plan.md) records
  the results and the remaining evaluation. The chapter leads with the
  rank-matched comparison and treats multimodal modeling as proposed work.
- [ ] Author review of the assembled prelim. Future analyses include
  cohort-specific coefficients, supervision strength and rank selection.
  Submission is due Sunday 2026-11-15 at 11:59 pm. Changes to the chapter stop on
  2026-11-13 so Andrew can review over the weekend (schedule in the
  [week plan](docs/plans/2026-11-09-week-plan.md)).

**Normalized-projection supervision (2026-10-30).**

The [targeted follow-up](docs/findings/2026-10-30-yfb-targeted-diagnostics-findings.md)
partly stabilizes reconstruction with fixed noise and guarded updates. Next
resolve normalized update directions and information weighting: exact Gaussian
coefficient inference alone does not repair the large-weight false activity.
The scientific gate remains unmet.

- [x] Complete the hazard-orientation and posterior-variance audit; preserve
  historical defaults and document the training-only orientation convention.
- [x] Implement an opt-in nonnegative normalized-projection fitter, exact
  posterior/KL checks and explicit numerical failure states.
- [x] Diagnose precision-share calibration and exponential-posterior numerical
  errors; retain independently integrated fixtures and all original attempts.
- [x] Complete the registered corrected-design grid and numerical diagnoses;
  the scientific gate failed. Retain the problem statement for the next model decision.
- [ ] Establish the pre-registered improvement in recovery with controlled
  false activity and reliable convergence. Simulation results, rather than
  implementation completion, control adoption.
- [ ] Only after that gate passes, evaluate training CV and component ablations.
  Multimodal fitting, external selection and a unified replacement are deferred.

The [execution report](docs/reviews/2026-10-30-codex-execution-report.md)
and [meeting chapter](docs/progress_book/chapters/2026-10-30.qmd) contain the
saved-results verdict and next decisions.


**Future research: transferable risk classifications (2026-10-16 meeting).**
Current low/middle/high risk groups are defined by within-cohort score
tertiles, following within-cohort expression standardization. They describe
relative prognosis within each dataset; identical labels do not establish
equivalent scores or absolute survival risk across datasets.

- [ ] Develop and independently evaluate a reference preprocessing procedure
  and fixed risk thresholds that can be applied consistently across cohorts
  and to individual future patients. Threshold selection must be confined to
  development data; validation must apply the fixed procedure without
  recalculating cohort-specific quantiles. Assess discrimination, category
  stability and survival separation; assess calibration if reporting absolute
  survival probabilities. Choosing a median split instead of tertiles alone
  would not establish transferability.
- [ ] Examine how overall risk categories relate to adverse/protective
  program projections and associated gene sets. The combined score can
  reflect multiple programs; high overall risk does not by itself identify
  one adverse program. Distinguish marginal program-survival associations
  from conditional contributions in the joint model and from causal claims.

This records a future research question, not an adopted classification rule
or authorization for new analyses. Fixed thresholds and reference
preprocessing require a separate prospective design.

**Writeup accuracy follow-up (2026-10-16):** The bounded manuscript revision
corrects cohort accounting, qualifies repeated-donor inference and the
historical log-transform chain, adds references/provenance, and moves detailed
diagnostics to Appendix C. Item-level dispositions are in
`paper/writeup/2026-10-16-writeup/_process/Accuracy_Review_Dispositions_10_16_26.md`.
Still requiring separate decisions: donor-aware external inference,
evaluation of any preprocessing alternative, and complete assay/software/gene-set
release provenance. These reporting changes do not resume fitting panels or
adopt a supervised/multimodal replacement.

**October16 checkpoint:** The advisor progress report is adapted into the
October16 progress-book chapter, with the complete expression curve, CpG
inventory, stable-arithmetic25k cap and current method review. The complete-
cycle observer's first objective summary is invalidated by an observer-only
cross-term error; the correction is tested, but a new replay requires its own
decision and registration. Full suite692/0. No supervised replacement is
validated. Keep the existing scientific gates and defer trace archival to a
separate retention decision; detailed new telemetry remains ignored.

The separately approved corrected replay now passes exact saved-fit and
late-coverage checks. F-prior refits and working refreshes can lose the local
reference objective while fixed-prior posterior steps pass. Joint L/beta
losses still require interpretation. Review the proposed fixed-q loading-prior
step before implementation; latest full suite694/0. No method is adopted.
The October16 chapter is published on GitHub Pages (publicationb5a413a), with
the corrected observation and limitations. This reporting milestone is complete;
the supervision, valid rank and multimodal-value research goals remain open.

> A living task list of potential extensions, methodological improvements, and dissemination
> goals for the multiomicsGEP project. Organized by theme. Add, edit, and check off items
> as the project evolves.
>
> **Active working plan (2026-10-02):** `docs/meetings/2026-10-02-meeting-notes-followup.md` follows the 10/2 advisor meeting. Its deliverables are a unified write-up as the start of the manuscript; survival supervision of the program loadings F (α_F = 0 cannot be the final method, DECISIONS.md 2026-10-02); and a sensitivity analysis on the number of genes and CpGs. Start open work there. The 10/1 plan (`docs/plans/2026-10-01-working-plan.md`) records the work done 10/1–10/2.
>
> **Status as of 2026-07-15.** Core model complete (modular CAVI, 374/374 tests passing).
> Two model variants fully implemented, benchmarked, and externally validated (5 held-out PDAC
> cohorts across RNA-seq and microarray platforms). Multi-cohort simulation
> study complete: shared vs. study-specific factor recovery validated across 3 scenarios and
> 5 arms; proposal and key results in `docs/plans/2026-06-14-multicohort-sim-proposal.pdf`.
> See `docs/findings/2026-05-27-desurv-alignment-report.pdf` for the real-data benchmark.
> 6/18/2026 lab-meeting deck delivered and merged to main (`905279b`); unsupervised EBMF→Cox
> external baseline added (mean external C=0.564, K=20 — DECISIONS.md 2026-06-15; **refreshed
> 2026-07-16 to 0.581 under the corrected preprocessing — the cached output had gone stale after the
> 2026-07-12 fix, see DECISIONS.md 2026-07-16**). Adverse/protective
> program directions corrected to the marginal (YF)-projection convention (DECISIONS.md 2026-06-16).
> Post-lab-meeting Phases 1-3 and the K-parsimony follow-up plan's Steps 1-4 (DECISIONS.md 2026-07-12/13)
> corrected and re-verified the recommended config's numbers below (superseding the earlier 0.636/K=7
> figure quoted through 2026-07-12) and confirmed K=7's extra factors beyond K_eff=2 are not load-bearing
> for survival prediction, though K=7 remains the practical default (see DECISIONS.md 2026-07-13, Step 4).
>
> **Recommended configuration — D4:** YFB (η = (YF)β), DeSurv-aligned gene selection
> (combined mean+variance rank, top-3000 per cohort before per-platform z-standardization,
> 2064 genes after intersection), K=7 (CV-selected with biological floor K≥3), no cohort
> indicator. **Mean external C=0.627 across 5 held-out PDAC cohorts** (corrected 2026-07-12 from an
> earlier 0.636 figure; see DECISIONS.md). Identifies 2 active gene expression programs (K_eff=2).
> A statistically-equivalent, more-parsimonious K=4 (or K=5) alternative is validated but requires a
> two-step warm-start fitting procedure rather than a single fresh fit (DECISIONS.md 2026-07-13, Step 4)
> — K=7 is kept as the default for one-step reproducibility, not because it out-performs K=4/K=5.
> By marginal (YF)-projection survival association — the convention
> used in the talk and the biologically sensible one — **Program 7 is adverse** (MET/ITGA3/glycolytic)
> and **Program 3 protective** (epithelial). The joint-β signs (β̂₇=−0.041, β̂₃=+0.011) are *opposite*
> the marginal direction, a suppression effect among correlated programs (see DECISIONS.md 2026-06-16).
> New-patient scoring: η_new = Y_new F β̂ (exact, no approximation). **Pathway enrichment on these
> two programs is complete** (DECISIONS.md 2026-07-15): four independent methods (gene-set
> enrichment, PurIST subtype concordance, external-cohort survival, SBMF-vs-DeSurv gene overlap)
> agree Program 7 is basal-like/squamous/MET-EGFR-driven and Program 3 is classical/differentiated-
> epithelial — the established PDAC subtype-survival axis. Full report:
> `docs/findings/2026-07-15-pathway-enrichment-report.pdf`.
>
> **Study-specific baseline hazard** (6/18 `+ strata(study)` feedback) is implemented as an optional
> stratified Cox partial likelihood (`strata_id=` in both fit functions; Breslow risk sets within
> study, no parametric baseline). On the recommended config it is performance-neutral (mean external
> C 0.6267 → 0.6263 with study strata) so it is kept as an option, not enabled by default
> (DECISIONS.md 2026-07-15).
>
> **Sensitivity — D3:** LB (η = Lβ), same DeSurv gene set, K=7, mean external C=0.611 (corrected
> 2026-07-15 from a stale pre-Phase-1c-preprocessing-fix figure of 0.622; current value from
> `results/benchmark_sim/outputs/desurv_comparison/desurv_comparison_results.csv`). Reproduces the
> same 2-program adverse/protective structure, confirming the finding is not specific to the YFB
> parameterization.
>
> **Key preprocessing finding:** Per-platform z-standardization applied before merging is
> required for pooled TCGA + CPTAC training. 10 of 12 non-per-platform preprocessing
> configurations collapse to β=0 (K_eff=0). YFB point_normal K-CV still returns C=0.5 for
> all K (spike-small-n collapse; open item). Both models use SVD initialization with
> post-convergence sign check (global β negation if training C<0.5).

---

## How to Use This Document

Each item follows this format:

```
- [ ] **Title** `[Priority: High/Medium/Low]` `[Effort: Small/Medium/Large]`
  Description of what this involves and why it matters.
  *Notes: dependencies, caveats, or relevant files*
```

**Priority:** How much this would strengthen the work (High = strengthens core contribution; Medium = meaningful addition; Low = nice-to-have)

**Effort:** Rough implementation cost (Small = hours; Medium = days; Large = weeks or HPC run)

Move completed items to the [Completed](#-completed) section at the bottom.

---

## Current research and publication priorities

Reliable survival supervision of the molecular loadings is the top priority.
Evaluate any fix against the registered recovery, false-active and convergence
criteria. LB with fold-in was compared on 2026-11-12 and YFB stays.
Multimodal development is deferred until supervision has a direction. The single-modality
R package can start once the model meets its acceptance criteria.

The rank-restricted Cox screen met its training criterion in eight
settings at K = 5. Each had a changed active program and retained
held-out concordance under the registered rule. The simulation
recovery, false-active and convergence gate remains open.
[Findings](docs/findings/2026-12-07-omega-topr-screen-findings.md)

The normalized survival-weight training screen is complete. The converged
fits reached 28.05% directional survival precision in the post-registration
refinement, with a matched gene-loading correlation of 0.869.
No weight met the preliminary results-slide criteria.
The simulation adoption gate remains open. See the [training-data findings](docs/findings/2026-12-06-omega-weight-screen-findings.md).

The single-modality fitters were renamed on 2026-11-04: `fit_ssbmf_yfb()` (η = (YF)β, formerly
`fit_cox_on_yf()`) and `fit_ssbmf_lb()` (η = Lβ, formerly `fit_supervised_mf_modular()`). Dated
entries below use the old names. See the 2026-11-04 entry in [DECISIONS.md](DECISIONS.md).

- `SSBMF` houses the R package, starting with the validated single-modality model.
- `paper/prelim/` contains the prelim proposal and progress chapter.
- `paper/thesis/` is the source for the final dissertation project chapter, to be ported to bios-dissertation.
- `SSBMF-paper` houses the reproducible journal submission, which can share the dissertation chapter’s scientific narrative.

The entries below retain dated implementation and evaluation history.

## 🔥 Immediate Priorities

- [x] **Part III script for the 2026-12-03 Rashid Lab talk and the oral prelim (2026-12-03).**
  Speaker notes for all 24 main and the backup slides were revised, with a notes viewer,
  speaker-notes PDF and companion document in
  `presentation/2026-12-03-walther-lab-meeting/notes/`. The prelim Part III deck was regenerated from it
  (`tools/make_prelim_part3.py`) and the combined prelim deck reassembled. The speaker-view copy of the
  notes still needs updating by the author. The survival-weight question (weights between 1 and 2) is
  the open item at line 23 of this file.

- [x] **Organize the unified writeup for advisor review (2026-10-12).**
  The proposed sections, evidence assessment, figure/table plan, and 54-source
  inventory are in `paper/writeup/2026-10-16-writeup/_process/planning.html`, with an editable Quarto source
  and implementation checklist alongside.
- [x] **Check the independent planning review and finalize the handoff (2026-10-14).**
  Source-checked dispositions, characterization methods, evidence-gap requirements,
  and supervised-F revision markers are recorded in the implementation plan.
  `paper/writeup/2026-10-16-writeup/_process/drafting_prompt.md` assigns Claude drafting and Codex review.
- [x] **Draft the unified technical report (2026-10-14).** Initial draft in
  `paper/writeup/2026-10-16-writeup/writeup.qmd` → HTML/PDF. Following review, the report has a
  24-page main text plus derivation Appendices A–B; source inventory has 63 IDs.
- [x] **Independent review and verification of the revised draft (2026-10-14).**
  Scientific corrections, derivations, captions and pagination verified in
  `paper/writeup/2026-10-16-writeup/_process/verification_round2.md`; its two minor corrections are applied.
- [x] **Approve and merge the interim writeup (2026-10-16).** The approved
  draft was merged and is kept as `paper/writeup/2026-10-16-writeup/`. Later
  versions go in their own dated folders, indexed in `paper/writeup/README.md`.
  The final dissertation and journal texts remain future deliverables.

- [x] **Unified YFB derivation and LB vs YFB comparison (2026-11-06).** Advisor-facing
  documents in `derivations/SSBMF-YFB-model-derivations/` and
  `derivations/SSBMF-LB-vs-YFB-comparison/`; `derivations/` reorganized by model.
- [x] **Fix the LB sign check (2026-11-06).** `fit_ssbmf_lb()` now checks training
  concordance with `reverse = TRUE` and keeps `EBeta2` on a flip.
- [x] **Add LB fold-in prediction (2026-11-06).** `fit_ssbmf_lb()` stores the fitted
  score priors; `predict_ssbmf_lb_foldin()` scores new patients under them.
- [x] **Compare LB and YFB under matched survival weights (2026-11-06).**
  `docs/findings/2026-11-06-lb-yfb-matched-comparison-findings.md`: YFB test C 0.78–0.79
  and stable across weights; LB gains at w = 1 and fails at w = 10 at the weaker signal.
- [x] **Choose the survival weight from the data and test supervision near the detection
  threshold (S-13 to S-15, 2026-11-05/06).** CV partial log-likelihood picks `w_S`. Supervision
  beats the two-step fit near the threshold (S-14), and the real-data weight stays at 1 (S-15).
  Findings in `docs/findings/2026-11-05-*` and `2026-11-06-supervised-real-refit-findings.md`.
- [x] **Rerun pruning after the KL fixes (KL-1, KL-2, 2026-11-06).** Pruning still removes the
  planted program, so the working fit is K = 7 unpruned.
- [x] **Progress book chapter for Monday 2026-11-30.**
  The [chapter](docs/progress_book/chapters/2026-11-30.qmd) shows the survival
  supervision screen, recovery cutoff sensitivity and exploratory PDAC results.
  Original chapter commit `538f058d`.
- [ ] **Keep the fit stable at large survival weights.** Real-data loadings move only at
  `w_S` near 10⁴ (S-15), and fits above about 40 stop converging (S-9, S-13). This is the main
  open methods problem.
- [ ] **Real-data comparators (issue #6 item 7) and DeSurv-style analyses.** PurIST as a
  prognostic comparator, DeSurv head to head, elastic-net Cox on genes, a clinical-covariate
  model, a per-program forest plot, HRs adjusted for PurIST and DeCAF, high-risk-group subtype
  enrichment, risk groups from one training-CV cutpoint, top-gene precision, the unsupervised
  model at matched and larger rank, and a program classification rule (coefficient ratio,
  risk-variance share, fold stability).
- [ ] **Later:** a deletion rule that keeps the planted program, multi-cohort (`strata_id`,
  per-cohort τ), the Linux check and Longleaf storage of the fits (issue #6 items 3 and 8), and
  the M-modality extension.

- [ ] **Registered LB vs YFB study.** Turn the exploratory comparison into a registered
  study after the YFB supervision decision: more datasets, signal levels that include
  near-threshold programs (as in S-14), the LB dead-program start fixed or controlled,
  and an LB arm that separates survival weight from (1 − α) tempering. Align the two
  models as far as possible so that only the parameterization differs: the same
  preprocessed Y, the same priors on L and F (Andrew suggests point-exponential) and on
  β (point-normal), and the same initialization. Use the agreed nonnegative setup
  (realignment plan, Phase P item 3; S-9 plan): X/sd within each cohort, kept
  nonnegative for reconstruction, with centering only inside the Cox projection.
  `fit_ssbmf_yfb(center_projection = TRUE)` provides the projection-only centering
  (2026-11-06, DECISIONS.md); before it the YFB arm took the z-score with
  point-Laplace priors. Include the
  real PDAC training data and external validation cohorts alongside the simulations.

- [ ] **Finish the November 6 writeup version.** The preparation phase is done (`53b8aaa`,
  numbers computed from saved CSVs). It is being finished together with the prelim Chapter 4
  revision (`docs/prompts/2026-11-06-codex-handoff-prompts.md`, prompts 4 and 5).

- [ ] **Prepare the final dissertation chapter and journal manuscript.**
  Draft the dissertation chapter in `paper/thesis/` and arrange its transfer to
  bios-dissertation. Build the standalone journal submission in `SSBMF-paper`
  with its own background and reproducible results.
  The journal introduction must restore the background that the prelim chapter
  leaves to the literature review (Chapter 1, Sections 1.3.1–1.3.6), with
  citations (keys in `paper/ssbmf-refs.bib`). PDAC subtyping and program
  discovery: Collisson2011, Rashid2020, Brunet2004, Kotliar2019. The two-step
  pipeline and supervised alternatives: Bair2004, Tibshirani1997, Nygard2008,
  Simon2011. Attenuation from treating estimated scores as fixed: Prentice1982,
  Carroll2006.

- [ ] **Complete replicated K selection for matched expression/methylation YFB**
  `[Priority: High]` `[Effort: Large]` — The approved raw joint-YFB derivation,
  isolated fitter, frozen predictor, and matched simulations are implemented.
  Run the checkpointed paired K=5,...,15 panel over independent seeds, selecting
  the smallest K within one standard error of the best mean held-out C-index.
  Report reconstruction-active, survival-active, and union-retained counts
  separately; do not use marginal PVE as a rank-selection rule. Confirm recovery
  in both the ordinary and adverse/protective-program simulation scenarios before
  considering matched expression--methylation real data.

- [ ] **Slow, thorough re-characterization of the selected gene programs' biological character,
  now that `beta_cohort_id` (cohort-specific survival coefficients) is integrated**
  `[Priority: High]` `[Effort: Large]` — Flagged 2026-09-04 (Andrew), explicitly as a NEXT step, not
  to be started immediately.
  The existing 5-method characterization of Programs 3/7 (fgsea + ORA gene-set enrichment, PurIST
  subtype concordance, external-cohort hazard-ratio consistency, SBMF-vs-DeSurv gene overlap;
  `code/pathway_enrichment.R`, `docs/findings/2026-07-15-pathway-enrichment-report.pdf`, DECISIONS.md
  2026-07-15) was run and reported without a slow walkthrough of what each method actually tests —
  Andrew does not currently have working understanding of the methods themselves, only the
  headline conclusion. It also predates `beta_cohort_id` (Stage 2, DECISIONS.md 2026-09-04) and so
  never incorporated what cohort-specific coefficients revealed: Program 3's effect is almost
  entirely CPTAC-specific, Program 7's is consistent across both training cohorts (2026-09-04
  chapter, §3). **Explicit preference for HOW to start this: teach-back first** — walk through each
  of the 5 existing methods in plain terms (what it tests, what its output means, its limitations)
  using the existing results as the worked example, before any new analysis or re-running is
  planned. Only after that understanding is solid should the group plan what's actually missing
  (e.g. whether the 5 methods should be re-run split by cohort, whether new methods are needed, how
  the cohort-specific finding should reshape the biological narrative). Do not skip to new analysis
  code before the teach-back.

- [ ] **Full ROADMAP.md review and pass, after the 9/4 meeting** `[Priority: High]` `[Effort: Small-Medium]`
  Flagged 2026-09-03 (Andrew). This document hasn't had a full top-to-bottom review in a while —
  several sections likely have stale priorities, items that are actually done but not checked off,
  or items overtaken by later decisions (compare against `DECISIONS.md` for anything logged since
  the last full pass). Do this once the 9/4 meeting and its prep are behind us, alongside picking
  up the infrastructure to-dos added the same day (code folder organization, `PROJECT_STATUS.qmd`
  refresh, `demos/` fate, dataset vendoring — see Infrastructure section below).

- [x] **HIGH PRIORITY, immediately after the 8/21 meeting: lab meeting slide deck for 8/27**
  *(Complete, 2026-08-27)* `presentation/walther_lab_meeting_08_27_2026/`. Delivered as new work,
  not a diff against June: loadings predictor ($L\beta$) dropped from the narrative entirely; $K$
  selection rewritten as the two-stage ARD framework (cross-validated external C-index + ELBO + BIC
  + log-likelihood inform $K_\text{init}$, ARD determines $K_\text{eff}$); K_init=2..20 consensus
  sweep (new `code/compute_bic.R`, extended `run_k_init_sweep.R`) with the full curve/table
  presented alongside the $K_\text{init}=7$ recommendation, not just the recommendation itself; the
  +0.026 external-C headline verified to reproduce from risk scores before being quoted; multi-cohort
  simulation re-run under ARD-based $K$ selection (15 seeds) and placed in the main body with honest
  framing (flat recovery/C-index = well-powered; FP-rate improvement = a trend, p=0.07, not
  significant). Full detail: DECISIONS.md 2026-08-27.

- [x] **Factor classification (survival-active/genomics-only/dead) + K-init sweep + best-of-
  multistart ELBO comparison (Analysis A)** *(Complete, 2026-08-19, branch
  `meeting/2026-08-21-prep`)*
  Per `docs/plans/2026-08-13-ssbmf-factor-classification-k-selection-plan.md` Step 1 + Analysis A:
  added `classify_factors()` (`code/select_K.R`) distinguishing survival-active from
  genomics-only-but-survival-silent factors, replacing `auto_prune_K()`'s binary active/shrunk
  split. Swept K_init ∈ {5,6,7,8,9,10,15,20} on real TCGA+CPTAC data (D4 preprocessing), then
  re-checked K ∈ {5..10} with 15-restart best-ELBO multistart after the single-init pass showed
  K=5/K=6 with the best training ELBO of the grid. **Result: K_survival_active=2 from K_init=7
  up (K=5/6 show 3, but fail external validation — C=0.596–0.597 vs. 0.6256–0.6279 for K≥7, and
  this gap is robust to multistart, not a single-init artifact).** Restricting to K∈{7,8,9,10}
  (all pass external validation), best-of-multistart ELBO is a near-tie between **K=7 (2
  survival-active + 2 genomics-only = 4 total factors)** and K=9 (2 survival-active + 3
  genomics-only = 5 total). **Recommendation: K=7**, on the same parsimony-tiebreaker precedent
  used for the July K=4/K=5 tie below; K=9 documented as a legitimate near-tied alternative. Also
  found K_init past ~10 costs ELBO with no new structure (K_eff_total plateaus at 5), arguing
  against a blanket "start as large as possible" rule. See DECISIONS.md 2026-08-19.

- [x] **Analysis B (ARD K-recovery simulation) + Analysis C (signal-ratio sweep at K_INIT≫K_true)**
  *(Complete, 2026-08-20, branch `meeting/2026-08-21-prep`)* `[open discussion item — see below]`
  Analysis B (`results/multi_cohort_sim/run_k_recovery_sim.R`, known-ground-truth simulation, 45
  fits) found ARD **substantially over-counts** survival-active factors: 91% of fits over-counted,
  0% under-counted, uniformly across K_init offsets. A follow-up diagnostic pinned down the cause —
  spurious "active" factors are real, genuinely non-prognostic study-specific gene programs that
  pick up small but non-zero β (not fragments of the true signal); `cohort_id` does not reliably
  fix this. Added an optional `rel_thresh` parameter to `classify_factors()` (real, largest-β-only
  factor was always ≥62%-above every spurious factor's ratio-to-max across all 5 seeds tested) —
  but confirmed this must NOT be applied to the real D4 PDAC fit, whose smaller-β factor (Program
  3) is independently validated via 5-cohort external HR<1 (2026-07-15 entry), unlike the
  simulation's provably-zero-effect factors. Analysis C (`run_signal_ratio_sweep.R`, now with a
  `K_INIT` parameter, default 20) confirmed the original YFB-vs-EBMF finding holds under ARD
  pruning, and separately confirmed `cohort_id` only partially reduces the false-positive rate
  found in Analysis B (no improvement at all at 2x/4x signal ratios). See DECISIONS.md 2026-08-20.
  **Open item, explicitly flagged for group discussion, not resolved:** ARD can misattribute
  survival signal to non-prognostic factors when no independent validation exists to check
  against — worth raising alongside possible mitigations (`rel_thresh`, `cohort_id`, other
  covariate adjustments, or validation-style checks for future datasets).
  **Update, 2026-08-27 (discussed with advisors):** treated as a relative non-issue rather than an
  open risk requiring mitigation — a small, non-zero spurious coefficient on a non-signal factor
  contributes minimally to the survival risk score in practice, so the over-counting this entry
  describes does not meaningfully distort predictions even when it occurs. Consistent with the
  8/27 deck's own simulation re-run under the *current* over-specify-then-ARD-prune procedure
  (`ard_k12`/`ard_k20`, 15 seeds): held-out C-index is flat across $K_\text{init}$ in every
  scenario regardless of the false-positive rate, and the false-positive rate itself trends lower
  (not higher) at larger $K_\text{init}$, though not significantly so at $n=15$ (paired $p=0.07$,
  hybrid scenario). See DECISIONS.md 2026-08-27.

- [x] **Bootstrap CI on the K=5-vs-K=7 external C-index gap** *(Complete, 2026-08-20)*
  `results/benchmark_sim/run_k5_vs_k7_bootstrap_ci.R` (reused the already-fitted K=5/K=7 models and
  `code/concordance_ci.R`'s `bootstrap_concordance_diff_ci()`, no re-fitting). Result: no single
  cohort alone is significant (n too small individually, 52–288), but pooled across all 5 cohorts
  (n=616) the gap is significant: K=5−K=7 = −0.0312, 95% CI [−0.0602, −0.0017]. See DECISIONS.md
  2026-08-20 (addendum to the Analysis B/C entry).

- [x] **RESOLVED (positive): YFB shows a real, pooled-significant advantage over a competently-built,
  independent two-step baseline** *(2026-08-20)* — a 3-round investigation, each round correcting a
  methodological flaw in the last:
  1. A K=7-matched simulation (`run_k7_signal_sweep.R`) found no advantage — apparently in tension
     with the previously-reported real-data advantage (+0.042, DECISIONS.md 2026-07-16).
  2. Checking that real-data comparison found it used an unmatched K (YFB K=7 vs. EBMF K=20). Re-run
     matched at K=7 (`run_ebmf_cox_external.R --k 7`): advantage collapses to +0.011, not significant
     (`run_yfb_vs_ebmf_k7_matched_ci.R`) — consistent with the simulation.
  3. But matching K itself hands the two-step method YFB's own answer about model complexity, an
     unfair advantage in the *other* direction. Checked whether EBMF has a natural self-selected K —
     it doesn't (flashier used every factor offered at ceilings of both 20 and 40, no early
     stopping). Also found the two-step baseline's stage-2 Cox was unregularized (used in every
     two-step comparison this project has run) — a real overfitting risk at large K (training C rose
     0.671→0.731 while external C fell 0.623→0.578, K=7→40). Replaced it with LASSO
     (`run_ebmf_cox_regularized.R`, reusing the already-fitted K=20/K=40 EBMF factors, no re-fitting
     of the unsupervised step). **Result: against the fairest baseline (K=40, YFB-uninformed,
     LASSO-regularized), YFB shows a pooled-significant advantage: +0.026, 95% CI [0.0002, 0.0498]**
     — YFB numerically wins in every configuration tested, significant against the 2 most defensible
     ones (original K=20, and fairest K=40+LASSO), non-significant only when the two-step method is
     handed YFB's own K. **Conclusion for the manuscript: the case for the joint model is real and
     strongest when the two-step baseline must choose its own model complexity — the realistic
     scenario.** Full numbers, all 6 configurations: DECISIONS.md 2026-08-20.

- [ ] **Follow-up: pathway-characterize the 2 genomics-only factors in the K=7 fit** `[Priority: low]`
  `results/benchmark_sim/generate_k7_kept_factors_summary.R` (2026-08-20) used top-N-by-loading genes
  for these 2 factors (no fresh fgsea run) as a fast first pass. Running `fgsea` on them the same way
  Programs 3/7 were characterized (DECISIONS.md 2026-07-15) would also make progress on the
  longstanding "characterize the non-active factors" open item (progress book §1).

- [ ] **Follow-up plan for the progress report's open items** `[Priority: see plan]` `[Effort: see plan]`
  A saved, not-yet-started backlog covering every open item from Item 2's progress report (§7) and
  its review passes: per-cohort concordance CIs and factor-stability-under-resampling (highest
  priority — likely first advisor questions, neither requires re-fitting the recommended model from
  scratch); the DeSurv-simulation review the 6/18 meeting asked for and that has gone unaddressed
  longest; the point_normal K-CV collapse, the general CAVI-collapse fix, and a re-run of the joint
  $(K,\alpha)$ Bayesian-optimization search with its identified acquisition-search issue fixed
  (all lower priority, none currently blocking); HPC/Longleaf workflow, dev-tooling backlog, and the
  larger matched DeSurv head-to-head as future/manuscript-stage work. Full spec with approach, effort
  estimates, and a priority table: `docs/plans/2026-07-15-ssbmf-open-items-followup-plan.md`.

- [x] **Executive summary / progress report for research team** *(Complete, 2026-07-15, branch
  `item2-executive-summary`)* Two deliverables: a long-form progress report
  (`docs/findings/2026-07-15-ssbmf-progress-report.{qmd,pdf,html}`) and a 2-page meeting-ready
  executive summary (`docs/progress_report/2026-07-15-ssbmf-status-update.{qmd,pdf,html}`), both
  incorporating Item 1's pathway-enrichment result. Preceded by a whole-branch net-benefit-gate
  review, a compliance check against every 6/18 feedback item, a performance-optimality check, a
  three-axis performance re-validation (joint-vs-2-step with/without signal, shared-vs-specific
  factors, external PDAC cohorts), and an external gap review of the report drafts themselves —
  all five passes' findings are recorded in DECISIONS.md and folded into the reports. See
  DECISIONS.md 2026-07-15 (five entries, newest first).

- [ ] **TO-DO (flagged by user, 2026-07-14): comprehensive HTML project document ("visual executive
  summary") — do not start until the entire consolidated plan is complete**
  Full spec: `docs/plans/2026-07-14-ssbmf-progress-consolidation-and-remaining-work-plan.md`, Part B,
  Item 6. A standalone HTML document — illustrative text, figures, workflow diagrams — describing
  current project state, key decisions constituting the current method, and its capabilities; the
  user's framing is "a demo of the method as a visual executive summary," meant to get the user,
  collaborators, and the research team to a common understanding of what's been accomplished and
  what shortfalls/open items remain. Related to, but distinct from, the text-based executive summary
  above (that one's content is a natural input to this one; now complete). **Explicitly gated: only
  start once every other item in the consolidated plan doc above is complete** — this is the final
  deliverable of the whole 6/18-meeting-notes-plus-followups arc, not something to build incrementally
  alongside
  it.

- [x] **Phase 3 (K-parsimony curve on real data)** *(Complete, 2026-07-13, branch `phase3-k-parsimony`)*
  Built `results/benchmark_sim/run_k_parsimony_curve.R`: refits YFB D4 (per-platform z-std, DeSurv
  combined-rank gene selection, top-3000 per cohort, no cohort_id) at K ∈ {2,3,4,5,7} and re-runs
  external validation against the same 5 held-out PDAC cohorts for each K — the curve the internal
  CV table doesn't give us. **Result: K=7 is not free to shrink, in this single-seed comparison.**
  Mean external C-index: K=2→0.541, K=3→0.594, K=4→0.541, K=5→0.596, K=7→**0.627** (SE=0.020) — no
  smaller K reaches within 1 SE of K=7 (margin 0.607). K=7 wins on every one of the 5 individual
  external cohorts, not just on average. The curve is non-monotonic (K=4 ties K=2 despite one more
  factor) and K_eff doesn't track external performance (K=5 has K_eff=3 but underperforms K=7's
  K_eff=2). **Caveat:** each K used a single seed/init; K=2 and K=4 converge suspiciously fast (7-9
  iterations) to a tiny beta_max, consistent with the Phase 2 CAVI factor-collapse failure mode —
  a multistart rerun at those K values is needed before treating them as a hard ceiling (K=5's
  result, which converges normally, is less suspect and already falls short of K=7 on its own).
  Conclusion: the K=7-vs-DeSurv's-K=3 gap is not simply "extra factors we could prune for free" —
  refitting at smaller K directly shows real performance loss in this run, though see the caveat
  before treating K=2/K=4 specifically as conclusive. Details: DECISIONS.md 2026-07-13.

- [x] **Re-verify Phase 3's K=2/K=4 results with multistart and warm-start before treating as conclusive**
  *(Complete, 2026-07-13, branch `phase3-followup-warmstart` — Step 1 of
  `docs/plans/2026-07-13-ssbmf-k-parsimony-followup-plan.md`)*
  Result: **K=4 and K=5 both reach K=7-level external performance (mean C=0.6270 vs. K=7's 0.6267)
  once warm-started from the converged K=7 fit's top-K PVE-ranked columns** — Phase 3's
  "K=7 is not free to shrink" does not survive better optimization at these two K values.
  K=2/K=3 remain short of the margin even with warm-start, so they look like a genuine capacity
  limit rather than a collapse artifact. Notably, best-ELBO multistart (15 restarts) rescued
  nothing at any K — SVD init was always the best-ELBO restart among them; it took a warm-start
  seeded from a demonstrably good (K=7) solution, not just more random restarts, to escape the
  degenerate fixed point. Mechanical decision rule outcome: **OPTIMIZATION-LIMITED → proceeds to
  the deflation-init fix (Step 2)**, not the joint-BO path (Step 3). Details: DECISIONS.md
  2026-07-13 (K-parsimony follow-up Step 1 entry).

- [x] **Deflation-style CAVI initialization (Step 2 of the K-parsimony follow-up plan)**
  *(Complete but NEGATIVE result, 2026-07-13, branch `cavi-deflation-init`)*
  Built and tested `code/deflation_init.R` (`deflation_svd_init()`, `init_method="deflation"` added
  to both models). **Does not reproduce the Step 1 warm-start rescue**: on real PDAC data,
  fresh deflation-init at K=4 and K=5 is *bit-identical* to fresh SVD-init (same C-index, K_eff,
  beta_max, iteration count at both K) — neither reaches the margin Step 1's warm-start reached.
  Reason, analytically understood rather than just an empirical miss: greedy rank-1 SVD deflation
  and a batch top-K SVD extract the same leading-K singular subspace whenever the top-K singular
  values are distinct (a standard linear-algebra fact) — true of essentially all real data, so
  deflation-init was mathematically guaranteed to match plain SVD-init here. Combined with Step 1's
  finding that random-restart multistart also didn't help, this points to the collapse being about
  the CAVI *dynamics* (EBNM shrinkage + Cox coupling + Gauss-Seidel), not which linear-algebra
  decomposition of Y seeds it — only a starting point already shaped by a full higher-K CAVI fit
  (Step 1's actual mechanism) escapes it. **Flagged to the user rather than resolved unilaterally**:
  the plan has no specified fallback for "Step 2's specific fix doesn't work." Recommendation:
  adopt Step 1's warm-start-from-a-higher-K-fit as the standing recipe for Step 4, rather than
  deflation-init. `deflation_svd_init()` code is kept (correct, tested, a narrow but real option for
  the true tied-singular-value edge case) but not claimed as the fix. Details: DECISIONS.md
  2026-07-13 (K-parsimony follow-up Step 2 entry).

- [x] **Joint (K, α) Bayesian-optimization (Step 3 of the K-parsimony follow-up plan)**
  *(Complete, 2026-07-13, branch `joint-k-alpha-bayesopt`)*
  Built `code/select_k_alpha_bo.R` (`rBayesianOptimization`-based joint search, reusing
  `select_K_cv()`'s fold machinery) and a validity gate (`pick_trustworthy_bo_winner()`) after a
  `--quick` dry run caught the raw BO objective picking a degenerate `alpha≈0, K_eff=0` "winner" that
  scored well by incidental unsupervised-reconstruction alignment — the same failure mode documented
  2026-05-05 below. **Result: found K=8, alpha=0.71, external mean C=0.6282 (K_eff=2) — marginally
  better than K=7's 0.6267, but a LARGER K, not a smaller one.** Did not meet this step's goal (a
  smaller K with comparable performance). A real limitation: the acquisition function got stuck
  re-proposing the identical point for 15 of 23 evaluations, so the smaller-K region was not
  thoroughly explored under varied alpha — recorded as open, not concluded to be unreachable.
  **Step 4 will adopt Step 1's validated warm-start-from-K=7 recipe (K=4 or K=5, matching K=7's
  performance)**, not this step's K=8 result, since K=8 moves away from the parsimony goal. Details:
  DECISIONS.md 2026-07-13 (K-parsimony follow-up Step 3 entry).

- [x] **Final validation (Step 4 of the K-parsimony follow-up plan)** *(Complete, 2026-07-13)*
  Synthesized Steps 1-3: K∈{4,5,7,8} are all statistically indistinguishable on external validation
  (spread of 0.0015, well inside any config's own SE) and all converge to the same K_eff=2 — the
  survival-relevant factor count is robust to total K once optimization artifacts are controlled for.
  **Decision: K=7 stays the recommended default** (`config/globals.yml` unchanged) since it's reachable
  with a single dependency-free fresh-SVD fit, while K=4/K=5's equivalent performance requires a
  two-step warm-start procedure for no measurable gain — a judgment call favoring reproducibility
  simplicity over total-K minimalism, stated plainly rather than silently resolved. The scientific
  finding (K=7's extra factors aren't load-bearing for survival prediction) is fully preserved and
  reportable either way. `CLAUDE.md`'s "Current model status" line updated. Details: DECISIONS.md
  2026-07-13 (K-parsimony follow-up Step 4 entry).

- [x] **Phase 2 (joint model vs. two-step value-add, survival-strength sweep)** *(Complete, 2026-07-12;
  comprehensively extended same day)*
  Post-lab-meeting action plan Phase 2, branch `validation-two-step`. Simulation sweep scaling the
  true prognostic effect from 0 to large, comparing YFB (joint) against new PCA+Cox and existing
  EBMF+Cox two-step baselines, across **10 seeds and 4 DGP scenarios** (`default` real EBMF
  templates, `sparse_synthetic`, `low_snr`, `high_K`; extended from an initial 5-seed/1-scenario
  pass). Honest results: equivalence at zero signal holds within ~1-2 SE; under `default`/`low_snr`/
  `high_K` the joint model's advantage is not immediate (tied with baselines at very weak signal) but
  emerges and grows reliably from moderate signal onward; the α=0 internal control is exact —
  max|F diff|=0 across all 240 scenario×strength×seed combinations. **`sparse_synthetic` reverses the
  ordering** (YFB ~5 SEs below both two-step baselines at strength=4) — root-caused with a persisted
  diagnostic script to a genuine, understood CAVI factor-collapse vulnerability shared by LB and YFB
  (see the follow-up item below), not a survival-coupling bug and not an amplitude-hierarchy effect
  (amplitude is identical across all shared factors in every scenario); the real differentiator is
  loading density/structure (real EBMF templates are dense and cross-correlated, `sparse_synthetic`
  is exactly sparse and disjoint). YFB has not collapsed in any real-template scenario tested
  (`default`/`low_snr`/`high_K`, 0/180 fits), but **LB has, occasionally, even with real templates**
  (`low_snr`/`high_K`, 10/180 fits) — so this is not purely a contrived-synthetic-data phenomenon.
  Full report: `docs/findings/2026-07-12-joint-vs-twostep-sweep-report.{qmd,pdf,html}`. New reusable code:
  `results/multi_cohort_sim/fit_pca_cox.R`, `results/multi_cohort_sim/plot_survival_strength_sweep.R`,
  `results/multi_cohort_sim/diagnose_factor_collapse.R`. Details: DECISIONS.md 2026-07-12.

- [ ] **Investigate CAVI factor-collapse vulnerability (discovered via Phase 2's comprehensive sweep)**
  Both LB and YFB's shared `update_L.R`/`update_F.R` joint-CAVI fitting can collapse multiple factors
  to exactly zero and get permanently stuck when factors have near-equal amplitude and disjoint
  (non-overlapping), low-density support — confirmed independent of the survival objective (identical
  dead-factor count at α=0 in every seed tested) and not fixable by switching to random init (makes
  it uniformly worse: 4/4 dead vs. 1-2/4 for SVD init). LB collapses more on average than YFB (mean
  2.4/4 vs. 1.8/4 dead over 5 seeds) but not in every individual seed. EBMF avoids this via greedy
  (residual-based) factor-at-a-time fitting; PCA avoids it by doing no sparsity-inducing shrinkage.
  Candidate fixes evaluated: (1) multistart best-ELBO selection via
  `code/fit_modular_multistart.R` (extended to YFB and tested against real PDAC data,
  2026-07-13) — **did not help**: best-ELBO restart was the SVD init at every K tested, i.e. random
  restarts from the same broad distribution don't escape the degenerate fixed point. What did work:
  warm-starting from a demonstrably good (already-converged, higher-K) solution's top-PVE columns
  (DECISIONS.md 2026-07-13, K-parsimony follow-up Step 1) — this rescued K=4/K=5 to K=7-level
  external performance. (2) A greedy/deflation-style sequential init variant (analogous to EBMF's,
  and to what the warm-start effectively achieves without requiring a pre-existing higher-K fit) is
  now the active candidate fix, in progress as the K-parsimony follow-up plan's Step 2
  (`cavi-deflation-init` branch). Priority: elevated from "no evidence it affects real fits" — LB has
  shown this collapse occasionally on real-template scenarios (`low_snr`, `high_K`), not only on
  contrived synthetic data, so this is a real (if so-far-occasional) robustness gap worth
  investigating, not purely hypothetical. Details: DECISIONS.md 2026-07-12 (Phase 2 same-day
  follow-up entry), 2026-07-13 (K-parsimony follow-up Step 1 entry).

- [x] **Phase 1 (objective normalization, λ retirement, train/test preprocessing fix)**
  *(Complete, merged to `main` 2026-07-12)*
  Post-lab-meeting action plan Phase 1 (`docs/plans/2026-07-08-ssbmf-post-lab-meeting-action-plan.md`):
  normalized the unnormalized ~p-fold genomics/survival ELBO-term scale gap by boosting the
  survival contribution for the ELBO monitor only (not shrinking genomics — shrinking genomics
  collapses LB's L/F to exactly zero via a bilinear feedback loop; boosting β's own precision was
  tried too but found unjustified and reverted, see below); retired the redundant `lambda`
  survival-scale multiplier (`alpha` already plays that role); fixed a train/test preprocessing
  mismatch where external cohorts were rank-transformed while training was per-platform
  z-standardized (the reverse), across 3 benchmark scripts. **Honest net effect on D4 (recommended
  config): external mean C-index 0.636 → 0.627, K=7, K_eff=2 (unchanged)** — the small decline is
  attributable entirely to the preprocessing fix (a genuine bug fix, kept regardless); objective
  normalization itself has zero effect on YFB's fitted output (there was no real per-coordinate
  imbalance in YFB to fix — see the K_eff root-cause entry below). 267/267 tests passing. Full
  investigation (including two rejected normalization directions and the beta-boost correction) in
  DECISIONS.md 2026-07-12.

- [x] **Re-run benchmarks with top_n=2000 to restore single-cohort baseline** *(complete 2026-05-05)*
  `top_n_genes` was inadvertently raised to 5000. Reverted to 2000. K=20 on single-cohort
  data (tcga_only n=144) still gave K_eff=1 and C=0.37–0.50 — K overfitting, not top_n.
  Fixed by adding `k_pdac_single=10` and re-running. See DECISIONS.md 2026-05-05.

- [x] **Restore alpha CV to benchmark runners** *(complete 2026-05-05)*
  `select_alpha_cv()` added to `run_LB_benchmark.R`. The sign correction must not run inside
  CV folds — doing so causes fold-to-fold sign inconsistency that inflates apparent concordance
  and causes the 1-SE rule to select α=1.0 (degenerate pure-survival mode). Fix: set
  `sign_correction=FALSE` in CV fold fits. All three LB training modes select α=0.50 via 1-SE
  rule. YFB runner uses fixed α=0.50 (YFB-compatible alpha CV not yet implemented).

- [x] **Fix K overfitting and re-run benchmarks** *(complete 2026-05-05)*
  `k_pdac_single=10` added; all 6 modes re-run. **K tuning did not recover archived baseline.**
  LB tcga_only K=10: K_eff=2, external C=0.34–0.43 (worse than K=20 which gave 0.47–0.50).
  More active factors → more anti-concordant external predictions. The archived 0.63–0.65 was
  a lucky PCA direction alignment, not a stable property. Root cause is A_surv/A_gen structural
  imbalance — must be addressed directly. See DECISIONS.md 2026-05-05.

- [x] **Fix YFB β→0 collapse on merged TCGA+CPTAC** *(Complete — Phase 1, 2026-05-06)*
  Per-platform z-standardization (normalize TCGA_PAAD and CPTAC separately before merging)
  plus removal of the per-subject rank transform resolves the collapse. With K=3, merged YFB
  training achieves external C=0.53–0.67 (median 0.64), matching or exceeding the DeSurv
  benchmark range of 0.60–0.65. Both priors agree at K=3 (factors strong enough to escape
  the spike component). Implementation: `--per-platform-norm --no-rank` flags in
  `results/benchmark_sim/run_YFB_benchmark.R`; `per_platform_standardize=TRUE` and
  `rank_transform=FALSE` in `preprocess_desurv_cohort()`.
  *Files: `code/preprocess_desurv.R`, `results/benchmark_sim/run_YFB_benchmark.R`,
  `config/globals.yml` (k_pdac_yfb_merged: 3). Results: `outputs/YFB_benchmark_perplatform/`.*

- [x] **Cohort dummy-variable extension: shared L with cohort-specific F columns** *(Complete — 2026-05-22)*
  Corner-point encoded cohort indicator columns appended to L; F_cohort rows estimated via
  Normal conjugate update; cohort_id and sigma_F_cohort parameters in both models.
  Synthetic: offset absorption |cor|=0.995, factor recovery +88–109% vs baseline.
  Real PDAC: LB_cohort gains on RNA-seq external cohorts (PACA_AU_seq +0.019, PACA_AU_array +0.007)
  but loses on Dijk/Puleo (mean C 0.604 vs LB_base 0.618). YFB β→0 unchanged.
  Full evaluation: `docs/findings/2026-05-22-cohort-lmm-benchmark-report.qmd` and DECISIONS.md 2026-05-22.
  *Files: `code/update_F_cohort.R`, `code/compute_elbo.R`, `code/fit_modular.R`, `code/fit_cox_on_yf.R`,
  `tests/test_update_F_cohort.R`, `tests/test_fit_modular_cohort.R`, `tests/test_fit_yf_cohort.R`.
  Validation: `results/cohort_lmm_sim/run_synthetic.R`, `results/benchmark_sim/run_cohort_lmm_benchmark.R`.*

- [x] **YFB β→0 on merged data: all CAVI-local fixes exhausted — formally closed** *(2026-05-25)*
  Frozen-F β pre-conditioning (N_frozen parameter, V9–V11) tested as the final CAVI-local
  strategy. All three frozen-F variants converge at iteration 9 — during the frozen phase,
  before EF unfreezes. Root cause: SVD initialization on merged TCGA+CPTAC is itself
  platform-dominated, so ZF_SVD has no survival correlation and β→0 during the frozen phase.
  Exhaustive record: V0 (baseline) through V11 (frozen-F N=30+warm-start) all fail.
  Practical solutions: (1) per-platform YFB (Phase 1, C_dijk≈0.573); (2) LB_cohort K=5
  (mean C=0.614); (3) LB_base K=20 (mean C=0.618). Possible future fix: initialize EF
  from a single-cohort TCGA-only YFB fit (not platform-dominated SVD) and freeze during
  merge training. Not implemented — deferred as low-priority.
  *Files: `code/fit_cox_on_yf.R` (N_frozen param, backward compat), `tests/test_fit_yf_frozen_f.R` (8 tests),
  `results/benchmark_sim/run_yfb_beta_fix_diagnostic.R` (V9–V11 added). DECISIONS.md 2026-05-25.*

- [x] **Evaluate cohort extension benefit on lower-K regimes** *(2026-05-25)*
  Run `run_cohort_lmm_benchmark.R --low-k` (K_LB=5, K_YFB=3, 300 iters).
  Key finding: at K=5, LB_base also collapses to β→0 (K_eff=0). LB_cohort at K=5 rescues
  β (K_eff=3, mean C=0.614), nearly matching LB_base K=20 (mean C=0.618) with 4× fewer
  biological factors. The cohort extension is *essential* in the interpretable low-K regime
  and *neutral to marginal* at K=20 where ARD handles platform effects implicitly.
  Practical recommendation: for merged multi-platform PDAC analysis, use K=5 + cohort_id.
  *Files: `results/benchmark_sim/run_cohort_lmm_benchmark.R` (--low-k flag added),
  `results/benchmark_sim/outputs/cohort_lmm_benchmark_low_k/`. DECISIONS.md 2026-05-25.*

- [x] **Merged-cohort comprehensive preprocessing benchmark (18 configurations)** *(Complete — 2026-05-25)*
  Extended 6-config comparison to 18 by adding joint quantile-no-rank, joint z-standardization,
  and log-only preprocessing. Biological K floor K_final = max(K_1se, 3) applied throughout.
  Winner: M5 (YFB × per-platform z-std × no cohort_id, K=3), mean external C=0.626, K_eff=2/3.
  Key finding: per-platform z-standardization is the *only* viable preprocessing for pooled
  TCGA + CPTAC training data. 10 of 12 non-per-platform configs collapse to β=0 (K_eff=0).
  Rank transform is not the driver of YFB β→0 on joint-QN data (M13/M14 also collapse without it).
  Recommended for manuscript: M5 (primary), M4 (sensitivity). See DECISIONS.md 2026-05-25.
  *Files: `results/benchmark_sim/run_merged_kcv.R`, `results/benchmark_sim/run_merged_benchmark.R`,
  `code/preprocess_desurv.R` (normalize_method param), `docs/findings/2026-05-25-merged-benchmark-report.qmd`.
  Results: `outputs/merged_benchmark/merged_benchmark_results_extended.csv`. DECISIONS.md 2026-05-25.*

- [x] **Align gene selection with DeSurv: combined mean+variance ranking, top-3000** *(Complete — 2026-05-27)*
  Implemented combined_rank method in select_top_variable_genes() and per-cohort
  selection (before normalization) in preprocess_merged_cohorts(). D4 (YFB DeSurv-aligned)
  mean external C=0.636 vs M5=0.624 (delta=+0.012, 5 cohorts). DeSurv gene selection
  adopted as new primary config. Also evaluated D5 (YFB DeSurv + cohort indicator, K=8):
  mean C=0.614 (−0.022 vs D4); per-platform z-std already absorbs the platform offset,
  making the cohort indicator counterproductive at K=7–8. See DECISIONS.md 2026-05-27.
  *Files: code/preprocess_desurv.R, results/benchmark_sim/run_desurv_comparison.R,
  docs/findings/2026-05-27-desurv-alignment-report.qmd,
  docs/progress_report/2026-05-28-ssbmf-status-update.qmd*

- [x] **Factor diagnostics report: convergence, survival associations, gene programs** *(Complete — 2026-05-27)*
  Full diagnostic evaluation of D1–D5 on merged TCGA+CPTAC training cohort. All five
  configurations converge to K_eff=2 (two active programs) regardless of K requested (3–8),
  confirming the ARD prior concentrates survival signal into at most 2 directions. D4 active
  factors: Factor 3 (β̂=+0.011) and Factor 7 (β̂=−0.041), both log-rank p<0.05.
  **[Corrected 2026-06-16: by the marginal (YF)-projection direction adopted in the 6/18 deck,
  Factor 7 is *adverse* (MET/ITGA3/glycolytic) and Factor 3 *protective* (epithelial) — opposite
  the joint-β-sign labels shown in this 05-27 report (suppression among correlated programs).
  See DECISIONS.md 2026-06-16.]**
  Signal replicates across all 5 external cohorts. Proportional hazards assumption not
  violated (Schoenfeld global p>0.05). Heatmaps and top-gene tables for all active factors
  provided as starting point for pathway enrichment.
  *Files: docs/findings/2026-05-27-desurv-factor-diagnostics-report.{qmd,pdf}*

- [x] **A/B comparison: SSBMF vs unsupervised EBMF on real PDAC data** *(All 3 parts complete, 2026-08-03)*
  Fit an unsupervised EBMF model (no survival objective) on the same merged TCGA+CPTAC training
  data and DeSurv gene set. Evaluate both on the same 5 held-out PDAC cohorts (η = YFβ for SSBMF;
  Cox PH on YF factor scores post-hoc for EBMF). Goal: quantify the performance and interpretability
  lift from the supervised component on real data. The multi-cohort simulation provides preliminary
  evidence: in the hybrid scenario (only some factors prognostic — the realistic case) the joint
  model achieves C=0.81 vs EBMF→Cox C=0.72 (+0.09); at equal signal the two-stage baseline nearly
  matches. Real-data confirmation would strengthen the manuscript's core claim.
  Key comparisons: (1) external C-index; (2) factor stability and biological coherence (do the
  same 2 active programs emerge unsupervised?); (3) pathway enrichment concordance.
  **Update 2026-06-16:** comparison (1) is done — `run_ebmf_cox_external.R` gives EBMF→Cox mean
  external C=0.564 (K=20) vs YFB 0.636 across the same 5 cohorts (DECISIONS.md 2026-06-15). The
  same-protocol external comparison is shown in the 6/18 deck. Parts (2) factor stability and
  (3) pathway concordance remain.
  **Update 2026-07-16:** the cached EBMF→Cox output above had gone stale (computed before the
  2026-07-12 preprocessing fix); refreshed to mean external C=0.581 (K=20) vs the recommended
  model's current 0.627. A **paired bootstrap comparison** (same patients, same 5 cohorts) finds the
  recommended model significantly more concordant, pooled across cohorts: +0.042 (95% CI
  0.013–0.071); individually only the largest cohort (Puleo, n=288) reaches significance alone —
  see DECISIONS.md 2026-07-16. Part (2) factor stability and (3) pathway concordance remain.
  **Re-examined 2026-08-20:** that K=20 baseline used an unregularized Cox stage 2 and a K not
  matched to YFB's. Matching K to 7 drops the advantage to a non-significant +0.011 — but a
  properly-built INDEPENDENT baseline (large, YFB-uninformed K=40 + LASSO stage 2) still finds a
  significant advantage: +0.026, 95% CI [0.0002, 0.0498]. Conclusion holds up. See the RESOLVED
  item below and DECISIONS.md 2026-08-20.
  **Update 2026-08-03:** Part (2) is done — no new fit needed, since `run_ebmf_cox_external.R`'s
  EBMF fit was already saved and uses the identical gene universe/order as D4. EBMF's own factors 1
  and 2 (unsupervised) correlate with Programs 3 and 7 at r=-0.72 and r=+0.69 respectively, both
  clearly the best match for their program and well separated from all other 18 factors (next-best
  |r| ≤ 0.60, with one honest secondary nuance for Program 3 — see DECISIONS.md 2026-08-03). The
  same 2-program structure is real, unsupervised signal, not an artifact of the survival term.
  **Part (3) is also done (same day):** pathway concordance is a real, non-trivial split, not clean
  agreement — coarse subtype-level gene sets (Moffitt/Bailey/DeSurv) replicate strongly in the
  matched unsupervised EBMF factor (4/5 concordant), but every specific KEGG signaling-pathway hit
  (integrin/FAK/RHOA for Program 3; RTK/RAS/PI3K for Program 7) fails to replicate (0/6) — either
  non-significant or flipped in direction. Supervision appears to sharpen or change the
  fine-grained mechanistic signal, not just re-weight genes within biology EBMF already sees — see
  DECISIONS.md 2026-08-03 for the full breakdown. All 3 parts of this comparison are now complete.
  *Files: YFB fit in `results/benchmark_sim/outputs/desurv_comparison/desurv_comparison_fits.rds`;
  EBMF via `flashier`; prediction via `code/predict.R`; baseline runner `run_ebmf_cox_external.R`;
  CI analysis: `results/benchmark_sim/run_external_ci_analysis.R`; factor correspondence:
  `run_ebmf_factor_correspondence.R`; pathway concordance: `run_ebmf_pathway_concordance.R`.*

- [x] **Pathway enrichment on D4 active factors** *(Complete, 2026-07-15, branch `pathway-enrichment-plan`)*
  `fgsea` ranked-by-weight enrichment (primary) + ORA (confirmatory) on Programs 7 (Adverse) and 3
  (Protective) against MSigDB Hallmark/Reactome/KEGG/GO:BP and a custom PDAC collection (Moffitt
  basal/classical, Bailey 4-subtype, DeSurv D1-D3). Cross-referenced with Moffitt/PurIST subtype
  concordance in TCGA-PAAD (not Bailey — no per-sample Bailey classifier output exists locally,
  only the registered gene-set schema; deferred per the original plan). Four independent methods
  (gene-set enrichment, PurIST subtype concordance, external-cohort survival, direct SBMF-DeSurv
  gene overlap) all agree with no contradictions: Program 7 = basal-like/squamous/MET-EGFR-driven,
  Program 3 = classical/differentiated-epithelial — the established PDAC subtype-survival axis.
  See DECISIONS.md 2026-07-15 for full results and a corrected assumption (the original plan's "MS
  /MS_K2" subtype-label reference was actually the Moffitt *stroma* axis, not tumor subtype; PurIST
  is the correct per-sample tumor axis and was used instead).
  *Files: `code/pathway_enrichment.R`; `results/benchmark_sim/run_pathway_enrichment.R`,
  `run_subtype_concordance.R`, `run_external_cohort_robustness.R`, `run_sbmf_desurv_overlap.R`;
  `docs/findings/2026-07-15-pathway-enrichment-report.{qmd,pdf,html}`.*

- [ ] **Prior comparison follow-up** `[Priority: Medium]` `[Effort: Small]`
  Current benchmarks test point_normal vs normal for both models. Key finding: for the YFB model
  on real PDAC data, the normal prior is strictly necessary — the spike-and-slab (point_normal)
  collapses all β to zero because the survival signal is too weak to exceed the spike threshold.
  For the LB model, both priors give identical results at the current signal level. A fuller
  comparison should include point_laplace and evaluate whether a β-only warm-up (fitting β while
  holding L fixed) helps the spike-and-slab prior find the active set.
  *Files: `results/benchmark_sim/run_LB_benchmark.R`, `results/benchmark_sim/run_YFB_benchmark.R`*

---

## 🧬 Model Specification

- [ ] **Decide survival-active programs from the posterior inclusion probability of β_k instead of a cutoff** `[Priority: Medium]` `[Effort: Small]`
  Raised 2026-11-04 (Andrew), as a question reviewers are likely to ask: why keep a threshold when β
  already has a spike-and-slab (point-normal) prior? The answer now is that the point-normal
  posterior mean of β_k shrinks toward zero for a program with no survival signal but almost never
  equals zero, so `classify_factors()` applies a cutoff to label programs survival-active. The point-
  normal posterior also gives each program's inclusion probability P(β_k ≠ 0 | data), which would base
  the label on the model's own uncertainty. This only works if β is well calibrated: the October 30
  screen found that a very large Cox weight made β overconfident (about 6.9 of 7 programs falsely
  active). Revisit after S-9 reports β calibration across survival weights. Separately, unneeded
  programs are dropped by an ELBO comparison with and without each program, which is a model
  comparison rather than a cutoff but still a step after the fit.

- [ ] **Test whether `alpha_F > 0` can be stabilized, to let F actually respond to survival** `[Priority: Medium]` `[Effort: Medium]`
  Raised 2026-09-04 (Andrew), following the factor-comparison finding that SSBMF's kept programs
  match EBMF's own top-5-by-variance factors, not low-variance ones. Verified directly in the code:
  under the default `alpha_F=0`, neither L nor F ever receives any survival-derived signal
  (`compute_R_k(Y, EL, EF, k)` is a function of Y/L/F only) -- the genomics factorization is
  mathematically identical to unsupervised MF at every iteration, and "jointness" only affects how
  beta is estimated afterward. The model's already-validated advantage over the two-step baseline
  (+0.026, significant) is therefore attributable to prior/estimation choices for L, F, and beta, not
  to survival reshaping which gene programs get found. Discovering a genuinely low-variance,
  otherwise-overlooked prognostic program would need `alpha_F > 0`, disabled by default for a
  documented positive-feedback instability (DECISIONS.md 2026-04-30). Worth revisiting with the
  stabilization techniques found useful elsewhere this session (deflation-init, warm-starting from a
  converged alpha_F=0 solution) -- not tested yet.

- [x] **Implement the expression-projection survival predictor.** Available in `code/fit_cox_on_yf.R`. Reliable supervision of the loadings remains open.

- [x] **EBMF warm-start initialization for SSBMF** `[Priority: High]` `[Effort: Medium]` *(Complete — 2026-04-29)*
  Initialize SSBMF L and F from an EBMF solution and run CAVI from that starting point.
  Two experiments run: (1) β-only with EL fixed → β non-zero at iter 1, 6/20 factors active,
  confirms β update is functional. (2) Full CAVI warm-start → β collapses to zero in 23 iters,
  L/F updates wash out EBMF structure. Root cause: `update_L_k()` A_surv dominated by A_gen.
  See DECISIONS.md 2026-04-29 warm-start entry.
  *Notes: `fit_modular.R` extended with `EL_init`/`EF_init` params. Driver: `run_ebmf_warmstart.R`.*

- [x] **Investigate and resolve β=0 collapse in LB model** *(Complete — 2026-04-29)*
  Instrumentation confirmed a ~5000× scale imbalance between survival and genomics precision
  contributions to the L update at iteration 1 (A_surv/A_gen ~ 0–2e-4). Three fixes were
  implemented and evaluated: (1) Gauss-Seidel update ordering (β before L in the inner loop);
  (2) β-only warm-up iterations with L held fixed; (3) rescaling survival and genomics
  precision contributions to comparable magnitude. On merged TCGA+CPTAC: 2/20 factors active,
  ELBO monotone. Training-side β=0 resolved. External C-index was mixed (1/5 cohorts improved),
  motivating the Cox-on-YF reformulation below.
  *Files: `code/fit_modular.R`, `code/update_L.R`*

- [x] **Cox-on-YF (YFB) reformulation** *(Complete — 2026-05-04, merged to `main`)*
  See completed section below.

- [x] **Add λ scaling parameter to balance genomics vs. survival objectives** `[Priority: High]` `[Effort: Medium]` *(Implemented and evaluated — fixed at λ=1.0)*
  λ is implemented as an exposed parameter in `update_L_k()`, `update_L_all()`, and
  `fit_supervised_mf_modular()` (default 1.0), and registered in `config/globals.yml`.
  A controlled sandbox (n=250, p=1000, K=5) tested λ∈{1, p/n=5, 2p/n=10}: hold-out C-index
  was flat at ≈0.805 across all conditions; β RMSE was *worse* at λ=p/n (+0.25) and λ=2p/n (+0.43).
  The dominant β scale error is L–β scale indeterminacy, not gradient imbalance. λ=1 retained.
  *Notes: To experiment, change `cavi.lambda` in `config/globals.yml`. See `DECISIONS.md` entry 2026-04-24 for full analysis. Sandbox: `results/benchmark_sim/archive/sandbox_lambda_test.R`.*

---

## 🌍 Validation & Generalization

- [x] **Audit external-cohort use and quantify donor dependence in S-12.** The
  [external-cohort audit](docs/findings/2026-11-06-external-cohort-uses.md)
  records which choices used external outcomes and compares the donor and
  record bootstrap intervals. All five single-modality external series
  contributed to earlier development decisions.

- [x] **Cross-cohort validation: train on TCGA-only or CPTAC-only, evaluate on 5 external cohorts** `[Priority: High]` `[Effort: Medium]` *(Complete — see `results/benchmark_sim/outputs/real_data/`)*
  Merge CPTAC and TCGA_PAAD (batch-corrected) as a training set and hold out Dijk,
  Moffitt_GEO_array, PACA_AU_array, PACA_AU_seq, and Puleo_array as independent test cohorts.
  This tests generalisation of learned gene expression programs across platforms (RNA-seq,
  microarray) and patient populations. More training data than the current 80/20
  within-cohort split. Requires R4 (inter-dataset normalisation) as a prerequisite.
  *Notes: `code/train_test_split.R` and `code/predict.R` are already in place for the projection step. Batch correction (ComBat or similar) not yet implemented — add to R4. See `results/legacy/modular_sim_factor/PDAC/` for current within-cohort results.*

- [x] **Inter-dataset normalisation before cohort merging** `[Priority: High]` `[Effort: Medium]` *(Complete — v2 preprocessing, 2026-04-29)*
  Before merging cohorts (required for R3), apply quantile normalisation or z-score
  standardisation across datasets beyond the current per-cohort column-centring. Addresses
  platform-specific mean/variance shifts between cohorts and between RNA-seq and microarray. Essential
  for any analysis that combines data across assay types.
  *Notes: Implemented as `preprocess_merged_cohorts()` in `code/preprocess_desurv.R`. Pipeline: intersect raw gene universes → log₂(x+1) [RNA-seq only] → `preprocessCore::normalize.quantiles()` across all merged samples → top-2000 by merged-matrix variance → per-subject rank transform. Gated by `preprocessing_version = "v2"` in `run_real_data_benchmark()`. See DECISIONS.md 2026-04-29 entry.*

---

## 📐 Model Selection

- [ ] **What causes the K_init=11/13 external-C dip?** `[Priority: Medium]` `[Effort: Medium]`
  Raised and only partly answered 2026-09-04 (`run_k_init_multistart_dip_check.R`, DECISIONS.md
  2026-09-04 addendum): a stated, falsifiable prediction that 15-restart best-ELBO multistart would
  remove the dip (treating it as a single-init CAVI local-optimum artifact, the documented failure
  mode elsewhere in this project) was WRONG — the SVD init already has the best ELBO of all 15
  restarts at every K in {10,...,15}, so multistart reproduces the dip exactly. The dip is real and
  reproducible, not a fixable initialization artifact, but why K_init=11 and K_init=13 specifically
  land on a 3-survival-active-factor solution with much worse external validity (while every other
  K_init in 7..20 does not) is still unexplained. Natural next steps, not yet tried:
  deflation-init (`code/deflation_init.R`) at K=11/13, or warm-starting from the converged K=7
  solution's factors plus 4-6 fresh ones.

- [x] **Sensitivity analysis for the ARD feature-retention thresholds** *(Complete, 2026-09-04, `results/benchmark_sim/run_threshold_sensitivity.R`, DECISIONS.md 2026-09-04)*. Re-classified the 19 cached K_init sweep fits over a `beta_thresh` x `pve_thresh` grid (no re-fitting). **Result: the current defaults sit in the middle of a wide, flat plateau.** `K_survival_active=2` at K_init=7 is unchanged across `beta_thresh` 1e-4 to 0.01 (100x span) and every `pve_thresh` tested; only the extremes move it (no threshold -> 4; the stale 0.05 default -> 0, at every K_init 2-20). The K_init=11/13 dips are NOT threshold-boundary sensitivity -- `K_survival_active` stays flat at 2 around both dips under every threshold in the stable range; the dip is fully explained by the CAVI-convergence finding in the same DECISIONS.md entry's Stage 6. `rel_thresh`'s ratio-to-max at K_init=7 is 0.285, confirming numerically (not just qualitatively) that `rel_thresh=0.65` must not be applied to this fit. Raw vs. variance-standardized `|beta_k|` ranking agrees exactly for the two survival-active factors -- the fixed cutoff is defensible in practice here. Literature grounding for a principled (non-reverse-engineered) threshold value is still open -- not addressed by this sensitivity check.
- [ ] **Literature grounding for the ARD feature-retention thresholds** `[Priority: Low]` `[Effort: Low-Medium]`
  `config/globals.yml`'s `k_selection$pve_threshold` (0.01, 1% PVE) and `k_selection$beta_threshold`
  (0.001) are **not** derived from a citable source — `beta_threshold` was reverse-engineered from
  this model's own observed `|β̂|` scale under YFB, not a principled cutoff from the
  sparse-Bayesian-factor / ARD literature; `pve_threshold` is an uncited round-number heuristic. The
  empirical sensitivity question (how much does K_eff move if these shift, and is the fixed cutoff
  fair across factors of different projection-score variance) is answered directly in DECISIONS.md
  2026-09-04 / `run_threshold_sensitivity.R` — both are stable in the range that matters for this
  fit. What remains here is purely a literature search for whether a principled (non-reverse-engineered)
  threshold exists in comparable sparse factor models, for the manuscript's methods section.

- [ ] **Fully Bayesian K selection: a prior on K itself, instead of a post-hoc ELBO/BIC/log-likelihood/C-index consensus** `[Priority: Low-Medium]` `[Effort: Medium-High]`
  Raised 2026-08-27 (Andrew), alongside the threshold item above. The current two-stage procedure
  (Stage 1: pick `K_init` by comparing four *separately computed* criteria across independent
  fits; Stage 2: ARD-prune within one fit) is not itself a Bayesian model-selection procedure — `K`
  is chosen externally, not integrated over. Worth a literature look at approaches that place an
  explicit prior on the number of active factors (e.g. Indian Buffet Process / other nonparametric
  Bayesian factor-count priors, or a spike-slab-on-K formulation) as an alternative to the current
  consensus-of-criteria approach — potentially resolving the ELBO/BIC-vs-external-C disagreement
  seen in the K_init sweep by folding K selection into the same variational objective rather than
  comparing across separately-fit models. No implementation started; scoping/literature review
  only at this point.

- [x] **Implement and evaluate joint K/α Bayesian optimization.** See `docs/plans/2026-07-12-joint-k-alpha-bayesopt-plan.md` and the dated results.

- [x] **K_eff 2→4 root-caused and resolved (not a `beta_threshold` calibration issue)** *(Complete — 2026-07-12)*
  D4's K_eff rose from 2 to 4 after the initial Phase 1 merge, alongside an apparent external
  C-index gain (0.636→0.642). Root cause, confirmed directly (not `beta_threshold` miscalibration
  as first suspected): an implementation detail in Phase 1a's objective normalization
  (`boost_beta=TRUE`) boosted β's own EBNM precision by a factor of p in *both* models, even
  though β's coordinate update has no genomics term competing with it in its own formula in
  either model — the genomics/survival imbalance Phase 1a targets does not structurally exist
  for β at all, so this boost corrected no real imbalance; it only reduced EBNM shrinkage,
  inflating K_eff without reflecting genuine new survival signal. Fix: `boost_beta` now defaults
  to `FALSE` in both `fit_supervised_mf_modular()` and `fit_cox_on_yf()`. Confirmed on real
  data: with `boost_beta=FALSE`, D4's β values are essentially identical to the pre-Phase-1
  baseline (+0.0115/−0.0404 vs. previously +0.011/−0.041) and K_eff is back to 2. The honest
  post-Phase-1 external C-index is **0.627** (down slightly from 0.636, attributable entirely to
  Phase 1c's preprocessing fix, not 1a) — see `DECISIONS.md` 2026-07-12 for the full comparison
  table and `CLAUDE.md` "Current model status" for the corrected headline numbers.

- [x] **Re-evaluate K=7's parsimony now that the objective/preprocessing fixes are settled** *(Complete — 2026-07-12)*
  Fresh `select_K_cv()` run (YFB, D4 preprocessing, K grid 2:10, no floor imposed a priori) under
  the corrected code (`boost_beta=FALSE`, fixed preprocessing): **K=7 is genuine, not an
  artifact.** A real, non-noise jump exists between K=6 (mean C=0.593) and K=7 (0.633) — larger
  than any fold's SE (~0.03) — with K=8 the actual peak (0.651) and K=7 the 1-SE-simplest choice
  tied with it. K=2 through K=6 are all meaningfully worse, not just noisier. Kept K=7. The
  K=7-vs-DeSurv's-k=3 gap is attributable to two confirmed methodology differences (DeSurv jointly
  tunes k/α/λ via Bayesian optimization with a fixed elastic-net penalty; we tune only K via CV
  with α fixed and no penalty at all) rather than evidence that the datasets themselves demand
  more latent structure — a fair comparison needs a matched-protocol re-run (Phase 2/6), not a
  different K-CV on our side. K_eff=2 (survival-active factors) already tracks DeSurv's own ~1
  reasonably well; the parsimony story that holds up is about *effective*, not total, factors.
  Full table and reasoning: `DECISIONS.md` 2026-07-12.
  *Files: `results/benchmark_sim/run_merged_kcv.R` (existing infra), a focused ad-hoc re-run for
  the D4 (YFB DeSurv-aligned) config specifically.*

- [x] **K selection via cross-validated C-index** *(Complete — Phase 4, 2026-05-06)*
  `select_K_cv()` implemented in `code/select_K.R` with 1-SE rule; accepts `model="LB"` or
  `model="YFB"`. Five-fold CV over K∈{2,…,10,15,20} on TCGA_PAAD (n=144):
  - LB normal prior: flat plateau (range=0.032 < per-K SE), K=3 selected (1-SE).
  - LB point_normal: K=8 selected (spike-small-n artefact; C=0.5 at K≤3). Practical default: K=5.
  - YFB point_normal: K=2 (β→0 collapse in all folds, C=0.5 everywhere).
  - YFB normal: K=5 selected (1-SE; C=0.56–0.61 across all K) after sign fix (2026-05-20).
  - YFB point_normal: C=0.5 for all K (β→0 collapse in folds; open item).
  193/193 tests passing (KCV-T15 added for YFB sign fix verification).
  *Files: `code/select_K.R`, `tests/test_select_K_cv.R`, `results/benchmark_sim/run_K_cv.R`.
  Results: `results/benchmark_sim/outputs/K_cv/`. Report: `docs/findings/2026-05-06-ssbmf-summary-report.pdf`.*

- [x] **YFB sign correction in K-CV** *(Complete — 2026-05-20)*
  `sign_correction=FALSE` parameter added to `fit_cox_on_yf()`; passed in YFB branch of
  `select_K_cv()`. CV folds deliver raw SVD-oriented EBeta; concordance evaluated via
  `I(-pred$risk_scores)`. After fix: normal prior yields C=0.56–0.61, K=5 selected (1-SE).
  *Files: `code/fit_cox_on_yf.R`, `code/select_K.R`, `tests/test_select_K_cv.R` (KCV-T15).
  Results: `results/benchmark_sim/outputs/K_cv/K_cv_table_YFB_normal.csv`.*

- [ ] **YFB point_normal K-CV collapse** `[Priority: Medium]` `[Effort: Medium]`
  Under the spike-and-slab (point_normal) prior, YFB β→0 in all CV folds regardless of K
  (C=0.5 for all K ∈ {2,…,20}). The reduced training fold size (~115 subjects) is insufficient
  to escape the spike component. This is a separate issue from the sign fix. Possible
  approaches: β-only warm-up iterations before the spike prior activates; adaptive spike
  weight schedule; or accepting that point_normal is not viable for YFB K-CV on small-n data.
  *Files: `code/fit_cox_on_yf.R`, `code/select_K.R`*

- [ ] **YFB preprocessing alignment** `[Priority: Medium]` `[Effort: Medium]`
  Single-cohort and merged YFB training use different preprocessing contracts:
  single-cohort uses the per-cohort DeSurv pipeline (`preprocess_desurv_cohort()`);
  merged uses per-platform z-standardization (`per_platform_standardize=TRUE`,
  `rank_transform=FALSE`). These are not interchangeable — a model trained in single-cohort
  mode cannot be applied with merged-mode preprocessing at prediction time. A unified
  preprocessing API that makes the contract explicit and enforces train/test consistency
  would reduce downstream errors.
  *Files: `code/preprocess_desurv.R`, `results/benchmark_sim/run_YFB_benchmark.R`*

- [ ] **Per-platform noise variance (τ) investigation** `[Priority: Low]` `[Effort: Medium]`
  The current model uses a single shared noise precision τ (estimated per gene, shared across
  subjects and cohorts). In merged multi-platform training (TCGA + CPTAC, both RNA-seq but processed separately),
  the noise variance may differ between cohorts. A per-platform τ would
  better reflect the generative structure and may reduce the genomics-term scale imbalance
  that drives β→0 in the L update. Requires a new q(τ) derivation for the grouped case.
  *Files: `code/update_tau.R`, `code/fit_modular.R`, `code/fit_cox_on_yf.R`*

- [ ] **Move `load_pdac_raw` and `plot_cohort_loading_heatmap` to `code/`** `[Priority: Low]` `[Effort: Small]`
  Both functions currently live in `results/benchmark_sim/archive/run_ssbmf_benchmark.R` (the data-loading
  hub). They are general enough to belong in `code/` for reuse across runner scripts without
  sourcing the full hub. Requires updating all `source()` calls in runner scripts.
  *Notes: Do in a dedicated commit; coordinate with any active Longleaf paths.*

---

## ⚙️ Infrastructure

- [ ] **Code folder organization pass** `[Priority: Medium]` `[Effort: Medium]`
  Flagged 2026-09-03 (Andrew), during 9/4 meeting prep. R code is currently spread across
  `code/`, `demos/`, `results/`, and `tests/`, and `code/` itself is getting expansive. The
  DeSurv paper repo (github.com/rashidlab/DeSurv-paper) splits into an `R/` folder and a
  `code/` folder, with `code/` scripts numbered sequentially in execution order — a useful
  reference point, not a template to copy blindly. Overlaps with the deferred "Repository
  reorganisation" item below (code/derivations portions of that item were never done); revisit
  both together rather than as separate passes.
  *Notes: Do not start until current meeting-prep work is committed and stable. Coordinate with
  the repository reorganisation item below.*

- [x] **Refresh `PROJECT_STATUS.qmd`.** The current-priorities section was reconciled in November 2026.

- [ ] **Decide the fate of the `demos/` folder** `[Priority: Low]` `[Effort: Small]`
  Flagged 2026-09-03 (Andrew). `demos/` has been untouched for ~6 months; unclear it still earns
  its keep as a standalone top-level folder. Options: fold its content into `results/`
  (simulations), archive it, or leave it as-is until the method is finalized and new demos are
  built deliberately. No decision made yet.

- [ ] **Consider vendoring analysis datasets into the repo** `[Priority: Low]` `[Effort: Medium]`
  Flagged 2026-09-03 (Andrew). The DeSurv paper repo includes its analysis datasets directly
  in-repo (github.com/rashidlab/DeSurv-paper/tree/public/data). This repo currently always
  references real PDAC data from the OneDrive folder (not in git — see `CLAUDE.md`). Open
  question: should some/all datasets be vendored into `multiomicsGEP` instead of always pointing
  to OneDrive? Weigh data size, licensing/PHI concerns (this is patient data), and reproducibility
  before deciding — do not commit patient-level data without confirming it's permitted.

- [ ] **Implement a local-first, versioned results workflow after design approval.**
  The [November 11 design](docs/plans/2026-11-11-results-rebuild-design.md) and
  [204-script disposition proposal](docs/plans/2026-11-11-results-rebuild-script-dispositions.csv)
  complete week-plan G as a design deliverable. The
  [small local software pilot](results/pilot/README.md) is implemented in
  `cc11b34`, with [14 workflow checks, 801 tests and clean-checkout verification](docs/findings/2026-11-11-local-results-pilot-findings.md).
  The full scientific workflow remains open. Provide a catalog for choosing current figures/tables and allow
  new LB/YFB, methylation and multimodal families to be registered independently.
  Model changes flag affected outputs as stale. Only an explicit rebuild launches
  fits. Measure time and peak resident memory before increasing local concurrency.
  Longleaf is optional and needs Andrew's approval and setup guidance.
  Pilot implementation, core release scope, physical migration and private archive
  storage remain separate decisions. Only the synthetic software pilot was built.
  Historical results remain in place and were not rerun.
  [Results navigation](results/README.md) and the [history index](results/history/README.md)
  now organize existing paths. The [267-file first migration proposal](docs/findings/2026-11-11-results-navigation-findings.md)
  was subsequently approved; the [migration record](docs/findings/2026-11-11-early-benchmark-migration-findings.md)
  documents its 267 preserved artifacts. Broader migration remains open.

- [x] **`results/` directory cleanup** `[Priority: High]` `[Effort: Small]` *(complete 2026-05-05)*
  The `results/` directory now mixes code scripts, CSV tables, PNG/PDF figures, and
  QMD/PDF/HTML reports within the same subdirectories, making it hard to navigate and
  prone to path errors. Proposed split (within `results/benchmark_sim/`):
  ```
  results/benchmark_sim/
    scripts/        ← MOVE run_ssbmf_benchmark.R, compute_ph_diagnostics.R
    reports/        ← MOVE ssbmf_summary_report.qmd/.pdf/.html
    outputs/        ← benchmark CSVs + figures (already structured by mode/prior)
  results/legacy/modular_sim_factor/
    scripts/        ← MOVE run_factor_modular_simulation.R, run_prior_k_comparison.R
    reports/        ← MOVE .qmd/.pdf/.html out of PDAC/ and synthetic/ subdirs
  ```
  Update all `source()` calls, `quarto render` paths, and README references when moving.
  *Notes: Dedicate a single refactor commit. Don't split across sessions. Update CLAUDE.md
  quick-reference table after moving. Coordinate with any active Longleaf HPC paths.*

- [x] **Repository reorganisation** `[Priority: Low]` `[Effort: Small]` *(results/ portion complete 2026-05-05; code/ and derivations/ portions deferred — low priority)*
  The current directory layout has accumulated structural debt across three simulation generations. 
  Need to clean up the results/ directory as multiple stages of tables/figures/reports are floating 
  around without clear structure Proposed clean structure (no file deletion — move and rename only):

  ```
  code/                     ← algorithm only (update_*.R, fit_modular.R, etc.)
    legacy/                 ← V1, V2 monolithic (already there); ADD Supervised_Bayesian_MF_V2.R
    demos/                  ← MOVE top-level demos/ here (executable examples per module)
  docs/                     ← companion .qmd/.pdf/.html (already clean)
    context/                ← MOVE code/SupervisedMF_Context.md, docs/findings/2026-03-31-pdac-data-audit/PDAC_data_audit.qmd here
  derivations/              ← mathematical derivations (already clean per-update)
    archive/                ← MOVE derivations/early-work/EBMF/, derivations/early-work/initial-SSBMF/ early sketches
                               MOVE dated .tex drafts from SSBMF-LB-model-derivations/ (keep only REVISED + Companion)
  results/
    reports/                ← MOVE .qmd/.pdf/.html report files out of modular_sim_factor/
    figures/                ← figures by cohort (already structured)
    tables/                 ← tables by cohort (already structured)
    legacy/                 ← MOVE results/full_sim/, results/modular_sim_block/ here
  tests/                    ← test suite (already clean)
  presentation/             ← slide decks (already clean)
  longleaf_setup/           ← HPC scripts (already clean)
  paper/                    ← manuscript (already clean)
  config/                   ← globals.yml (added in Session 15)
  ```

  Additional housekeeping: add `.obsidian/`, `.claire/`, `.claude/worktrees/` to `.gitignore`
  (IDE/tool artifacts should not be tracked). Remove `.Rhistory` files scattered in subdirectories.
  *Notes: Propose only — do not move files until a dedicated refactor commit. Flag as pending in `DECISIONS.md`. Coordinate with any active branches before moving paths that appear in runner scripts or `.qmd` files.*

---

## ✅ Completed

- [x] **Mathematical proposal for multimodal YFB** — Shared subject scores,
  modality-specific empirical-Bayes loading priors, feature-wise precision updates,
  Cox survival updates, prior-hyperparameter derivations, prediction rules, and
  explicit weighting/normalization comparisons are documented in
  `derivations/SSBMF-YFB-multimodal-model-derivations/multimodal_YFB_derivation.{qmd,pdf}`.
  Base-R numerical checks accompany the derivation. This completes document
  preparation, not advisor approval or model implementation. *(2026-09-10)*

- [x] **Multi-cohort simulation study: shared vs. study-specific factor recovery** *(Complete — 2026-06-14)*
  Validated that YFB natively recovers the shared/study-specific distinction across 3 scenarios
  (all-shared, hybrid, nothing-shared), 5 arms (YFB/LB ± cohort indicator + unsupervised EBMF→Cox),
  and 5 seeds. Key findings: specificity-classification accuracy 0.97–1.00 (hybrid, YFB); held-out
  C-index 0.81 vs EBMF→Cox 0.72 in the hybrid regime; β false-positive rate 0.03–0.07 in the
  null scenario. Signal-ratio sweep (1×–16× specific-to-shared variance) shows FP rate is bounded
  and does not grow monotonically. Recommendation from simulation: include cohort indicator as
  default and use |β̂| magnitude thresholding rather than binary nonzero classification.
  *Files: `results/multi_cohort_sim/`, `config/globals.yml` (`synthetic_multicohort` block),
  `docs/plans/2026-06-14-multicohort-sim-proposal.{qmd,pdf}`. Branch: `multi-cohort-sim`.*

- [x] **YFB K-CV sign fix (2026-05-20)** — `sign_correction=FALSE` parameter added to
  `fit_cox_on_yf()` and passed in `select_K_cv(model="YFB")`. Before fix: C<0.5 for all K
  (Phase C oriented EBeta, then `I(-.)` re-flipped, producing anti-concordant predictions).
  After fix: YFB normal prior yields C=0.56–0.61 across K ∈ {2,…,20}; K=5 selected by 1-SE
  rule on TCGA_PAAD. YFB point_normal remains C=0.5 (spike-small-n collapse; separate open
  item). 193/193 tests passing.
  *Files: `code/fit_cox_on_yf.R`, `code/select_K.R`, `tests/test_select_K_cv.R`.*

- [x] **Training concordance sign correction + alpha CV fix (2026-05-05)** — Both LB and YFB
  were producing anti-concordant predictions (C < 0.5) due to sign ambiguity in SVD initialization:
  the positive-part truncation of the SVD can produce factor loadings whose inner product with β
  is inversely related to survival risk. Fix: after CAVI convergence, compute training concordance;
  if C_train < 0.5, negate β globally. Implemented as `sign_correction=TRUE` parameter in both
  `fit_supervised_mf_modular()` (LB) and `fit_cox_on_yf()` (YFB).
  A related bug in the alpha CV routine was fixed in the same pass: applying the sign correction
  inside CV folds caused fold-to-fold inconsistency, making the 1-SE rule select α=1.0 (pure-
  survival, degenerate). Fix: `sign_correction=FALSE` in fold fits.
  YFB synthetic result: C-index 0.12 → 0.91 (K_eff=4). LB external results (all modes, α=0.50):
  TCGA-only K_eff=2, C=0.55–0.66; CPTAC-only K_eff=3, C=0.55–0.67; merged K_eff=3, C=0.51–0.67.
  *Files: `code/fit_modular.R`, `code/select_alpha_cv.R`, `code/fit_cox_on_yf.R`,
  `code/predict_cox_on_yf.R`. Report: `docs/findings/2026-05-05-ssbmf-summary-report.pdf`.*

- [x] **Benchmark pipeline consolidation (2026-05-04)** — Replaced scattered diagnostic scripts
  with two canonical benchmark runners: `run_LB_benchmark.R` (LB model, η = Lβ) and
  `run_YFB_benchmark.R` (YFB model, η = (YF)β). Both follow a 4-section structure (synthetic
  validation + PDAC training + external validation + CSV output) and test point_normal vs normal
  prior side-by-side. Archived 7 retired scripts to `results/benchmark_sim/archive/`. Updated
  `config/globals.yml` with benchmark defaults (K=10, α=0.5, λ=1.0, beta_threshold=0.001).

- [x] **Cox-on-YF (YFB) model implementation (2026-05-04)** — Reformulated linear predictor to
  η = (Y·F)·β, replacing η = L·β. Training and prediction both use the observed expression matrix
  projected onto the factor space, eliminating the train/test mismatch where training used
  EBNM-shrunk loadings but prediction used OLS-projected loadings. Implementation: `code/fit_cox_on_yf.R`,
  `code/predict_cox_on_yf.R`, `code/update_L_surv_YFB.R`, `code/update_F_surv_YFB.R`,
  derivations in `derivations/SSBMF-YFB-model-derivations/`. Synthetic: C-index 0.605 vs PCA 0.471 (3 active factors).
  Full PDAC benchmark comparison in `docs/findings/2026-05-05-ssbmf-summary-report.pdf`.
- [x] **Core modular CAVI implementation** — `code/fit_modular.R` with four independently-tested update modules. 171/171 tests passing. *(Completed March 2026)*
- [x] **Hold-out prediction pipeline** — `code/predict.R` (`predict_supervised_mf()`), `code/train_test_split.R` (`stratified_split()`). 80/20 stratified hold-out. *(Completed March 2026)*
- [x] **Prior family comparison (PN vs PL × K=5 vs K_eff)** — Four-condition benchmark across 7 PDAC cohorts. Point-laplace preferred at fixed K; K selection dominates prior choice. *(Completed April 2026)*
- [x] **Full ELBO tracking** — Both proxy and full ELBO (genomics + survival + KL) tracked per iteration. `code/compute_elbo.R`. *(Completed April 2026)*
- [x] **DeSurv benchmark — synthetic + PDAC cross-cohort** — DeSurv-aligned preprocessing, alpha CV (1-SE rule), SVD pseudoinverse fix, prior sensitivity (point_normal vs point_laplace). Synthetic: supervised 0.79 > PCA 0.76. PDAC external median C-index 0.60 across 5 cohorts. *(Completed April 2026)*
- [x] **Prior sensitivity report** — point_normal vs point_laplace compared on synthetic and all PDAC training modes. point_normal recommended as default. *(Completed April 2026)*
- [x] **24-page DeSurv benchmark report** — `docs/findings/2026-04-29-ssbmf-summary-report.pdf`. Includes ARD justification over ELBO K-grid-search, alpha gradient notation, per-figure takeaways, side-by-side prior comparison (Fig 19), multi-modal failure documented. *(Completed April 2026)*
- [x] **C-index honest reporting fix** — `get_cindex_comparison()` uses model's own `EL %*% EBeta`; corrected `concordance()` direction convention. *(Completed April 2026)*

## Chapter 4 narrative revision — 2026-10-02

- Removed the fixed-date chapter timeline at the author's request; original
  source retained in `paper/prelim/notes/removed-timeline-2026-10-02.md`.
- Reframed continuing work around additional methodology and expected
  evidence, retaining current limitations and making no new result claims.
- Advisor-meeting follow-up remains the authority for the later substantive
  revision. No analytical code, model defaults or results changed.

## 2026-10-25 — docs folder reorganized by type

- Documents now sit in type folders under `docs/`: `plans/`, `findings/`,
  `reviews/`, `prompts/`, `meetings/` and `notes/`, named
  `YYYY-MM-DD-topic-type`. `docs/plans/archive/` and `docs/reports/` are gone;
  superseded documents keep their type folder and are marked superseded. Each
  folder's README lists date, document, purpose and status, and
  `docs/README.md` holds the old → new rename table.
- `progress_book/`, `progress_report/` (now with date-first names) and
  `lb_walkthroughs/` keep their folders; the PDAC data audit moved to
  `docs/findings/2026-03-31-pdac-data-audit/`.
- References were updated everywhere except `paper/prelim/project3-ssbmf.qmd`
  (to avoid firing the Chapter 4 sync to bios-dissertation),
  `paper/writeup/2026-10-16-writeup/_process/` records, generated HTML and the bios-dissertation
  repository; `docs/README.md` lists them. Relative links and `docs/...` paths
  resolve, and the test suite passes.
- This was done on `main` only. `round2/supervised` was not merged, following
  the 2026-10-16 close-out plan; its documents are reorganized when that plan
  brings its findings to `main`.

## October 15–16 diagnostic work (merged into main 2026-10-26)

- Planted comparator run (2026-10-15): noise-0.25 comparison complete; noise-1 comparison
  blocked for ten datasets by zero/one-factor EBMF outputs. Decide how those methods should
  be defined in that case before any rerun; no padding or tuning was applied.

- Constant multimodal two-step C investigated (2026-10-15): ceilings 6/7/8 retain the same
  six factors and identical risks. Reporting now shows the retained rank. No stage-1
  rank-forcing change is needed.

- Multimodal real-data method issue (2026-10-15): selected shared-prior configuration
  gives constant risks and hits the iteration cap. The 10/1 reference also does not
  converge. Resolve on training diagnostics before claiming a validated multimodal
  prognostic method; no alternative was chosen from ICGC performance.

## Supervised robustness and comparator follow-up (2026-10-15)

- [x] Evaluate fixed jittered starts, Normal loading priors, refreshed training CV
  and training-only feature-count sensitivity on `m6/robustness` (550 passing tests;
  all tables verified, but trailing process exit 1 recorded in the report).
- [x] Audit identical multimodal two-step concordance and run the four-arm comparison;
  report constant selected-model risks, caps and EBMF warning without tuning.
- [ ] Resolve the unavailable multimodal ELBO convergence assessment before any
  protected-pruning adoption or conditional 1-SE analysis.
- [ ] Obtain a usable DeSurv fitter and documented training-only selection procedure.
- [ ] Decide how to handle EBMF zero/one-factor lasso failures before a complete
  high-noise comparator study; the current conditional subset is insufficient.
- [ ] Review the real-data multimodal coefficient collapse and convergence caps
  before extending validation. Do not choose fixes against ICGC outcomes.

Evidence and independent branch commits:
`docs/findings/2026-10-15-m6-m7-summary.md`. No configuration change was adopted.

- DeSurv head-to-head prerequisite (2026-10-15): obtain a usable version of the authors'
  companion package and its tuning/prediction procedure; confirm input-scale compatibility.
  Audit: `results/benchmark_sim/outputs/desurv_h2h/BLOCKED.md`. No benchmark has been run.

## Round2 pruning and collapse follow-up

- [x] Correct the positive-SD protection boundary and verify unchanged default fits.
- [x] Locate a supervised single-program loss during a refit after deletion of
  another program, using a pre-registered unchanged-model trace.
- [x] Evaluate Andrew's approved full-posterior single refits on the unchanged
  160-cell protected panel; retain the recovery, false-positive, convergence
  and true-rank requirements at every starting K/noise group.
- [ ] Diagnose the multimodal shared-prior collapse on unchanged TCGA inputs;
  continue the handoff's remedy ladder using simulation and training CV only.

The approved interim write-up remains the benchmark. A new configuration is a
proposal only after all criteria pass and still needs Claude review and Andrew
approval. Attempt designs and outcomes: `docs/plans/2026-10-16-round2-attempts-log.md`.

- [x] Complete the 800-cell protected-pruning panel using model-specific
  convergence (zero execution errors/warnings); neither model meets the full
  adoption rule. Single fails recovery/rank. MM fails median rank at K = 5, noise = 1
  and final convergence at K = 15, noise = 1; intermediate caps remain visible.

The full-state experiment improved recovery but failed the fixed rule; Single
K selection remains unresolved and needs review before another remedy.

TCGA collapse diagnosis is complete (Round2): exact shared-prior absorption is
observed, and all multimodal diagnostic arms cap with molecular predictions
still changing. The remedy ladder remains open. Andrew deferred the separate
DeSurv real-data head-to-head for review; the five-comparator simulation panel
will omit DeSurv as approved. See the Round2 handoff for benchmark-linked tables.

The bounded five-comparator rerun is complete:40 datasets/200 method rows,
zero errors, full20-seed denominators and explicit EBMF rank0/rank1 handling.
Supervised recovery17/20 and19/20 exceeds these comparators, but two caps
prevent a universal-convergence claim. The Round2 handoff holds all tables.

### Training-fold collapse and prior consistency (2026-10-15)

- [x] Complete the unchanged-framework fold1 trace: all13 saved-fit identity checks
  pass; preserve C=NA and continue Task2's training-only diagnosis and remedy ladder.
- [ ] Review the common beta prior under factor-specific canonicalization before
  describing any shared-prior candidate as a principled replacement. The Round2
  handoff distinguishes this mathematical question from per-factor CV collapse.

- [x] Complete the fixed-prior100-fit evaluation; reject adoption for the failed
  Single convergence/CV and multimodal credible-program/convergence requirements.
- [x] Implement and evaluate the profiled Cox curvature. The 102-record panel is complete and convergence remains unresolved.

### Pause after the profiled-curvature panel (2026-10-15)

- [x] Complete the approved102-record training/simulation evaluation with all
  failures, original undefined reference scores and benchmark rows retained.
- [ ] Resolve convergence and credible-program retention before proposing any
  supervised replacement. The current option is not adopted.
- [ ] Review molecular prior/posterior KL consistency and common beta-prior
  canonicalization; a prepared observational rerun is not yet executed.
- [ ] Resume only when Andrew requests it. Continue Task2's applicable ladder;
  Task5 waits on Task1/2 stopping decisions, Task3 remains explicitly deferred.

Full suite631/631. The approved write-up and frozen benchmark remain unchanged.


### Advisor-requested priorities after resumption (2026-10-15)

The reviewed evidence and proposed order are in
`docs/plans/2026-10-15-advisor-priorities-and-execution-plan.md`.
Prioritize the advisor progress report, full-CpG mean/SD histogram and a nested
feature-count curve at fixed K7 through the available universe. Start with
one modality, then vary expression/CpGs separately in matched joint fits.
Confirm use of the benchmark/fallback for this sensitivity study before
implementation; the supervised replacement and real-data pruning remain
unresolved. Do not interpret the existing limited gene-count or skewness
analyses as completion of these advisor requests.


- [x] Produce the advisor progress PDF from saved evidence and include the
  benchmark seven-program role table, distinguishing classified Single
  retention from deletion/refitting. Andrew approved the revised sequence.
- [x] Produce the full-CpG mean/SD inventory and variability histograms:305492 probes,144 training patients; no filter adopted.
- [x] Produce fixed-K7 expression curves through17,900 shared genes:24/24 converged, conditional CV .608/.577/.609/.607, material program/risk changes; no new default. CpG/joint curves remain open.

- [x] Reconstruct the original305352-CpG eligible training universe and verify
  exact frozen10k values/ranking (Task5-P1); supplied mean/proportion masks
  retain182934/221142 probes. No filter/default adopted.
- [ ] Complete methylation-only10k/25k/50k/100k/all count sensitivity, then
  separate filter and joint comparisons. The30-cell design is registered;
  first10k full fit capped with zero credible coefficients; larger-count
  performance unverified. Saved joint-program roles show expression/methylation
  structure and one credible program in both benchmark and profiled fits,
  but both fits remain unconverged; no optimal-rank claim.
- [x] Diagnose the25k methylation-only F-update moment-validity failure before
  further count fits; preserve its undefined score and the10k cap/zero-credible
  result. No numerical remedy or altered scientific settings are approved.

- [x] Incorporate verified expression sensitivity and partial CpG results into
  the progress report and larger write-up at Andrew's request, preserving
  benchmark comparisons and the approved interim tag. CpG loading agreement
  across counts remains unavailable because25k failed before a saved fit.
- [x] Repair and verify Cox risk-set arithmetic at the captured25k failure
  point, with original default/base-fit identity preserved.
- [x] Replay the 25k full fit with stable arithmetic.
- [ ] Resolve remaining predictor drift and convergence before interpreting the large-CpG curve.


### 2026-10-15: regrouping checkpoint

- Completed the same25k CpG arithmetic test: original numeric failure removed;
  unchanged500 cap still reached, with extreme risk scores. Not adopted.
- Recorded provisional10k/25k loading agreement; four strong and three weak
  matches, with both fits unconverged. Updated meeting report and manuscript.
- Pause further fitting for Andrew's requested review. Next scientific decision
  concerns working-step stability and prior/objective consistency before more
  large-CpG panels; supervised replacement, rank and multimodal value stay open.


### 2026-10-15: consolidated restart documents and bounded goals

Start with `docs/plans/2026-10-15-advisor-priorities-and-execution-plan.md` and the
concise `2026-10-16-round2-return-note.md` in that folder. The former long handoff
is preserved verbatim as `2026-10-15-round2-history-note.md`.
Original meeting notes/experiment specifications remain historical sources;
obsolete branch/prompt instructions do not override the active plan.

Keep the north star as the project objective. The next recommended execution
goal is a bounded evidence/equation review and one prospective experiment,
ending in regrouping before fitting. Subsequent remedy evaluation, remaining
feature curves, rank/multimodal value and final write-up are separate milestones.
Planning consolidation does not resume the paused scientific goal.


## 2026-10-16: prior-consistency prototype and clarified feature reporting

Fixed-q point-Laplace loading-prior maximization with atomic KL correction is
implemented opt-in, with12 focused checks and full suite706/0. Scientific
validation remains unrun; the existing extreme-tail moment approximation is
a recorded limitation. The exact next one-case proposal and stopping rule are
in docs/plans/2026-10-16-round2-fixed-q-loading-prior-proposal.md. No default/adoption,
new external score or benchmark change. Original simulation/CV/convergence
and final external criteria remain required.

The meeting chapter, advisor report and full write-up distinguish strong
5,001→10,000-gene agreement (loading r.960–.994; risk r.972) from weaker
agreement across the entire feature range. The completed curve concerns
Single benchmark training/CV; matched TCGA expression-only, CpG/filter/joint,
large-p noise, rank and final multimodal/biology work remain open. The long
October15 development log is retained in the book with an explicit methods-development label.


## Advisor overview and bounded mechanism check — 2026-10-16

The full write-up leads with a one-page structured overview; the2-page meeting
brief guides model, validation, biology and manuscript discussion. The size/
test audit finds the large branch diff dominated by saved CSV traces and
recommends lossless compression after reader checks, not indiscriminate
deletion. Task2-9 prepares one fixed-q comparison against saved cell021;
full suite710/0. Scientific result pending at registration.


Task2-9 terminal: one candidate reaches native ELBO stopping in10 iterations
versus reference300 cap, yet max relative output movement is.01915 versus
1e-4 and outputs_converged stays false. Local prior gains and four density
checks pass. Planted recovery/false-active count are unchanged; no gain or
configuration adopted. Stop before expansion and review stopping/objective
consistency; detailed result is in fixed_q_seed26/VALIDITY.md and the attempt log.

### Fixed S-11 comparator and program analyses

The [real-data comparators](docs/findings/2026-11-06-real-data-comparators-findings.md)
and [risk-group and program analyses](docs/findings/2026-11-06-desurv-style-analyses-findings.md)
were reviewed independently on 2026-11-06. Every committed aggregate was reproduced
by rerunning the runners. The review added donor-clustered intervals for pooled HRs and
corrected the TCGA margin field. The results are in the November 6 progress-book chapter,
prelim Chapter 4 and the 11/6 writeup. The supervised fit performs like DeSurv and
elastic-net Cox trained on the same patients, and the proposed classification rule names
programs 2 and 3 (simulation support incomplete). The registered recovery, false-activity and convergence criteria
still govern adoption of survival supervision.

- [x] Real-data comparators (GitHub issue #6 item 7). A clinical model was not
  possible under the registered rule.
- [x] Redraw the Chapter 4 Kaplan–Meier figures with the fixed training cutpoint
  instead of within-cohort tertiles. Done for the risk score
  (`paper/prelim/make_figure_fixed_cutpoint_km.R`, Figure `fig:km-risk`). The per-program
  curves in Appendix C still use within-series tertiles; a transferable risk scale is listed
  in Chapter 4 Future Work (2026-11-15).
- [ ] Check the fold-stability part of the program rule in simulation (needs
  fold-level program identities in the simulation checkpoints).
- [ ] Registered LB versus YFB comparison with fold-in prediction.
