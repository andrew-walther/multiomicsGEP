# Round 2 attempt history

Authority: `docs/plans/2026-10-16-round2-handoff-plan.md` and Andrew's request.
Log each attempt here and commit its design before running it. Append outcomes;
never remove or rewrite a failed attempt. Defaults, thresholds and test beds stay
fixed. Selection uses simulation and training data only. New real-data tables
must include the immutable benchmark snapshot rows.

## Benchmark and integration record

Before Round 2, all ten SHA256 entries passed in
`results/benchmark_snapshot_2026-10-14/`. The annotated benchmark tag resolves to
`a352f17ca9cff523caa80756aa2af085e62551e1`; neither tag nor snapshot was changed.
Created `round2/supervised` from clean `feature/supervised-F` at `2bebbd4`.
Task 0 integration completed in the required order with `--no-ff` merges,
preserving all entries and tests. Successive full-suite counts were 553, 554,
556, 559 and 559, all with zero failures. No scientific attempt has run yet.

## Task 1 attempt 1 — positive-SD protection and the prescribed rank panel

**Status before execution:** pre-registered; no panel fit has run. This design
and its implementation are committed before execution.

**Hypothesis:** excluding zero-variance β point masses from protection allows
dead programs to be removed while retaining credibly prognostic programs.
**Exact scientific change:** protection now requires |Eβ|≥1.96 SD(β) **and**
SD(β)>0 in both nullchecks. Protection remains opt-in. Default/off paths retain
bit-for-bit identity to `feature/supervised-F` in regression tests. The specified
convergence clarification is applied to assessment, not to fitting defaults.

**Arms and fixed data:** 800 cells, seeds 20261016:20261035, noise {.25,1},
K_init {5,7,10,15}, calibrated n_train400/n_validation120, p50 per modality,
β3=3.3. Single: selected model with protected pruning; α_F=0 reference with
signed point-Laplace L/F. Multimodal: selected model with/without protection,
and 10/1 framework reference. All other settings match the handoff.

**Pass/fail:** in every K/noise group, recovery≥16/20, mean false prognostic
programs≤that model's reference+.5, 20/20 converged, median retained K=3.
Single uses its ELBO flag; multimodal uses its output-change flag. Single's
last-iteration output criterion and intermediate pruning caps are also reported;
neither changes the adoption rule. The returned fit's convergence flag is the
criterion, with pre-pruning caps exposed separately. Errors/missing cells cannot
pass. No threshold, default, test bed or parameter tuning is permitted.

**Execution:** after this entry's commit, run
`Rscript results/benchmark_sim/run_k_selection_panel.R 6`. Each cell, including
errors/warnings, checkpoints independently to
`results/benchmark_sim/outputs/k_selection/round2/attempt1/cells/`; aggregates,
summary and adoption assessment are in that attempt folder. The existing Round 1
outputs are preserved. No real-data cohort is loaded. Conditional training-only
1-SE fitting is eligible only if single-modality simulation adoption passes.

**Verification before execution:** dead-boundary tests failed against old code,
then 23/23 protection tests and 2/2 panel tests passed. Full-suite result is
563 passed, 0 failed (fresh full suite before the pre-run commit). Results pending.

**Result, Task1-1:** execution failed before the grid or any fit was dispatched.
Exact error: `cannot change value of locked binding for 'grid'`, from `grid <<-`.
The function's superassignment searched into the graphics package rather than
creating a local grid. Zero scientific cells completed; no criterion was assessed.
Output: `outputs/k_selection/round2/attempt1/execution_status.md`.

## Task 1 attempt 2 — repair runner scope; unchanged scientific design

**Before execution:** pre-registered and committed before retrying.
**Hypothesis and exact change:** local configuration variables plus an explicit
`clusterExport(..., envir=environment())` prevent inherited locked bindings from
intercepting the entry point. Add an output-folder argument solely for isolated
entry tests/fresh attempts. No fitter, data, arm, metric or adoption rule changes.
**Arms and pass/fail:** exactly the 800 cells and every criterion of Task1-1.
A zero-worker entry-point test failed before the fix and now must reach worker
setup after writing the 800-row design. The previous failed launch is preserved.
**Execution after this entry's commit:** same command, fresh
`results/benchmark_sim/outputs/k_selection/round2/attempt2/`. No overwriting,
external cohorts or tuning. Scientific results pending.

Task1-2 verification before execution: entry tests 3/3; fresh full suite
**564 passed, 0 failed**. Execution waits until the added Task 7 housekeeping
finishes; no scientific cell has yet run in either attempt.

Task 7 housekeeping completed at this pre-run pause: fourteen process records
relocated, both renders successful with native Quarto, protected deliverables
unchanged, full suite 564/0. No scientific configuration or attempt design changed.
Task1-2 is still the next scientific execution.

**Result, Task1-2:** stopped the coordinator and six identified workers before
editing code (exit143). Saved 209 cell rows: 48 complete metric rows and 161
reporting errors, with zero malformed checkpoint files. The error was
`invalid argument type` from applying `!` to NULL when no pruning history exists.
It occurred after fitting; these are reporting errors, not established model
failures. Every raw checkpoint is retained; `results_partial.csv` and
`execution_status.md` in the attempt2 folder document the partial execution.
No adoption criterion is assessed from this incomplete/error-affected panel.

## Task 1 attempt 3 — repair absent-history reporting; unchanged science

**Before execution:** pre-registered and committed before running.
**Hypothesis/exact change:** coerce absent pruning-history flags to logical(0)
before negation in the cap counter, so unpruned fits report zero intermediate
caps instead of losing metrics. Apply the same two-line reporting fix to both
models. NA flags remain NA; no warnings are silently removed.
**Arms and pass/fail:** exactly Task1-1's 800 cells and every unchanged criterion.
No fitter, prior, threshold, test bed or stopping rule changes. A real-fit
integration test reproduces the prior reporting error before the fix.
**After this entry's commit:** same command, fresh
`results/benchmark_sim/outputs/k_selection/round2/attempt3/`. Task1-1 and Task1-2
outputs remain untouched. Scientific results pending.

Task1-3 verification before execution: real-cell reporting test RED→GREEN,
4/4 panel tests; fresh full suite **565 passed, 0 failed**.

Task1-3 interim single portion (all320 cells, no errors): protected recovery2/20
in each of eight groups; ELBO convergence20/20, false-active margins all pass,
medianK2 (noise.25)/1 (noise1) at every startingK. Recovery and rank fail, so
no adoption. Single's objective is already variance-corrected; no new approved
ladder rung is available. Issue needs Andrew; see the interim handoff and
single_summary_interim.csv. Multimodal results are still pending; no run was
changed or terminated on this assessment.


### Andrew's clarification while Task1-3 was running

Andrew approved option 1: Task5 may use the unchanged K7/no-pruning single
fallback. He also asked that supervised K selection remain an active objective,
recognizing the strong earlier alpha_F=0 result. The failed protected-pruning
panel does not invalidate that benchmark or the unpruned supervised simulation
result (17/20 and 19/20 recovery). Any viable prior remedy from Task2 can motivate
rechecking supervised K selection under the unchanged criteria; this approval
does not authorize changing a threshold, test bed, default or adoption rule.
The recorded 2026-07-13 real-data K4/K5 warm-start alternatives have K_eff=2 and
mean external C=.6270, versus K7's .6267/K_eff=2. The older K_eff=4 beta-boost
entry is explicitly superseded in DECISIONS.md. Retained rank and survival-active
rank must remain distinct in subsequent reports.

## Task 1 attempt 4 — observe the single-modality pruning transition

**Before execution:** register and commit before running this diagnosis. The
completed 320-cell single portion of Task1-3 has 2/20 recovery in every group,
although the earlier unpruned selected model recovered17/20 and19/20. Andrew
asked that supervised K selection continue while approving the unchanged K7
fallback for Task5. The multimodal part of Task1-3 is still running unchanged.

**Hypothesis/exact change:** instrumentation only. Record each posterior state
presented to the existing single pruning nullcheck and its exact returned gains.
This distinguishes loss of credible protection before deletion from loss during
a subsequent refit. No fitter source, fitting argument, moment initialization,
prior, threshold, objective or convergence rule is changed. The observer is a
process-local binding, restored on success or error. It consumes no RNG draws.
Saved real-data supervised fit has a nondegenerate shared prior; do not presume
that a point-mass prior explains every single-modality pruning loss.

**Arms/data:** no new statistical arm; exactly the selected protected single
configuration from Task1-3, first prescribed seed20261016, K7, noise.25 and1,
same calibrated n400/p50 data, original caps/tolerance. These two fixed case
traces diagnose a transition, not its frequency or a new adoption rule. No seed
substitution is allowed if a case does not exhibit the failure. No external data.

**Pass/fail/report:** record loading correlation/recovery, matched beta/SD,
credible protection, matched deletion gain, actual dropped program, shared
prior slab probability/scale and convergence at each pruning stage. Identify
the first loss only if observed. No remedy is adopted from a case study.
The unit test must show an identical fit and identical nullcheck gains, and
restoration of the original binding after both success and error. The existing
attempt folder must refuse overwrite. Full suite must pass before committing.

**Execution after commit:**
`Rscript results/benchmark_sim/run_single_pruning_trace.R`;
fresh `results/benchmark_sim/outputs/k_selection/round2/attempt4_trace/`.
No running panel or fitter source is edited.

Task1-4 pre-run verification: the state-capture assertion failed against the
non-observing stub, then passed with an identical full fit and exact nullcheck
gains. Original bindings restore after success and error; old attempt folders
refuse overwrite. Fresh full suite **567 passed, 0 failed**. Task1-3 is still
running, with 783/800 checkpoints and no recorded execution errors; its source
has not been edited. This diagnosis does not change that panel or its design.

**Result, Task1-4:** both pre-specified cases completed without errors or
warnings, and every observed fit converged. At noise .25 the K = 7 fit recovered
the planted program (|cor| .895844,beta−.914905,SD.056769), protected it with
nullcheck gain−Inf, and deleted a different program3. The K = 6 refit lost recovery
(best |cor| .390941); the terminal K2 fit has |cor| .477163. At noise 1 recovery
survives (.958283→.715245 after the first refit→.734053 at terminal K1), so the
rank criterion fails there independently of recovery. Effective shared-prior
slab probability stays positive in both cases (.5 initially, near1 terminal).
A point-mass beta prior is not the cause observed in these cases. Source audit:
mean-only refits reset EL2/EF2 to squared means, beta moments to zero, Tau to
initial feature variances, and the persistent loading-prior state to empty.
Output: `outputs/k_selection/round2/attempt4_trace/stages.csv`; raw state objects
are ignored RDS files. This two-case diagnosis estimates no population frequency.

Andrew explicitly approved testing full-posterior pruning refits as an additional
opt-in remedy beyond the listed Task1 ladder. All criteria/defaults remain fixed.
Implementation/tests are being prepared in separate temporary copies while the
unchanged original panel finishes; no candidate scientific fit has run yet.

## Task 1 attempt 5 — full posterior state in single protected-pruning refits

**Before execution:** this entry and the exact runner/opt-in implementation are
committed before any candidate scientific fit. Andrew explicitly approved this
additional remedy after Task1-4 showed the protected program was lost during a
refit after a different program was deleted. This approval adds a remedy; it
changes no criterion, threshold, data, test bed or default.

**Hypothesis/one change:** preserving the retained posterior state prevents the
refit initialization from erasing the prognostic direction. Carry EL/EL2, EF/EF2,
beta/second moments, feature precisions, persistent F priors and the shared beta
prior into each refit. The L prior is fit from its pseudo-observations on every
coordinate update and has no separately held state. Keep the existing refit
warm-up 0, update order, EBNM calls, objective and nullcheck unchanged. The new
`prune_preserve_posterior=TRUE` path is opt-in; FALSE/default stays bit-identical.

**Arms/data:** all 160 protected single cells, seeds20261016:20261035, noise .25/1,
K_init5/7/10/15, unchanged n = 400 / p = 50,β₃ = 3.3 calibrated bed, selected signed
point-Laplace/shared-beta configuration. Reuse the 160 unchanged alpha_F=0
reference rows and retain the 160 old mean-only protected rows from Task1-3.
The new runner refuses to start until the original800-cell panel is complete,
unique and error-free; it records that source table's checksum. No external data.

**Adoption rule:** the same four conditions in all eight K/noise groups:
recovery>=16/20; mean false prognostic<=reference+.5; all 20 final fits converge
under the single ELBO rule; median K=3. Single last-iteration output flags and
all intermediate refit caps remain separate reported diagnostics as in Task1-3.
Missing/error cells cannot pass. No additional seed case, threshold, start,
prior or fitting tolerance may be selected from these results. If simulation
adopts, run the handoff's training-only 1-SE analysis with this same candidate.
The benchmark can change only after Claude review and Andrew approval.

**Software verification:** original API fails the new tests as unsupported.
Temporary implementation tests verify exact state subsetting, nonzero retained
beta in the first working predictor, retained F variance in beta precision,
FALSE/default identity, malformed-state errors and exact recursive state transfer
using a deliberately dead-column unit fixture. The scientific bed is untouched.
The adapter test verifies the flag is forwarded only when requested. Full suite
and base-branch identity tests must pass after the original panel stops and the
prepared copies are applied, before this attempt's commit.

**Execution after commit:**
`Rscript results/benchmark_sim/run_posterior_k_panel.R 6`;
fresh `outputs/k_selection/round2/attempt5_posterior/`. Six socket workers,
one serial fit per worker, scheduling chunks of1 (no scientific change).
Longleaf160-cell wrapper prepared; no jobs submitted. Results pending.


**Full result, Task1-3:** exited 0;800/800 unique cells,errors 0,warnings 0,93.23min.
Single protected recovery2/20 and median K2(.25)/1(1) at all four starting K;
false margins and all returned ELBO flags pass. Four intermediate Single stages
cap. MM protected recovered19/20;20/20(K = 5),18;20(K = 7),17;19(K = 10),18;20(K = 15).
Every MM false-positive margin passes. MedianK3 exceptK = 5, noise = 1=2. Final output
convergence20/20 exceptK = 15, noise = 1=19/20 (seed 20261033,finalK = 5,cap 500,
cor .934102). MM protected also has one intermediate cap. Reference MM has zero
final/one intermediate cap; ordinary selected MM one final/one intermediate.
Officialadoption.csv rejects Single(recovery,rank) and MM(convergence,rank).
No newK/protection is adopted; no 1-SE run. Full tables are in the attempt3 folder
and the interim handoff/progress chapter. This completes the prior pending MM
portion; no failed attempt or earlier interim entry was rewritten. Andrew's
approved Task1-5 remedy continues for Single; Task2 will address MM collapse.

Task1-5 final pre-run verification: **573 passed, 0 failed** after applying the
prepared code only once the original panel and workers had exited. All four
posterior-state tests and six panel/adapter tests pass; existing regression
checks confirm bit-for-bit base-branch/default identity. A standalone regression
invocation initially omitted the prediction module (one harness error); loading
the master suite's normal dependencies gives17/17. The full suite passes after
a final logging-only clarification and matching the adoption CSV's established
`adopted` column. No candidate scientific fit has run before this commit.


**Result, Task1-5 (after execution):**

### Task1-5 completed: full-state refits improve recovery but are not adopted

All 160 new fits completed with zero execution errors or warnings. The comparison
retains all 160 original reference and 160 mean-only protected rows. Full-state
recovery is 15–19/20 instead of 2/20, and every false-positive margin passes.
However, K_init=5/noise=.25 misses the recovery threshold (15/20); five final
fits hit the 300-iteration ELBO cap; high-noise median K is 1 at every starting K.
The candidate therefore fails recovery, convergence and rank. No 1-SE run is
eligible, no configuration is adopted, and the benchmark/defaults stay unchanged.

| K_init | Noise | Recovery /20 | False active | Reference + .5 | Final ELBO converged /20 | Median K | Intermediate caps |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.25 | 15 | 1.15 | 1.75 | 19 | 3 | 2 |
| 5 | 1 | 18 | 0.20 | 0.90 | 20 | 1 | 0 |
| 7 | 0.25 | 17 | 1.10 | 1.65 | 19 | 3 | 4 |
| 7 | 1 | 19 | 0.15 | 0.85 | 19 | 1 | 5 |
| 10 | 0.25 | 17 | 1.15 | 1.80 | 19 | 3 | 6 |
| 10 | 1 | 19 | 0.20 | 0.90 | 19 | 1 | 8 |
| 15 | 0.25 | 16 | 1.10 | 1.80 | 20 | 3 | 0 |
| 15 | 1 | 19 | 0.30 | 0.90 | 20 | 1 | 0 |

The five final caps are seed20261026 at noise .25 with K_init5/7/10 (final K3),
and seed20261017 at noise1 with K_init7/10 (final K2). Intermediate caps total25,
reported separately from returned-fit flags. Outputs:
`results/benchmark_sim/outputs/k_selection/round2/attempt5_posterior/`;
`adoption.csv` records `adopted=FALSE`. Original reference table MD5:
`d45c207936855fe274ad14209474bf34`.

This completes Andrew's additional full-state experiment. The listed Single
ladder has no remaining applicable remedy: its survival objective is already
variance-corrected, and the failure is not convergence alone. Further changes
require a new decision; the approved K7/no-pruning fallback remains available
for Task5. Continue Task2's separate multimodal diagnosis and prescribed ladder.
No external data were scored or used for this assessment.

Task1-5 result checkpoint: fresh full suite **573 passed, 0 failed**. All ten
benchmark manifest checks pass; annotated tag and peeled commit remain unchanged.

## Task 2 attempt 1 — trace the specified TCGA contrasts before choosing a remedy

**Before execution:** this entry, runner header, opt-in controls and tests are
committed before any diagnostic fit. Prepared tiny synthetic unit tests are
software verification and are not used to select a statistical configuration.

**Hypothesis:** refitting the shared point-Laplace beta prior produces a point
mass at zero; subsequent updates under that prior keep beta exactly zero. A
fixed starting prior separates this mechanism from the supervised initialization.
The Normal/warm-up and per-factor historical arms distinguish shared prior
estimation from its family. The no-start contrast isolates supervised initialization.

**Exact implementation change:** opt-in multimodal trace records the prior before
and after each inner sweep, posterior beta means/SDs, raw update x and A,
canonical scale, live loading columns, ELBO parts and the actual output changes.
Additional read-only diagnostics measure full molecular prediction changes
including the intercept, centered molecular changes, and centered Cox predictor
changes. They diagnose intercept allocation without changing any stopping rule.
Single's existing trace opt-in also records its actual sweep prior before/after,
raw coefficient x/s/A and posterior beta moments.
All recursive pruning stages remain in the trace. Explicit trace=FALSE and
beta_prior_fix=FALSE preserve the original object. The specified diagnostic
controls beta_prior_fix=TRUE and beta_prior="shared_normal" are new opt-ins;
no default, objective, stopping rule or threshold changes.

**Arms/data:** K7, seed42, unchanged 144 TCGA matched patients, expression3000
and methylation10000; selected, fixed starting shared Laplace(pi=.5,scale1),
shared Normal(0,1) with the same warmup10 then EB refit, historical per-factor
Normal without supervised start, selected without supervised start. Repeat all
five for the expression block alone with fit_cox_on_yf and its selected settings.
The single per-factor counterpart retains w_S=1 and uses per-program Normal
beta/no supervised start. Single remains unpruned as the handoff fallback;
multimodal retains ordinary unprotected pruning. Use each model's original cap
and convergence rule. The explicit historical reference is not presented as a
one-option contrast. Every other diagnostic contrast changes exactly one option.

**Input authorization:** Andrew approved extracting the existing cache's unchanged
$training block (including its original methylation imputation) to ignored
`data/round2_tcga_training.rds`. Frozen patient/feature IDs and order match.
No ICGC outcomes, predictions or metrics select these arms or any remedy.

**Pass/fail and report:** diagnose the hypothesis only when a point-mass refit
(effective slab probability=sum of weights on positive-scale components=0)
is followed by all beta means/SDs exactly zero in the next and subsequent
updates. Record the first occurrence and any contrary case without assuming
causality. For each cap, report which actual reconstruction/eta change exceeds
the unchanged tolerance, plus centered-eta change as a diagnostic only.
A remedy still requires the later fixed simulation and 5-fold training-CV
criteria; this diagnostic comparison adopts nothing. All warnings/errors are
checkpointed per arm. Comparison tables carry the relevant frozen TCGA benchmark
rows. Raw update pseudo-observations/precisions and canonical scales are distinct
columns, so unit changes remain visible.

**Execution after commit:**
`Rscript results/multimodal_real/run_round2_collapse_diagnosis.R all`.
Fresh output `results/multimodal_real/outputs/round2/diagnosis1/`; existing arm
checkpoints refuse overwrite. Six PSOCK workers, one serial fit each. Longleaf
array wrapper prepared (10 cells,8GB/cell,12h); no jobs submitted. Default identity
against feature/supervised-F and the full suite must pass before this commit.

Task2-1 software verification update (before any real-data fit): the first full
suite returned581 passed/3 failed. All three failures came from the new Single
trace trying to read g_beta in historical per-program fits, where no shared
prior exists. Restricted the additional prior records to shared-prior fits;
existing per-program traces remain unchanged. The affected supervision tests
and new diagnosis tests now pass22/22; the full suite is being rerun. This is a
software correction before the diagnostic attempt, not a scientific retry or
a change to its arms, criteria, inputs or defaults.

Task2-1 final pre-run verification: **584 passed, 0 failed**, including
base-branch/default identity checks, all6 multimodal trace tests and all5
diagnosis tests. Longleaf wrapper syntax passes. No diagnostic real-data fit
has run before this preregistration commit.


## Task3 bounded head-to-head design (prepared; no scientific execution yet)

Approved package/paper SHAs are recorded in DECISIONS. Use the paper's reported
TCGA+CPTAC parameters, not new local BO: its full search is documented as4–8h
on30 cores (50 initial+100 BO evaluations,30 starts,5 folds). Andrew explicitly
authorized this fallback. Parameters: k3,alpha .333935556177224,
lambda .349448737941329,nu .0556512168045738,ntop270;lambdaW=lambdaH=0,
ngene3000,within-sample ranks. Parameter binary SHA256
23ec3fe34cfd306cabfef64ee64edd25d60eddfd0adf756be5d6d3e977d842ec.

Use authors' unchanged raw loader, same ordered eligible TCGA_PAAD/CPTAC
patients/outcomes as D4 (check independently against the D4 project loader),
then authors' outer-union/zero-fill/package preprocess_data(). No second log
is applied in DeSurv; no D4 preprocessing change. Fit100 seeds, each ninit1,
tol1e-7,tol_init1e-5,maxit=imaxit4000,parallel_initFALSE; record errors,
warnings, convergence/nan flags for every seed. The paper keeps successful
non-nan fits for consensus, min_frequency=max(1,ceiling(.3*n_success)),ntop270.
Final fit uses consensusW0/H0/beta0,seedNULL,tol1e-7,maxit4000 exactly as paper04.
No external metric chooses a seed, parameter or orientation.

Refit selected Single on exact D4 preprocessing/patients with set.seed42 and
unchanged selected K7/no-pruning controls. D4 remains the frozen benchmark,
using cached risk and its documented negative-eta orientation. DeSurv and
selected Single use fixed positive-hazard Cox orientation. Score all5 held-out
cohorts once, with each method's pipeline; DeSurv projection is paper05's UNION
of top genes, X'Wbeta. Include missing-gene counts and patient/outcome alignment.
Report per-cohort and mean C, model convergence, and paired per-cohort differences
plus mean-of-cohorts stratified bootstrap B2000/seed1 versus D4 and selected
Single. Frozen benchmark rows come from snapshot, never a D4 refit. Undefined
bootstrap replicates fail loudly, not silently dropped. This is a comparison,
not benchmark replacement. Add a Longleaf full-BO wrapper; no job submission.


Task3 software preparation only (while the unchanged Task2 diagnosis runs):
pinned package installed in isolated ignored library, tiny software fit
converges in22 iterations without nan_flag, and9 focused adapter/driver tests
pass. They verify exact preprocessing/projection, full-precision reported
parameters, seed-fit identity to the author call, per-seed error checkpoints,
no overwrite, raw in-fold BO inputs, invalid-mode failure and the literal
paper03 one-SE postprocessing. A missing/changed cached author helper fails
its checksum check. The full suite and preregistration commit remain required
before any head-to-head scientific fit; none has started. Current preparatory
work does not choose a remedy for Task2 or score external cohorts.


## Task2-1 completed TCGA diagnosis (2026-10-15)

Commit `ccebdf8` preceded all ten fits; its full suite passed584/0. The process
completed with exit0, ten status checkpoints, no errors or warnings. Single
fits took100–102 seconds; multimodal fits took2384–2556 seconds each. All returned
K7, with no pruning refits. Fits and trace CSVs are in
`results/multimodal_real/outputs/round2/diagnosis1/`; real-data RDS files are
ignored. All new training results are shown beside frozen benchmark rows:

| Source/model | Arm | K | Active | Risk SD | Training C | Converged/iterations |
|---|---|---:|---:|---:|---:|---|
| round2/single | selected | 7 | 1 | 0.350339 | 0.654791 | TRUE/297 |
| round2/single | fixed | 7 | 0 | 0.309121 | 0.638645 | TRUE/297 |
| round2/single | normal | 7 | 3 | 0.396799 | 0.661636 | TRUE/298 |
| round2/single | framework | 7 | 3 | 0.456210 | 0.651632 | FALSE/300 |
| round2/single | no_start | 7 | 1 | 0.346748 | 0.654967 | FALSE/300 |
| round2/multimodal | selected | 7 | 0 | 0.000000 | NA | FALSE/500 |
| round2/multimodal | fixed | 7 | 0 | 0.059893 | 0.635837 | FALSE/500 |
| round2/multimodal | normal | 7 | 0 | 0.000000 | 0.629695 | FALSE/500 |
| round2/multimodal | framework | 7 | 1 | 0.255337 | 0.646367 | FALSE/500 |
| round2/multimodal | no_start | 7 | 0 | 0.000000 | NA | FALSE/500 |
| benchmark_snapshot/multimodal_framework | pruned | 7 | 1 | NA | 0.637768 | FALSE/NA |
| benchmark_snapshot/single_alpha_F0 | pruned_expression_only | NA | NA | NA | 0.593717 | NA/NA |
| benchmark_snapshot/expression_only_framework | pruned_expression_only | 7 | 1 | NA | 0.643559 | FALSE/NA |

The absorbing-prior hypothesis holds in both affected arms. In selected
multimodal, slab probability reaches exactly0 at outer99/inner1; all beta means
and SDs become exactly0 at outer99/inner2 and stay0 thereafter. Without the
supervised start, these events occur at outer54/inner3 and54/inner4. The prior
at extinction retains a nominal Laplace scale1, with zero slab weight; this is
not a numerical scale-zero diagnosis. Fixed Laplace never loses its .5 slab
weight, but has zero credible programs. Shared Normal avoids exact point-mass
absorption but ends with risk SD1.61e-7 and zero credible programs. Historical
per-factor Normal retains one credible program. None of Single's shared-prior
contrasts has a zero slab probability. No configuration is adopted.

Every multimodal arm hits the unchanged500-iteration output cap. Final raw
expression/methylation reconstruction changes are respectively:
selected .000446/.008929; fixed .001263/.015696; Normal .000456/.007998;
framework .001139/.006451; no-start .001139/.006375. Both exceed1e-4 in all
arms. Including intercepts or centering predictions does not remove molecular
movement (see `cap_diagnosis.csv`). Selected and no-start eta changes are0;
fixed/framework eta changes are .000424/.001163, Normal2.23e-10. Every arm's
last100 ELBO differences is positive: no observed ELBO oscillation supports
choosing damping at this point. This does not prove every coordinate is
monotone. No stopping criterion, iteration cap, prior default or benchmark changed.

The newly fitted framework training C .646367 differs from the frozen
framework's .637768. It is a current-code diagnostic refit, not a tagged-code
reproduction; no equality or superiority claim follows. This difference and
the framework's output cap remain explicit. No external score selects a remedy.

Next causally applicable rung: constrain the refitted shared Laplace slab
probability below at1/K (R2); R1 fixed-prior diagnostic already fails the
necessary full-training credible-program and convergence requirements, but
its required simulation/CV evaluation has not yet been performed. Those
unrun parts must not be described as completed. Continue the prescribed
ladder with a committed design and unchanged simulation/CV criteria.

Task3 scope update, Andrew's explicit answer (2026-10-15): **defer the real-data
head-to-head for review**. The prospective design above is preserved as a
proposal, not execution authorization. Installation and nine software tests
are preparation only. No DeSurv scientific fit or external score has run.
Andrew also explicitly approved omitting DeSurv from Task4's signed-Gaussian
panel, which will retain the five specified comparators.

Task2-1 result-checkpoint verification: fresh full suite **584 passed,0 failed**;
all ten benchmark SHA256 entries pass and the annotated/peeled tag IDs remain
unchanged. The result checkpoint adopts no configuration.

Task3 preparation/defer checkpoint: fresh full suite **593 passed,0 failed**,
including all nine author-adapter/driver tests. Both Longleaf scripts pass
bash syntax checks. No scientific DeSurv run was started.

## Task4 bounded rerun — fixed small-rank handling and full denominators

Before scientific execution: this design and all code/tests are committed.
The original calibrated bed, sample sizes, seed vector20261016:20261035,
noise .25/1, p50, beta3=3.3, and five original methods are unchanged. Andrew
explicitly approved omitting DeSurv from signed-Gaussian data; Task3's
separate real-data comparison is deferred. This bounded task is independent
of Task2's open remedy ladder and follows its completed diagnostic checkpoint.

Exact changes: preserve every method row even when another arm errors; use
ordinary Cox for an EBMF rank1 fit and explicitly mark lasso inapplicable;
for rank0, keep all rows in the20-dataset denominator, count recoveryFALSE,
C=NA. Check actual flash$n_factors before ldf(), which throws on valid rank0.
Record numbers of rank0/rank1/rank>=2 separately from failures. Cox-z selects
the two-step program; lasso uses that ranking and its own coefficient sign.
Lasso nonzeros are not posterior credible intervals, so their false-active
quantity staysNA. Method-specific warnings/errors stay explicit.

Arms: EBMF alone, EBMF->Cox, EBMF->lasso-Cox, PCA->Cox(K7), unchanged selected
canonical shared-point-Laplace supervised model(K7,no pruning,w_S1,warmup10).
There are40 independent datasets,200 method rows. Recovery and C definitions
are unchanged. Summaries keep n20 per method/noise, with denominators for
finite C/correlation explicitly labelled; errors count as not recovered and
cannot silently disappear. No new adoption rule or tuning occurs here.

Verification: six new tests were RED against the old runner, then GREEN in
an isolated draft. A first draft passed5/6; the remaining failure exposed
ldf() on rank0, corrected using the fitted object's actual retained count.
Tests cover rank0, rank1, isolated Cox and supervised errors, full denominator,
and distinguishing EBMF errors from zero factors. No package code changes.
Full-suite verification is required before committing/running.

Run: Rscript results/benchmark_sim/run_supervision_comparators.R 6.
Fresh output results/benchmark_sim/outputs/supervision_comparators/round2/;
40 per-dataset checkpoints, results.csv, summary.csv, ebmf_rank_counts.csv.
Fresh-folder guard prevents overwrites. Six serial PSOCK workers, one dataset
per task; no nested BLAS parallelism. All tables write before any final
nonzero exit for retained per-arm errors. No external cohorts or real data.

Task4 final pre-run verification: fresh full suite **599 passed,0 failed**,
including all six small-rank/error-isolation intent tests. The five-arm design
is committed before the40-dataset scientific rerun.

Task4 execution failure before any fit: committed dd11923, fresh599/0 suite.
The sandbox blocked PSOCK serverSocket port11504. Only design.csv exists;
zero datasets/fit results. Preserve the original round2 folder and its
execution_status.md. Retry the exact committed design/code using host socket
access, via source()+run_comparator_panel(6L,out_dir=.../round2_retry1).
The output folder and execution permission are the only changes. No arm,
seed, threshold, sample, prior or stopping criterion changes. This entry is
committed before retrying. No failed run is overwritten or discarded.

Task4 socket-retry pre-run verification: fresh **599 passed,0 failed**;
no scientific code changed from dd11923.

## Task2 attempt2 — complete fixed-shared-prior simulation/CV evaluation (R1)

**Before execution:** commit this entry, runner header, wrapper and tests before
any candidate simulation or training-CV fit. The ten-arm diagnosis is already
complete and separately committed589656a. This attempt changes exactly one
option from each selected model: beta_prior_fix=TRUE. No extra warmup, scale,
threshold, weight, cap or data change. Trace is disabled only as an observational
performance option whose numerical identity is already tested.

**Hypothesis:** preventing shared-prior refitting avoids exact absorbing slab
weight0, but may still fail credible-program/convergence or recovery criteria.
Full-TCGA fixed-prior diagnostics already fail the necessary credible-program
and output-convergence requirements. Complete the handoff's specified
simulation/CV evaluation; do not select or adopt R1 by ignoring those failures.

**Arms/test bed:** selected K7 Single (no pruning) and selected K7 multimodal
(ordinary unprotected pruning), fixed initial shared Laplace(pi=.5,scale1).
Original calibrated n400/validation120,p50 per modality,beta3=3.3,
seeds20261016:20261035,noise .25/1:80 new simulation fits. Compare false-active
counts to the80 unchanged saved K7 reference rows in Task1-3 results.csv:
alpha_F0 Single and10/1 multimodal. They are reused, never overwritten/refit.

**Training evaluation:** same144 TCGA patients,3000 genes,10000 imputed CpGs
from the approved unchanged cache, with IDs/order checked against frozen fit
metadata. Five event-stratified folds, seed42, shared across models/candidate
and reference. For Single, estimate column center/SD within training folds
and apply these to held-out patients; no validation values set the transform.
Multimodal retains its existing training-defined intercept/projection behavior.
Fit fixed-prior and each model's diagnostic-framework reference in each fold,
seed42:20 CV fits. References are exactly collapse_arm_controls(...,"framework"):
Single canonicalw_S1,per-programNormal,no supervised start; multimodal10/1
per-factorNormal,no supervised start. These are the already committed diagnosis
controls, not a new reference chosen after CV. The simulation Single reference
remains the handoff's alpha_F0 reference; training and simulation references are
explicitly labelled. No ICGC or other external cohort is loaded/scored.

**Pass/fail:** each model must recover>=16/20 at both noises, mean null
survival-active<=its specified simulation reference+.5, and all20 returned
fits converge under its own original rule. Intermediate pruning caps remain
separate. No median-K gate until K selection is adopted. The paired fivefold
mean deltaC must be>=minus one paired SE (sd of five differences/sqrt5).
An error/missing seed/fold or undefined C cannot pass by dropping rows. Full
TCGA credible/nonconstant/convergence requirements also remain necessary; R1
currently fails those. No external check or replacement proposal follows a
failure. Simulation validation C is descriptive, never used to select an arm.

**Outputs/run:** results/benchmark_sim/run_round2_fixed_prior.R6; fresh
results/benchmark_sim/outputs/round2/fixed_prior/.100 independent checkpoints,
results.csv,simulation_summary.csv,training_cv_summary.csv,
training_cv_with_benchmark.csv,folds.csv,simulation_references.csv. Frozen
benchmark rows are explicitly non-CV rows alongside new CV results; no frozen
training C is presented as a CV estimate. Every fit records errors/warnings,
iterations,convergence,pruning caps,risk SD and active-program count. RDS inputs/
fits remain ignored. Same full-prior diagnostic rows remain in diagnosis1.
Longleaf wrapper100 cells,8GB/cell,12h, serial fits; prepare/finalize modes
support independent cells, all100 required for aggregation. Never submit jobs.
Fresh-folder/MD5 guards prevent overwriting and a changed training cache.

**Software verification:** seven tests were RED0/7 before the new runner,
then GREEN7/7; the added invalid-mode guard passes (8/8 total). Tests verify
the exact80+20 design, balanced deterministic folds, training-only scaling,
one-option controls, no denominator deletion after failure, paired SE and
undefined-C handling, isolated exact error checkpoint and no overwrite.
Fresh full suite must pass before the preregistration commit and fits.


## Task4 completed five-comparator panel (2026-10-15)

Pre-run commits dd11923 and d353322; full suite599/0 before each. The first
sandbox launch failed before any dataset because a PSOCK socket could not
open; its design and execution_status.md remain in round2/. The unchanged
host-socket retry completed with exit0:40 datasets,200 method rows, zero
fitting errors. Outputs:
`results/benchmark_sim/outputs/supervision_comparators/round2_retry1/`.
DeSurv was omitted by Andrew's explicit decision; no arm or threshold changed.

| Method | Noise | Recovered/n | Validation C (finite n) | Null active/fit | Median K | ELBO-converged |
|---|---:|---:|---:|---:|---:|---|
| ebmf_alone | 0.25 | 0/20 | NA (0) | NA | 2 | not reported |
| ebmf_cox | 0.25 | 0/20 | 0.634182 (20) | 1.15 | 2 | not reported |
| ebmf_lasso_cox | 0.25 | 0/20 | 0.638527 (19) | NA | 2 | not reported |
| pca_cox | 0.25 | 0/20 | 0.687753 (20) | 4.25 | 7 | not reported |
| supervised | 0.25 | 17/20 | 0.763449 (20) | 1.1 | 7 | 19/20 |
| ebmf_alone | 1 | 0/20 | NA (0) | NA | 1.5 | not reported |
| ebmf_cox | 1 | 0/20 | 0.538504 (18) | 0.45 | 1.5 | not reported |
| ebmf_lasso_cox | 1 | 0/20 | 0.553546 (6) | NA | 1.5 | not reported |
| pca_cox | 1 | 0/20 | 0.596066 (20) | 3.3 | 7 | not reported |
| supervised | 1 | 19/20 | 0.765290 (19) | 0.25 | 7 | 19/20 |

EBMF rank counts: low noise0 zero-factor,0 one-factor,20 at least2; high
noise2 zero-factor,8 one-factor,10 at least2. No EBMF fitting error. Every
method/noise denominator is20, including constant-risk and inapplicable
cases. At high noise lasso is applicable to10 datasets and has finite C in6;
its undefined scores are retained. EBMF-alone has no fitted survival risk,
so its C is undefined by design. The summaries label every finite-C count.
Lasso's nonzero count is not Bayesian credibility; false-active isNA.

The supervised fit caps at300 iterations for seed20261026/noise .25 and
seed20261017/noise1; both recover the planted program. At seed20261018/noise1
it has no active program and undefined constant-risk C, counted as not
recovered. Consequently this panel does not establish universal convergence
or satisfy all project criteria. It is a comparator report, not adoption.
There are30 warning-bearing lasso rows: installed glmnet warns that a future
release will change the Cox tie default from Breslow to Efron. The exact
warning is retained per row; no package/default was changed to silence it.

This completes the bounded Task4 rerun, including rank/denominator reporting.
Task2's remedy ladder remains open and is the priority. No real-data or
external-cohort selection occurred in this simulation task.

Task2-2 software update before any scientific fit: the ninth test reproduced
CSV's all-NA integer column reloading as logical, which would reject valid
Longleaf checkpoints. Compare design-key values as character (includingNA),
still rejecting a changed seed. RED8/9, then GREEN9/9. No arm/data/criterion
change; this correction is part of the original pre-run implementation.

Task2-2 final pre-run verification: fresh full suite **608 passed,0 failed**,
including all nine new fixed-prior protocol tests and unchanged-default checks.
Longleaf wrapper syntax passes. No candidate simulation/CV fit ran before
this preregistration commit.

Task4 result-checkpoint verification: fresh full suite **608 passed,0 failed**.
The40-dataset retry exited0; all200 rows and40 cell checkpoints are preserved.
No model/default change follows the two supervised caps.

Task2-2 interim simulation result (all80 simulation cells complete; CV still
running, no adoption): errors0. Single low/high recovery17/20,19/20;
null-active1.00,.35 against reference1.15,.35 (all margins pass);
ELBO-converged19/20,20/20. Seed20261026/noise .25 caps at300.
Multimodal low/high recovery19/20,20/20; null-active .35,0 against
reference .75,.65 (all margins pass); output-converged20/20 at both noises.
Single therefore fails universal simulation convergence. Multimodal passes
the simulation gates but the full-TCGA fixed-prior diagnosis has zero credible
programs and caps, so this is not an adoption. Saved via the committed summary
function as outputs/round2/fixed_prior/simulation_summary_interim.csv.
All20 training-CV fit specifications remain unchanged and are completing.

Task2-2 data handling: folds.csv contains patient IDs and event indicators and
remains local/ignored, alongside controlled input/model files. Aggregate and
per-fit metrics contain no individual outcomes and may be committed. The
seed42 fold rule and a hash of the local fold manifest preserve the design
without committing a patient-level clinical manifest. This changes git
tracking only, not the running analysis or reference reuse.

Read-only interpretation audit during R1 CV: the frozen bed's survival eta
uses both observed modalities (including molecular residual variation).
Single's stored oracle is joint eta, while Single fits expression only;
its recovery target remains original raw F after per-gene standardization of
Y. Preserve all approved generators, thresholds and scores exactly. These
facts are recorded as framing limitations in the Claude handoff, not a reason
to change the bed or reinterpret a failed adoption criterion as passing.


Task2-2 framework CV collapse and Andrew's direction: completed multimodal
framework fold1 has beta means and second moments exactly0, no credible
program, risk SD0, C=NA, and hits500 iterations. Other completed framework
folds2/3 retain one prognostic program. Andrew explicitly requests continued
diagnosis of the constant prediction, not a tied-risk C=.5 substitution.
Keep the committed scorer and all five finite paired-fold requirements.
Compare this failed training fold with the successful full-TCGA framework
diagnosis and the other folds; do not tune on external data. The ongoing
R1 evaluation remains unchanged. No scoring amendment or new remedy is
adopted. This is an additional instability in the reference itself.

### Task2-3: unchanged framework fold1 trace (preregistered before fitting)

Hypothesis: the historical per-factor Normal model also loses survival signal
on a TCGA training fold because each variance MLE max(0,x²−1/A) can be zero.
Its variance is refitted every coordinate, so unlike a fixed shared point mass
this need not be absorbing. The saved fold1 has beta and second moments0;
its beta KL is0 from outer167 onward, while folds2/3 and full TCGA retain
signal. Read-only final-state pseudo-z magnitudes are .245,.503,.651,.910,
.019,.311,.524; all seven variance MLEs are0. Projection uncertainty
contributes at most .000381 of A at this saved state. This does not yet
explain the earlier trajectory or imply an external-data defect.

Exact change: enable observational trace only for R1 cell84, seed42/fold1,
same frozen TCGA matrices, per-factor Normal, no supervised initialization,
K7, ordinary pruning, original500 cap/output rule. Use the existing full-TCGA
framework trace as a descriptive comparison; do not refit or select on it.
Runner: results/multimodal_real/run_framework_fold_trace.R.
Output: results/multimodal_real/outputs/round2/framework_fold_trace/.
No external data or C=.5 substitution. Andrew requests continued collapse
diagnosis and leaves C=NA. No criterion, prior, default or test bed changes.

Pass/fail for diagnostic validity: all saved posterior fields and history
must be identical to original cell84. Report every inner-sweep pseudo-z and
zero/nonzero posterior sequence, including revival, persistent extinction,
and cap. A mismatch blocks interpretation. This diagnostic cannot adopt a
configuration and does not count as a successful remedy. Fresh outputs only.
Expected serial runtime about1hour,8GB; no HPC submission. Code/report
checkpoint and full R suite precede this diagnostic fit.

Task2-3 preregistration verification: new focused checks3/3 passed after
RED0/3; full suite **611 passed,0 failed** before the diagnostic commit.
The trace has not yet been fitted at this checkpoint.


### Auxiliary mathematical audit during Task2-3 (no real-data fit or remedy)

Canonicalization maps (L,F,beta) to (aL,F/a,a beta), factor by factor.
It transforms L/F priors but has no beta-prior argument; the shared prior
g_beta is not transformed by the caller. Preserving fitted products alone
therefore does not establish preservation of KL(q_beta||g_beta) under a
shared fixed prior. A deterministic two-program software calculation uses
scales2.581989/1.154701 and a shared N(0,1) prior: eta changes0, while the
correct Normal KL changes1.629438/1.209438 to3.627545/1.098930.
The current carried beta KL is not recomputed by canonicalization.

This is a prior/parameterization consistency question for review, distinct
from the historical per-factor Normal CV collapse; that update re-estimates
its own variance at each coordinate. It does not demonstrate that scale
handling causes the observed zero beta. In the saved selected/no-start
traces the per-sweep scales are already close to1 at prior extinction
(selected outer99 range .998530–1.000556; no-start outer54 .998964–1.003347),
although first-outer scales are much larger. No prior, canonicalization,
objective, default or candidate is changed on this evidence. Any proposed
shared-prior configuration needs this formulation checked in addition to
the numerical adoption criteria; product-invariance tests alone are
insufficient mathematical validation. No new real-data fit or score follows.


### Saved framework loading-pattern comparison (descriptive, no new fit)

All comparisons use existing fits and the same frozen feature order. For
benchmark program4 (the frozen fit's sole credible program), the largest
absolute loading correlations by block are:

| Saved fit | Expression r | Methylation r | Combined r | Credible programs | Training C | Fold-validation C |
|---|---:|---:|---:|---:|---:|---:|
| Frozen benchmark full TCGA | 1 | 1 | 1 | 1 | .637768 | NA |
| Current full-TCGA framework diagnosis | .915133 | .898948 | .895973 | 1 | .646367 | NA |
| Current framework CV fold1 | .787112 | .685382 | .752163 | 0 | NA | NA |

Each strongest match above is program4. Relative to the current full-TCGA
program4, fold1's correlations are .938139 (expression), .846790
(methylation), .933739 (combined), yet its beta is exactly0. Thus the
loading pattern remains recognizable; this is not removal of the program
by pruning (fold1 has K7 and no pruning refit). This comparison is a
description of saved fits, not a cross-validation estimate using a
full-training loading matrix, an external selection criterion, or proof of
benchmark reproducibility. No fit, score convention or model is changed.


### Task2-2 final fixed-prior evaluation: not adopted

The100-fit local evaluation exited0:80 simulations and20 TCGA CV fits,
with0 fitting errors and0 nonempty warning records. All100 design keys,
the unchanged training-cache MD5 and the local fold-manifest SHA256 were
verified. Output: results/benchmark_sim/outputs/round2/fixed_prior/.

| Model | Noise | Recovered | Null active / reference | Converged |
|---|---:|---:|---:|---:|
| Single | .25 | 17/20 | 1.00 / 1.15 | 19/20 |
| Single | 1 | 19/20 | .35 / .35 | 20/20 |
| Multimodal | .25 | 19/20 | .35 / .75 | 20/20 |
| Multimodal | 1 | 20/20 | 0 / .65 | 20/20 |

Recovery and false-positive margins pass throughout. Single's low-noise
seed20261026 hits300 iterations, so universal simulation convergence fails.
These are unchanged K7 beds; K selection has not been adopted.

| Source/model | Fixed-prior CV mean C | Framework CV mean C | Delta / paired SE | Converged candidate/reference | Frozen training C |
|---|---:|---:|---:|---:|---:|
| Round2 Single (5 pairs) | .608225 | .623985 | -.015761 / .006968 | 5/5, 5/5 | NA |
| Round2 multimodal (5 specified pairs) | NA | NA | NA / NA | 0/5, 0/5 | NA |
| Frozen multimodal benchmark, full TCGA | NA | NA | NA | NA | .637768 |
| Frozen alpha_F0 expression-only benchmark, full TCGA | NA | NA | NA | NA | .593717 |
| Frozen expression-only framework, full TCGA | NA | NA | NA | NA | .643559 |

Single fails the one-paired-SE CV rule. Multimodal's reference fold1 has
C=NA/risk SD0; no finite five-pair difference exists, so the rule cannot
pass. The candidate's own five C values are all finite, mean .599978,
but none of its five fits has a credible program, and all cap at500.
All five reference fits also cap at500; reference credible-program counts
by fold are0,1,1,0,0. Its finite fold C values2–5 are .541502,.586047,
.485437,.359223. No conditional four-fold mean is substituted.

The frozen training rows above are labelled non-CV references, not
comparisons against a refitted benchmark. Earlier full-TCGA fixed-prior
diagnosis likewise has0 credible programs and a500 cap. Thus R1 fails
necessary real-data criteria despite the multimodal simulation passes.
No fixed prior, K, default or benchmark change is adopted. No external
cohort is scored. The unchanged-fold trace continues, and Andrew approves
the separate prospective profiled-curvature experiment after exact trace
reproduction; its implementation is still private and no scientific
profiled-curvature fit has run.

Task2-2 final checkpoint verification: fresh full suite **611 passed,0 failed**.
All100 fit records are retained; clinical folds.csv and all RDS/data remain
ignored. Only aggregate/per-fit metrics and hash/package provenance are staged.


### Task2-3 result: exact reproduction; loss at outer167/inner1

The unchanged-fold trace exited0 in2142.164 seconds, with no warnings.
All13 checks in identity.csv are TRUE: every saved posterior/prior field
and the complete500-iteration history equal original R1 cell84 exactly.
No numerical fit changed when observation was enabled.

Of2500 inner sweeps, the first all-zero posterior occurs at sweep831,
outer167/inner1. The maximum absolute pseudo-z falls from1.368511,
1.262920 and1.128647 in outer166/inner3–5 to .966195 at the next sweep.
Programs3 and4 are the last two nondegenerate coefficients. All1670
sweeps from831 through2500 have zero means/SDs; there is no later revival.
Earlier revival is real: programs1/3/4/5/6 revive7/8/2/1/2 times,
respectively. The existing full-TCGA framework trace never loses all
coefficients, and its program4 is nondegenerate throughout2500 sweeps.
This supports the per-coordinate variance-boundary diagnosis, not shared
point-mass absorption, a scoring defect or removal by pruning.

The repeated fold retains K7, has no credible program, risk SD0/C=NA,
and reaches the unchanged500 cap. Its comparison_with_benchmark.csv retains
all frozen benchmark training rows. The frozen multimodal benchmark
training C remains .637768 (one credible program); this is not a CV row.

Outputs: results/multimodal_real/outputs/round2/framework_fold_trace/:
identity.csv, fold1_trace.csv, fold1_boundaries.csv,
full_training_boundaries.csv, comparison_with_benchmark.csv,
training_source.txt and warnings.txt. The fit RDS remains ignored.

Andrew's explicit approval of the separate profiled-curvature test was
conditional on this reproduction, and that prerequisite now passes.
No remedy has been fitted at this checkpoint. Source edits still wait for
the fresh full suite/result commit. The prospective test uses the existing
framework priors/initialization and changes only the working-intercept
profile flag; it will not combine the unresolved shared-prior scale question.

Task2-3 result-checkpoint verification: fresh full suite **611 passed,0 failed**.
All13 exact reproduction checks pass; only safe factor-level diagnostic CSVs
and hash/status records are committed, with the model RDS kept ignored.

### Task2-4: approved profiled Cox working intercept (preregistered before fitting)

**Authorization/prerequisite.** Andrew explicitly approves this additional
remedy outside the prior ladder. Task2-3 must first reproduce R1 cell84 exactly;
its13 posterior/history checks pass, including all500 history rows.
The collapse at outer167/inner1 coincides with every per-factor pseudo-z
falling below1, and occurs with the loading pattern retained. Read-only
saved-state calculations show58% constant-component curvature for the matched
prognostic program. The diagonal approximation penalizes a direction along
which the actual Cox partial likelihood is invariant.

**One change.** Set profile_cox_intercept=TRUE on each model's existing
framework controls, otherwise unchanged: per-program/per-factor Normal beta,
no supervised initialization, point-Laplace molecular priors, w_S1 in Single,
K7, Single unpruned, multimodal ordinary unprotected pruning. This does not
combine the separate shared-prior/canonicalization issue with a curvature
remedy. Unsupported shared-prior combinations fail explicitly.

Profile the arbitrary constant in the fixed quadratic, giving
Hc=diag(w)-ww'/sum(w), hc=u+Hc eta0. An exactly equivalent implementation
weighted-centers only the survival design under frozen w, including its
loading-uncertainty moments, and centers the old predictor in its working
response. Genomic residuals/precisions, raw prediction, canonicalization,
reported ELBOs/pruning scores and original convergence monitors/rules/caps stay
unchanged. The multimodal fixed-working monitor reports its actual profiled
quadratic; Single retains its original ELBO monitor and rule. Refreshing either
working approximation does not guarantee monotonicity of the original monitor.
Zero total curvature preserves the zero-information path; no tuned constant
or new prior, observed-data change, default or threshold is introduced.
The derivation and limitations are in
docs/plans/2026-10-15-round2-profiled-curvature-proposal.md.

**Simulation and training arms.**80 new simulations on the original beds:
20 seeds20261016:20261035, noise .25/1, both models, n400/validation120,
p50 per modality, beta3=3.3. Reuse the original80 K7 simulation reference
rows, with unchanged false-positive bounds. TCGA uses the approved144-patient,
3000-gene/10000-CpG imputed training cache and original event-stratified fivefold
assignments(seed42). Single scaling is estimated within each training fold.
Screening/imputation stays fixed: this is conditional CV, not a nested raw
pipeline. Fit10 new candidate CV fits and both full-TCGA candidates. Reuse
exactly10 unchanged R1 framework CV references after checking the complete100
source keys, cache/fold hashes, per-cell keys/errors and source checksums.
Total102 records,92 new fits; no external cohort for selection.

**Unchanged pass/fail.** Recovery>=16/20 at each noise; null-active mean
<=original model/noise reference+.5; every simulation fit converged under
its original rule (ELBO for Single, output change for multimodal). The
retained-rank gate is not adopted. Training CV requires all5 finite matched
pairs and mean delta>=-sd(delta)/sqrt5, without dropped/error/constant folds.
The existing multimodal framework fold1 remains C=NA, so that paired
criterion cannot pass unchanged; success on another criterion cannot conceal
it. Report a candidate's own mean only when all its5 folds are finite,
separately from the paired comparison and labelled finite counts.

Full-training no-collapse requires>=1 credible program (SD>0 and
|Ebeta|>=1.96SD) AND nonconstant risk. All caps remain failures against the
convergence goal. Every real-data table retains labelled frozen benchmark
rows. This is not automatic adoption: only all-criterion evidence can support
a proposal pending Claude review and Andrew approval, with the prescribed
one-time external report only for a final configuration selected without
external values. No external tuning, rule amendment, C=.5 substitution or
new reference is authorized by this experiment.

**Software and execution.** The new behavior first fails8 model/math and6
protocol checks on the old project. Private implementations pass8/8,
6/6 and9/9 existing R1 checks. Dense independently computed covariance
quadratics agree with actual precision, linear terms and the fixed-working
monitor; raw genomic residuals are preserved. Default/off objects match
the previous implementation; existing base-branch identity tests also remain
required. Before scientific execution, apply the opt-in code, register tests,
run the full suite, record its actual count and commit this entry/code.
Do not infer the full count from private tests.

Runner: results/benchmark_sim/run_round2_profiled_cox.R6.
Fresh output: results/benchmark_sim/outputs/round2/profiled/.
Longleaf wrapper: round2_profiled_cox.slurm,92 new serial tasks,8GB each,
12hours; prepare freezes the10 references, finalize aggregates102 records.
No jobs are submitted. Local execution uses six serial socket workers and
the recorded R1 BLAS environment; package/runtime provenance is preserved.
Patient-level folds.csv and all data/RDS stay ignored; only safe aggregate/
per-fit metrics, hashes and provenance may be committed. Any error/warning
is retained per fit, never silently retried or overwritten.

Task2-4 preregistration verification: focused23/23 (14 new plus9 existing)
and fresh full suite **625 passed,0 failed**. Default/off fits match
protected-base fitter definitions. The SLURM wrapper passes bash syntax
checking. No scientific profiled-curvature fit has run before this commit.


### Additional software invariant found during Task2-4 (no model change)

A deterministic zero-pseudo-observation helper call returns a refitted
point-mass molecular prior while returning posterior moments computed under
the previous nondegenerate prior. For F with Normal prior variance1, the
returned second moment is .1851852 and stored KL .4357921, while the new
prior is delta0. For the actual point-Laplace loading family (pi=.5,rate1),
the returned second moment is .04679413 and KL .2366599, again with a
returned delta0 prior. A shared-score example similarly returns mean
.3246915, second moment .4220161 and KL .1185925 with a new delta0 prior.

These q distributions are not absolutely continuous with respect to the
returned point prior; their KL to that returned prior is infinite. The
finite stored KL instead refers to the prior used before hyperparameter
refitting. This is a concrete prior/posterior consistency gap, predating
Round2, that product-invariance/default-identity tests do not check.
It affects interpretation of the reported ELBO/pruning criterion as the
variational objective of the returned state. It is not established as the
cause of the real-data collapse or Single oscillation. The completed full-TCGA
selected/framework states do not have a point-mass/positive-second-moment
support conflict on inspection; finite prior-lag discrepancies require
further observation. No benchmark result, default, helper or running script
is changed on this finding; record it for methodological review.

Single's completed simulation seed20261026/noise .25 shows oscillation in
both fixed-prior and profiled-framework fits. Over the last50 iterations,
relative ELBO increments are negative16 and17 times, respectively; ranges
are [-.000197505,.000128715] and[-.000180143,.000116265].
Final output changes .143724 and .105693 also fail the output tolerance.
This is not simply a near-convergence cap; the original ELBO rule remains
the criterion. No extra iterations, damping or rule change is applied.


### Pause checkpoint preparation — prior audit prepared, not executed

Andrew requested a pause after the running Task2-4 panel finishes and its
results are committed. No additional scientific fit will start before that
pause. The next diagnostic is prepared only, not an executed attempt and not
a model remedy; it must receive its prospective attempt-log entry and commit
before any execution after resumption.

`round2_prior_consistency_helpers.R` computes posterior slab probabilities
and E[|F|] from each existing point-Laplace quadratic (A,B), then evaluates
E_q[log g] under the prior used for the update and the returned refitted prior.
The difference yields the corresponding F-prior KL correction; a support
conflict is retained as infinity. The observer returns the original update
object unchanged and records aggregate iteration/factor diagnostics. It uses
base R probability functions and the existing truncated-Normal moment helper;
no dependency, fitted prior or posterior is replaced.

`run_round2_prior_consistency_trace.R` is prepared to repeat only the already
completed Single simulation seed20261026/noise .25 with identical controls.
It must reproduce the entire saved fit exactly. It records every warning,
partial loading trace on error, prior-density differences and a diagnostic
F-prior-adjusted monitor. That monitor corrects only the measured F-prior
contribution; it is not a corrected full objective or an adoption criterion.
The analytic/native slab-probability tolerance is a software check only.
Six focused tests cover numerical quadrature, units, incompatible support,
a fixed-q prior-density identity, the no-spike boundary and unchanged update
objects. These tests do not establish a remedy for any scientific failure.

Checkpoint software verification (2026-10-15): fresh
`Rscript tests/run_tests.R` completed with **631 passed,0 failed**.
This includes the six prior-consistency fixtures. The prepared observational
simulation rerun has not been executed; no new remedy was tested by those fixtures.


## Task2-4 completed: profiled Cox curvature is not adopted (2026-10-15)

The preregistered panel finished with exit0:102 records,92 new fits and10
unchanged cached framework CV references, zero execution errors and zero
warning-bearing records. All original controls, criteria, fixed simulation
beds, TCGA cache and folds were retained. Output directory:
`results/benchmark_sim/outputs/round2/profiled/`.

| Model | Noise | Recovered /20 | False active | Reference false active | Converged /20 |
|---|---:|---:|---:|---:|---:|
| Single | .25 | 18 | 1.35 | 1.15 | 19 |
| Single | 1 | 20 | .40 | .35 | 20 |
| Multimodal | .25 | 16 | .80 | .75 | 20 |
| Multimodal | 1 | 19 | .40 | .65 | 20 |

Every recovery and false-positive criterion passes. Single seed20261026 at
noise .25 reaches300 iterations; its oscillation is documented above. All40
multimodal simulations converge. These are the approved recovery/false-positive
criteria, not proof that protected K selection is resolved.

| Source/model | Mean candidate CV C | Reference CV C | Paired delta | Paired SE | CV converged | Frozen training C |
|---|---:|---:|---:|---:|---:|---:|
| Round2 Single, profiled | .624776 | .623985 | .000791 | .000791 | 5/5 | — |
| Round2 multimodal, profiled | .563678 | NA | NA | NA | 0/5 | — |
| Frozen multimodal framework | — | — | — | — | — | .637768 |
| Frozen single alpha_F=0, matching TCGA comparison | — | — | — | — | — | .593717 |
| Frozen expression-only framework | — | — | — | — | — | .643559 |

Single passes its five-pair one-SE comparison. Multimodal has five finite
candidate scores, but only four finite original-reference scores: the
predeclared paired comparison remains undefined and fails eligibility. The
candidate's own mean uses all five folds; no undefined reference is replaced
or dropped. All five profiled multimodal folds now have nonconstant risk,
including formerly collapsed fold1; their credible-program counts are
0,1,0,0,0. Every multimodal candidate CV fit reaches500 iterations, as did
all five cached reference fits. All five Single candidate and reference CV
fits converge. Frozen training C values are labelled historical training
quantities, not CV estimates or external scores.

| Source/model | Training C | Credible programs | Nonconstant risk | Converged | Iterations | K_final |
|---|---:|---:|---|---|---:|---:|
| Round2 Single, profiled | .651632 | 3 | yes | no | 300 | 7 |
| Round2 multimodal, profiled | .639172 | 1 | yes | no | 500 | 7 |
| Frozen multimodal framework | .637768 | 1 | — | no | — | 7 |
| Frozen single alpha_F=0, matching TCGA comparison | .593717 | — | — | — | — | — |
| Frozen expression-only framework | .643559 | 1 | — | no | — | 7 |

Both full-training candidates pass the defined no-collapse check and fail
convergence. No full-training factor is deleted. Eight of92 new fits cap:
one Single simulation, the full Single fit, five multimodal CV fits and the
full multimodal fit; another five caps belong to the unchanged cached
multimodal references. No intermediate pruning cap is reported. Detailed
per-fit C, activity counts, risk SD, rank, caps and warnings are in
`results.csv`, `training_cv_with_benchmark.csv` and
`training_full_with_benchmark.csv`; the latter two retain frozen rows.

**Decision: do not adopt.** Profiling removes exact constant-risk collapse
in this candidate's five training-CV folds, but does not deliver stable,
credibly prognostic programs throughout CV or universal convergence. The
original paired-reference issue remains open. No external cohort is scored,
no criterion/default is changed, and the benchmark remains the current best
state. Further Task2 work is paused by Andrew, not resolved or ladder-exhausted.
The prior/posterior KL and common-beta-prior scale questions remain separate
review items, not established explanations for these results.

Final checkpoint verification: full R suite **631 passed,0 failed** (including
six new prior-consistency fixtures); prepared observer syntax parses. The
observer itself has not been run and requires prospective registration and
commit before execution. All ten benchmark SHA256 checks pass after the
panel; tag object0fea14903a75606e495267f2f35712eac10d9fc6 still peels to
a352f17ca9cff523caa80756aa2af085e62551e1. The writeup.qmd/html/pdf files
have no diff against that tag. Patient-level folds.csv and RDS/data are
ignored and excluded from the commit. No push, protected-branch edit or
merge has occurred.


## Task5-QC1: full-probe TCGA methylation variability (prospective)

Andrew approved the revised order before implementation. This descriptive
attempt addresses the10/2 per-probe mean/SD histogram request, before any
feature-count model fits. It changes no model, filter, preprocessing,
imputation, criterion or default and uses no survival outcomes or external
scores. No full-probe mean/SD analysis has run at this preregistration.

Inputs: raw TCGA `tcga_meth_filtered_sex.rds`$meth (305492 probes x150 samples),
existing TCGA-only training cache (144 patients x10000 screened probes), and
the frozen joint fit's training_spec feature/patient manifest as the screened reference.
Patient matching is by cache IDs, preserving its144-patient order. The raw
universe is all305492 available TCGA probes, not a newly approved shared
TCGA/ICGC universe. No ICGC values, outcomes or scores are used. Input MD5
and a non-identifying patient-ID hash are retained; raw/cached inputs and the
snapshot must not change. Cross-reactive/SNP-filter provenance is currently
unverified; the run applies no additional QC.

For each probe on observed raw beta values: count observed/missing, mean,
sample variance/SD using n_observed-1, arcsine-scale SD after asin(2*beta-1),
and proportions <.1, >.9 and outside[.1,.9]. Probes with n<2 have undefined
SD; n=0 also has undefined mean/filter membership. They remain in inventory
and aggregate denominators. No missing value is filled. Constants stay zero.
The unchanged cached screened imputation is summarized separately, without
rerunning imputation.

Descriptive groups: all available; mean filter .1<=mean<=.9; proportion
filter retaining probes with neither extreme fraction>=.95; both; mean-only;
proportion-only; current screened set. The two extreme fractions are tested
separately, not combined. Unknown membership is reported. Screened probe IDs
must match the frozen benchmark exactly as sets. There is no new SD cutoff.

Figures: per-probe SD histograms on beta/arcsine scales,80 bins, separate axes
for each group/scale; mean-beta versus SD binned density. Histograms display
all/mean/proportion/screened groups; finite/missing SD counts remain explicit.
They do not estimate a survival benefit or choose features from outcomes.
Probe inventory RDS stays ignored/local. Commit only aggregate tables,
provenance and plots. Fresh output only:
`results/multimodal_real/outputs/feature_sensitivity/cpg_qc/`.

Software validity: known means/sample variances and transform moments match
independent calculations; block size does not change values; missing/constant
and boundary cases are correct; invalid range/identities fail; filter counts
and histogram bins conserve finite observations; the driver preserves input
hashes and refuses overwrite. All warnings and errors are retained. A failure
is reported, not silently retried or used to change a cutoff. This attempt
has no model-adoption pass rule; it cannot satisfy supervision/pruning goals.

Runner: `Rscript results/multimodal_real/summarize_cpg_variability.R run`.
Serial local run, minutes, several-GB input peak;10k-row summaries bound the
extra working memory. No jobs or parallel workers submitted. Preregister,
run the full suite, record the actual count and commit BEFORE execution.

Software preflight clarification before any descriptive run: the frozen
loading matrix has no row names. Its training_spec stores feature and patient
identities; the driver verifies those fields, not row positions. The
end-to-end fixture was tightened to this real archive schema (RED), then the
driver was corrected (GREEN). No result, test bed or statistical rule changes.

Task5-QC1 preregistration verification: focused11/11 pass after real-archive
manifest RED/GREEN check. Fresh full suite **642 passed,0 failed**. Frozen
feature IDs and patient order match the unchanged cache. No full-probe
variability result has been computed before this commit.


## Task5-QC1 result: full-probe methylation variability completed

Preregistered in dc69f6d; serial run completed with exit0, no errors and zero
warning records. All305492 available TCGA probes are described on the unchanged
144 training patients. Frozen screened probe IDs and training patient order
match the cache. No imputation, survival fit, filter/default adoption or
external scoring occurred. Outputs:
`results/multimodal_real/outputs/feature_sensitivity/cpg_qc/`.

| Descriptive group | Probes | Overlap with frozen screened10k |
|---|---:|---:|
| All available TCGA |305492|10000|
| Mean beta in[.1,.9] |182996|9990|
| Neither observed extreme fraction>=.95 |221222|10000|
| Both filters |182996|9990|
| Mean-only |0|0|
| Proportion-only |38226|10|
| Frozen/current screened reference |10000|10000|

Every probe has defined sample SD; no probe is constant. There are29414
missing raw entries, retained as missing in observed-value summaries. Of
these,2130 occur in the screened reference; the unchanged cached imputation
contains none. Median beta SD is .060008 across all probes, .179288 in raw
screened probes and .179186 in the imputed screened cache. Median arcsine SD
is .153757/.417231/.416941, respectively. Median probe mean beta is
.461005/.350031/.350125. These are data descriptions, not survival results.
The current10k screen is strongly enriched for variability; that does not
establish the best feature universe. The mean filter would discard10 of the
currently selected probes and is not adopted. Upstream cross-reactive/SNP
filtering remains unverified; this is an explicit provenance gap.

The requested SD histograms and mean-versus-SD binned plot were visually
checked. No SD threshold was selected. An independent check on21 probes
(including the most-missing probe) agrees with base-R mean/SD to maxima
4.44e-16/4.16e-17, and transformed SD to5.55e-17. Cached values at observed
raw entries agree exactly. Input hashes remain unchanged; zero warnings.
The full probe inventory RDS remains local/ignored; only aggregate tables,
plots and non-identifying hashes/provenance are committed.

The advisor progress PDF is updated to six pages with these results and the
SD figure; changed pages were visually checked. The original write-up is
unchanged. Fresh post-run full suite **642 passed,0 failed**. No new
performance, biological or supervision claim is made. Next: the fixed-K7
expression feature-count study and its training-only factor-agreement curve.


## Task5 expression preflight and agreement software (no feature fit)

The D4 training universe has17900 shared genes on273 patients. Its frozen
baseline gene order is reproduced exactly, and its standardized matrix is
exactly the corresponding subset of the all-gene matrix. Existing per-cohort
combined ranking reaches shared counts2064/5001/10000/17900 at screening
sizes3000/6607/11602/17900. No ranking rule or tie-breaking changes. The nominal
5000 target is crossed at5001 and will be plotted at its actual count.
Safe design tables are in
`results/benchmark_sim/outputs/feature_expansion/design_preflight/`.

The frozen D4 activity matrix has rank4 of7 and exact zero columns1,2,4.
Thus original Task5's inverse(L-transpose-L) continuation is undefined. A
cold-start primary curve at all four counts is proposed, preserving fixed K7,
alpha_F=0 benchmark settings, five training folds and all original criteria;
warm continuation would wait for a rank-deficient policy. This decision is
pending Andrew; no feature-count fit has started.

`code/feature_sensitivity.R` supplies only independent preparation/agreement
utilities. `feature_count_manifest()` consumes cohort-specific log-scale
training matrices and the existing rankings, reports the reached shared counts
and unavailable targets, and returns nested gene sets. It changes neither
preprocessing nor model fitting. `feature_cor()` calculates centered Pearson
correlations, preserving NA for constant columns. `feature_program_agreement()`
uses the existing greedy non-reused activity matching pattern, aligns loading
rows on common gene identities, compares proper normalized projection/risk
scores and reports beta times projection SD. This avoids raw coefficient-unit
comparisons. Matching matrices, unmatched slots and continuous best-match
margins stay visible; no match-quality threshold is selected.

Inputs to agreement must represent the same ordered patients. Named row-order
mismatches fail, and the future runner must retain the ordered identity manifest
for unnamed matrices. Constant factors remain unmatched, rather than forcing
correlation0 or a fabricated match. Signed correlations remain signed; frozen
biological labels are not automatically assigned. Existing base-R operations,
preprocessing and prediction avoid dependencies. Nine focused checks pass
from RED to GREEN, including scale/permutation/common-feature/constant and
patient-order cases. Full-suite count is recorded after completion below.

The matched expression-only multimodal framework itself retains K7 in the
frozen results. The pooled Single classified4 versus joint7 comparison also
changes training population and model settings; it does not isolate a
methylation effect. A retained K7 can be appropriate if its nonredundant
molecular/prognostic roles and stability justify it. Fewer factors alone are
not an adoption criterion for the real-data study.

Feature preparation checkpoint: fresh full suite **651 passed,0 failed**,
including nine new agreement/manifest checks. No feature-performance fit has
run. The original benchmark/write-up are unchanged; the initialization
decision remains pending.


## Task2-5: unchanged Single loading-prior consistency audit (prospective)

This is the bounded observational diagnostic already included in the approved
priority plan, executed while the independent feature-curve initialization
decision is pending. It is not a remedy, new test bed, parameter selection or
claim that debugging replaces the feature deliverables. The report/CpG tasks
are complete; no feature-performance fit is authorized by this entry.

Hypothesis: the F update returns moments under its incoming point-Laplace
prior, then refits and returns a different prior, while retaining KL against
the incoming prior. Quantify that discrepancy during one actual completed
simulation, beyond the existing synthetic counterexample. One observational
change only: a process-local wrapper records old/new priors and moments and
returns the original loading-update object unchanged.

Repeat ONLY Task2-4 cell021: seed20261026, noise .25,400 training/120 simulated
validation subjects,p50,K7; framework per-program Normal beta, no supervised
start, profile_cox_intercept TRUE, w_S1, no pruning, the original300-iteration
ELBO rule/cap. No weight, prior, initialization, bed, convergence criterion or
scorer is changed. No external or patient-level real-data input is read.
The saved original fit is
`results/benchmark_sim/outputs/round2/profiled/cells/cell_021.rds`.
Its original result is recoveryTRUE and convergenceFALSE at300; neither can
be reclassified by this diagnostic. The simulated validation outcomes are
not used to select or repair anything.

Per loading block record incoming/returned pi and rate, reconstructed slab
mass and absolute moment, native returned slab mass and second-moment sum,
old/new expected log prior, cached KL and the F-prior KL correction. Analytic
support conflicts and returned point priors with strictly positive native
second moments are counted separately; a tiny probability discrepancy alone
does not establish the native posterior support. The monitor adjustment is
only the measured F-prior contribution, not a corrected full ELBO.

Validity requires exact identity of the ENTIRE saved fit, plus every named
field and complete history, and max analytic/native slab-probability gap
<=1e-7 (existing software tolerance, not an adoption threshold). Preserve all
warnings, partial rows and errors; any mismatch blocks interpretation. Keep
all finite/nonfinite adjustments and support conflicts; no missing cases,
extra iterations, retry, damping or new prior update is allowed. Report the
original convergence failure unchanged. No adoption is possible in this audit.

Runner: `Rscript results/benchmark_sim/run_round2_prior_consistency_trace.R`.
Fresh output:
`results/benchmark_sim/outputs/round2/prior_consistency_seed26/`.
Local serial, minutes,1GB; no HPC job. Safe CSVs/provenance only may be
committed; fit RDS remains ignored. The already prepared observer is extended
only with native moment telemetry, tested RED/GREEN before this commit.
Run the full suite and record its actual count before committing this entry;
no audit fit runs until the commit exists.

Task2-5 preregistration verification: strengthened native-telemetry fixture
RED5/6 then GREEN6/6; fresh full suite **651 passed,0 failed**. No audit fit
has run before this commit.


Task2-5 result: exit0,13.544s, zero warnings; exact entire-fit identity and
18/18 component checks. Analytic/native probability error6.66e-16. Three
support conflicts independently confirmed by positive native EF2 with a
returned point prior, at iterations2/3/8; none in the last50. The F-prior-only
adjustment retains17 negative late increments; the fit remains unconverged
at300. No full-objective correction or model remedy is established. Safe
aggregate outputs are in `outputs/round2/prior_consistency_seed26/`; local fit
RDS is excluded. Fresh suite651/0. Andrew subsequently authorized cold-primary
feature sensitivity and requested HTML progress output; no feature fit yet.

## Task5-F1: fixed-K7 cold-primary expression feature sensitivity (prospective)

Andrew approved the revised advisor-first order and authorized judgment to
proceed after the prescribed frozen warm inverse proved singular. One
experimental axis: feature count. Four nested sets use the unchanged D4
combined mean/variance cohort screening and intersection:2064/5001/10000/17900
shared genes (per-cohort cutoffs3000/6607/11602/17900). The5000 target crosses
at5001; no arbitrary trim. Full common measured universe is17900. Same273
TCGA+CPTAC training patients, same existing log flags and per-platform z
standardization, no external loading. Existing constant columns are retained.

All24 fits use K7, cold SVD, alpha_F0, alpha/configured maximum iterations and
tolerance from globals.yml, point-exponential L/F, per-program Normal beta,
no canonicalization, no supervised start, no cohort indicator, no pruning.
This is sensitivity of the benchmark formulation, not a supervised remedy.
Warm continuation is deferred; no model default or adoption rule changes.
Five event-stratified folds from create_stratified_folds(status,5,seed42) are
identical across counts, plus one full fit per count; seed42 for each fit.
Selection/scaling are fixed before patient CV, so label it CONDITIONAL CV,
not a fully nested preprocessing assessment. CV sign orientation uses only
training outcomes under the existing CV convention; full fits retain the
benchmark sign correction. No feature count or weight is adopted from this
study, and no external cohort is rescored.

Record all24 rows: held-out C and Cox partial log-likelihood, training C for
full fits, risk SD, operational shrinkage categories using existing configured
thresholds, convergence/caps, iterations, warnings/errors, runtime, R allocation
high-water MB (not OS RSS), and constant-feature counts. Constant risk C=NA,
never substituted0.5; errors stay visible. Global ELBOs across different p
are not comparable. Operational activity is not posterior credibility.

After full fits, use the tested agreement utility against the fresh2064-gene
fit and the preceding feature count: non-reused activity matching, common-gene
signed loading correlations, normalized YF projection/risk correlations,
beta per projection SD and best-match margins; undefined/dead entries remain
NA/unmatched. Save full matrices locally and safe aggregate pairs/tables.
Compare the fresh2064 full fit directly with frozen D4; discrepancies must
be explained before biological claims. Label frozen benchmark training rows
alongside new C/logPL tables; the frozen external mean0.627 remains separate
historical evidence, not a new CV estimate. No external scores select settings.

Runner: `Rscript results/benchmark_sim/run_feature_expansion.R prepare`, then
`... all` (serial) or a single cell1-24. Prepare freezes ordered local patients,
genes/folds/controls and input hashes; that RDS stays ignored. Aggregate design
and per-fit CSVs are safe; no patient-level predictions or outcomes committed.
Expected local budget: up to a few hours, increasing with p; each cell is
checkpointed. Independent HPC cells require one CPU,4GB; no submission here.
Do not edit any running script or loaded helper. The runner and this design
must be committed, with a fresh passing full suite, before any model fit.

New scorer tests require actual risk direction and equality to the existing
partial-likelihood calculation, constant-risk C=NA and null logPL, and rejection
of nonfinite predictions with the intended error. RED9/12 then GREEN12/12.
The author-line cleanup and HTML/PDF regeneration are presentation changes,
not a second scientific change. Scientific defaults remain unchanged.

Pre-fit reference verification: archived D4 predates the sign correction, as
already documented in the2026-10-02 decision. Preserve its frozen risk=-eta
orientation, yielding training C0.6563073062 (raw stored eta C0.3436926938).
This is an existing convention, not orientation selected on held-out outcomes.
New fits use the current training-only orientation. No archived fit is edited.
Prepared-input checks pass, exact baseline/order identity and all24 design
cells verified; no model fit has run. Full suite **654 passed,0 failed**.


### Task5-F1 reporting correction before continuation

Cell1 completed: p2064/full training,20 iterations, convergenceTRUE, four
retained/two operational survival-active, C0.6562590484 (frozen0.6563073062).
The process then falsely reported a failure: read.csv inferred an all-empty
error column as logical NA, and nzchar(NA) is TRUE. Separately this R gc()
table has eight columns; fixed column6 records raw counts, not MB. Neither
bug changed fitting, predictions, convergence or scientific controls.

Use character columns for terminal error/warning reads and the final gc()
column for MB. Regression tests RED12/15 then GREEN15/15 explicitly verify
successful/failed CSV round trips and both gc layouts. Preserve the original
cell1 CSV as cell_01_original_telemetry.csv; mark its invalid MB unavailable
in the published cell row, retaining every other value and the existing fit.
No scientific rerun, no new attempt axis, and no criterion changed. Refresh
only runner/helper provenance hashes before continuation, preserving the
original hashes in git. Commit this correction with the fresh full test count
before running the remaining cells.

Correction verification: full suite **657 passed,0 failed**. Re-reading cell1
through the runner exits0, explicitly preserving the existing terminal cell
without refitting. The aggregate table now preserves its empty diagnostics
and unavailable memory value alongside the frozen benchmark.


## Task5-F1 completed: full-range fixed-K expression sensitivity

All24 fits finish with exit0, converge under the unchanged rule and yield
finite C; zero warnings/errors. Five patient folds at each of four counts,
plus full fits, use unchanged benchmark alpha_F0/K7/no-deletion controls.
Screening/scaling precede folds: conditional CV, not nested validation.

| Genes | Training C | Conditional CV C ± SE | CV converged | Retained / active |
|---:|---:|---:|---:|---:|
| 2,064 | 0.656259 | 0.608404 ± 0.046195 | 5/5 | 4 / 2 |
| 5,001 | 0.615915 | 0.577289 ± 0.026584 | 5/5 | 4 / 2 |
| 10,000 | 0.616977 | 0.608789 ± 0.039651 | 5/5 | 4 / 2 |
| 17,900 | 0.619149 | 0.606791 ± 0.018562 | 5/5 | 3 / 2 |
| Frozen D4: 2,064 | .656307 | Not rescored | Historical full fit converged | 4 / 2 |

The full fits take20/25/31/37 iterations; maximum fold211/300. Total measured
fit time553.487 seconds; maximum R allocation estimate819.3MB (not RSS).
First-cell memory is unavailable, with its original invalid telemetry saved.
All-gene input retains240 constant columns under unchanged preprocessing.
No external cohort is scored and no feature count/default is adopted.

Full-training matches to the fresh2064 baseline:4/4/3 defined pairs at
5001/10000/17900; median common-loading correlations .297/.333/.566,
activity .301/.306/.408, projection .485/.467/.534, risk .655/.638/.505.
Adjacent5k-to10k risk correlation .972,10k-toall .667. Preserve all unmatched
and ambiguous comparisons. Greedy matches do not distinguish rotation from
biological change. Loading summaries show dense posterior means in every
nonzero full-fit program; no gene-level threshold or selection claim is made.

Fresh baseline loading/activity maxima differ from archive by about1e-10;
its oriented risk correlation is .9999999587. Small coefficient differences
and training-C delta .000048 remain explicit. The archive's beta second
moments equal squared means, consistent with the documented historical
variance-discarding bug; current uncertainty is retained. Historical D4 uses
fixed risk=-eta. Neither the archive nor its benchmark is overwritten.
The older limited feature study used point-Laplace L/F and beta; its CV means
are not directly comparable to this benchmark point-exponential/Normal curve.

Andrew clarified that avoiding arbitrary screening may favor full-feature
fitting without a C improvement, provided performance/stability are preserved.
Retain this rationale; these five-fold results do not establish noninferiority
or reliable gene-level signal/noise separation. No threshold/gate is changed.

Outputs: `results/benchmark_sim/outputs/feature_expansion/cold_primary/`:
`results_with_benchmark.csv`, `summary_with_benchmark.csv`,
`loading_shrinkage_with_benchmark.csv`, `program_agreement.csv`,
`agreement_curve.csv`, `risk_agreement.csv`, two PNG curves,
`baseline_reproduction.csv`, `independent_validation.txt`, per-cell rows and
program classifications. Patient/fitted RDS stay ignored. Mean/SE arithmetic
independently matches all five fold rows to1e-14. Both plots visually checked;
progress report HTML/PDF updated. Full suite **657 passed,0 failed**.

Next: methylation-only feature curve, then joint one-modality-at-a-time curves.
Read-only probe-ID preflight confirms original shared universe305352 versus
305492 raw TCGA probes (140 extra TCGA-only). No ICGC outcome or score was
used. Reconstruct the original TCGA imputation and verify exact frozen10k
values before fitting; do not silently change eligibility, imputation or mean
filter. Warm continuation remains deferred. Tasks1/2 remain unresolved;
Task3 deferred; Task4/7 complete; Task6 optional/unrun. This is not final goal
completion or a replacement supervised model.

## Task5-P1: original full-CpG training-input reconstruction (prospective)

Purpose: prepare the approved methylation count curve through the entire
eligible universe, not repeat a10k-only experiment. Counts are10k/25k/50k/
100k/all positive-variance eligible probes (original shared universe305352;
raw TCGA305492,140 excluded by the existing shared-probe rule). This is a
bounded data-only preflight, with no model, survival score, choice of a
feature count, or adoption. Log/commit this entry and software before running.

Retain the existing sex-filtered input files, TCGA patient/survival eligibility,
patient order, shared-probe identities, and whole-universe missing-row KNN
imputation before variance ranking. Validation contributes only the original
probe-availability IDs, never expression/outcomes/clinical data/scores. Exact
same impute::impute.knn input submatrix and default arguments as the current
loader; expose/log its warnings instead of suppressing them. This observation
change does not alter the imputation algorithm. Keep observed entries exact.

Required before any fit:144 ordered training patients with identical time/event
vectors, all305352 eligible probes, finite beta values, bit-identical frozen10k
matrix and variance-ranked probe order, identical frozen expression subset.
Any mismatch/error is written and stops this preflight; no new tolerance,
subset-specific imputation, filter, retry or cache replacement is allowed.
Publish all warnings, eligible counts and aggregate checks. The immutable
snapshot and original training cache remain read-only. Record versions/hashes;
local full matrices, patient identities and probe inventory stay ignored.

Andrew reiterates the importance of using hundreds of thousands of CpGs and
evaluating his filters. Retain his exact supplied observed-value rules:
mean beta in[.1,.9], and separately neither tail (<.1 or >.9) reaching95%.
Use the existing tested QC functions to describe each mask within the original
eligible universe, before imputation. No high-/low-SD cutoff was specified;
do not invent one. Save these masks locally for a separate prospective filter
comparison after the count-only reference curve. Descriptive filter counts
are not adoption or proof of predictive/biological benefit. Original 10k is a
reference/check only, never the upper limit of the planned curve.

Runner: Rscript results/multimodal_real/prepare_feature_universe.R.
New local cache: data/round2_tcga_feature_universe.rds; never commit.
Safe output: results/multimodal_real/outputs/feature_sensitivity/universe_preflight/.
Serial local preparation, expected minutes, memory up to several GB; HPC8GB/
one CPU if needed. No fit/Longleaf job submission in this attempt. The raw
TCGA expression matrix is labelled raw, not a newly approved shared-gene set.

Four new guard tests: original variance ordering/constants/unavailable targets,
wrong frozen screen rejected, exact probe-wise reconstruction allowing column
reordering, and patient-order/nonfinite/value perturbation failures. RED0/4
then GREEN4/4. Helpers live in code/cpg_feature_sensitivity.R so the completed
expression panel's frozen source hashes remain unchanged. Run the full suite
and record its count before commit/execution; no reconstruction run yet.

Task5-P1 preregistration verification: guards RED0/4 then GREEN4/4; full
suite **661 passed,0 failed** after final module separation. Preparation
syntax parses. No reconstruction or model has run before this commit.

Task5-P1 result (after da9bce1): exit0 in24.719 seconds, zero warnings. The
305352-probe144-patient reconstruction imputes29307 entries in8133 probes;
no missing values remain. Frozen10k values/order/ranking and expression
subset match exactly, as do patient/survival vectors. All requested counts
10k/25k/50k/100k/305352 are available. Within this shared universe, the
observed-mean rule retains182934 probes (9990 of frozen10k), proportion rule
221142 (all10k), both182934;38208 pass only the proportion rule. These counts
differ from the full305492-probe descriptive inventory because the original
eligibility excludes140 TCGA-only probes. Neither filter is adopted. Safe
aggregate outputs: feature_sensitivity/universe_preflight/. Full RDS ignored.

## Task5-M1: unfiltered methylation-only feature-count curve (prospective)

Execute the approved one-modality-first study with10k/25k/50k/100k/all305352
CpGs. The10k frozen subset is a reference, not a study endpoint. One variable:
feature count, using nested original variance ranks and the unchanged P1
whole-universe imputation. No mean/proportion/SD filter is applied in this
reference curve. Andrew's filter request will have a separate prospective
comparison, so count and filtering effects remain identifiable.

Fixed144 TCGA patients, K7/no deletion, cold SVD starts, same five event-
stratified folds from create_stratified_folds(event,5,seed42), seed42 each fit.
Historical10/1 framework: raw beta scale, per-feature fitted intercept,
point-Laplace loadings, point-exponential scores, ebnm prior update, EB Normal
beta, feature-specific precision, plugin survival ELBO and original diagonal
Cox working curvature. No supervised initialization, shared beta prior,
profiled curvature, weighting, damping change or protection. Caps/inner
sweeps/tolerance/classification thresholds remain from globals.yml (500/5/
1e-4 and the original1.96 criterion). Pruning is off as approved for the
fixed-K count study. This is the historical-framework fallback, with its known
convergence limitations; it is not the alpha_F0 pooled-expression formulation
and not an adopted supervised remedy.

Full training plus five folds per count =30 new fits. The fitter estimates
intercepts within each training fold; imputation and variance screening
precede folds, so label scores conditional CV. Predict using the existing raw
multimodal projection, with no outcome-based sign flip. Constant risk remains
C=NA, never0.5; no omitted fold in an aggregate mean. Preserve every cap,
warning/error and terminal row. No extra iterations or altered stopping rule.

Record C and actual Breslow logPL, risk SD, original retained classification,
credible beta count requiring positive posterior SD, program loadings/units,
full-training reconstruction RMSE, iterations/convergence, runtime and R
allocation high-water MB (not OS RSS). Retain posterior fits locally and safe
program summaries. After the panel, compare full-fit activities and common-
CpG loadings/risk to baseline and preceding count, preserving undefined or
ambiguous matches. No claim that dense posterior means prove gene/CpG
selection. No feature count/filter/model is adopted or selected externally.

Every score table includes frozen joint and expression-only TCGA training
rows (.637768/.643559), with molecular inputs labelled. These are contextual
historical training references, not matched methylation-only CV estimates or
an incremental-modality test. No ICGC outcome/score is read or recomputed.
No benchmark/tag/snapshot edits or replacement. General code identity/hashes
and prepared data/design are frozen prospectively before model execution.

Runner: Rscript results/multimodal_real/run_feature_expansion_multimodal.R
with design (no fit), then1 for the first full10k fit, or all for the30-cell
serial panel; terminal cells are preserved. Local feasibility starts with
cell1; larger cells run only as resources permit. HPC wrapper
feature_expansion_methylation.slurm is an independent30-cell array, one CPU,
8GB/cell,12h; never submit automatically. If larger counts are infeasible,
report those exact cells unrun, not silently reduce their probe count.
Local inputs/fits remain ignored. All errors/warnings are retained.

Design generation validates all30 cells and computes only the two frozen
training reference rows. Three new scoring tests RED0/3 then GREEN3/3 verify
perfect risk ordering, Cox shift invariance, constant-risk C=NA with exact
null logPL, and nonfinite failure. Full suite must pass before commit and
any fit; no M1 model has run before that commit.

Task5-M1 preregistration verification: scoring fixtures RED0/3 then GREEN3/3;
fresh full suite **664 passed,0 failed**. All30 design cells and frozen
training benchmark rows generated without fitting. P1 source/cache hashes
remain identical after reconstruction. No M1 model has run before this commit.

## Task5-Roles1: saved joint-program characterization (prospective)

Hypothesis: the seven retained joint programs may have distinct expression,
methylation and prognostic roles despite no reduction in K. This audit is
descriptive, not a remedy or an adoption test. Compare only the frozen full
TCGA joint benchmark and the already fitted unadopted profiled-curvature
cell102, using the identical original144 training patients and molecular
matrices. Both saved fits reached their original500-iteration cap. No new
fit, survival score, external outcome, enrichment or biological-label transfer.

Run results/multimodal_real/run_saved_program_roles.R after this commit.
Report rank-one molecular squared-norm shares normalized separately within
each modality; these are not additive PVE or survival-explained fractions.
Report coefficient moments, the unchanged configured positive-SD credibility
rule, exact nonzero loading-mean counts, and beta per SD of raw YF projection.
Use existing non-reused greedy absolute activity-correlation matching,
retaining undefined/ambiguous matches and signed correlations. Loading
correlations are computed separately by modality on common features. Preserve
fitted coefficient orientation. No correlation threshold or selection gate.

Software verification: five new fixtures pass (initial RED0/4, GREEN4/4
following an integer-count correction, then GREEN5/5 after the two-block
fixture). They verify raw-projection preservation, rescaling/permutation,
dead-factor NA handling, within-block norm shares, positive-SD credibility,
exact patient-order rejection and two-block feature identities. Fresh full
suite669 passed,0 failed. Input hashes must be identical before and after
the audit. Frozen benchmark appears alongside the unadopted fit in each
comparison. This entry is committed before running the audit.

Task5-M1 cell1 terminal: full10k methylation-only training C=.6126711,
risk SD=.1172642, zero credible coefficients, retained classification4,
500-iteration cap (not converged),963.827s, R allocation high-water1075.7MB,
no warnings/errors. This is not evidence of an adopted supervised model.
Continue unchanged predeclared count cells as resources permit; no tuning.

Task5-Roles1 executed after0c6851e. Both saved fits retain one credible
program (4) and reach500 without convergence. All seven activity matches
preserve their original indices (correlations .8315255–.9989893); risk
correlation .9541891. Program4 activity .9467298, expression/methylation
loading correlations .9155589/.9034111. Program7 has zero expression norm
in both and methylation share .589483/.686649, loading correlation .9931784.
The newer program3 methylation block is exactly zero. Within-block nonzero
loading means remain dense, so this is not validated feature selection.
All saved input fingerprints unchanged. No new fitting/scoring/outcomes.

Task5-M1 cell7 terminal: unchanged full25k run stops after27.981s with
"Cox working and projection moments must be finite with nonnegative variances."
No fit/score/iteration checkpoint was saved; C, logPL and classification are
undefined. Guard is code/multimodal_yfb_updates.R in the F update; it jointly
checks w, h_minus_k, EZ and VZ, so the message does not identify the specific
invalid quantity or its origin. R allocation high-water1259.9MB, no warnings.
Terminal row and benchmark context are retained. No further fit launched;
no longer cap, scaling, prior, variance clipping or other remedy applied.
Andrew asked whether to authorize a bounded unchanged-settings diagnostic
trace or leave the failure for review. Larger counts and CV remain unrun,
not silently omitted or labelled infeasible solely from this failure.

## Task5-M2: observe the unchanged25k moment failure (prospective)

Andrew explicitly approved a bounded diagnostic rerun with identical settings.
Hypothesis: the aggregate F-update guard obscures which working/projection
quantity first becomes invalid. Repeat only M1 cell7 (full144 TCGA,25k CpGs,
seed42, same frozen design and source fingerprints). No new fit controls,
preprocessing, initial state, model equations, stopping rule or remedy.

Use process-local trace() at entry to multimodal_yfb_update_F_mk(), recording
outer/inner/program/modality and counts/ranges for w, h_minus_k, EZ_k and VZ_k.
Negative h/EZ are allowed; exactly reproduce the original guard's w>=0,
VZ>=-1e-10 and finite-value conditions. Keep the preceding valid call and
first invalid call as aggregate CSVs. Detailed argument/current-fit state
is saved only to ignored data/round2_methylation_moment_failure.rds for
inspection; no patient arrays or per-patient outcomes are committed.

Diagnostic success requires the original error message and an invalid-input
capture; a different error, successful fit or missed observation is a failed
reproduction, never a remedy. Original terminal result rows remain intact;
copy their benchmark-linked table for context, without rescoring any model.
The script itself exits0 only after successful reproduction/input-identity
checks, which does not mean the scientific fit succeeds. No further count
cell or corrective scientific run follows without its own justified design.
Runner: results/multimodal_real/diagnose_methylation_moments.R.

Three fixtures RED0/3 then GREEN3/3 verify correct signed-value handling,
nonfinite/negative-variance field identification and exact F-update output
identity with entry observation on/off. Full suite must pass before this
prospective commit; no diagnostic real-data rerun has yet executed.

Task5-M2 preregistration checkpoint: fresh full suite672 passed,0 failed;
three focused fixtures pass after observed RED0/3. Driver syntax parses.
No real-data diagnostic replay has run before this commit. Existing core
fitter/update/prediction files and M1 immutable inputs are unchanged.

Task5-M2 completed after df455e0. The original error reproduces exactly,
32.218s, zero warnings, unchanged input fingerprints,176 F-update calls.
First invalid entry: outer6/inner1/program1. Both w and h_minus_k have17
nonfinite values; EZ and VZ are finite, with minimum VZ6.39e-7 (positive).
The preceding outer5/inner5/program7 call has all finite inputs.

Saved-state inspection locates the numerical failure upstream in the Cox
working helper: all144 predictors are finite, range[-358.7754,5375.2718],
span5734.047. After subtracting one global maximum,143 exp weights become
exact zero;17 risk-set denominators are zero, including6 event rows. The
resulting hazard arithmetic gives17 nonfinite working w/h values. This is
not negative loading/projection variance. The risk expansion remains a
separate algorithmic stability problem: stable Cox arithmetic would prevent
this numerical failure but would not prove convergence or credible recovery.
No clipping, new scaling, prior change or scientific remedy was applied.
Aggregate state is in moment_diagnosis/root_cause_summary.csv; detailed
patient-level state stays ignored. No additional fit is run by this diagnosis.

Task5-M2 reporting checkpoint: full suite672/0; exact error reproduced with
valid projection moments and identified nonfinite Cox working inputs. All10
benchmark hashes pass. Progress HTML/PDF and the author-requested bounded
manuscript update render successfully; no new fit is part of that editorial
update. Source inventory and verification record retain the claim evidence.

## Task2-B1: saved-state loading likelihood balance (prospective)

The approved advisor-priority plan asks for per-loading reconstruction and
survival precision/numerator contributions. Describe four saved full TCGA
states: frozen joint and expression-only benchmarks, unadopted profiled joint
cell102 and the M1 methylation-only10k fit. All hit500 sweeps. No fit, new C,
external outcome, model choice or survival-weight selection is performed.

At each terminal state reconstruct its intercept-centered molecular blocks,
current Cox working quantities and, only for the profiled fit, its existing
weighted-centered survival design. For every modality/program compute A_gen,
A_surv, B_gen and B_surv exactly as in the F-update coordinate conditional,
excluding that coordinate's own current projection contribution. Hold other
moments fixed for every coordinate: this is not an executed sequential sweep
or a claim about the trajectory causing collapse. Report medians/p90/max,
A_surv/(A_gen+A_surv), |B_surv|/(|B_gen|+|B_surv|), undefined counts and beta
point-mass gating. Separate cached objective components, with their stale-prior
KL caveat; a raw objective ratio is not the F-update information share.

Diagnostic success: finite conformable contributions, exact saved input
fingerprints before/after, all saved benchmark rows retained alongside the
unadopted fits. No numerical precision/share threshold is adopted. Zero total
information gives NA; beta mean0 alone need not gate survival if E[beta²]>0.
Five software fixtures pass: RED0/4 then GREEN4/4, plus a fifth check against
the actual F-update first-coordinate A/B. They verify hand algebra, scale-
invariant shares, point-mass gating, and undefined cases. Fresh full suite
677 passed,0 failed. Run audit_loading_balance.R only after this commit.

Andrew's intervening request prioritizes resolving the25k numerical failure.
Complete this already prepared bounded read-only audit at its checkpoint,
then address stable Cox arithmetic separately; do not treat its ratios as a
substitute for making large-CpG fitting numerically usable.

Task2-B1 completed after1692431, before numerical-source edits. All four
saved-state audits finish without fitting; source/input fingerprints unchanged.
Among non-point-mass programs, median survival precision shares range from
6.30e-11 to3.03e-7; median absolute-numerator shares from8.70e-7 to1.82e-4.
Frozen joint credible program4 expression/methylation shares are2.03e-7/
9.00e-10 for precision and7.27e-5/4.40e-6 for numerator. This is conditional
on capped terminal states and excludes priors: no trajectory-causality,
universal balance or weight-selection claim. Objective components are saved
separately with the existing KL caveat. Safe tables: outputs/round2/loading_balance/.

## Task5-M3: opt-in stable Cox arithmetic in the same25k case (prospective)

Andrew asks to solve the CpG expansion hangup or give clear causes/resolutions.
The unchanged replay identifies risk-set underflow with finite predictors and
valid projection moments. One analytical change: control$cox_arithmetic=
"logspace", evaluating the SAME Breslow likelihood and diagonal working terms
via suffix log-sum-exp and cumulative log-hazard. No new weight, clipping,
prior, imputation, K, initialization, damping, stopping rule, criterion or
reference. Default/original arithmetic and protected-base fit remain identical.
The option is carried through working, monitoring and removal calculations.
Mathematical description: 2026-10-15-cox-logspace-arithmetic-plan.md.

Before fitting, evaluate the captured outer6 working point with original and
log-space arithmetic. Require the original nonfinite failure, finite new
working quantities and sum(w)=death count within1e-8 (software numerical
identity check, not a model-selection/adoption threshold). Then fit only the
original full25k cell7 with seed42,144 TCGA patients, original fixed500/5 caps
and every M1 setting except arithmetic. Observe outer predictor ranges without
changing fit arguments. Preserve any failure/cap and saved posterior locally.

Report the terminal row with original failed25k, original capped10k and frozen
joint/expression benchmark rows, labelled different molecular inputs. Record
training C with original risk orientation (constant risk remains NA), stable
logPL, credible programs under the original positive-SD rule, retained count,
convergence, iterations, runtime and all warnings/errors. No external outcome.
Numerical success means getting past the identified arithmetic failure with
finite quantities, not satisfying every scientific goal. No model adoption
or automatic larger panel follows from that alone; remaining failure determines
next diagnosis. Do not silently extend caps or reduce feature count.

Seven focused checks pass after RED0/5 then GREEN5/5 and additional GREEN7/7:
tied-time hand algebra; extreme finite predictors; original agreement/shift
identities; numerical score derivative/no-event cases; default/off full-fit
identity; opt-in objective propagation; exact protected-base default identity.
The full suite must pass and this design be committed before the captured
real-data point or case is evaluated. Runner: run_logspace_cpg_case.R.

Task5-M3 preregistration checkpoint: fresh full suite684 passed,0 failed;
seven focused arithmetic tests pass, including default fit identity against
feature/supervised-F and actual objective propagation. No real-data captured-
point evaluation or new25k fit has run before this commit. M1's frozen input
and remaining source hashes must match; the two arithmetic-dispatch sources
have explicit new fingerprints, with unchanged default behavior verified.

Task5-M3 captured-point check passes after73c4f0b. Original arithmetic has34
nonfinite working entries (17 weights and17 numerators), undefined logPL and
weight total; log-space arithmetic has0 nonfinite working entries, finite
logPL -311554.982429466 and sum(w)=74.9999999999582 against75 deaths.
This fixes the diagnosed arithmetic failure at that exact saved predictor.
The original data/design/source identities pass except the two explicitly
updated opt-in dispatcher sources. Fresh full suite684 passed,0 failed.

The full25k same-case fit is live (exec session99846); it has passed outer6
and reached53 with finite predictors, but the predictor range continues
expanding. This is not yet a terminal/converged fit. No early stop, altered
cap, model tuning or extra count cell is introduced. Do not edit its script,
core fitter/helpers, predictor or new log-space kernel while it runs. A
later terminal result must supersede this live checkpoint. Only the completed
captured-point CSV is committed now; progress.csv remains live/uncommitted.

## Task5-A1: provisional saved CpG-count agreement (prospective)

Andrew requests loading correlations across CpG counts. After M3 terminates
without an execution error and saves its posterior, compare the original10k
methylation-only fit to the new25k log-space fit on the same144 patients and
common10000 probes. Statistical formulation and scientific controls match,
but numerical arithmetic differs; original10k is capped. Label this a
provisional saved-fit comparison, not a complete converged count curve or a
pure test of floating-point-path effects. No new fit, C, external outcome,
feature count/weight selection, correlation threshold or biological label.

Use the already tested multimodal_feature_agreement(): greedy non-reused
absolute activity matching, signed common-CpG loading correlations, complete
activity/loading/projection matrices, risk correlation and original ambiguity
margins. Retain dead/undefined/unmatched cases. Every pair records both counts,
arithmetic choices, convergence and iterations. Companion terminal table
preserves original failed/capped and frozen benchmark context without rescoring.

Success is accurate alignment on identical patient order and common probe
IDs, with unchanged input fingerprints; it is not a minimum correlation.
Wait for the SAME live M3 process to finish; this script never starts a fit.
Missing/errored M3 output stops the comparison and remains unavailable.
Runner: results/multimodal_real/compare_cpg_count_programs.R. No new helper:
reuse the existing tested matcher and typed terminal reader. Driver syntax
parses; full suite must pass before this prospective commit and any execution.

Task5-A1 preregistration verification: fresh full suite684 passed,0 failed;
new driver parses and reuses existing tested matching/typed terminal helpers.
M3 is still live, so no saved25k comparison has executed before this commit.
No loaded scientific source was edited. Only post-terminal characterization
is prepared; no extra count fit or altered stopping rule is authorized here.


### Task5-M3 terminal result and Task5-A1 agreement: regrouping checkpoint

The SAME process99846 exits0 at its unchanged500 cap. Stable arithmetic
passes the identified numerical failure but scientific convergence FAILS.
No warnings/errors; runtime2660.496s (44.3min). Full-training25k C=.983853984,
logPL=-40176.962256, riskSD39086.312543, credible7/retained7. Final relative
eta/reconstruction changes=.005891900/.06215805 versus tol1e-4. Predictor
range at the start of outer500 is312267.6–520103.6; logPL worsens in178/499
outer transitions. LogPL alone need not be monotone in joint fitting; this
observation does not establish a cause. High training C with these extreme,
unconverged estimates is NOT a predictive gain or meaningful discovery.
Saved terminal history is an aggregate export, not another experiment.

Benchmark context (same144 TCGA training patients; different molecular inputs):

| Source | Genes | CpGs | Training C | Credible | Convergence |
|---|---:|---:|---:|---:|---|
| Frozen joint |3000|10000|.637768|1|No,500 cap|
| Frozen expression-only |3000|0|.643559|1|No,500 cap|
| Original methylation-only |0|10000|.612671|0|No,500 cap|
| Original methylation-only |0|25000|NA|NA|Original numeric error|
| Stable-arithmetic same case |0|25000|.983854|7|No,500 cap|

A1 executes only after authoritative M3 termination, exits0 and verifies
unchanged inputs. Same144 patients/common10000 probes; all7 activity pairs
match identical indices. Both fits are capped;25k arithmetic differs.

| Program | Activity r | Common-CpG loading r |
|---:|---:|---:|
|1|.982335|.945217|
|2|.877731|.921874|
|3|.968273|.925401|
|4|.512932|.118295|
|5|.764353|.038005|
|6|.234632|-.086562|
|7|.940994|.922771|

Risk r=.244887983. Accurate comparison succeeds; no minimum correlation was
specified and no stability/adoption criterion is invented. Complete matrices,
matching margins and convergence/arithmetic labels preserve weak matches.
This is provisional saved-fit agreement, not a clean converged count curve.
No new fitting, CV, external scoring, biology transfer or feature selection.
Outputs: results/multimodal_real/outputs/feature_sensitivity/logspace_case/
(case.csv,results_with_benchmark.csv,input_hashes.csv,progress.csv,
terminal_history.csv; patient-level fit.rds ignored) and cpg_count_agreement/
(program_pairs.csv, full matrices, risk_agreement.csv, input hashes,
interpretation.txt and companion benchmark-context table).

**North-star assessment and next decision.** Full-range expression24/24 fits
converge, full CpG descriptive inventory and exact imputation reconstruction
are complete, and the larger-CpG numeric crash is diagnosed/repaired opt-in.
These are concrete advances. A converged, defensible survival-supervised
replacement is NOT established; benchmark Single retains alpha_F=0.
Pruning/rank adoption fails; multimodal incremental survival/biological value
is unproven; CpG/joint CV curves, filters and final allowed external report
remain open. Task3 is explicitly deferred; Task6 optional clean rerun is unrun;
Tasks0/4/7 completed. Earlier selected supervised Single external NI FAILS
(lower95% delta=-.031708 below-.02), contrary to the stale goal description.
The unchanged benchmark remains the current best state.

Andrew explicitly requests pausing after this report/commit. Start no further
fit. Recommend reviewing working-step stability and prior/objective consistency
from saved states before any larger-dimensional panel; numeric stabilization
cannot guarantee an improving variational trajectory. No extra model remedy,
weight, damping, cap or criterion change is authorized by this recommendation.
Both presentation documents incorporate the bounded findings without claiming
adoption. Fresh full suite684 passed,0 failed; snapshot10/10 SHA256 pass.

## Task2-6: complete working-cycle observation (prospective, 2026-10-16)

Andrew approved the bounded observer proposed in the current handoff on
2026-10-16 ("ok proceed"). This is an explicitly approved diagnostic
extension after the interim review, not a remedy rung or an adoption attempt.

Hypothesis: the late Single oscillation can be localized to frozen-working
posterior/prior changes versus refresh, after accounting for complete density
information. Exact single change: reversible process-local observation only.
All original function results and fit arguments remain unchanged.

Fixed arms: saved profiled Task2-4 cell021 versus one observer-enabled replay
of the same Single seed20261026/noise.25, n400/validation120,p50,K7, original
framework per-factor Normal beta, point-Laplace L/F, profile TRUE,w_S1,
no supervised start/pruning, original300 cap/ELBO rule. Use existing
make_testbed() and fixed_prior_controls(); no new bed, patient data or external
score. Freeze source/reference hashes before replay. Runner:
`Rscript results/benchmark_sim/run_working_cycle_audit.R`.

Observe posterior formation, prior refits, tau, canonicalization and working
refresh separately. Reconstruct mixed-measure entropy from the incoming prior,
actual A/B, native moments and actual normalizers, not moments alone. Include
the anchor constant, profiled full projection uncertainty and L/F/beta KL.
Record unevaluated initialization coverage and incompatible support as such.
L/beta priors are not carried through canonicalization by the fitter: retain
their transformed copies as explicit mathematical references, never claim
they are actual implemented carried priors. The F prior is carried. This
distinction may block certification of a common implemented objective.

Validity: exact ENTIRE saved-fit/history identity, unchanged hashes, complete
late50-cycle density coverage, native/ledger moments within1e-12, all warnings
and errors retained. Anchored-quadratic/KL software comparisons use existing
1e-8 quadrature and1e-12 unit tolerances; analytical/native slab comparisons
retain1e-7. Finite reference-objective losses below−1e-8 are descriptive
transition flags, not a changed convergence/adoption threshold. Infinite
transitions are not subtracted. No diagnostic replaces the original monitor.

The original scientific gates all stand: recovery>=16/20 per noise, false
active<=reference+.5, universal model-specific convergence, median rank3
when rank adoption is considered, real nonconstant risk/credible positive-SD
coefficient, five finite matched CV pairs with mean delta>=minus pairedSE,
and the eventual lower95% external deltaC limit>−.02. This diagnostic cannot
pass those gates. Reference C=NA stays undefined; no external selection.

Stop after this one replay. Identity/density/coverage failure blocks
interpretation, with no retry, additional arm or silent repair. A within-step
loss motivates derivation review; a prior-step loss motivates consistency
review; refresh-only losses motivate working-step review, not an automatic
damping constant. None proves the cause of multimodal/M3 instability. Return
to Andrew before implementing any remedy or starting another panel.

Detailed rows remain ignored in `data/round2_working_cycle_seed26.rds`;
only compact iteration/transition summaries, identity, hashes, warnings and
interpretation enter `outputs/round2/working_cycle_seed26/`. Local serial,
minutes and approximately1GB; no nested parallelism/HPC submission. Existing
tests remain required, including default identity against the protected base.
Seven new fixtures were RED0/7 then GREEN7/7, including full observer-off/on
fit identity, independent dense covariance, mixed KL quadrature, support,
units and the actual F-update A/B. Full suite must pass and this entry/code
must be committed before scientific replay. No replay has run at this entry.
Fresh full suite691 passed,0 failed before the prospective commit. Reference
cell021 SHA256 is `5b83bf02f24603e9be1ebc337b7cb3f9beba9bf53d7c2a0458885d429132b820`;
unchanged Single fitter SHA256 is `9ee9fb0eb824bba4cae94a617dafa13689c2b029c0539904f5eb47a6383a4e89`;
unchanged modular F-update SHA256 is `e8d5986ffdcf6c0e2955be177278d989f3355ff9ecf90d9145ab2837704eb43c`.

Task2-6 outcome: the one replay after88df7d3 completed in42.345s with zero
warnings, exact entire-fit identity,20700 diagnostic rows and complete late50
coverage; maximum native/ledger moment gap2.22e-16. The scientific fit remains
unconverged at300. Post-run review found the observer's expected reconstruction
residual omitted between-program mean cross-products. Its one-program
objective fixture did not exercise that term. New Cycle-T4b failed by.0064,
then passed with the corrected observer expression. All8 focused tests pass.
The original telemetry/summaries are preserved and marked INVALID for full
objective/ascent interpretation in VALIDITY.md. No posterior-step loss counts
are evidence of a fitter defect. No model source or fit output changed.
Follow the no-retry stop: no corrected replay without Andrew's separate
decision and prospective registration/commit. Detailed rows remain ignored;
compact outputs include the validity warning. The book must report this
limitation rather than advertise a completed mathematical diagnosis.
Corrective software verification: Cycle-T4b RED with.0064 discrepancy, then
all8 focused tests GREEN; fresh full suite692 passed,0 failed. No second
scientific replay has run. Shared fitter/update sources remain unchanged.

## Task2-7: corrected complete-cycle observer (prospective, 2026-10-16)

Andrew explicitly approves "one corrected replay" after the Task2-6
observer error was disclosed. This is a separate diagnostic attempt; the
invalid Task2-6 outputs are preserved, not overwritten or reclassified.

Hypothesis, fixed arms, controls, distribution coverage and scientific gates
are exactly Task2-6's. The one analytical correction is the observer-only
Gaussian expectation: (Y−EL EFᵀ)²+EL2 EF2ᵀ−(EL²)(EF²)ᵀ. This restores the
between-program mean cross-products that were absent from its first
objective summary. No model function, prior, initialization, curvature,
scale, likelihood, stopping rule, data, seed or test bed changes.

Repeat ONLY saved Single profiled cell021, seed20261026/noise.25, n400 plus
120 simulated validation,p50,K7, per-factor Normal beta, point-Laplace L/F,
profile TRUE,w_S1,no start/pruning, original300 cap and ELBO rule. Saved
reference SHA256 remains5b83bf02f24603e9be1ebc337b7cb3f9beba9bf53d7c2a0458885d429132b820.
Use a fixed corrected mode in the same runner, with fresh
`outputs/round2/working_cycle_seed26_corrected/` and ignored
`data/round2_working_cycle_seed26_corrected.rds`. Existing paths refuse reuse.
Freeze all source hashes immediately before execution, as in Task2-6.

Validity still requires exact ENTIRE saved-fit/history identity, unchanged
hashes, complete last50 coverage and native moment agreement<=1e-12. Preserve
all errors/warnings/nonfinite components. Current L/beta reference priors
remain distinct from implemented carried priors: a finite reference objective
does not certify a common implemented variational target. Use the same
1e-8 descriptive finite-transition tolerance; all original scientific
recovery/false-positive/model-convergence/rank/CV/credible/external gates
remain unchanged and cannot be passed by this diagnostic.

Required before the prospective commit: the independent multi-program
reconstruction fixture (RED.0064, then GREEN), all eight previous density,
algebra and identity fixtures, driver mode/path isolation checks, and the
fresh full suite including protected-base default identity. Commit before
`Rscript results/benchmark_sim/run_working_cycle_audit.R corrected`.
Serial local, minutes, approximately1GB; no new parallelism/HPC submission.

Stop after this one replay. Failure of identity, density, coverage or
source checks blocks interpretation; no automatic retry or new case. Report
which transitions lose the independently evaluated reference objective,
distinguishing joint EB prior/posterior changes from isolated fixed-prior
coordinates. Do not turn a marginal empirical-Bayes block's intermediate
fixed-q prior loss into proof its joint update is wrong. No numerical or
scientific remedy follows automatically. Update the October16 meeting
chapter/report with the actual outcome before the final Pages refresh.
Task2-7 preregistration verification: path checks RED0/2 then GREEN2/2;
all8 density/objective checks pass, including the independent two-program
reconstruction regression. Fresh full suite694 passed,0 failed. No Task2-7
scientific replay has run before this commit.

Task2-7 outcome afterc94c182: exit0,42.867s, zero warnings; entire saved fit
and all18 component/history checks identical, source/input hashes unchanged.
All20700 observations retained locally; last50 coverage complete, maximum
native/ledger moment gap2.22e-16. Original fit still fails convergence at300.
Safe corrected summaries are in outputs/round2/working_cycle_seed26_corrected/.
The original invalid attempt is preserved separately.

Late50 finite comparisons: F/L/beta posterior updates each0/350 decreases;
F-prior refit50/350 (minimum−.0253224), working refresh18/50 (minimum−.00206559),
canonicalization0/50 and tau0/50, at the registered1e-8 descriptive tolerance.
Do not infer only refresh is responsible, a mixing weight is needed, or the
fixed-prior F coordinate is faulty. Joint L prior+posterior differences
include17/350 decreases (minimum−1.09106); joint beta16/350 (minimum−1.13e-8,
near tolerance). Their optimizer/density/reference-prior interpretation is
unresolved; isolated prior-step loss is not a joint EB failure by itself.
VALIDITY.md preserves these limitations and the exact finite comparison counts.

Recommendation: derive/review a prior-consistent fixed-q F-prior EM step
and coherent KL before damping/weights, subject to a separate decision and
prospective single-change design. L/beta reference priors still do not certify
a common implemented objective. No remedy is implemented, no external data
scored and no model criterion/default changes. Stop at this result and refresh
the authorized meeting account. Latest full suite694 passed,0 failed.
Crosscheck against the existing Task2-5 F-prior trace:2100 keys identical,
2074 finite prior-density changes agree within3.64e-12. The earlier
native/analytic probability gap6.66e-16 is reused on the identical saved
trajectory, not relabelled a new probability test of all L/beta densities.
Joint-block summaries compare pre_L/pre_beta with the corresponding
posterior rows at identical iteration/factor keys, retaining nonfinite cases.


## Task2-8 — Fixed-q loading-prior implementation; scientific evaluation unrun

2026-10-16: Andrew authorized proceeding with the recommended consistency
repair and current report/book/manuscript updates. Implement only the
point-Laplace F-prior maximizer at fixed q plus its necessary KL correction,
opt-in loading_prior_update="fixed_q_em". Historical remains the default;
no posterior-sweep kernel, cap, test bed, benchmark, threshold, preprocessing
or external restriction changes. Unsupported damping/pruning/shared-beta
combinations fail loudly. No new scientific fit in this session.

The complete derivation, supported controls,12 focused fixtures, numerical
limits and teach-back are in 2026-10-16-round2-fixed-q-loading-prior-proposal.md.
Tests observed RED before implementation, then GREEN; the full suite passes
706/0 including protected-base default identity. The same-sweep regression
requires entire EF/EF2/EZ/VZ/details equality; quadrature independently tests
E|F| and mixed-measure KL. Boundary/no-information/no-spike, scale invariance,
missing normalizer failure and actual caller forwarding are covered.

Independent kernel integration also finds E|F| error3.54e-5 near the existing
h=8.01 asymptotic branch (A=1/8.01²,B=0,pi=1,rate=1); at h=32 error6.35e-10.
No tail arithmetic is changed here. Algebraic prior maximization does not
prove exact numerical density bookkeeping or global algorithm ascent.
This known approximation must be checked on future actual diagnostic states.

Prospective next scientific check: same saved profiled Single cell021 versus
one new candidate, exact single change fixed_q_em, original seed20261026,
noise.25,n400/120,p50,K7,Normal beta,no supervised start/pruning,w_S1,
profileTRUE,original300 cap/ELBO rule. Reference SHA256 and all original
adoption criteria are in the proposal. The reference is reused, not rerun.
This entry is preparation, not execution authorization: a fixed fresh-path
driver/source hashes/final registration commit are required before running.
Stop after that one case, preserve failures, no retry or automatic expansion.
No real/external outcome is used and no method is adopted.

Additional engine verification exposed the pre-existing named-scalar
point-Laplace posterior lookup error in the R fallback. A separate regression
fails RED with `weights[["pos"]]` out of bounds; stripping A/B scalar names
restores identical named/unnamed results. Both engine fixture runs pass after
the metadata fix. Values, posterior formulas and C++ kernel are unchanged.


## Task2-9 — One fixed-q loading-prior mechanism case (prospective)

2026-10-16: Andrew requests completing advisor/narrative preparation and the
bookkeeping audit, then continuing the methodological plan. Resume only the
one-case comparison already specified in 2026-10-16-round2-fixed-q-loading-prior-proposal.md.
Commit this driver/design before execution; no fit has run at registration.

Exact candidate: run_fixed_q_loading_case.R, no CLI alternatives. Original
profiled Single cell021 test bed seed20261026,noise.25,n400training/120simulated
validation,p50,K7,point-Laplace L/F,per-program Normal beta,w_S1,profileTRUE,
no supervised start/pruning, original300 cap/ELBO tolerance. Sole change:
loading_prior_update="fixed_q_em", including its necessary KL correction.
Reuse saved reference without refitting, SHA256
5b83bf02f24603e9be1ebc337b7cb3f9beba9bf53d7c2a0458885d429132b820.
No real or external data, new weight, preprocessing, bed/default or criterion.

Observe actual returned prior gains/KL without changing update outputs.
Retain four predetermined scalar states: first coordinate of the first informative non-point-prior
block; last coordinate of the last such block; closest positive/negative
standardized slab location to h=-8 across all observed coordinates; largest
|B|/sqrt(A). Independently integrate these posteriors on rescaled half-lines,
report native mean/second/normalizer discrepancies. This selection is a
numerical stress check, not model selection or exhaustive density validation.
The known tail approximation remains; unresolved accuracy blocks claims of
exact density consistency/global ascent. No new accuracy tolerance replaces
any scientific rule. Existing1e-8 observer tolerance only describes finite
local prior-gain losses. Report original recovery/sign/.7 rule, credibility,
false-program count, validation C, native convergence/cap and terminal norms.
One seed cannot meet an adoption or recovery-rate criterion.

Required tests: sole-control equality, independent mixed-density quadrature,
known tail-error detection, recovery/sign/false-program reporting, full suite
and protected-base identity. Source/reference hashes must remain identical
through execution. Fresh fixed output only:
results/benchmark_sim/outputs/round2/fixed_q_seed26/; full fit ignored at
data/round2_fixed_q_seed26.rds, detailed telemetry ignored under outputs.
Commit compact comparison/prior-summary/four-density-check/provenance only.
Serial local, minutes, ~1GB; no nested workers or HPC submission.

All original future validation gates remain:80 simulations,20 seeds/model/noise,
>=16/20 recovery at each noise, false programs<=reference+.5, every fit
converged without runaway; original five-finite-pair CV rule and undefined
reference C; credible/nonconstant training risk; original rank and final
external lower95% deltaC>-.02 gate. No new adoption panel or external scoring.

Stopping: one candidate execution only. On error, nonfinite posterior/KL,
negative local gain beyond registered numerical tolerance, hash mismatch or
unresolved density accuracy, retain failure and stop interpretation; no retry
or automatic second remedy/panel. Even if locally valid, stop at this one
case and report the remaining scientific uncertainty. Do not edit running
script/helpers. Command after prospective commit:
Rscript results/benchmark_sim/run_fixed_q_loading_case.R

Task2-9 registration verification: four new checks were RED before the
case helpers existed, then GREEN. Fresh full suite710 passed/0 failed in
104.22s, including protected-base identity. All108 local book links resolve;
the2-page advisor guide and overview-first44-page write-up render. No
candidate fit/output exists before this registration commit.


Task2-9 terminal outcome after02a658a: exit0,2.659s,no warnings, source/reference
hashes unchanged. Native ELBO stopping at10 versus reference300 cap; however
existing outputs_converged is FALSE, max relative LF/eta change.01914876
versus1e-4. Last ELBO relative change9.997123e-6 versus1e-5. Preserve both
native success and unsettled outputs; no rule was changed. Candidate monitor
has3 decreases. The reference's output change is.105693 with98 monitor decreases.

Both recover the planted program (candidate|r|.894630/reference.895639),
2 credible/1 false-active programs each. Simulated validation C.756846 versus
.753722 is not a demonstrated gain. All67 observed prior helper calls have
finite KL and nonnegative recorded gains. Four selected independent density
checks have maximum mean/second/normalizer errors5.55e-17/1.39e-17/7.06e-14.
These selected checks do not certify all states or a common implemented ELBO.
The established tail approximation remains a general numerical limitation.

Saved-history postprocessing (no refit) adds stopping_checks.csv from
history$delta_elbo_rel/output_change/elbo_converged/outputs_converged and
counts negative monitor increments. See fixed_q_seed26/VALIDITY.md. Full fit
and telemetry remain ignored; no new long CSV. Stop under the one-case rule.
Do not expand on the strength of10 iterations. Next recommendation: review
stopping/objective consistency before a panel, retaining original gates.

Final software/report checks after Task2-9: full suite710/0 in106.49s,
all10 benchmark hashes match, rendered write-up/meeting/evidence/book outputs.
No retry or panel follows. Detailed run objects stay ignored.

## 2026-10-30 — Supervision decision test, attempt S-1 (registered before execution)

**Question.** Do the normalized projection, nonnegative priors, bounded β prior,
hybrid start and damped sequential F messages jointly improve program recovery?

**Fixed design.** Ten paired seeds (1–10), n=400 training and 120 independent
synthetic validation patients, p∈{50,2000}, planted raw centered variance share
∈{0.0025,0.01,0.05}; K=7; 300 sweeps, tolerance 1e-5. Extend the calibrated A1
bed (noise .25, coefficient 3.3). Rescale the third activity to each variance
share and regenerate expression-only survival outcomes (the original generator
also included methylation). Feature offsets preserve Gaussian noise and ensure
nonnegative inputs; center only in the Cox projection. Report actual shares.
This design differs from the signed A1 input and is required by the new prior.

**Arms.** Unsupervised new engine (γ=0), three fixed γ values targeting median
F survival precision share 0.05, 0.2, 0.5 at the paired unsupervised fit, canonical
historical fitter w_S=1 with point-Laplace priors, and five-fold training-CV Cox
lasso at lambda.min. Calibrate γ once from the untempered two-step reference,
including the fixed ρ=.2 damping in the denominator. Do not update γ during
fitting. The common median is over genes and factors, not an oracle match.
No real or external cohort is used for any choice.

**Metrics.** A1 recovered-active: loading |r|≥.7, coefficient of correct sign,
and |Eβ|≥1.96 posterior SD. False-active counts every significant unmatched
factor (including all factors when no loading match reaches .7). Failed fits
remain non-converged, unrecovered, with seven false-active programs. Count
undefined validation C separately. Save each fit, all sweep traces, warnings,
errors, inactive factors and each arm's γ. Lasso is a prediction ceiling;
its loading coefficient correlation is descriptive, without a factor-count gate.

**Gate S, unchanged.** At p=2000 a single share-target arm must exceed γ=0
recovery by at least 3 of 10 datasets in at least two variance cells, with mean
false-active ≤1 and ≥90% convergence. Apply the false-active and convergence
requirements in each of those qualifying cells (the conservative interpretation).
No criterion will be edited after results. Only a pass permits real training CV.
If passed, run paired one-at-a-time ablations removing the hybrid start, damping,
and β bound at the winning target. If failed, diagnose saved sweep trajectories
before registering another numbered attempt. Original results remain immutable.

S-1 launch note: the first sandboxed launch could not open a local server
socket, before worker creation or any fit. Reran the identical registered
command with local-socket permission. No statistical result came from the
failed launch. Focused tests exposed and repaired a residual-variance matrix
expression and undefined dead-prior pseudo-observations before launch; the
regression fixtures are retained. These did not change the registered arms.

## 2026-10-30 — Supervision decision test, attempt S-2 (registered before execution)

**Diagnosis from S-1.** Dead factor columns had A_R=0 while the finite floor in
projection scaling produced a nonzero A_S. The common median over all genes
and factors was then undefined when most columns were dead. Those datasets
saved the unsupervised checkpoint but could not start their supervised arms.
This is a calibration error, not evidence that supervision works or fails.
Original checkpoints and task errors remain under attempt1. Report their
counts alongside S-2; missing arms cannot be treated as converged or recovered.

**Single correction.** Compute the median share over live factors only, defined
by positive loading norm and positive activity second moments. Solve the
median-share equation numerically in log γ, rather than commuting the median
through an odds transformation. A regression test excludes dead columns and
asserts the attained target. This changes no fitting update or outcome metric.

**Arms and gate.** Repeat all S-1 paired seeds, dimensions, variance cells,
controls and six arms under attempt2, with the corrected calibration only.
The original Gate S is unchanged: a single target at p=2000 must improve
recovery by ≥3/10 in at least two variance cells, each with mean false-active
≤1 and ≥90% convergence. No external cohort is accessed. S-1 is retained as
a failed execution and is not pooled into S-2.

## 2026-10-30 — Supervision decision test, attempt S-3 (registered before execution)

**Diagnoses from S-2 and small reproductions.** Strong messages produce
pseudo-observations around 10^9 with SE around 10^6. In a reproduced factor,
ebnm's returned second moment loses the slab variance, while the compiled
sequential posterior retains it. Another reproduced all-zero pseudo-vector
with precision above 10^22 yields a slightly negative KL from optimizer
round-off. A fixed failing message is saved as a regression fixture. Four
paired damping diagnostics (ρ=.2,.02,.002,.0002 at the same γ) all fail,
through posterior disagreement, marginal-likelihood optimization, or KL.
Thus damping alone has not repaired the model.

**Additional comparison defect.** The γ=0 reference inherited the Cox-score
initialization, so it was not a strictly unsupervised factorization. A new test
fails when its loadings depend on enabling that start. Force the start off
when γ=0; its subsequent Cox fit remains allowed. S-1/S-2 cannot establish a
clean comparison with an unsupervised reference and are retained separately.

**Corrections.** Normalize each ebnm problem by its median pseudo-SE and map
posterior moments and prior scales back; KL is invariant under this map.
Require agreement of both first and second loading moments with the compiled
sweep. Numerical failures return the last coherent state, a failure flag,
failing sweep and message, and all completed sweep traces. They cannot be
reported as convergence. Use ρ=.02 for the revised supervised arms, retaining
the γ values calibrated with the original .2 denominator; this deliberately
reduces their effective F messages tenfold without reducing β's likelihood
weight. Report the attained shares rather than calling them target matches.

**Design and gate.** Repeat the full S-1 grid and six arms with these corrections
under attempt3. Ten paired seeds per dimension and variance cell. Keep Gate S
exactly unchanged, including the false-active and convergence requirements.
This is a numerical-stability attempt, not a relaxation of the scientific gate.
The prior family and slab bounds are unchanged. No external data are accessed.

S-1 completion: the original driver exited after writing all dataset task
statuses. Calibration failed for most datasets; the aggregator retains every
missing arm in the registered denominator. Exact counts are saved in
`attempt1/counts.csv`, with task failures in `task_status.txt`; Gate S was not
reached as a valid full comparison. No real training CV was run from S-1.

## 2026-10-30 — Supervision decision test, attempt S-4 (registered before execution)

**Independent numerical diagnosis.** Direct quadrature of the saved synthetic
pseudo-message confirms a posterior variance near 8.54 while the ebnm moment
implies approximately zero. The compiled approximation retains the variance
but has smaller cancellation error too. The reference integral cancels the
common N(x;0,s²) term before integration. This supplies a diagnosed correction,
not a new prior or a statistical tuning choice.

**Correction and explicit deviation.** Keep ebnm's marginal-likelihood prior
fit, but evaluate point-exponential posterior moments and KL with a stable
closed form at that exact fitted prior and those exact pseudo-messages. Let
I=∫λ exp((B−λ)θ−Aθ²/2)dθ and N=1−π+πI. Then
KL=B Eθ−A Eθ²/2−log N. This is algebraically the same EBNM posterior and KL,
but deliberately departs from extracting unreliable posterior moments and KL
unchanged from ebnm's returned numerical values. Use a separate opt-in compiled
kernel; do not change the shared historical kernel. Independent quadrature
checks both weak and moderate messages. The stable gene sweep uses the same
coupling and damping as before.

A second saved fixture reproduces bounded β optimizer failure at a constrained
boundary. If L-BFGS-B fails, profile over the slab proportion and search log SD
within the same permitted bounds. This keeps the same marginal-likelihood
problem; it does not change the prior family, its bounds or γ. Emit a warning
whenever the fallback is used and retain it with the fit. If it fails, return
a numerical failure. Tests reproduce the original error and verify a bounded
solution whose likelihood beats the allowed starting prior.

**Arms and gate.** Repeat the complete paired grid from S-3 under attempt4,
with ρ=.02 and γ calibrated using .2 as before. Keep all six arms, ten seeds,
feature counts, variance cells and Gate S unchanged. Keep every earlier
attempt separately, including errors and missing records. This tests whether
numerically faithful updates repair the observed failure; it makes no claim
in advance that they solve recovery, false activity or convergence. No real
or external validation data enter this test.

Diagnostic follow-up (no arm or criterion change): completed checkpoints remain
unchanged. Later diagnostics exclude dead columns from precision-share traces
and retain factor-specific coefficients and norms. The original aggregate
trace medians included artificial scale floors for dead columns and must not
be interpreted as meaningful survival precision. Final-state matched-factor
and live-factor shares are recomputed in derived metrics from each saved state;
they are explicitly distinguished from the original sweep trace. This affects
no recovery, false-active, convergence or gate verdict. Configured K, alpha,
iteration cap, tolerance and fold count are read from globals rather than
restated as fitting defaults; values are unchanged for these registrations.

A full-suite run after adding quadrature tests exposed seven failures because
a test assigned to the global mathematical constant pi. The test is isolated
in a local environment and an assertion checks that pi remains unchanged.
An intermediate edit to that isolation had an unmatched parenthesis; it was
caught on loading and corrected before the final acceptance run. Neither
failure occurred in a simulation worker or changed any registered result.

S-2 and S-3 completion: all 360 registered records in each attempt were
checkpointed. S-2 has 149 errored fits and 161 non-converged records; S-3 has
155 numerical-failure records and 161 non-converged records. Their exact
summaries and unchanged gate verdicts are saved separately. S-3 retains finite
partial-state validation predictions even for numerical failures; this does
not turn them into successful fits. Neither attempt passes Gate S.

Both original drivers encountered a trailing parse error after saving task
statuses because their source file had been edited while the processes were
active. Cached-checkpoint driver resumes use the frozen source and rerun no
fits. This is recorded separately from model failures. The same precaution
is applied to the final driver before declaring execution complete.

## 2026-10-30 — Supervision decision test, attempt S-5 (registered before execution)

**Further diagnosis from S-4 fixed-seed traces.** A loading can survive in the
YF predictor after its activity posterior is exactly zero. Its scale then has
no reconstruction constraint, and activity RMS normalization cannot identify
that scale. The saved low-variance replay has such a loading norm above 10^9.
A second replay has positive activity second moments around 10^-22 that the
implementation skipped because its RMS was below an arbitrary threshold.
The saved table `canonicalization_diagnosis.csv` identifies the columns.
The old positive floor in projection normalization also breaks the required
scale invariance for small live loading columns; a regression fails by about
two units on a nonzero hand-calculated fixture.

**Numerical correction, same model.** Normalize every strictly positive activity
RMS, however small. When an activity is exactly zero but its loading survives,
normalize that loading to unit norm and push its prior scale forward. This
leaves reconstruction, normalized projection moments, β, its prior and KL
unchanged; independent tests check those identities. Use the exact loading
norm for every live column, with an arbitrary finite denominator only for a
truly zero column. Report survival-only loading columns explicitly. This
prevents arbitrary units from interacting with absolute precision floors.
No prior, likelihood weight or rank-selection criterion changes.

Also defer the reconstruction-only reference's coefficient warm-up until its
factorization is complete. Although its score-based start had already been
disabled, the earlier warm-up could still influence risk-based stopping.
The reference now has no outcome-dependent factor updates or stopping values;
its same untempered coefficient stage follows reconstruction. A regression
checks that its first normal-means update is an activity update, not β.

**Arms and gate.** Repeat all S-4 paired seeds, dimensions, variance cells and
six arms under attempt5, with the same reduced damping and calibration
convention. Keep the original Gate S exactly. Use one dataset per socket
work item to avoid imbalanced default chunks; RNG seeds and statistical
controls are unchanged. Preserve S-4 raw checkpoints and its failed gate.
The derived scoring audit also enforces the already registered failed-fit
penalty and removes an unintended zero-error restriction: the actual gate
requires 90% convergence, not 100%. Raw diagnostic counts are retained beside
penalized counts. These are scoring corrections to the registration, not new
thresholds, and no gate is relaxed after seeing a passing result.

## 2026-10-30 — Supervision decision test, attempt S-6 (registered before execution)

**Observed failure and stop of S-5.** A completed small-p checkpoint had a
nonzero coefficient near 4.8×10^4 but a stored variance of zero under a
nondegenerate prior. The same audit finds zero or negative subtracted
variances in S-4. These can hide false survival activity. The S-5 driver was
interrupted; socket workers finished their current checkpoints. Every saved
record is retained and every unstarted record is explicit missing data, not
a valid scientific gate. No completed fit is overwritten.

**Exact numerical correction.** Carry variances of L, F and β separately from
second moments. A tiny positive variance cannot in general be recovered from
E[θ²]−E[θ]² when the mean is large. Evaluate centered Normal/point-normal
posteriors analytically at the fitted prior. Their KL is the Bernoulli spike/
slab KL plus posterior slab probability times the conditional Normal KL.
The exponential kernel also returns its variance directly. Use sums of
nonnegative variance terms for reconstruction and prediction, including
Var(η)=Z² Var(β)+Var(Z)(β²+Var(β)), rather than subtracting huge second moments.
Second moments remain available for the update formulas, and `VBeta`, `VL`
and `VF` are the authoritative variance carriers. Priors, bounds and the
statistical objective are unchanged. Direct ebnm posterior values and its
marginal likelihood are unreliable on the saved extreme-scale reproduction;
this extends the already documented numerical evaluation exception.

Three new regression checks fail without this correction: strong point-normal
variance and KL, strong exponential variance, and a nonzero predictor variance
that would be lost by subtracting large moments. Existing moderate and
quadrature checks continue to pass. Old stored-variance failures are marked
invalid in derived gate metrics, with their raw values retained separately.

**Arms and gate.** Run the same complete six-arm grid under attempt6: ten
paired seeds, both feature counts, all three variance cells, K and controls
from globals, reduced damping .02 with the original .2 calibration denominator.
Retain S-5's canonicalization and strict reconstruction-only reference. Keep
Gate S unchanged, use one dataset per socket work item, and report raw
alongside conservative failed-fit counts. No external cohort is accessed.

### Supervision attempt 7 — correct the shared-loading simulation units (registered before running)

**Diagnosis.** Attempts 1–6 generated Cox risk using the raw loading F but
reconstructed SD-divided expression using F/SD. The recovery target F×SD
matched the generated risk in prepared coordinates, not the reconstruction
loading. Those grids remain numerical and design diagnostics; they cannot
establish the shared-loading model's recovery gate.

**Correction.** Generate risk from the unit-normalized prepared reconstruction
loading F/SD_train and use that same training direction in validation. Keep
the raw centered variance shares and all six arms, ten seeds, two feature
counts, damping .02, fixed calibration weights, and literal Gate S unchanged.
The coefficient 3.3 is now per unit normalized prepared projection; predictive
strength across attempts is consequently not directly comparable. Save the
prepared variance share separately. No fitter change from fe7064b. A unit
test checks the reconstruction and Cox directions algebraically; an exact
legacy comparison confirms old generated inputs and outcomes are unchanged.

**Decision.** Apply the original gate only to this corrected grid. Preserve
all original checkpoints, missing records, and raw/penalized diagnostics.
No external cohort scoring and no retuning the gate or choosing variance cells.


## 2026-10-30 — Supervision execution outcomes (after all registrations)

The corrected shared-loading grid completed all **360/360** fits, with
**0 raw numerical-error checkpoints**,
**0 lost-variance records**, and
**153 nonconverged fits**. **Gate S failed:** none of the
three share-target arms qualifies in the required two large-feature cells.
The original criteria are unchanged. Earlier grids are retained as numerical
and design diagnostics because their risk and reconstruction directions used
different units.

| attempt | saved | missing | task_level_errors | raw_checkpoint_errors | variance_loss_records | sweep_cap_records | nonconverged | undefined_C |
|---|---|---|---|---|---|---|---|---|
| attempt1 | 80 | 280 | 56 | 4 | 0 | 1 | 285 | 284 |
| attempt2 | 360 | 0 | 0 | 149 | 0 | 12 | 161 | 149 |
| attempt3 | 360 | 0 | 0 | 155 | 0 | 6 | 161 | 0 |
| attempt4 | 360 | 0 | 0 | 0 | 53 | 115 | 140 | 0 |
| attempt5 | 90 | 270 | NA | 0 | 4 | 22 | 293 | 270 |
| attempt6 | 360 | 0 | 0 | 0 | 0 | 129 | 129 | 0 |
| attempt7 | 360 | 0 | 0 | 0 | 0 | 153 | 153 | 0 |

Missing files, fitting exceptions, variance loss and caps are distinct and can
overlap in the conservative nonconvergence total. Task-level status is
unavailable for the deliberately interrupted fifth driver; its stop reason
and complete missing-record denominator are saved. Undefined C is counted
explicitly. Partial-state C does not establish a successful fit.

| attempt | all_zero_returned_states | nonfinite_returned_eta | inactive_factor_total | orphan_factor_total | unavailable_factor_states | warning_records | objective_decreases |
|---|---|---|---|---|---|---|---|
| attempt1 | 0 | 0 | 261 | 0 | 228 | 4 | 479 |
| attempt2 | 0 | 0 | 431 | 45 | 149 | 60 | 1325 |
| attempt3 | 0 | 0 | 882 | 302 | 0 | 60 | 2951 |
| attempt4 | 0 | 0 | 781 | 267 | 0 | 124 | 13708 |
| attempt5 | 0 | 0 | 238 | 82 | 225 | 31 | 3318 |
| attempt6 | 0 | 0 | 844 | 305 | 0 | 112 | 16600 |
| attempt7 | 0 | 0 | 823 | 293 | 0 | 145 | 16862 |

Warning-record counts are cumulative within datasets in the original driver;
they are not independent warning-event counts. Zero/nonfinite counts concern
returned states; unavailable states are explicit. Objective decreases concern
the monitored approximation and cannot be described as monotone exact ascent.

| variance | arm | recovered | baseline_recovered | recovery_gain | mean_false | converged | qualifies |
|---|---|---|---|---|---|---|---|
| 0.0025 | share0.05 | 0 | 0 | 0 | 6.8 | 2 | FALSE |
| 0.01 | share0.05 | 0 | 0 | 0 | 6.8 | 1 | FALSE |
| 0.05 | share0.05 | 0 | 1 | -1 | 7 | 1 | FALSE |
| 0.0025 | share0.2 | 0 | 0 | 0 | 7 | 0 | FALSE |
| 0.01 | share0.2 | 0 | 0 | 0 | 7 | 0 | FALSE |
| 0.05 | share0.2 | 0 | 1 | -1 | 6.8 | 1 | FALSE |
| 0.0025 | share0.5 | 0 | 0 | 0 | 7 | 0 | FALSE |
| 0.01 | share0.5 | 0 | 0 | 0 | 7 | 0 | FALSE |
| 0.05 | share0.5 | 0 | 1 | -1 | 7 | 0 | FALSE |

The exact cell and arm verdicts are in `attempt7/gate_cells.csv` and
`attempt7/gate.csv`. All fit-level failures and derived penalties are in the
attempt-specific `metrics.csv`; raw checkpoints are unchanged.

The fixed diagnostic replays match registered loading means exactly. A loading
match can coexist with a sweep cap, unmatched activity and severe distortion
of reconstruction. Feature-specific residual precisions become extremely
small on affected genes; all posterior calculations can remain finite while
joint fitting is unstable. The fixed cases are diagnostic, not extra gate
observations.

| variance | recovered | false_active | converged | decreases | largest_mean_difference | first_decrease |
|---|---|---|---|---|---|---|
| 0.0025 | FALSE | 6 | TRUE | 1 | 0 | 2 |
| 0.01 | FALSE | 4 | FALSE | 17 | 0 | 2 |
| 0.05 | TRUE | 4 | FALSE | 84 | 0 | 2 |

| variance | expected_reconstruction_loss | min_tau | max_loading_energy_fraction |
|---|---|---|---|
| 0.0025 | 0.103143039382764 | 0.00554563962473137 | 0.0148814777294625 |
| 0.01 | 939.106205910707 | 4.16326340616329e-08 | 0.999074191437772 |
| 0.05 | 453803162951241 | 8.7483777770172e-20 | 0.999999999999997 |

The fitted engine is fe7064b and corrected design is ad331c8. Diagnostic-only
changes follow in 4a0e15a and f60a6d5. The full suite passes 742/742 with
a clean exit. No external cohort was scored. Post-pass ablations and real
training CV were not run because the controlling corrected-design gate failed.
Original failures remain visible beside the corrected result; no attempts are
pooled. See the execution report and standalone problem statement for the
fixed-case trajectories, numerical repairs, deviations and next model decisions.

## 2026-10-30 — S-8 targeted mechanism screen (registered before execution)

The user approved the four-step quick diagnostic plan in chat. The controlling
registration is `2026-10-30-yfb-targeted-diagnostics-plan.md`: twelve new paired
fits (three seed-1 shared-loading cases; matched adaptive/fixed τ; native/guarded
updates), plus a fixed-design coefficient experiment. Preserve all S-7 records.
This is a mechanism screen, not a replacement or relaxation of Gate S. Priors,
K, saved γ and nominal damping remain unchanged; normalization and guard
semantics, retry budget, metrics and stopping rules are specified in the plan.
The Gaussian coefficient experiment explicitly separates posterior approximation
and likelihood tempering and is not full-Cox frequentist coverage validation.


### S-8 outcome

All twelve registered fits saved without numerical exceptions. One guarded
adaptive-noise case converges and recovers the program but has two false-active
factors. Eight fits hit the cap, three report backtrack_stalled, and zero pass
all screening conditions. Fixed precisions exactly retain the supplied vector
and prevent the matched reconstruction explosions. All guarded accepted states
preserve their specified criterion within tolerance. This does not establish
an exact normalized generative ELBO or a new full-grid gate pass.

The 800-row coefficient experiment has 50 paired responses per setting. Both
methods recover the planted coefficient in all weight-one controls; the exact
joint posterior still flags about 6.9 of seven null coefficients at the saved
large weight. No mean-field fit caps. This isolates a Gaussian working-target
tempering mechanism, not full-Cox coverage. Final full suite: 749 passed, zero
failed, clean exit; initial red checks are preserved. Source checkpoint0bf3740;
full evidence and teach-back are in the targeted findings and output README.

## 2026-11-04 — S-9: the survival-weighted YFB fit at 2,000 genes (registered before execution)

**Question.** Does `fit_ssbmf_yfb(canonicalize = TRUE, w_S)`, which recovered the planted
low-variance program at p = 50 on October 15, still recover it at p = 2,000, and does a larger or
p-scaled weight change that? The controlling registration is
`2026-11-03-survival-weight-p2000-plan.md`.

**Prior run found first.** S-7 already ran this fitter at w_S = 1 (arm `canonical_w1`, registered
in S-1 as a baseline, never reported). At p = 2,000 it recovered 10/10 in every variance cell with
10/10 converged, against 0, 0 and 1 of 10 for the unsupervised reference, but its mean
false-active was 1.0, 1.5 and 1.1. It received the nonnegative uncentered input prepared for the
new fitter, not the column-centered input this fitter is documented for, so it does not settle
the question.

**Design.** The S-7 corrected shared-loading datasets (same generator and seeds 1–10,
p ∈ {50, 2,000}, planted variance 0.25%, 1%, 5%), given to this fitter as the signed per-cohort
z-score. Arms: w_S = 0 (same-fitter reference), w_S ∈ {1, 10, 100, 1,000, 10,000}, w_S = p/50,
and the weight giving median survival share 0.2 at the w_S = 0 fit, fixed before fitting. Priors,
K, sweeps, tolerance and α as in the S-7 `canonical_w1` call. Replication: the A1 calibrated bed
(p = 50, n = 400, β₃ = 3.3, 20 seeds) at w_S = 1 must recover at least 15/20 at noise 0.25, with
per-seed differences from the saved A1 results explained.

**Metrics.** S-7/A1 recovered and false-active definitions, convergence flag, final survival
share, validation calibration slope, coverage of the projected true coefficient, validation C,
training five-fold CV C (share0.2 recalibrated in each fold), and the τ/β mechanism diagnostics.
Failed fits count as non-converged, unrecovered, seven false-active.

**Gate S, unchanged.** At p = 2,000 a single arm qualifies in at least two variance cells, each
with recovery at least 3/10 above the S-7 unsupervised reference, mean false-active ≤ 1 and ≥ 90%
convergence. Read at the best registered arm (simulation only). The CV-chosen arm per dataset is
reported beside it, not gated. The same verdict against the w_S = 0 reference is reported; the S-7
reference controls. A pass leads to real-data training CV (S3) and the null calibration check,
each registered first. A failure leads to S-10. No external or real cohort is used.

**Outcome (2026-11-04).** All 480 registered fits ran. **Gate S passes at w_S = 1**: at p = 2,000
it recovers 10/10 in each variance cell (S-7 reference 0, 0, 1), mean false-active 0.9, 0.1 and
0.0, 30/30 converged; three of three cells qualify, and the verdict is the same against w_S = 0.
Training CV picks w_S = 1 in 55 of 60 datasets, and the CV-chosen fits meet the same counts. No
other arm passes. Every arm with w_S ≥ 40 at p = 2,000 hits the 300-sweep cap with |E β| up to
26 and bounded reconstruction (the β mechanism). share0.2 calibrated to w_S ≈ 0.002–0.02 because
the w_S = 0 fit has zero coefficients. Remaining limitation: at p = 2,000 and w_S = 1 the
validation calibration slope is 1.20, 0.42 and 0.18, and no interval covers β*. S-10 is not run
because raising survival's share made calibration worse in this grid. Tempering calibration
(SafeBayes, Holmes–Walker) is the named follow-up. Replication: 18/20 and 19/20 with the same
recovered seeds as A1; per-seed sweep differences come from the `compute_ebnm_kl` normalizer fix
committed after A1 and were reproduced by restoring the old function. Findings:
`docs/findings/2026-11-04-survival-weight-p2000-findings.md`.

## 2026-11-04 — S-11: the survival-weighted YFB fit on the real training data (registered before execution)

**Why.** S-9 passed Gate S at w_S = 1, and the 2026-11-04 decision sends a working simulation
result to real data. Full registration: `docs/plans/2026-11-04-supervised-real-data-plan.md`.

**Fixed model.** The S-9 call, `fit_ssbmf_yfb(canonicalize = TRUE, w_S = 1)`, with the same fitter
at w_S = 0 as the unsupervised-loadings comparison. Training patients only (TCGA_PAAD, CPTAC),
single log, per-cohort z-scores of all shared genes, five folds stratified by cohort × event
(seed 2026).

**Parts.** (1) Step S3 and the feature-set-size curve: nested outcome-free mean/variance sets from
the D4 size to all shared genes; preferred size is the smallest within one SE of the all-genes
mean fold C whose all-patient fit matches every survival-active all-genes program at |r| ≥ 0.7.
(2) Survival screening: U(N) versus a fold-internal stratified Cox screen S(N) of the D4 genes,
N ∈ {250, 500, 1,000}, at w_S = 1 and 0, paired differences reported. (3) Null check: the S-7
datasets with permuted training outcomes at w_S = 1; mean false-active at most 1 per cell.
No external cohort is used; one external scoring of the fixed model follows Andrew's review.

**S-11 outcome (2026-11-04).** All 144 real-data fits and 60 null fits ran. At D4 (2,218 genes)
the w_S = 1 fit has training CV C 0.663 (SE 0.024) and three survival-active programs. The
w_S = 0 arm has β = 0 by construction (w_S also weights the β update under canonicalize), so the
registered comparison was replaced by w_S = 0 loadings followed by Cox, added after registration:
C 0.652, paired difference +0.011 (SE 0.005). Survival's share of the loading precision is 10⁻⁸
to 10⁻⁶ on real data. Preferred size by the registered rule: D4 for both arms. Survival screening:
S(N) − U(N) of +0.003 to +0.021, each within about one paired SE. Null check: mean false-active
0.1 to 0.5 per cell, passes. Findings: `docs/findings/2026-11-04-supervised-real-data-findings.md`.

## 2026-11-05 — S-12: one external scoring of the fixed survival-weighted YFB fit (registered before execution)

**Why.** Andrew reviewed S-11 and asked for the external scoring. Registration:
`docs/plans/2026-11-05-supervised-external-scoring-plan.md`. The saved S-11 all-patient D4 fits
(w_S = 1, and w_S = 0 loadings followed by Cox) are scored once on the five external cohorts after
per-cohort z-scoring. Orientation is frozen, and nothing is chosen from the results.

**S-12 outcome (2026-11-05).** External C of the w_S = 1 fit: 0.584, 0.537, 0.656, 0.681 and 0.644
(mean 0.620; the historical frozen YFB mean is 0.627 under the earlier pipeline). The cohort-stratified
paired difference against the two-step fit is +0.007 (95% CI −0.002 to 0.017). Calibration slopes
are 0.36 to 1.57, with Puleo at 0.99. Findings:
`docs/findings/2026-11-05-supervised-external-scoring-findings.md`.

**S-9 correction (2026-11-05, after the independent review).** The registered calibration slope was
computed with `coxph`'s default `timefix = TRUE`, which merges the extreme simulated times at
p = 2,000 (the true predictor's slope came out 0.04 to 0.27). Recomputed from the saved fits with
exact times (`recompute_s9_cal_slope.R`): the true predictor gives about 1, and w_S = 1 gives
1.04 to 1.07 at p = 50 and 1.45, 2.16 and 3.23 at p = 2,000, so the coefficients are attenuated,
not overconfident. w_S = 10 gives 0.26, 0.71 and 1.74, and w_S ≥ 100 gives 0.07 to 0.17. Gate S,
recovery, false activity and the CV choice are unchanged. The stated reason for not running S-10
is withdrawn. The runner now uses exact times.


## 2026-11-05 — S-13: survival-block-weighted objective and joint q(β) (registered before execution)

**Why.** Corrected S-9: w_S = 1 is too weak at p = 2,000 (calibration slopes 1.45–3.23), and
w_S ≥ 40 drifts: the matched program detaches from expression (survival share 1.0) and β grows
without a plateau, as for a separating predictor. Under the current objective w_S also tempers
β, so its prior loses weight as w_S grows. Registration:
`docs/plans/2026-11-05-supervision-strength-plan.md` (section "Registration").

**Arms.** A1: w_S multiplies the Cox term and KL(q(β)‖g_β) together, so β is untempered while F
sees survival at weight w_S. A2: A1 with a joint Gaussian q(β) and per-program prior variances by
type-II ML. Weights {1, 2, 5, 10, 20, 50}, chosen per dataset by five-fold CV partial
log-likelihood. Cells: S-9 p = 2,000 cells, a weak cell (oracle C ≈ 0.68), permuted nulls.
**Criteria:** Gate S (S-9 definition); median exact-times calibration slope in [0.8, 1.25] in ≥ 2
of 3 S-9 cells; ≥ 9/10 converged per cell; null mean false-active ≤ 1; weak cell reported against
the two-step fit without a threshold.

## 2026-11-05 — S-14: supervision near the detection threshold (registered before execution)

**Why.** The matched two-step fit recovers the planted program in every S-9 cell (10/10), so the
S-9 Gate S gain over the uncentered S-7 reference is not a supervision effect. A masked-program
pilot showed too-small K is not fixed by supervision; a near-threshold pilot (shares 0.05–0.1%,
two seeds) showed w_S = 1 recovering programs the two-step fit misses. Registration:
`docs/plans/2026-11-05-near-threshold-plan.md`. Arms: two-step, A1 w_S = 1 and 5, A2 w_S = 1;
shares 0.05%, 0.1%, 0.2%; strong and realistic survival; seeds 1–10. **Primary criterion:** A1 at
w_S = 1 recovers ≥ 3 more datasets than the two-step fit in ≥ 2 of 3 strong cells, with mean
false-active ≤ 1 and ≥ 9/10 converged.

## 2026-11-05 — S-14 result

**Primary criterion fails** (0 of 3 strong cells). At 0.05% A1 w_S = 1 recovers 5/10 against the
two-step fit's 0/10 but averages 2.5 false-active programs (two-step 2.8). At 0.1% the gain is 2
(10 vs 8), and at 0.2% it is 0. **Secondary passes:** paired validation C is higher in
strong datasets (+0.156, +0.041, +0.008; 29 of 30 after the two-step rerun with exact times). A1 w_S = 5 recovers more in strong cells, but its
slopes are 0.04–0.65 and it loses recovery under realistic survival. A2 matches A1. Findings:
`docs/findings/2026-11-05-near-threshold-findings.md`.

## 2026-11-05 — S-13 result

Neither arm passes every criterion. Gate S passes for A1 and A2 in 3 of 3 cells, but only against
the uncentered S-7 reference: the matched two-step fit also recovers 10/10 everywhere. The median
calibration slope at the CV-selected weight is 1.24, 1.27 and 1.45 (in band for 1 of 3 cells),
and A1's null mean false-active is 1.1 at its modal weight of 5 (A2: 0.9 at 2). CV partial
log-likelihood chooses w_S = 1–2 in the weak and 0.0025 cells, 5 at 0.01 and 10 at 0.05, never 20
or 50, where full fits stop converging. The paired C difference from the two-step fit is +0.007 or
less. A2 matches A1. **Correction:** the two-step arms of S-13 and S-14 were rerun with
`coxph(timefix = FALSE)` on the training times. The default attenuated them (S-13 slopes 1.80,
6.70, 12.74 → 1.16, 1.10, 0.96). Findings: `docs/findings/2026-11-05-supervision-strength-findings.md`.

## 2026-11-06 — S-15: real-data refit with the CV-chosen survival weight (registered before execution)

**Why.** Andrew asked for the real-data refit after reviewing S-13 and S-14. S-11 fixed w_S = 1,
at which survival supplies 10⁻⁷–10⁻⁶ of the loading precision. In S-13 the CV rule chose 1–10.
Registration: `docs/plans/2026-11-06-supervised-real-refit-plan.md`. A1 on the S-11 D4 training
matrix, weights {1, 2, 5, 10, 20, 50}, weight by CV partial log-likelihood on the S-11 folds,
nested CV for an honest C. **Adopt** w* if w* > 1, the full fit is sound, and the nested-CV C is
≥ 0.639 (S-11 w_S = 1 C minus one SE). Then do one external scoring with the S-12 procedure. False
activity is reported as contribution (standardized β, risk-variance share), not as a count.

## 2026-11-06 — KL-1: single-modality pruning cells rerun after the KL fix (registered before execution)

**Why.** Issue #6, item 1. Commit 31db892 fixed the per-patient log-normalizer in
`compute_ebnm_kl()`, which feeds the canonical fit's stopping rule and the
pruning nullcheck. The Task1-3 result (protected pruning recovers 2/20) and the
earlier finding that ordinary pruning removes the planted program predate the
fix and were never rerun. Registration:
`docs/plans/2026-11-06-kl-fix-pruning-rerun-plan.md`.

**Design.** Unchanged Task1-3 test bed and settings (seeds 20261016–20261035,
noise 0.25 and 1, n = 400, p = 50, β₃ = 3.3, point-Laplace L/F, 300 iterations,
tol 1e-5, ELBO stopping), starting K = 7 only. Arms: `alpha_F = 0` reference;
selected canonical fit unpruned; with ordinary pruning; with protected pruning.
160 fits, runner `results/benchmark_sim/run_kl_fix_pruning_rerun.R`, 4 PSOCK
workers, run from a `git archive` of the registration commit. No code change.

**Criteria (Task1-1, unchanged).** Recovery ≥ 16/20; mean false-active ≤
reference + 0.5; 20/20 ELBO-converged; median retained K = 3 for the pruning
arms. Compared with the Task1-3 K = 7 rows, on current code, so differences are
not attributed to the KL fix alone. Nothing is adopted from this run.

## 2026-11-06 — KL-1 result

160/160 fits, no errors or warnings, all ELBO-converged, no intermediate caps. Unpruned
selected fit: 17/20 and 19/20 recovered (as on October 15). Ordinary and protected pruning
are identical in every seed: 11/20 at both noise levels (October 15 protected: 2/20), median
K 7 and 6.5. Both pruning arms fail recovery and rank and pass false-active and convergence.
In 23 of 40 fits no deletion has gain ≥ 0, so nothing is pruned. When pruning does remove a
program, the planted program is lost in 14 of 15 previously recovered fits, during the
mean-only refit, as Task1-4 traced. A numerical defect decides whether pruning starts in
many fits: an empty program's β KL is computed where ebnm's point-Laplace solver is
inaccurate (s = 1e5), giving −KL ≈ +1e-6 to +1e-5 instead of 0. Failing test:
`tests/test_empty_program_kl.R` (not in the suite). No fitter change. Findings:
`docs/findings/2026-11-06-kl-fix-pruning-rerun-findings.md`.

## 2026-11-06 — S-15 result

w* = 1, so nothing is adopted and the S-11/S-12 model stands. The CV partial log-likelihood is
flat (−775.17 at w = 1 to −775.43 at w = 50). The weights chosen in the nested folds were 5, 2,
50, 1 and 10, and the nested mean C is 0.656 (SE 0.027) against 0.663 at w_S = 1. Survival's
share of the loading precision is at most 7 × 10⁻⁵ even at w_S = 50, and the loadings correlate
1.000 with the unsupervised ones. The w = 1 fold fits reproduce S-11 exactly. Findings:
`docs/findings/2026-11-06-supervised-real-refit-findings.md`.

## 2026-11-06 — KL-2: repeat the pruning comparison after the flat β fix

Registered before simulation. Repeat KL-1 with the same 160 synthetic fits,
scoring rules and rank criterion. The canonical shared-prior fitter now
returns the prior moments and zero β KL for exactly flat β likelihoods.
The deletion rule and refit initialization are unchanged. See the
[KL-2 registration](2026-11-06-flat-beta-pruning-rerun-plan.md).

**Result.** All 160 synthetic fits returned without errors or fit warnings.
At noise 0.25 and 1, unpruned recovery was 17/20 and 19/20. Each pruning arm
recovered 2/20 at both noise levels, with median retained K = 2 and 1.
Each arm hit one intermediate refit cap at noise 1, but all returned fits
converged. See the [findings](../findings/2026-11-06-flat-beta-pruning-rerun-findings.md).

## 2026-11-06 — Prompt 6 real-data comparators

[Registration](2026-11-06-real-data-comparators-plan.md). Freeze the S-11
references and fit comparators on TCGA and CPTAC. Evaluate paired differences
on common external rows with S-12 donor resampling. No external selection.

## 2026-11-06 — Prompt 7 DeSurv-style analyses

[Registration](2026-11-06-desurv-style-analyses-plan.md). Freeze training-CV
risk cutpoints and the program rule. Evaluate the fixed models and three
unsupervised ranks, audit saved synthetic fits, and run the mixed-signal
simulation with exact Cox times. No external selection.

## 2026-11-06 — Prompt 6 and Prompt 7 outcomes

The [comparator findings](../findings/2026-11-06-real-data-comparators-findings.md)
record the fixed-reference comparison and the clinical field audit. The
[DeSurv-style findings](../findings/2026-11-06-desurv-style-analyses-findings.md)
record the risk groups, program analyses, rank comparison and simulation.
The full program rule could not be checked on the saved simulation
checkpoints. Rank 40 returned scores with an iteration-limit warning.
No model or rank was adopted.

## 2026-11-12 — A: point-exponential vs point-Laplace priors on L and F (registered before execution)

Task A of the [November 9 week plan](2026-11-09-week-plan.md), as revised on
2026-11-12 (DECISIONS.md): pooled training data, no `strata_id`. Runner:
`results/benchmark_sim/run_lf_prior_comparison.R`; outputs under
`results/benchmark_sim/outputs/lf_prior_2026-11-09/`, patient-level files under `data/`.

**Arms.** Both: `fit_ssbmf_yfb(canonicalize = TRUE, w_S = 1)`, Normal β, K = 7, no
pruning, 300 sweeps, tolerance 10⁻⁵ (the working-model call). PL: z-score within cohort,
point-Laplace L and F. PE: X/sd within cohort (nonnegative), point-exponential L and F,
`center_projection = TRUE` with one pooled center. Real data adds the task F fixed arm,
"rank transform, per-gene SD scaling": within-patient ranks over the D4 genes, each gene
divided by its within-cohort SD of the ranks without centering, point-exponential,
`center_projection = TRUE`, pooled. It is descriptive and not part of A's decision.

**Simulation.** `yfb_decision_data(seed, 2000, share, "shared")`, seeds 1 to 10, shares
0.25%, 1% and 5%, plus the S-14 near-threshold cell (share 0.05%, strong survival),
10 seeds: 40 datasets × 2 arms. PL is refitted in every dataset with the same scoring
code. The refits double as the reuse spot check against the saved S-9 and S-14 fits
(same recovery verdict, same false-active count, validation C equal to three decimals);
any disagreement is reported.

**Real data.** The 273 TCGA and CPTAC training patients, the D4 genes and the S-11 folds
(cohort × event, seed 2026), five folds plus one full-data fit per arm. Primary metric:
within-cohort concordance (pairs within TCGA or within CPTAC, pooled by pair count), with
pooled and per-cohort concordance and the held-out partial log-likelihood beside it. The
PL refits are compared with the saved S-11 fold fits.

**Recorded per fit.** Simulation: recovery (best |r| ≥ 0.7, matched program
survival-active with the correct sign), false-active programs, convergence, validation C,
calibration slope (exact times). Real data: fold-wise concordances, convergence, programs
with nonzero loadings, survival-active programs, and per program the correlation of its
training scores with each patient's mean expression and with the cohort label; for the
full-data fits, top-100 gene overlap with every program of the current S-11 fit.

**Criteria (PE adopted if all hold).** (1) Recovery in every simulation cell at least
PL's minus 1 of 10. (2) Mean false-active programs per fit at most 1 in every cell.
(3) At least 9 of 10 fits converged in every cell. (4) Mean within-cohort CV concordance
no lower than PL's by more than one SE of the paired fold difference, and every fold
converges. Otherwise PL stays and the failed cell is recorded. A program absorbing the
mean level is reported, not fixed by raising K.

## 2026-11-12 — A result

98/98 fits returned without errors or fit warnings. Point-exponential passes recovery
(8, 10, 10, 10 of 10 against point-Laplace's 5, 10, 10, 10) and convergence (10/10 in
every cell) but fails false activity (mean 2.6, 3.0, 4.0, 4.3 per fit) and the real-data
criterion: within-cohort CV C 0.573 against 0.658, difference −0.085 (SE 0.031), 0/5
folds converged. Its programs track the TCGA indicator (one program at 0.998 in every
fold). Point-Laplace stays. Rank-transform arm, descriptive: 0.615, difference −0.043
(SE 0.016), 0/5 converged. The point-Laplace refits reproduced the saved S-9, S-14 and
S-11 fits; five S-14 false-active counts differ by one only because S-14's scoring
excluded the best program when it did not match. Findings:
`docs/findings/2026-11-12-lf-prior-comparison-findings.md`.

## 2026-11-12 — B: β prior (registered before execution)

Task B of the [November 9 week plan](2026-11-09-week-plan.md), under A's result:
point-Laplace L and F on z-scored input, pooled, no strata. Same runner
(`results/benchmark_sim/run_lf_prior_comparison.R`, part `beta`), same four simulation
cells and the same five real folds as A.

**Arms.** All use the A PL call except the β prior.
1. Normal (working model): per-program Normal prior. A's PL fits are reused unchanged.
2. Point-Laplace: one point-Laplace prior shared across the K programs
   (`beta_prior_mode = "shared"`).
3. Point-normal: one point-normal prior shared across the K programs.
4. Shared Normal (reference, descriptive): one Normal prior shared across programs.

The sparse priors are shared because a per-program prior is fitted to a single
pseudo-observation, which a two-parameter point-mass prior cannot estimate. The
2026-10-15 comparison used the shared point-Laplace prior. Arm 4 separates the effect of
sharing from the effect of sparsity. No warm-up or supervised start, as in the working call.

**Recorded.** As in A. For point-normal, each program's posterior inclusion probability
at the final sweep, from the prior used in that sweep and the program's pseudo-observation.

**Rule.** A sparse prior replaces Normal if it (a) meets A's recovery (at least Normal's
minus 1 of 10), false-activity (mean at most 1) and convergence (at least 9 of 10)
criteria in every cell, (b) has median validation calibration slope closer to 1 than
Normal in at least two of the four cells, and (c) has mean within-cohort CV concordance
no lower than Normal's by more than one SE of the paired fold difference. If both qualify,
the one with fewer false-active programs is chosen. Otherwise Normal stays. A point-normal
fit that sets every β to zero on the training data counts as a failure. The rule is
applied literally. Normal itself averages 3.0 false-active programs in the S-14 cell, and
the findings will report whether that cell decides the verdict.

## 2026-11-12 — A2: point-exponential with cohort differences removed (registered before execution)

Follow-up to A, requested by Andrew after A's result. A's point-exponential programs
tracked TCGA versus CPTAC because X/sd keeps each cohort's mean level. Two setups test
whether removing that difference lets point-exponential compete. Both use point-exponential
L and F, Normal β (per program), K = 7, `canonicalize = TRUE`, `w_S = 1`, the S-11 folds and
A's metrics, with point-Laplace on z-scores (A's PL arm, reused) as the comparison.

1. **Shifted z-score.** The per-cohort z-scores plus one constant per gene, equal in both
   cohorts, chosen so the smallest value over the 273 training patients is 0 (outcome-free,
   computed once). Pooled, `center_projection = TRUE`, no strata. Also fitted in A's four
   simulation cells (the z-scored synthetic data shifted the same way).
2. **X/sd with cohort strata.** A's PE input with `strata_id = cohort`, which centers the
   projection within cohort and gives each cohort its own baseline hazard. Real data only.

A's four criteria are reported for each setup. As stated by Andrew on 2026-11-12, small
false-active coefficients are acceptable, so false-active programs are also described by
their |β| relative to the matched program; that description is a post-result judgment, not
a change to criterion 2. Adoption, if either setup qualifies, needs a DECISIONS.md entry by
Andrew.

## 2026-11-12 — B result

138/138 new fits without errors or warnings. Neither sparse prior qualifies: both fail
false activity in the S-14 cell (shared point-Laplace 3.3, shared point-normal 3.5; Normal
3.0), and shared point-Laplace fails CV (−0.008, SE 0.002). Shared point-normal would
qualify without the S-14 cell (CV −0.002, SE 0.004; calibration part passed by slope
differences of 0.03 and 0.0003). Normal β stays. Real-data point-normal inclusion
probabilities 0.94 to 1.00 in the full fit. Findings:
`docs/findings/2026-11-12-beta-prior-comparison-findings.md`.

## 2026-11-12 — A2 result

Neither setup qualifies. The shifted z-score removes the cohort artifact (largest program
correlation with cohort 0.05), but within-cohort CV C is 0.635 against 0.658 for
point-Laplace (−0.023, SE 0.008), 1/5 folds converge, and the simulation gives 2.8 to 4.4
false-active programs per fit. Cohort strata on X/sd keep the directions of task A's
point-exponential programs (|r| ≥ 0.9999) and make 3 or 4 of them survival-active.
Within-cohort C is 0.628 (−0.030, SE 0.015), and no fold converges. False-active
coefficients in the shifted z-score simulation are mostly 0.1 to 0.3 of the matched
program's |β| (largest 0.51). Findings: `docs/findings/2026-11-12-lf-prior-followup-findings.md`.

## 2026-11-12 — F: training-CV redo of the gene screen, input scaling and rank (registered before execution)

Task F of the [November 9 week plan](2026-11-09-week-plan.md), under the settled model:
point-Laplace L and F, per-program Normal β, `canonicalize = TRUE`, `w_S = 1`, pooled
TCGA and CPTAC training, no strata, no pruning. All comparisons use the S-11 five folds
(cohort × event, seed 2026) so that every arm is paired with task A's point-Laplace fits,
and within-cohort concordance is the primary metric. Runner:
`results/benchmark_sim/run_training_cv_redo.R`; outputs under
`results/benchmark_sim/outputs/training_cv_redo_2026-11-12/`.

1. **Gene screen.** D1 to D5 of 2026-05-27 were model × preprocessing configurations.
   Under the YFB model without a cohort indicator, two screens remain: D2 (per-cohort
   z-score, quantile normalization of the merged matrix, top 2,000 by variance after
   normalization) and D4 (per-cohort combined mean and variance rank, top 3,000 per
   cohort, intersection, then per-cohort z-score; the current 2,218 genes). D1 and D3 are
   the LB model (task E) and D5 adds a cohort indicator (replaced by the cohort decision).
   Both screens are outcome-free and computed once on all 273 patients. K = 7.
2. **Input scaling.** On the chosen screen: per-cohort z-score (current), X/sd within cohort
   with `center_projection = TRUE`, and within-patient ranks followed by per-cohort
   z-score. All point-Laplace. The rank-transform point-exponential arm is already
   reported in A and is not refitted. K = 7.
3. **Rank.** K = 2 to 12 on the chosen screen and scaling. With pruning set aside, this
   chooses the fitted rank K_init. The number of programs with nonzero loadings and
   survival-active programs is reported at each K. `select_K_cv()` is not used: it scores
   pooled concordance and would need `strata_id` in the fit to score within-cohort pairs,
   and it returns only the chosen K. (Corrected after review: it also returns its CV table
   and fold results; the operative reason is that its pairs follow the fit's `strata_id`.)

**Selection rules (fixed before fitting).** For the screen and the scaling, the current
choice is kept unless an alternative's mean within-cohort CV C exceeds it by more than one
SE of the paired fold difference. For K, the one-SE rule: the smallest K whose mean
within-cohort C is at least the best mean minus the SE of the fold C at the best K. If the
screen or K changes, A's point-exponential vs point-Laplace real-data CV is rerun once at
the new setting. Pooled concordance and held-out partial log-likelihood are reported
beside the primary metric.

## 2026-11-12 — F result

78/78 new fits without errors, plus 6 point-exponential fits for the task A rerun.
Screen: D4 kept (D2 −0.012, paired SE 0.014). Scaling: per-cohort z-score kept (X/sd
−0.020, SE 0.007; rank then z-score −0.017, SE 0.009). Rank: within-cohort CV C 0.611,
0.617, 0.620 at K = 2 to 4 and 0.649 to 0.666 at K = 5 to 12; best K = 10 (0.666, fold SE
0.027), one-SE threshold 0.639, **K = 5 selected**. Every column keeps nonzero loadings at
every K; survival-active programs in the full fit rise from 1 (K = 2) to 3 (K = 5 to 8)
and 4 (K = 9 to 12). Task A rerun at K = 5: point-exponential 0.519 against point-Laplace 0.655 (−0.135,
SE 0.021), 0/5 converged; point-Laplace holds. Findings:
`docs/findings/2026-11-12-training-cv-redo-findings.md`.

**Correction to the B result (2026-11-12, after the independent review).** The "without the
S-14 cell" statement above kept S-14's calibration result in part (b). With S-14 removed
from both parts, part (b) holds in only one cell (1%), so neither sparse prior qualifies.
Shared point-normal qualifies only if S-14 is exempted from part (a) alone. The real-data
all-zero check now tests the coefficients (largest |E[β]| below 10⁻⁸) instead of the
survival-active count; no fold has every coefficient zero. The decision is unchanged.

## 2026-11-12 — F repeat splits (registered before execution)

The week plan repeats the five-fold split with four more seeds when a paired difference is
within one SE. In task F that applies to the gene screen (D2 vs D4) and the rank (K = 5 vs
7). Four new fold assignments use the S-11 construction (cohort × event cells, sampled
round-robin) with seeds 2027 to 2030. For each seed: D2 and D4 at K = 7, and D4 at
K = 2 to 12, five folds each (240 fits). Same model, inputs and metric as task F.

**Summary rules (fixed before fitting).** Screen: the mean paired D2 − D4 difference over
all five splits, with SE = SD of the five split-level mean differences / √5. D4 stays
unless D2 is better by more than one SE. Rank: (i) the one-SE choice within each split
(how often each K is chosen) and (ii) the one-SE rule on the curve averaged over the five
splits, using as SE the average of the five splits' fold SEs at the best K. K = 5 is
reported as stable if (ii) selects 5. Any different result is reported to Andrew, who
adopted K = 5.

## 2026-11-12 — F repeat splits result

240/240 fits without errors. Rank: the one-SE choice is K = 5 in splits 2026, 2027, 2029 and
2030 and K = 10 in 2028. On the curve averaged over the five splits (best K = 12, 0.651;
threshold 0.627) the rule selects K = 5 (0.643), so K = 5 is stable by the registered
definition. Mean C 0.610 to 0.618 at K = 2 to 4, 0.643 to 0.651 at K = 5 to 12. Folds
converged: 25/25 at K = 5, 18/25 at K = 7, 1/25 at K = 12. Screen: D2 − D4 −0.002 (SE
0.008), D2 better in 1 of 5 splits; D4 stays. Findings section "Repeat splits" in
`docs/findings/2026-11-12-training-cv-redo-findings.md`.

## 2026-11-12 — B repeated at K = 5

Real-data β-prior CV repeated at the adopted K = 5 on the S-11 folds (18 new fits, all
converged, no warnings; the per-program Normal reference is the rank-sweep fit). Within-
cohort C: Normal 0.655, shared point-Laplace 0.649 (−0.006, SE 0.005), shared point-normal
0.648 (−0.007, SE 0.007), identical to shared Normal. Both sparse priors fail the CV part;
simulation parts were not rerun. Normal β stays. `b_rerun_paired.csv` in
`results/benchmark_sim/outputs/training_cv_redo_2026-11-12/`.

## 2026-11-12 — C result (K = 5)

144 matched TCGA patients, 75 events, five saved folds, 182,934 eligible CpGs. K = 7 run
stopped at Andrew's request after nine full fits; K = 5 completed instead: ten methylation
full fits (seven converged, three capped), 35 methylation CV fits (34 converged), 12
expression fits (four converged, eight capped); 57 fits, 45 converged, 12 capped, no errors
or warnings. Mean point-Laplace methylation CV C 0.545,
0.504, 0.511, 0.502, 0.520 (10k to all) against 0.591 for expression; point-exponential
0.539 (100k) and 0.512 (all) against 0.622. No point-Laplace program met the
methylation-only rule. No point-exponential program can meet it (neither converged PE
methylation full fit is survival-active); only its expression-correlation step is
unassessed, because the expression PE full fit capped. Paired SEs 0.038 to 0.053; most
expression folds capped. Descriptive; nothing adopted; no ICGC scoring. Findings:
`docs/findings/2026-11-12-methylation-single-modality-findings.md`.


## 2026-11-12 — K = 5 expression convergence and factor characterization

Approved K = 5 numerical follow-up and descriptive analysis, implemented in
`ba5e6a1f`. All eight capped K = 5 expression fits restarted with only max_iter
changed to 1000. At K = 5, all converged in 305 to 438 sweeps, all 300-sweep ELBO
prefixes reproduced exactly and no fitting warnings/errors occurred. K = 5 PL
mean CV C changed 0.59116016 → 0.58231061 and PE 0.62236103 → 0.62021429. At K = 5,
all seven completed methylation comparisons remain lower. No K = 5 prognostic
methylation-only program qualifies, and the PE expression-correlation step is
now assessed. The K = 5 methylation fits were not extended: three smaller PE full
fits and one 100k PE fold remain capped.

At K = 5, 19/35 factor-at-count instances meet the fixed descriptive specificity
rule (9 PL, 10 PE), without requiring survival activity. K = 5 annotation uses
450K hg19 version 0.6.1. At K = 5, 6,952/9,086 promoter CpG–D4-gene pairs have
negative Spearman correlation, with 3,001 below −0.3 and 949 below −0.5. K = 5
ABSOLUTE purity correlations use 143 complete patients. At K = 5, 19 contextual
fgsea warnings and 18 undefined rows among 2,475 are retained without tuning.
K = 5 limitations: n = 144, pre-fold screening/imputation, 2,218 D4 genes,
descriptive specificity does not imply separation from expression score space,
and no external scoring or adoption. K = 5 10k PL is recommended for a future
authorized joint fit, not selected as a joint optimum.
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

K = 5 verification: 849 full-suite tests passed, zero failed; focused tests
15 + 15 assertions passed. Independent recomputation verified all paired stats,
score/CCA correlations, specificity calls, annotations, overlap nulls, promoter
correlations and purity values, plus representative enrichment values. The K = 5
CSV sources and exact document text are in the final section of
`docs/findings/2026-11-12-methylation-single-modality-findings.md`. K = 5 aggregate
outputs are under `results/multimodal_real/outputs/methylation_single_modality_2026-11-12/K05/`,
including `factor_characterization/`. Patient-level K = 5 data remain ignored.

## 2026-12-06 normalized survival-weight screen

Registered in [the training-data screen plan](2026-12-06-omega-weight-screen-plan.md). The rank-5 sweep compares estimated and fixed gene precisions, followed by fold-specific training CV over eligible weights. A relative objective decrease above tolerance invalidates convergence. The simulation adoption gate remains in force.

Outcome. Twelve of 26 full fits converged, including both expression-only references. Estimated τ advanced to the rank grid, where 143 of 150 CV fits converged. In the post-registration estimated-precision refinement, all four full fits advanced to CV and 64 of 100 fold fits converged. No weight met the preliminary results-slide criteria. The full suite passed 893 tests. See the [findings](../findings/2026-12-06-omega-weight-screen-findings.md).

## 2026-12-07 rank-restricted Cox design screen

Registered before fitting in the [top-r screen plan](2026-12-07-omega-topr-screen-plan.md). The training-only K = 5 grid crosses three Cox design ranks with six survival weights. Converged settings with training C < 1 and minimum matched |r| < 0.95 advance to the seed-2026, K = 3–7 rank grid. Each fold learns its survival basis from its own training rows and uses a matched two-step reference. The simulation adoption gate remains in force.

Outcome. All 18 full fits and all 225 fold fits converged. None of the full fits separated. Nine settings crossed the loading-movement threshold and eight met the K = 5 held-out retention rule. See the [findings](../findings/2026-12-07-omega-topr-screen-findings.md).
