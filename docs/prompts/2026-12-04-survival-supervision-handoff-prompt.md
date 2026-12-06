# Survival supervision balance in SSBMF-YFB: diagnosis and solution plan

Handoff for a Claude Code session in `multiomicsGEP`. Written 2026-12-04 from a read of the repository at commit `HEAD` of 2026-11-29 and the DeSurv source (`rashidlab/DeSurv`, `src/functions.cpp`).

Suggested location in the repo: `docs/prompts/2026-12-04-survival-supervision-handoff.md`.

---

## 0. Ground rules (read first)

- Follow `AGENTS.md` (loaded through `CLAUDE.md`). In particular:
  - Registered plan in `docs/plans/` **before** any run. Implementation is separate from scientific adoption.
  - Do not open, tune on or score the external validation cohorts.
  - Use `VBeta`, `VL`, `VF` as variance carriers. Never form variances by subtracting large second moments.
  - Runners must refuse to overwrite existing output directories. Failed fits stay in denominators.
  - Any supervision change gets an independent review before merge.
  - Remind Andrew of the registered recovery / false-active / convergence gate when work continues.
- Work in phases. **Stop at every checkpoint (marked STOP) and report before continuing.** Andrew triggers the next phase with "go ahead".
- One branch per candidate. Small, logical commits.
- New behavior is opt-in behind arguments. Historical defaults do not change.
- Flag ambiguity before implementing. Do not resolve a design choice silently. Section 9 lists the known open choices.
- When an issue is hit and solved, record the solution in the relevant findings note (Andrew's standing preference). Update `README.md`, `PROJECT_STATUS.qmd` and `DECISIONS.md` at the end of each phase, as the repo already does.

---

## 1. Required reading

In this order:

1. `AGENTS.md`, `PROJECT_STATUS.qmd` ("Open priorities", "Survival-weight studies")
2. `docs/findings/2026-11-20-supervision-influence-brainstorm-findings.md`: the full diagnosis, the DeSurv comparison, and candidate list
3. `docs/findings/2026-11-28-survival-supervision-screen-findings.md`: the 8-candidate screen; all recovered 0/30
4. `docs/findings/2026-10-30-yfb-supervision-diagnosis.md` and `2026-10-30-yfb-targeted-diagnostics-findings.md`
5. `docs/findings/2026-11-13-share-targeted-weight-findings.md`
6. `derivations/SSBMF-YFB-model-derivations/components/survival_block_weight/2026-11-05-survival-block-weight-derivation.qmd`
7. `derivations/SSBMF-YFB-model-derivations/components/qF_supervised/qF_supervised_derivation.tex`, including the 2026-10-15 correction box, and `components/canonical_ZF/`
8. Code: `code/fit_ssbmf_yfb.R` (canonical branch of the F update, around lines 1255–1330), `code/update_F_surv_YFB.R`, `code/update_beta.R`, `code/share_targeted_ws.R`, `code/fit_yfb_supervised.R`
9. DeSurv reference: `src/functions.cpp`, `update_W_damped_backtrack` (lines ~153–258) and `calc_loss_cpp` (lines ~112–135)

---

## 2. What is already established (do not redo)

| Fact | Source |
|---|---|
| At w_S = 1, survival supplies ≤ ~1.5×10⁻⁴ of loading precision along survival-active programs (median per gene ~10⁻⁶). The fit equals EBMF (loading r > 0.99999). | 11-20, 11-13 |
| This is correct joint-posterior behavior, not a bug: p Gaussian gene likelihoods vs one Cox partial likelihood. | 11-20 §1 |
| Large w_S overfits through low-variance and null-space directions of Y (p > n). The break-even is w_S ≈ 110 on real data. τ_j collapse amplifies it. The objective stops ascending. | 11-20 §2 |
| A naive w_S ≈ np/d (in the thousands here) lands in the degenerate regime. | follows from above |
| w_S = 10 moves loadings (r ≈ 0.77 with two-step) **away** from the planted program. C drops ~0.08. w_S ≥ 100 doesn't converge. | 11-20 §7 |
| Guarded ascent, fixed τ, soft spectral shrinkage, Gaussian tempering (ω = 0.5), response-row, Cox screen, separate program and fixed share-targeted power all recovered 0/30 at realistic signal. | 11-28 |
| Positive control: unit-weight YFB recovers 11/30 at very strong survival signal (EBMF 0/30). The mechanism is not broken. | 11-28 |
| Cross-gene term in the survival F message: fixed in the canonical sequential sweep (`canonicalize = TRUE`). | qF derivation correction, `fit_ssbmf_yfb.R` |

---

## 3. What DeSurv actually does (verified in source)

DeSurv has the **same YF structure**: `lp = (X.t() * W) * beta`, line 194. It faces the same imbalance. Its stated loss is

```
(1-α)·SSE/(2‖X‖²) − α·(2·loglik_Cox/n_event − λ·pen(β)) + penalties
```

As a Gaussian-equivalent weight, that is ~10⁴ or more. It does **not** solve the balance by normalizing the loss. What sets the steps is:

1. **Gradient-share normalization** (lines 198–205):
   `cox_scale = α · min(‖∇_W NMF‖_F / ‖∇_W Cox‖_F, 1e6)`.
   The survival push is always ~α of the reconstruction push. **This divides out the magnitude of β**, so the survival direction keeps acting even when β is small. In SSBMF, A_surv ∝ E[β²] and B_surv ∝ E[β], so a weak β mutes survival. This β-decoupling is the one DeSurv mechanism that has not been tested. The 11-28 note says direct gradient-share control was not implemented. The 11-13 share target failed because the pilots had no active β to calibrate from.
2. **Bounded multiplicative steps**: ratio clamped to [0.2, 5], damping θ = 0.5 shrinking ×0.9, up to 30 backtracks. A step is accepted only if the stated loss does not increase. Otherwise W stays put, and stalls count as converged.
3. **Nonnegative, unit-norm W on nonnegative rank input.** No gene contrasts, so no access to the low-variance / null-space directions that break SSBMF at large w_S.
4. **Common fixed noise level** (no τ_j), so there is no τ collapse.
5. **α chosen by CV C** (Bayesian optimization over k, α, λ), with warm starts across α.

Caveat: the gradient-share direction is not the gradient of any fixed objective. Copying it gives up the ELBO interpretation, and the method has to be judged out of sample.

---

## 4. Working hypotheses for this session

- **H1 (β-coupling).** Survival influence on F scales with E[β] and E[β²]. When β is weak (any realistic signal), survival cannot move F at any safe w_S. Decoupling the survival message from |β| (the DeSurv rule) is necessary.
- **H2 (direction space).** Once survival can move F, it moves along low-variance directions unless restricted to them. A hard top-r restriction of the survival projection (untested; only soft shrinkage was tried) or nonnegativity is necessary.
- **H3 (H1 and H2 interact).** Each alone fails: H1 alone overfits, H2 alone has no force. Only the combination recovers. This would explain why every one-at-a-time candidate in 11-28 failed.
- **H4 (test bed).** The realistic cell may be outside the regime where supervision can help. The planted programs hold 0.05–0.1% of expression variance, while real prognostic programs hold 3.6% (current Program 5) to 7% (DeSurv's leading factor). At 0.1% the two-step fit already recovers 8/10. DeSurv's demonstrated gain was **disentangling and sharpening** programs (gene precision 0.50 vs 0.07; k = 3 vs 7), not discovering near-invisible ones. A scenario where a prognostic program is entangled with a stronger non-prognostic one is missing.

---

## 5. Phase 0: orientation and verification

1. Read Section 1. Run `Rscript tests/run_tests.R` and record the pass count. 879 is expected; note the known bounded-β fallback warning.
2. Confirm in code:
   - Where the canonical F update forms A_surv and h_k, and how `w_S`, `EBeta[k]` and `EBeta2[k]` enter.
   - **Latent hazard to check:** in `fit_ssbmf_yfb.R` the non-canonical branch (`canonicalize = FALSE`, the default) still calls `update_F_surv_YFB_k` with `w_surv = w_S`. That uses the **incomplete** B_surv without the cross-gene term, which the qF derivation's 2026-10-15 correction flags. List every runner that uses `canonicalize = FALSE` with a nonzero survival weight in F. If any exists, report it. If none does, propose a guard (`stop()` for that combination) as a tiny separate commit.
3. Locate the saved fits and traces usable without refitting: the fixed-β-prior real-data pilot and the 5%/25%/50% targets from 2026-11-14, the near-threshold seeds, and the 11-28 checkpoints under ignored `data/`.

**STOP.** Report: test status, the hazard finding, the list of reusable fits, and anything in Sections 2–4 that the code contradicts.

---

## 6. Phase 1: diagnostic instrumentation (no model change)

Add an opt-in trace (extend `trace_supervision`) that records per sweep and per program:

| Quantity | Why |
|---|---|
| Precision share s_A = w_S·A_surv / (A_gen + w_S·A_surv): median, p90 and **directional** (f̄ᵀ diag(·) f̄ form) | existing measure, in comparable units |
| **DeSurv-comparable gradient share**: ‖w_S·g_surv‖ / ‖g_gen‖, with g = B − A·f̄ (cross-gene term included) | puts SSBMF on DeSurv's α scale |
| Same share with E[β] and E[β²] replaced by 1 (unit-effect survival message) | measures how much of the weakness is β-coupling (H1) |
| E[β_k], SD(β_k) | β collapse timing |
| Variance of η by PC band of training Y (1–10, 11–50, 51–rank) | low-variance escape (H2) |
| min_j τ_j, count of τ_j < 10⁻³ | amplifier |
| Expression log-lik, Cox log-lik, KLs and the total, separately | which term moves |

Apply the trace to the reusable fits from Phase 0 where moments are saved. Otherwise do one short refit per arm: real-data pilot at w_S = 1, the near-threshold w_S = 1 and 10, and a strong-signal positive-control seed.

Deliverable: `docs/findings/2026-12-xx-supervision-share-trace-findings.md`. It must answer:

- How large is the unit-effect share relative to the actual share? A large ratio supports H1.
- In the positive control (where supervision works), what gradient share did the survival message reach? That gives an empirical target for Phase 3.
- At w_S = 10, which PC band carries the η variance?

**STOP.** Report the three answers with numbers.

---

## 7. Phase 2: test-bed extension (entanglement scenario)

Write a registered plan first, following the format of `docs/plans/2026-11-28-survival-supervision-screen-plan.md`.

Add a cell family to the existing generator (do not change existing cells or their seeds):

- Program A: non-prognostic, 2–5% variance share.
- Program B: prognostic, 0.5–1% variance share, sharing 30–60% of its genes with A. Its scores are correlated with A's at ρ ∈ {0.3, 0.6}, so EBMF at the working K tends to return a mixture.
- True log-hazard SD 0.8, as in the realistic cells. Keep n = 400, p = 2000, K = 5, 120 validation samples and 30 paired seeds.
- Include matching permuted-survival null cells.

Success in this family means the matched program's correlation with B's loadings exceeds the two-step fit's, and precision/recall of B-unique genes among top genes improves. **H4 is open:** whether this family should become a primary success criterion is Andrew's decision (Section 9).

**STOP** after the plan is written. Do not run until Andrew approves.

---

## 8. Phase 3: candidates (one branch each, opt-in)

### C1: β-decoupled, share-controlled survival message (DeSurv rule, Bayesian form)

In the canonical F update for program k at sweep t, form the survival message with a **unit effect**: replace E[β_k] by sign(E[β_k]) and E[β_k²] by 1, or by max(E[β_k²], b₀²); see Section 9. Then choose the per-program weight so the survival share hits a target s:

```
w_t,k = s/(1-s) · D_gen,k / D_surv,k,   capped at w_max
D_gen,k  = Σ_j f̄_jk² · A_gen,j        (directional precisions)
D_surv,k = Σ_j f̄_jk² · A_surv,unit,j
```

Use w_t,k in place of w_S for the F update only. Keep the β update unchanged at weight 1, as in arm A1 of the survival-block derivation. Expose `s` (grid 0.05, 0.1, 0.2, 0.33), `w_max` and the decoupling variant.

Notes:

- DeSurv's literal gradient-norm rule degenerates near an expression-only fixed point, where g_gen ≈ 0 and the ratio blows up. That's why precision share is the proposed control. Log the gradient share anyway.
- Because w changes across sweeps, there is no fixed objective. Monotonicity is checked on a fixed criterion: either the objective at the final w, frozen for the last N sweeps, or DeSurv semantics with backtracking. Flag this choice.

### C2: hard top-r restriction of the survival projection

Replace Y by Y_r = U_r D_r V_rᵀ (top r training PCs) **in the Cox term only**. The Gaussian term keeps Y. Predict with η_new = y_newᵀ V_r V_rᵀ F β. Choose r from {10, 25, 50, 100} by inner CV. This reuses the `ss_spectral` utilities from the 11-28 screen with a hard filter.

### C3: C1 + C2, with fixed τ from the expression-only fit

This tests H3. Fixed τ is already implemented (`tau_fixed`, `tau_init`).

### C4 (optional): C1 in the nonnegative diagnostic fitter (`fit_yfb_supervised`)

Nonnegativity is the alternative to C2 for blocking low-variance directions.

Each candidate needs unit tests written first. At s = 0 the candidate must reproduce the w_S = 0 fit exactly. With the unit-effect variant off and w fixed at 1, it must reproduce the current fit exactly. Also add a small-problem check of the cross-gene term against a brute-force coordinate update.

**STOP** after implementation and tests, before any evaluation run.

---

## 9. Phase 4: evaluation protocol

**Design.** Run one factor at a time against a matched baseline (same prior family, same factor representation, same guard settings) on paired seeds. Then run a 2×2 factorial of the two strongest mechanisms (expected: C1 × C2) to test H3. In 11-28, comparisons across the signed and nonnegative families confounded the candidate with the baseline. Avoid that.

Tune s and r by inner CV only (held-out partial log-likelihood per event, as in 11-28). Freeze them, then evaluate on fresh seeds.

**Four metric layers, read in order:**

1. **Engagement:** did the knob do what it targets? Survival share reached the target, β not collapsed, η variance in the tail PC bands stayed low (C2), min τ stayed above threshold. If a change did not engage, "no effect" is uninformative. Report it as non-engagement, not as a negative result.
2. **Movement:** matched loading r with the two-step fit. Necessary, not sufficient.
3. **Accuracy:** correlation with the planted program (continuous), registered recovery count, and gene-level precision/recall. This separates help from overfitting.
4. **Prediction and specificity:** held-out partial log-likelihood per event, C, calibration slope, and false-active count under permuted survival.

**Dose-response.** A real mechanism should show a monotone accuracy trend across the s or r grid up to a turning point. A single-setting gain with no trend is treated as noise.

**Classification per candidate** (paired differences vs matched baseline, with descriptive 95% intervals):

| Outcome | Pattern |
|---|---|
| Helps | engages; accuracy ↑; held-out partial log-likelihood not worse; null clean |
| Hurts | movement ↑ with accuracy ↓, or C ↓, or null false-actives ↑ |
| No impact | engages but no movement, or does not engage (reported separately) |

The registered recovery / false-active / convergence gate still governs advancement to PDAC training CV.

---

## 10. Phase 5: report

Write a findings note in the 11-28 style: tables, per-dataset CSVs, and links to exact commits. Update `PROJECT_STATUS.qmd`, `DECISIONS.md`, `ROADMAP.md`, the current-state chapter and `README.md`. Request the independent review.

---

## 11. Open decisions for Andrew (ask before the relevant phase)

1. Should the entanglement scenario (H4) become a **primary** success criterion alongside the 0.05% cell? (Before Phase 2.)
2. β-decoupling variant for C1: sign-only unit effect, or a floor b₀ on E[β²]? (Before Phase 3.)
3. Is a non-objective (DeSurv-style) adaptive weight acceptable for the reported model, given it gives up the ELBO interpretation? Or must the final fit be a fixed-w objective, warm-started from the adaptive path? (Before Phase 3.)
4. Is a hard rank-r restriction acceptable, given it can exclude a prognostic direction below rank r? This was already open in 11-20 §9. (Before Phase 3.)
5. Should fixed τ be part of the reported model, or should τ get a shrinkage prior? This was already open in 11-20 §9.
