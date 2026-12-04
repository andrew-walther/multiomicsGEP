# Survival supervision in SSBMF-YFB: diagnosis, mechanics and proposed solutions

Date: 2026-12-04. Explanatory note for the progress notebook. It complements the execution handoff in `docs/prompts/2026-12-04-survival-supervision-handoff-prompt.md`. Sources: the November findings notes in this folder, the SSBMF code (`code/fit_ssbmf_yfb.R`, `code/update_F_surv_YFB.R`) and the DeSurv source (`rashidlab/DeSurv`, `src/functions.cpp`).

---

## 1. Summary

- **At w_S = 1 the fit is EBMF because the model says it should be.** p Gaussian gene likelihoods share the loadings F with one Cox partial likelihood. Survival supplies about 10⁻⁴ of the loading precision. This is the correct joint posterior, not a bug, and it would occur with any p ≫ n expression data.
- **Raising w_S moves the loadings the wrong way.** With p > n, survival can be fit almost perfectly through low-variance and null-space gene combinations. Above w_S ≈ 110 the weighted objective prefers that degenerate fit. Normalizing the terms to equal size (w_S ≈ np/d, in the thousands here) is therefore not a fix for this model.
- **Survival's pull on F is proportional to β.** At a realistic signal β stays small, so survival stays silent at any safe weight. DeSurv's step rule cancels out β's size. That is the one DeSurv mechanism SSBMF has not tried.
- **The goal should probably shift from discovery to separation.** Finding a program that holds about 0.05% of expression variance at realistic survival signal looks infeasible in a factorization, for any method. Using survival to separate a prognostic program from a non-prognostic one it is tangled with is a much easier problem. It is also closer to what DeSurv's results show. SSBMF has not yet been tested on it.

---

## 2. How survival enters the model

Objective (log scale; the Cox term is a partial log-likelihood):

```
F_obj = E[log p(Y | L, F, τ)]  +  w_S · E[ℓ_Cox(YFβ)]  −  Σ_k KL terms
```

With w_S ≠ 1, the fit targets a tempered (generalized-Bayes) posterior ∝ prior × p(Y | ·) × PL(η)^{w_S}. Because the Cox term is a partial likelihood, w_S is a legitimate tuning parameter. Two consequences:

- The ELBO is no longer a bound on the evidence.
- ELBO- and BIC-based comparisons are only valid at a fixed w_S.

Where survival enters each coordinate update:

| Block | Survival enters? | How |
|---|---|---|
| L | **No** | η = YFβ does not involve L. L only follows F through the reconstruction. |
| F (gene j, program k) | Yes | Precision A = τ_j Σ E[l²] + w_S·**E[β_k²]**·Σ w_i y_ij². Signal B = B_gen + w_S·**E[β_k]**·(working-residual term, including the cross-gene term). |
| β | Yes | A weighted Cox working regression on Z = YF. Under arm A1 the β update is independent of w_S. |
| τ | Indirectly | τ_j = n / E[RSS_j]. A gene that F abandons gets τ_j → 0 and stops constraining F. |
| EB priors (π₀, λ, σ²_k) | Indirectly | They are refit to the pseudo-observations, so they shrink whatever survival nudges look like noise. |

Three quantities set the balance:

1. **Survival share of loading precision:** ρ/(1+ρ), with ρ = w_S·A_surv/A_gen. A_gen grows with n and with the program's strength. A_surv is bounded by the Cox working weights and scales with E[β²].
2. **The cost of moving F_k away from its expression optimum.** It grows with n·p times the eigengap between program k and its neighbours. **When programs are nearly degenerate (tangled), that cost is small.** This drives the argument in Section 5.
3. **How much survival can gain.** The Cox log-likelihood can improve by at most about the number of events d, whatever the loadings are. Even moving to the degenerate fit gained only about 400 nats on real data.

---

## 3. What goes wrong, mechanism by mechanism

| # | Mechanism | Evidence | Consequence |
|---|---|---|---|
| M1 | **Scale imbalance.** About n·p expression terms vs about d survival terms. | Precision share ≤ 1.5×10⁻⁴ (11-13, 11-20). Loading r > 0.99999 with EBMF. | At w_S = 1 the fit is EBMF. |
| M2 | **β-coupling.** The survival message on F scales with E[β] and E[β²]. A weak β gives a weak pull, F stays unsupervised, and β stays weak. | β → 0 on merged data (April–May). The share-targeted pilots had no active program to calibrate from (11-13, 11-28). | Raising w_S does little until β is already strong, which is the strong-signal regime only. |
| M3 | **Low-variance escape (p > n).** Gene combinations with almost no expression variance can order the training survival times. | At the 25% and 50% targets, 47–86% of loading norm sat in the null space of Y. The break-even weight is ≈ 110 (11-20 §2). | Large w_S overfits. Loadings move away from the planted program and C drops. |
| M4 | **τ collapse amplifier.** Abandoned genes lose precision and stop resisting. | 6–42 genes had τ_j < 10⁻³ in the degenerate fits. | It speeds up M3 once M3 starts. |
| M5 | **Sparse EB priors absorb small nudges.** Point-Laplace shrinkage treats small survival-driven shifts as noise. | Implied by M1 together with the normal-means updates. | Moderate weights move fewer genes than expected. |
| M6 | **Non-ascent updates at large w_S.** The once-per-sweep Cox quadratic expansion, rescaling, EB refits and the mean-field β all contribute. | The objective peaks around sweep 43, then mostly declines (11-20 §2). | Results at large w_S partly reflect the optimizer, not the model. |

The 11-28 screen tested fixes for M3–M6 (guard, fixed τ, soft spectral shrinkage, tempering, response row, screening, separate program) one at a time. All recovered 0/30. **No tested arm targets M2.** One explanation that fits every result is that a successful fix needs both more pull (M2) and fewer directions to escape into (M3). Either one alone fails: pull alone overfits, and restriction alone has nothing to restrict.

---

## 4. How each kind of change acts on the model

| Change | What it does mechanically | Expected effect | Status |
|---|---|---|---|
| Raise w_S | Scales A_surv and B_surv. Pull still ∝ β. | Small w_S: nothing. Large w_S: M3 overfitting. | Tested; fails |
| Scale to equal size (np/d) | Same as raising w_S, to about 10³ | Squarely in the degenerate regime | Not recommended |
| Temper expression (ω < 1) | Weakens A_gen and the expression evidence behind the EB priors. Close to raising w_S, but it also strengthens the prior relative to the data. | Can empty loadings through EB, as seen in the multimodal weight path | ω = 0.5 tested; no gain |
| Fix τ | Removes M4 | Stabilizes fits; does not create pull | Tested; stabilizes, no recovery |
| Guard / backtracking | Enforces ascent (M6) | Needed for valid comparisons. Can shrink the effective survival step to almost nothing. | Tested; keep as infrastructure |
| β prior or Firth penalty | Bounds β under separation | Treats a symptom of M3; β is already per SD | Not sufficient alone |
| **Decouple the message from β (DeSurv rule)** | Survival direction applied at a fixed share s, independent of the size of β | Targets M2 directly. Risk: M3 unless combined with a restriction. | **Untested** |
| Hard top-r restriction of the Cox projection | η uses Y_r = U_r D_r V_rᵀ | Removes M3's escape route. Risk: excludes prognostic directions below rank r. | Only soft shrinkage tested |
| Nonnegativity, unit-norm loadings (DeSurv) | No gene contrasts, so much less access to low-variance directions | Removes most of M3 | Diagnostic fitter exists; not combined with β-decoupling |
| **Supervised rotation within an expression subspace** | Survival chooses only a K′×K mixing of well-determined expression programs | Few parameters, so little overfitting; aims at separation (Section 5) | **New proposal** |

---

## 5. What DeSurv does and does not solve

### What the source does

DeSurv's risk score has the same YF form as SSBMF's (`lp = (Xᵀ W) β`), so it faces the same imbalance. Its stated loss puts both terms on an O(1) scale:

```
(1−α)·SSE / (2‖X‖²)  −  α·(2·ℓ_Cox / n_event)
```

As a Gaussian-equivalent weight this is enormous (about 10⁴). What actually controls the updates is:

1. **Gradient share.** `cox_scale = α·‖∇NMF‖/‖∇Cox‖`, so the survival push is always a fraction α (≈ 1/3) of the reconstruction push, **whatever the size of β**.
2. **Bounded steps.** Multiplicative ratios are clamped to [0.2, 5], with damped backtracking, and a step is accepted only if the stated loss does not increase.
3. **Nonnegative, unit-norm W on rank-transformed input.** Programs cannot form contrasts.
4. **One common noise level.** There is no τ_j to collapse.
5. **α chosen by cross-validated C.**

The gradient-share direction is not the gradient of any fixed objective. DeSurv trades a coherent objective for control over the balance.

### What its results show

The headline results are parsimony (k = 3 vs 7 for NMF at similar C), concentration of survival signal in one leading factor, and better gene-level recovery in simulation: precision 0.50 vs 0.07 for NMF. DeSurv's leading factor explains about 7% of expression variance. It is a moderate-variance program, not a near-invisible one.

**What the gene-precision gain means.** Gene precision is the fraction of a fitted program's top-ranked genes that truly belong to the planted prognostic program. At 0.07, unsupervised NMF did produce a program correlated with the prognostic one, but its top genes were mostly drawn from other, co-expressed, non-prognostic structure. The program was a mixture. At 0.50, supervision reordered the genes so the prognostic ones rose to the top: the same expression subspace, rotated or reweighted toward the survival-relevant part. In practice this matters more for interpretation than for C. The top-gene lists are what go into pathway enrichment, subtype comparisons and biological claims. A mixed program gives a muddy gene list, even when its risk score predicts.

**Verified against the paper (2026-12-04, Young et al., main text and Methods).** The 0.50 vs 0.07 precision, k = 3 vs 7 and the 7% leading factor are correct. Corrections to the reading above: (1) the paper's primary simulation has a prognostic program that explains low variance relative to neutral programs, with Cox coefficient 2 on one of three programs (p = 3,000, n = 200), median C 0.839 vs 0.724. So DeSurv does recover a masked, lower-variance program there, at strong signal comparable to our positive control (mean validation C 0.80), not only separate overlapping programs. (2) The paper explains the 0.07 as variance-driven factorization failing to concentrate on the survival genes (near-zero precision), not as a mixture with co-expressed non-prognostic structure. (3) The benefit shrank under partial overlap (C gain 0.065 vs 0.115) and vanished under the null. The separation framing below remains a hypothesis to test with the entangled test bed, not something the paper demonstrates.

**So DeSurv mostly demonstrates separation, not low-variance discovery.**

### Why separation is feasible and low-variance discovery largely isn't

- **Low-variance discovery** asks survival to find a direction in p-dimensional gene space that expression barely constrains. With p > n there are many such directions that fit the training survival times. At realistic signal (C ≈ 0.69), the one true direction can't be told apart from them. That is a supervised regression problem (ridge Cox, partial factor models), and a factorization adds little. Only the strong-signal positive control (C ≥ 0.86) recovers it, and real data does not look like that.
- **Separation** asks survival to choose a rotation among programs that expression already pins down as a subspace, but cannot pin down individually. When two programs overlap, the expression likelihood is nearly flat along the rotation between them: the eigengap is small, so the cost in Section 2 is small. Survival has to decide only a few angles, roughly K(K−1)/2, using about d events. That is a low-dimensional decision with little room to overfit, and the weight needed to make it is modest.

### Does real data have low-variance prognostic programs?

We can't tell directly. A program SSBMF never fits is invisible either way. The evidence:

- The prognostic programs we can see hold 3.6% (Program 5) to 7% (DeSurv) of variance.
- The simulation window where supervision could help discovery is narrow: at 0.1% the two-step fit already recovers 8/10, and at 0.05% nothing recovers at realistic signal.
- The flat fits at w_S = 1 and the failures at large weights both match the scenario where prognostic structure is shared with, or tangled with, larger programs.

**Recommendation:** reframe the main supervision claim as **separating prognostic programs from co-expressed non-prognostic structure.** Low-variance discovery can stay as a reported limitation, with the strong-signal positive control as the evidence that the mechanism works when the signal allows it.

---

## 6. Proposed solutions (ranked)

1. **Build a separation test bed before adding more fitter variants.**
   Plant a non-prognostic program A (2–5% of variance) and a prognostic program B (0.5–1%). Let them share 30–60% of genes, with correlated scores, so EBMF at the working K returns a mixture. Keep realistic survival signal and add permuted-survival null cells.
   Primary metrics: correlation with B's loadings, and precision/recall of B-unique genes among top genes, against the two-step fit.
   *Why:* every candidate so far was judged against a target that may be out of reach for any method. This test bed measures what DeSurv actually demonstrates, and gives the real-data claim a matching simulation.

2. **Supervised rotation within an expression subspace.**
   Fit EBMF with K′ ≥ K programs. Hold the subspace fixed, or let it move only slightly. Have survival choose the K′×K mixing M, so that F_sup = F_EBMF·M with sparsity re-imposed through the F prior. Optimize expression fit + w·Cox over M.
   *Why:* this restricts supervision to the separation problem by construction. It has K′·K parameters instead of p·K, so a larger w is safe and M3 cannot happen. It also gives an interpretable output, "program k was rotated toward survival by angle θ", and a natural null (the rotation under permuted survival).
   *Open question:* how to keep the sparse point-Laplace structure after mixing. Options are to refit F's sparse posterior given the mixed scores, or to put the rotation inside the CAVI sweep as an extra block.

3. **β-decoupled, share-controlled survival message (DeSurv rule in Bayesian form).**
   In the F update, use a unit-effect survival message: sign(E[β]), or a floor on E[β²]. Set a per-program weight each sweep so that survival's directional precision share equals a target s (about 0.05–0.33).
   *Why:* targets M2, the one mechanism no arm has addressed, and puts SSBMF on DeSurv's α scale.
   *Must be combined with 4 or 5,* otherwise it overfits through M3. The adaptive weight gives up a fixed objective, so it must be evaluated out of sample.

4. **Restrict survival's directions.**
   Use a hard top-r projection for the Cox term only, with r from {10, 25, 50, 100} by inner CV. Prediction uses V_r V_rᵀ F.
   *Why:* removes the null-space and low-variance escape route (M3). In the separation framing, the cost (excluding prognostic directions below rank r) mostly disappears, because separable programs live in the top subspace.

5. **Nonnegative unit-norm variant as an alternative to 4.**
   *Why:* this is DeSurv's implicit regularizer. Contrasts are impossible, so most low-variance directions are unreachable. Combine it with 3.

6. **Keep as infrastructure, not as solutions:**
   - Guarded or monotone updates (M6).
   - Fixed τ, or a shared prior bounding τ_j away from zero (M4).
   - Per-sweep traces of survival share, β, η-variance by PC band, min τ and the per-term objective.

**Not recommended:**
- Large fixed w_S without restriction.
- np/d-style equalization.
- Continuation from small weights without restarts (Hughes et al., 2018).
- CoxNMF-style unnormalized weights with best-iterate selection.

---

## 7. How to tell whether a change helped

Read four layers, in order:

1. **Engagement:** survival share reached its target, β did not collapse, η variance stayed in the top PC bands, min τ stayed healthy. If a change didn't engage, report that, not a null result.
2. **Movement:** loading correlation with the two-step fit. Necessary, but not sufficient.
3. **Accuracy:** correlation with the planted program and gene-level precision/recall. This separates help from overfitting.
4. **Prediction and specificity:** held-out partial log-likelihood per event, C, calibration, and false-active programs under permuted survival.

A real mechanism should show a monotone dose-response over its knob (s, r or w). Test single changes against a matched baseline first, then test the leading pair (3 × 4, or 2 alone) in a factorial design, because the mechanisms are expected to interact.

On real data, the separation framing implies these success criteria:

- A prognostic program whose top genes differ from its EBMF counterpart and are more coherent (enrichment).
- Other programs stay close to EBMF (the change is local).
- Stability across folds and starts.
- Per-program hazard ratios that replicate in the external cohorts.
- Added value over PurIST and DeCAF.
