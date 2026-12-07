# Plan: lab-meeting issues, the prelim deck, and the survival-supervision proposal

Written 2026-12-04, reorganized 2026-12-06. Prelim exam: **Monday 2026-12-07, 1pm ET.**
Presented deck: `bios-dissertation/slides/prelim/draft/prelim_deck.html`.
Codex makes the changes from the briefs in
[`docs/prompts/2026-12-05-prelim-codex-briefs.md`](../prompts/2026-12-05-prelim-codex-briefs.md).
Claude reviews each result. Andrew accepts, edits or rejects every slide change from a
preview before it goes into the deck.

---

## 1. Status at a glance

### Done

Completed work from the original phases (4 Dec to 6 Dec). The earlier phase-by-phase
text is in git history (`2350b5e4` and before).

| Item | Issue | Result | Where |
|---|---|---|---|
| Original Phase 0: branch policy and moving work to `main` | – | Deck and notebook work goes on `main`, and the supervision branch holds experiments only (Andrew, 12/4). Local `main` was rebased onto `origin/main`. The lab-deck and Part III commits are on `origin/main`. Supervision code (11/28 screen) stays on `ssbmf/survival-supervision-yfb`. | git, memory note |
| Original Phase 1: EBMF rank under the same training CV | #10 | EBMF selects K = 5 (4/5 partitions repository fit, 3/5 flashier, averaged curve K = 5), the same as SSBMF. Flashier's own greedy rank is at least 50. | `docs/findings/2026-12-04-ebmf-rank-cv-findings.md` |
| Original Phase 2: 12/4 progress-book chapter | – | Live on the progress-book site, with the issue table, the EBMF rank result (five partitions) and the supervision diagnosis and candidate fixes. Reviewed before publishing. | `docs/progress_book/chapters/2026-12-04.qmd` |
| Would a training-only refresh change the preprocessing choices? | #12 | No. In the 11/12 training-only redo every alternative had *lower* CV C than the incumbent: D2 screen −0.012, per-sample scaling −0.020, rank-z scaling −0.017. K was re-chosen on training data (7 → 5). No refit is needed, only a wording fix. | `training_cv_redo_2026-11-12/paired.csv` |
| Draft reply to #10 and slide 51 text | #10 | Drafted, not posted |
| Plan reorganized; Codex briefs written | – | This document and the briefs (12/6) | `docs/prompts/2026-12-05-prelim-codex-briefs.md` |
| Candidate proposal slide, first preview | #11, #9 | Rendered for review, not in the deck | `bios-dissertation/slides/prelim/draft/preview/proposal_preview.{qmd,png}` (git-ignored) | `docs/notes/2026-12-04-ebmf-rank-issue-reply-and-slide-draft.md` |

### Before Monday 1pm (top priority, in order)

1. **Brief A: deck edits, one at a time, each previewed** (Section 2).
2. **Agree on the supervision-balance proposal** (Section 3). The proposal slide (A4)
   needs it, and the slide may be all that the deck can show.
3. **Brief B: derivation check, then the ω experiment.** It runs overnight Sunday after
   Brief A. Its result goes on a slide only if it meets the criteria in Section 4
   (Brief C).

### Issue progress after Brief A (12/6; notes only, nothing posted to GitHub)

| Issue | State |
|---|---|
| 7, fewer words and equation slides | The new proposal slide is equation-led. The rest waits until after the prelim. |
| 8, slide 50 distributions | Addressed: the box-plot figure is on the slide. Reply not posted. |
| 9, scale expression and Cox terms | The weighted objective is on the proposal slide and Brief B tests it. Open until the experiment and the simulation gate. |
| 10, EBMF rank | Addressed on slide 51 and in the notes. Reply not posted. |
| 11, plan slide and real-data results as pending | Addressed: results moved to backup, proposal slide added. The timeline slide waits until after the prelim. |
| 12, "scored once" | Wording fixed. The paper items (which choices external C informed, holding out an unscored cohort) stay open. |
| 13, interval coverage | Aim 1 wording softened and notes added. The cause stays open and depends on the supervision fix. |
| 14, 15 | Untouched, after the prelim. |

Replies to the issues and the lab-meetings checklist wait until after the prelim.

### After the prelim (in order)

1. Supervision balance: full derivation, implementation, simulation gate and real-data
   CV, then decide whether to adopt (issues #9 and #11). Section 3 is the plan.
2. #14: false-active scorer fix and rescoring (refit the supervised arms with E[β²]
   saved).
3. #13: why the coefficient intervals undercover. This depends on the supervision fix.
4. #12: for the paper, list in the chapter which choices external C informed, and
   consider holding out one cohort that has never been scored.
5. #15: patient-overlap check and wording, as part of the M-modality work.
6. M-modality extension.
7. #7: fewer words per slide, equation slides, click reveals, for later talks and the
   defense. Keep definition cards that help committee members from other areas.
8. Timeline slide and go/no-go date for the supervision weight. Fallback backup slide
   only if needed.
9. Post the #10 reply and tick the lab-meetings#5 boxes, only after Andrew approves.

---

## 2. Brief A: deck edits before Monday

The edits go directly into `bios-dissertation/slides/prelim/draft/prelim_deck.qmd`, the
deck that will be presented. Do not run `assemble_prelim.py` or `make_prelim_part3.py`,
because both would overwrite these edits. Porting the edits back to
`rashid_lab_talk.qmd` or `ssbmf_talk.qmd` is optional and comes later.

For each item, Codex drafts the change and renders a preview containing only the changed
slides, with a PNG thumbnail. Then it **stops** until Andrew accepts, edits or rejects
it. Only then is it applied and committed. Prelim slide numbers count the title slide
as 1.

| # | Slide | Change | Status |
|---|---|---|---|
| A1 | 51, rank selection | Card: "EBMF under the same cross-validation also selects K = 5." One notes bullet and one `Question: EBMF rank` item (numbers in the #10 draft note). | done 12/6, deck commit 9f374af; EBMF line worded as "Unsupervised Model: Under the same cross-validation procedure, EBMF also selects rank K=5." |
| A2 | 47 and its notes, plus any "scored once" text | Replace "scored once" with Andrew's wording: **"All settings of the final model were selected by cross-validation in the training cohorts."** Add a `Question: external scoring history` item (earlier development scorings, the 11/12 training-only redo, alternatives all lower). | done 12/6, deck commit e672c0f. Final wording: all settings were selected by cross-validation in the training cohorts and the external cohorts only scored the frozen fits. The history question was dropped by Andrew, so the notes have no ready answer on earlier scorings. |
| A3 | 40, aims, item 1 (#13) | Revise for now instead of dropping the aim. Proposed: "Model molecular data and survival together, with posterior uncertainty for the survival associations." Add a notes item saying interval calibration is still being checked (0/30 coverage in simulation at w_S = 1). | done 12/6, deck commit aefb90a, plus notes on why the intervals undercover (attenuated coefficients, cause not isolated) and how it would be addressed |
| A4 | New slide after 52 | **Proposal slide** with the content in Section 3.6, once Andrew agrees on it | done 12/6, deck commit 72bc526. Backup derivation placed first in a new Methods group in Backup - Part III. A results slide would follow only if Brief B qualifies. |
| A5 | 53–57 → backup; 58 take-home; 60 limitations | Move the five real-data result slides to the start of Part III backup unchanged. Revise the take-home and limitations so no main slide relies on them. The current findings and limitations stay. They will be updated if the experiment gives new results. | done 12/6, deck commit 33d4a7a. The moved slides sit in the "Real PDAC data" backup group, not at the very start of the backup. Slides 51 and 52 stay in the main deck for now and may be dropped or trimmed after Brief B. |
| A6 | 50, faint-program recovery (#8) | Build violin and boxplot versions beside the current figure. Andrew picks one or keeps the current figure. | done 12/6. Box plot chosen. Script commit 7a2a50f9, deck commit 43984db. |
| A7 | whole deck | Render, check overflow and the math, recompute Part III timing, commit and push | done 12/6, bios-dissertation pushed through c4b453b. Part III notes run 58.5 minutes, 148 slides, no overflow at 1920x1080. |

---

## 3. The supervision-balance proposal (to agree on before A4 and Brief B)

### 3.1 Why survival has almost no influence now

The training data have N = 273 patients, P = 2,218 genes and d = 139 deaths.

- **Size.** The expression likelihood has N·P = 605,514 Gaussian terms. The Cox partial
  likelihood has 139 terms, one per death. At w_S = 1, survival supplies at most about
  1.5 × 10⁻⁴ of the loading precision along survival-active programs, and the PDAC
  loadings match EBMF (r > 0.9999).
- **F and β hold each other in place.** Survival's pull on the loadings is proportional
  to E[β] (its precision contribution to E[β²]). β is estimated from scores built from
  those loadings. Starting from near-EBMF loadings, β is small, so survival pulls weakly
  and the loadings stay near EBMF. DeSurv avoids this with a step rule that divides out
  the size of β.
- **What breaks at large weights (11/14 saved fits, 11/20 findings).** w_S ≈ 390
  converged, with the loadings still mostly in the top 5 expression PCs. w_S ≈ 2,500 and
  7,500 did not converge. In those fits:
  - The per-gene noise precision τ_j collapsed on a few genes.
  - Loading mass moved into directions with no expression variance.
  - The fit separated training survival.

  With p > n, a large weight makes fitting training survival through low-variance
  expression directions worth more than describing expression (break-even about
  w_S = 110). DeSurv cannot do this, because it uses one common noise level and
  nonnegative loadings.

The problem is technical, not biological.

### 3.2 The weighted, normalized objective

Following the advisors' "fundamental idea": write the likelihood exactly, weight and
normalize its two parts, and carry that through to the ELBO.

Joint likelihood (YFB model):

p(Y, t, δ | L, F, τ, β) = ∏ᵢⱼ N(yᵢⱼ ; lᵢᵀfⱼ, 1/τⱼ) × PL(β ; YF),

with PL(β; YF) = ∏_{i: δᵢ = 1} exp(ηᵢ) / Σ_{j ∈ R(tᵢ)} exp(ηⱼ) and η = YFβ.

Weighted, normalized ELBO, with ω ∈ [0, 1):

ELBO_ω = (1 − ω)/(NP) · E_q[log p(Y | L, F, τ)] + ω/d · E_q[log PL(β; YF)] − KL(q ‖ p).

- **Each likelihood is divided by the number of terms it sums over.** That is NP for
  expression and d for the Cox partial likelihood, which sums over deaths. This fixes the
  ratio of the per-term averages for any N and P. It does not make ω fully
  dataset-invariant: survival's share of each gene's loading precision still falls
  roughly as 1/P (ρ ≈ [ω/(1 − ω)] E[β²] / (τ_j P v_k²)), so the selected ω can differ
  across datasets and is chosen by CV. DeSurv divides the same way: by ‖X‖², which is
  about NP for standardized data, and by the number of events.
- **d, not N (decided 12/6).** The Cox partial likelihood sums over the d deaths, so
  dividing by d averages it, as DeSurv does. Dividing by N is noted as an alternative.
  It differs by a constant (N/d = 1.96 here) that CV absorbs. DeSurv uses N only through
  ‖X‖² on the expression side.
- **KL terms (Andrew's question).** They involve only q and the priors, not the
  likelihood, so their form does not change. This matches the advisors' reading of
  equation 6. But the *scale* of the likelihood terms relative to the KL terms decides
  how strongly the data override the priors. Taken literally, (1 − ω)/(NP) makes all of
  the expression data count as less than one observation, so the priors would shrink the
  loadings to zero. The empirical-Bayes priors did exactly this when the multimodal fit
  tempered a likelihood.
- **The fix for that (corrected 12/6).** Divide the KL terms by NP as well, which is
  the same as multiplying only the two likelihood terms by c = NP. Multiplying the
  whole objective, KL included, by a constant would change nothing, because the
  maximizer stays the same. The fitted objective is therefore

  F_ω = (1 − ω)/(NP) · E[log p(Y | L, F, τ)] + ω/d · E[ℓ_Cox(YFβ)] − (1/NP) Σ_k KL_k,

  which, multiplied by NP, is expression weighted by (1 − ω), survival weighted by
  ω · NP/d and the KL terms unchanged. At ω = 0 it is exactly EBMF. Down-weighting
  expression by (1 − ω) gives the priors relatively more pull, by 1/(1 − ω), which can
  shrink the loadings at large ω. That is a reason to watch reconstruction and the
  loading norms. The two choices for the likelihood constant:
  - c = NP/(1 − ω): expression weight 1, survival weight **w_S = ω/(1 − ω) · NP/d**.
    This is the existing fitter with a reparametrized w_S, so no new model code is
    needed.
  - c = NP: expression weight (1 − ω), survival weight ω · NP/d. Both terms are
    weighted, as in the advisors' form. This needs a new expression-weight argument in
    the L, F and τ updates. It differs from the first choice only by priors that are
    1/(1 − ω) times stronger (1.4× at ω = 0.3).
  **Decided 12/6: c = NP**, so expression is weighted by (1 − ω) and survival by
  ω · NP/d, as on the slide. ω is bounded in [0, 1] either way, and both choices make
  the same ratio, so both apply to any dataset. The difference is that c = NP weights
  both terms explicitly. It needs one opt-in expression-weight argument that multiplies
  the expression precision and mean contributions in the L and F updates. If τ is a
  point estimate without a prior, its update does not change. Brief B adds it with
  tests, and keeps the w_S-only form as a cross-check. ω = 1 is excluded, because with
  no expression term the factors are not identified.
- **Review caveats (independent review, 12/6).** The algebra checks out: F_ω is the
  ELBO of the power posterior ∝ p(Y | ·)^{1−ω} PL^{ωNP/d} g, divided by NP. ω = 0 is
  EBMF, and the τ̂_j update is unchanged for ω < 1. Three points to carry into Brief B:
  1. **ω is a larger survival weight on a bounded scale.** ω = 0.025 already equals
     w_S ≈ 110, where earlier fixed weights began to fail, and ω = 0.3 equals
     w_S ≈ 1,870. The grid must stay dense near 0. The safeguards, not the
     reparametrization, are what should make larger ω usable.
  2. **Separation risk.** Survival's power ωNP/d is large while KL(q(β)) keeps weight 1,
     so the β prior offers little resistance. Report E[β], SD(β) and the training-C
     jump, and state the `survival_block_weight` setting.
  3. **E[ℓ_Cox] is the existing quadratic (Taylor) surrogate**, so "ELBO" means the
     surrogate bound the fitter already uses, and PL is a pseudo-likelihood.

ω on the w_S scale (d normalization; N normalization gives half of these values):

| ω | 0.01 | 0.03 | 0.05 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 |
|---|---|---|---|---|---|---|---|---|
| w_S | 44 | 135 | 229 | 484 | 1,089 | 1,867 | 2,904 | 4,356 |

### 3.3 What reweighting alone can and cannot do (Andrew's "are we confident?")

- **It will raise survival's share of the loading precision.** The share is
  w_S·A_surv / (A_gen + w_S·A_surv), so it moves from parts per million toward percents
  as ω grows. This is what Andrew wants to see first.
- **By itself it is the same family of fits the 11/13–11/14 studies ran.** Their
  w_S ≈ 390, 2,500 and 7,500 correspond to ω ≈ 0.08, 0.36 and 0.63. Amber's α of
  0.3–0.4 maps into the range that degenerated with the current fitter. So with the
  current fitting procedure, reweighting is expected to repeat that outcome: little
  change at small ω, and separation and non-convergence at large ω. Amber's α is not
  directly comparable to ω, because DeSurv's steps also rescale the survival gradient
  and its loadings are nonnegative with a common noise level.
- **What DeSurv does differently, and what each difference prevents** (11/20 findings,
  DeSurv source):

| DeSurv | SSBMF now | Consequence for SSBMF | Proposed counterpart |
|---|---|---|---|
| Both losses normalized (‖X‖², events) and weighted (1 − α), α | w_S on survival only, unnormalized | Survival is about 10⁻⁶ of precision at w_S = 1 | ω objective (Section 3.2) |
| Point estimates, no priors | Variational posterior with empirical-Bayes priors and KL terms | Down-scaling the likelihood lets priors empty the loadings | overall constant c = NP |
| Survival gradient rescaled to α × the reconstruction gradient, independent of β's size | Survival's pull on F is proportional to E[β] and E[β²] | F and β hold each other near EBMF | later candidate: β-decoupled step |
| One common, fixed noise level | Per-gene τ_j | τ_j collapses on a few genes at large weights | common or fixed τ |
| Nonnegative, unit-norm loadings on rank-transformed data | Signed loadings on z-scored data, p > n | Survival fit through low-variance gene contrasts | survival limited to the top-r expression PCs (or a nonnegative prior) |
| Bounded multiplicative steps with backtracking, accepted only if the loss falls | Closed-form updates that stop ascending at large w_S | Non-convergence | guarded (monotone) updates |
| α, k, λ by Bayesian optimization of CV C, with warm starts | w_S grid by CV partial likelihood | – | joint (K, ω) CV |

  DeSurv's results may owe as much to these constraints as to α itself (11/20 findings).
- **Candidate ladder.** Tonight's screen tests the ω objective, with τ fixed at the
  EBMF values versus estimated, and the existing guarded updates. If that is not
  enough, the later candidates are, in order:
  1. survival limited to the top-r expression PCs
  2. a β-decoupled survival step (DeSurv's gradient rescaling)
  3. one common noise level
  4. nonnegative loadings with point-exponential priors (they lowered training C by
     0.023–0.085 at w_S = 1)

  Per-gene τ is the EBMF default (flashier `var_type = 2`) because genes differ in
  noise. Fixed τ was tested on 10/30. It prevented the explosions but did not recover
  the program on its own.
- **So the proposal is the weighted objective plus fitting safeguards that target the
  observed failure:**
  1. **One common noise precision τ, or τ fixed at the EBMF values.** This removes the
     per-gene collapse. It is DeSurv's setup and is already available
     (`tau_fixed`/`tau_init`).
  2. **Restrict the survival term to the leading expression directions** (top r
     training PCs in the Cox term only). This removes the low-variance escape. It needs
     code, so it comes after the prelim.
  3. **Monotone (guarded) updates**, so every accepted step improves the objective.
     The 11/28 guards exist.
  4. **Optionally, a β-decoupled survival step (DeSurv rule)** to break the F–β lock.
     This is a later candidate.

### 3.4 Choosing the weight and the rank

- **Coarse, then fine.** After the coarse grid, add points inside the ω region where
  survival's share rises but reconstruction and held-out C have not yet degraded.
- **Joint training CV over (K, ω)**, over the full range ω ∈ {0, 0.005, 0.01, 0.02, 0.03,
  0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9} (dense near 0, where w_S passes the values that
  failed before) and
  K ∈ {3, …, 7}. ω's bounded range makes the grid easy to specify. External cohorts are
  scored only after the final choice.
- **Later:** a prior on ω (or w_S), so the data choose the balance.

### 3.5 How a candidate is judged, in order

1. **Engagement:** survival's share of the loading precision rises well above parts per
   million.
2. **Movement:** the loadings differ from EBMF (matched |r| well below 0.99).
3. **Balance:** expression reconstruction (expression log likelihood or held-out
   reconstruction error) must not degrade badly. ω is a balance between the two terms,
   not a push to improve one of them.
4. **Concordance:** track training C and held-out (validation-fold) C. Then the
   simulation recovery / false-active / convergence gate decides adoption.

Movement without generalization means overfitting, which is what the large-w_S fits
did. So layers 1–2 are the first signs of success, and layer 3 decides adoption.

### 3.6 Proposed slide (draft text for A4)

Second preview (Andrew's edits applied), rendered 12/6:
`bios-dissertation/slides/prelim/draft/preview/proposal_preview.png` (source `.qmd`
beside it). Title "Proposal for solving the survival-supervision balance issue".
A callout box, then the current objective in small type and the proposed F_ω in the
slide-46 notation, with the new factors in orange. Below it, three cards: supervision
influence is currently weak, keeping larger weights stable, and selection and
evaluation of ω. The text below is the earlier draft, kept for
reference.

**Title:** Proposed fix: weight and scale the expression and survival terms, then choose
the weight by cross-validation

**Left, "Why survival has little influence":**
- 605,514 expression terms (N × P) against 139 Cox terms (one per death)
- Survival's pull on the loadings grows with β, which stays small, so the fit stays near
  EBMF
- Large unscaled weights overfit through low-variance genes when p > n

**Right, "Proposed objective"** (centered equation):

ELBO_ω = (1 − ω)/(NP) · E_q log p(Y | L, F, τ) + ω/d · E_q log PL(β; YF) − KL

- ω ∈ [0, 1]: ω = 0 is EBMF, and ω means the same for any N and P
- A common noise level and survival restricted to leading expression directions guard
  against overfitting
- (K, ω) chosen jointly by cross-validation
- Success: larger survival share of precision, loadings distinct from EBMF, and held-out
  C and simulated recovery maintained

**Notes (about 1.25 min)**, with Questions after `-----`:
- KL terms unchanged, overall scale (Section 3.2)
- N or d
- relation to DeSurv's α
- why not just a large w_S (break-even about 110, w_S = 10 lost a weak program in
  simulation)
- technical, not biological

---

## 4. Brief B: derivation check and the ω experiment (overnight Sunday, after Brief A)

Brief B runs on branch `ssbmf/omega-weight`, cut from `ssbmf/survival-supervision-yfb`,
in the main checkout once Brief A is done. No worktree is used.

1. **B0, derivation note, then STOP for review.** It goes from the exact likelihood to
   the weighted ELBO and the coordinate updates, and shows:
   - which precision and mean terms take the weights in the L, F, β and τ updates
   - that the KL form is unchanged
   - the overall-scale choice
   - N or d

   It cross-checks against the YFB full derivation (ELBO and F-combination equation),
   `MF_Derivations_UpdateAlgo_REVISED.pdf` eq. 6, and DeSurv's `calc_loss_cpp` and
   `update_W_damped_backtrack` (normalization by ‖X‖² and events, gradient-share step).
   It confirms in code that `w_S` enters exactly where the note says, and records the
   `survival_block_weight` choice (whether KL(q(β)) is also weighted). Claude (Opus)
   reviews the note before any fit.
2. **B1, register** the screen in `docs/plans/` and the attempts log.
3. **B2, full-data fits at K = 5**, with the c = NP form (new opt-in expression weight) and the w_S-only form as a check. ω ∈ {0, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9},
   crossed with τ estimated per gene versus τ fixed at the ω = 0 values. For each fit,
   report:
   - convergence and the objective trace
   - survival share of loading precision per program
   - matched |r| with EBMF
   - E[β] and SD(β)
   - min τ
   - training C
4. **B3, overnight joint CV** over K ∈ {3, …, 7} × the ω values that converged in B2,
   with the seed-2026 folds and held-out within-cohort C.
5. **B4, findings note** with the layered verdict from Section 3.5. External cohorts are
   not used.

**Brief C, a results slide.** It goes in only if some ω meets all of the following and
Andrew approves:
- the full fit and at least 4/5 folds converge
- survival share ≥ 5% on a survival-active program
- matched |r| with EBMF < 0.95
- held-out C not lower than ω = 0 by more than one fold SE

It is labeled preliminary (training data only, simulation gate not yet run).

---

## 5. Decisions record

| Date | Decision |
|---|---|
| 12/4 | Deck and notebook work goes on `main`. `ssbmf/survival-supervision-yfb` holds supervision experiments only. |
| 12/5 | Real-data result slides (53–57) move to backup, so known-flawed results are not presented. Slides 51–52 stay. A proposal slide follows 52. |
| 12/5 | Timeline slide, go/no-go date, aim tags, coverage backup slide and #7 wait until after the prelim. A fallback backup slide only if needed. |
| 12/5 | Defense 2027-04-09. Thesis to the committee 2027-03-18. Abstract 2027-03-04. |
| 12/6 | Every slide change is previewed and approved before insertion. Edits go into the bios-dissertation deck directly. Brief A runs before Brief B, one at a time. |
| 12/6 | #12 wording: "All settings of the final model were selected by cross-validation in the training cohorts." |
| 12/6 | #15 overlap waits for the M-modality work. |
| 12/6 | Cox term divided by d (deaths), with N as a noted alternative. Overall constant c = NP, so expression has weight (1 − ω) and survival ω · NP/d. ω grid covers the full range. Success signs: rising survival share, loadings less similar to EBMF, training and held-out C tracked. |
| 12/6 | Proposal slide approved and inserted. Backups in all three parts are grouped under Carolina-blue subsection dividers (Part I: model and weights, simulation results, design properties and trial planning. Part II: designs, model and setup, grid results, robustness and sensitivity analyses, case-study planning. Part III: methods and the proposed objective, simulation results, real PDAC data, methylation extension). The five moved real-data slides sit with the real-data backups. |
| 12/6 | Slide 50 uses the box-plot figure. The "Freeze the fits before external scoring" text in the slide 47 figure stays. Slide 47 and aim 4 keep naming the external cohorts. Slides 51 and 52 stay for now and may be dropped or trimmed after Brief B. |
- 2026-12-06: Brief B runs in its own worktree, with the ignored result caches copied in. The canonical fitter gets an opt-in fixed τ (B0c). Guarded updates are not implemented for this screen. A falling objective trace counts as non-convergence instead.
- 2026-12-06 night, results (both branches unmerged, code not yet independently reviewed):
  - `ssbmf/omega-weight` (Brief B): the weight works through ω = 0.09. Survival's directional share rises from 0.44% to 28%, matched |r| with EBMF falls to 0.87, and reconstruction RMSE rises 0.753 → 0.759. All fits separate (training C = 1) at ω ≥ 0.10. Best held-out C is 0.658 at K = 5, ω = 0.05, against 0.644 for the two-step reference (+0.014, SE 0.008). No weight met the results-slide criteria.
  - `ssbmf/omega-separation`: survival-block weighting and a tighter β slab did not move the cliff. At ω = 0.08, survival-block weighting reached |r| 0.68 but lost held-out C, with only 1/5 folds converged.
- 2026-12-07 morning: Andrew runs the top-r survival screen (`ssbmf/omega-topr`, Brief D in `docs/prompts/2026-12-05-prelim-codex-briefs.md`) to test whether limiting the Cox term to the leading expression directions removes the cliff. Then a preliminary-results slide goes after the proposal slide, previewed first and labeled preliminary and training-only. Advisors encouraged showing preliminary results that move in the right direction.
- 2026-12-07, top-r screen (`ssbmf/omega-topr`): restricting survival to the leading 10–50 expression directions removed separation. All 18 full fits and 225 fold fits converged. Program 5's matched |r| with EBMF fell as low as 0.14, reconstruction RMSE rose at most 3%, and held-out C stayed within noise of the two-step reference. Programs 1–4 barely moved.
- 2026-12-07, prelim decisions (Andrew):
  - Configuration fixed by the plateau rule: K = 5, r = 50, ω = 0.15. K stays at 5 for the prelim. A full joint (K, r, ω) CV comes after it.
  - Tier 1 for the main deck (Brief E figures). Tier 2 (Brief F) is the backup real-data replication, with external cohorts scored once after the configuration is frozen. Every new result is labeled preliminary.
  - Deck restructure (revised by Andrew): move only slide 51 (unit-weight rank) to backup. Slide 52, the negative precision-share and correlation result, stays and leads into the proposal. Main order: simulation recovery → unit-weight precision share and correlation → proposal → new rank selection → new precision share and correlation. The "what we tried" table goes to backup, and its content is carried in the script of the new results slides. The ω-path figure and the Tier 2 slides start in backup, and Andrew decides main or backup after reviewing them. Nothing is deleted. The new results focus on survival's precision share, loading correlation with EBMF, and stable concordance.
  - Wording: "survival restricted to the leading expression directions". DeSurv one-liner: DeSurv prevents overfitting through nonnegative loadings, while SSBMF keeps signed loadings and restricts survival to the leading expression directions (the supervised-PCA idea).
  - Notes caveat: the leading directions carry the most expression variance, not necessarily the most prognostic signal. A faint program outside the top r is invisible to survival, so r is a tuning choice and the simulation gate must check it.
- Post-prelim additions:
  - Independent review of `ssbmf/omega-weight`, `-separation`, `-topr` and `-exhibits` before any merge.
  - The simulation gate with `survival_rank`, including a faint program outside the top r.
  - Full joint (K, r, ω) CV, or priors on K and ω so the data select them instead of a grid (for K, the empirical-Bayes priors already shrink unused programs, so start from a larger K and prune).
  - Reopen nonnegative factorization as one registered study: rank-transformed input, point-exponential priors on L and F, the ω objective with and without the restriction, re-run K selection, and a nonnegative planted-program simulation. The earlier rejection ran with negligible supervision on z-scored input, so it is not valid evidence.

## 6. Issue index

| Issue | Ask | Disposition |
|---|---|---|
| [#7](https://github.com/andrew-walther/multiomicsGEP/issues/7) | Fewer words, equation slides, click reveals | after the prelim |
| [#8](https://github.com/andrew-walther/multiomicsGEP/issues/8) | Slide 50 (lab 13) distributions | A6 |
| [#9](https://github.com/andrew-walther/multiomicsGEP/issues/9) | Scale expression and Cox terms to parity | Section 3; implementation after the prelim |
| [#10](https://github.com/andrew-walther/multiomicsGEP/issues/10) | EBMF rank, benefit over EBMF | done; A1 |
| [#11](https://github.com/andrew-walther/multiomicsGEP/issues/11) | Plan slide, real-data results as pending; timeline comment | A4, A5; timeline after the prelim |
| [#12](https://github.com/andrew-walther/multiomicsGEP/issues/12) | "Scored once" overstates external validation | A2; paper items after |
| [#13](https://github.com/andrew-walther/multiomicsGEP/issues/13) | Coefficient intervals undercover | A3 wording; cause after |
| [#14](https://github.com/andrew-walther/multiomicsGEP/issues/14) | False-active scorer undercounts | after the prelim |
| [#15](https://github.com/andrew-walther/multiomicsGEP/issues/15) | Methylation patients overlap training | with the M-modality work |
| [lab-meetings#5](https://github.com/rashidlab/lab-meetings/issues/5) | Action-item checklist | replies after Andrew approves |

Key sources:
- `docs/findings/2026-11-20-supervision-influence-brainstorm-findings.md`
- `docs/findings/2026-11-13-share-targeted-weight-findings.md`
- `docs/findings/2026-11-28-survival-supervision-screen-findings.md`
- `docs/prompts/2026-12-04-survival-supervision-handoff-prompt.md`
- the YFB full derivation
- the DeSurv source (`rashidlab/DeSurv`, `src/functions.cpp`) and the DeSurv folder in
  Andrew's OneDrive `papers/`
