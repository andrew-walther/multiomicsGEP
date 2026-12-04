# Draft reply to issue #10 and suggested slide edits for the EBMF rank result

Written 2026-12-04. Drafts only. Nothing has been posted to GitHub and no deck has been
edited. Source: [EBMF rank findings](../findings/2026-12-04-ebmf-rank-cv-findings.md).

## Draft reply to issue #10

> Thanks Naim. We ran the check under the same training cross-validation that selected
> K = 5 for SSBMF: the 273 TCGA and CPTAC training patients, five folds balanced by cohort
> and event, ranks 2 to 12, held-out within-cohort concordance, and the one-standard-error
> rule. External cohorts were not used. Two EBMF fits were scored: the repository fit with
> the survival weight set to zero, and the flashier package with greedy search and
> backfitting. Both were scored with a Cox model fit on the training-fold scores.
>
> **EBMF also selects K = 5.** On the original partition both EBMF fits select K = 5.
> Across five fold partitions the choice is K = 5 in four partitions for the repository
> fit, three for flashier (K = 6 in one partition for both, K = 4 for flashier in another),
> and four for SSBMF (K = 10 in one partition). On the curve averaged over the five
> partitions the rule selects K = 5 for both EBMF fits and for SSBMF, with mean
> concordance 0.642, 0.641 and 0.643. The curves have the same shape: lower at ranks 2 to
> 4, then flat from rank 5. The two EBMF implementations agree within 0.005 at every rank.
> Flashier's own greedy search on all 273 training patients did not stop before its ceiling
> of 50 factors.
>
> **What this means for the comparison with DeSurv.** At unit survival weight SSBMF is
> effectively EBMF (the fitted loadings correlate above 0.99999), so the supervised model
> does not select a smaller rank than the unsupervised one. That differs from Amber's
> result for DeSurv against NMF, and it is expected here because survival has almost no
> influence on the loadings at this weight. It also answers your second question for now:
> in the external series SSBMF does not beat EBMF (mean C 0.630 against 0.631, paired
> difference −0.001). Whether stronger supervision lowers the selected rank is part of the
> supervision work planned after the prelim. The rule picks the first rank on a flat
> plateau, so these results do not show that K = 5 predicts better than larger ranks.
>
> Details, tables and the registration are in
> `docs/findings/2026-12-04-ebmf-rank-cv-findings.md` and the 12/4 progress chapter.

## Suggested edits to the lab deck (port to the prelim deck afterward)

The "Training cross-validation chose five programs on a concordance plateau" slide
(`rashid_lab_talk.qmd`, line 291) is where the result belongs. Its figure shows SSBMF only.
The edits keep the practiced script intact.

1. **Add one callout card under the figure** in the style of the existing
   `take-home` div:
   "EBMF under the same cross-validation also selects K = 5 (four or five of five
   partitions, depending on the fit). SSBMF and EBMF choose the same rank at unit weight."
2. **Optional second line in the card** (only if it fits): "Flashier's own greedy search did
   not stop before 50 factors."
3. **Add one speaker-note bullet** to the same slide, so the script is unchanged and the
   answer is ready if asked: "We repeated this cross-validation with EBMF, both our fit with
   the survival weight at zero and the flashier package. Both select five, on the original
   partition and on the average over five partitions. At unit weight SSBMF is effectively
   EBMF, so the supervised model does not choose a smaller rank here, unlike DeSurv against
   NMF."
4. **The "SSBMF and EBMF rank survival similarly across external PDAC series" slide
   (line 427):** no change needed. Optionally append to its take-home: "Both select
   K = 5." This ties Naim's two questions together on one slide.
5. **The supervision plan slide (issue #11):** add the DeSurv contrast as one line under
   the goals: "A supervised fit that influences the loadings should also be checked for
   whether it selects a smaller rank than EBMF, as DeSurv does against NMF."

If a rank-curve figure is wanted, the data for it are
`results/benchmark_sim/outputs/ebmf_rank_cv_2026-12-04/e_average.csv`, which has the
averaged mean C by rank for SSBMF and both EBMF arms. Overlaying the three lines on the
existing rank figure would be a figure change, so it is not part of the minimal edit.
Slide numbers shift if a slide is added, and `tools/build_companion.py` keys its guide
by slide number.

## Details to keep in mind

- **The two EBMF fits are the same model here.** The two arms give identical concordance at
  K = 5 on the original partition because unpenalized Cox on K scores does not depend on how
  the factors are rotated. This is a consistency check on the repository implementation
  against flashier, not independent evidence.
- **SSBMF's own supervised fit does not choose a smaller rank than EBMF.** Both pick K = 5
  on the original partition and the averaged curve. The one SSBMF departure is K = 10 in
  seed 2028 and the EBMF departures are K = 6 and K = 4, so differences of one rank are
  within what the plateau allows. This contrasts with DeSurv, where the supervised choice
  was smaller than NMF's, and it should be revisited when the supervision weight is fixed.
  If stronger supervision works, one check is whether the supervised rank drops below the
  EBMF rank under the same rule.
- **The rule selects the start of a plateau.** Concordance is flat from K = 5 to 12 for all
  three fits, and the fold SE (about 0.03) is larger than the differences between ranks.
  K = 5 is a parsimonious choice but is not shown to predict better than larger ranks.
- **Flashier has no natural stopping rank here.** Its greedy search reached the ceiling of
  50 on 273 patients, as it reached 20 in the earlier external runs. Any statement that EBMF
  "chooses" a rank needs the cross-validation, not the package default.
- **Convergence differs between the fits.** The repository fit and SSBMF both stop
  converging within 300 sweeps above K = 6 (172 of 275 fits converged for the repository
  EBMF). Flashier converged in all 275. Concordance for non-converged fits is taken at the
  cap and is kept in all averages.
- **Partitions are not independent samples.** They reuse the same 273 patients and
  measure sensitivity to fold assignment only.
