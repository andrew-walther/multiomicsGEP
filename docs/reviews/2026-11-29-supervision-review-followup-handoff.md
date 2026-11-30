# Review handoff for the November 28 supervision follow-up

Author: Andrew Walther

## Main findings

No candidate advanced under the November 28 simulation rule. In the
descriptive follow-up, the unit-weight YFB loading shift survives both
one-to-one and span matching. The paired intervals for YFB and both
candidates exclude zero for Fisher z and top-50 precision.

Two limits matter for the next study. The saved simulations cannot establish
how much loading precision survival supplied. In PDAC, the separate ridge
direction's fold-pair correlations are compatible with its permutation
benchmark despite a gain over the refit four-program Cox comparator in
training CV. External scores are unchanged from the original evaluation.

## A1. Seed-paired effects

We replayed the expression inputs at the saved seeds. Both expression
matrices and the saved EBMF loadings match exactly for all 30 primary and
permuted pairs. Each draw resampled seeds jointly across all methods and
both survival conditions. The table gives original minus permuted mean
changes with 95% paired bootstrap intervals. The EBMF changes are exactly
zero, making each within-arm estimate and interval equal to its
difference-in-differences relative to EBMF.

| Method | Fisher z change | Top-50 precision change |
|---|---:|---:|
| EBMF plus Cox | 0.000 (0.000 to 0.000) | 0.000 (0.000 to 0.000) |
| Unit-weight YFB | 0.093 (0.066 to 0.124) | 0.085 (0.052 to 0.121) |
| Separate ridge-Cox direction | 0.100 (0.075 to 0.124) | 0.085 (0.051 to 0.120) |
| Cox screen | 0.214 (0.196 to 0.231) | 0.164 (0.133 to 0.193) |

The Cox screen's larger shift reflects both high primary alignment and
an unusually low permuted alignment. It refers to this matched design,
and does not change the original screening verdict.

[Per-arm means and seed-level SDs](../../results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/permutation_contrast.csv)

## A2. Matching

A one-to-one assignment uses all three planted columns in the prepared
expression units and maximizes summed absolute correlation over distinct
fitted columns. The span analysis uses the centered projection of the
planted weak loading on all nonconstant fitted structural columns.

| Method | One-to-one Fisher z contrast vs EBMF | Span R² contrast vs EBMF |
|---|---:|---:|
| EBMF plus Cox | 0.000 (0.000 to 0.000) | 0.000 (0.000 to 0.000) |
| Unit-weight YFB | 0.093 (0.066 to 0.124) | 0.046 (0.030 to 0.065) |
| Separate ridge-Cox direction | 0.101 (0.076 to 0.125) | 0.041 (0.037 to 0.046) |
| Cox screen | 0.218 (0.201 to 0.235) | 0.069 (0.061 to 0.079) |

For YFB, one-to-one top-300 precision increased by 0.0176 (95% interval
0.0099 to 0.0254). This is smaller than its top-50 shift. The draft uses
the one-to-one assignment for both lists because it identifies a single
matched column. An exact gene-weight tie is broken in source gene order.

[Alternative matches and gene precision](../../results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/matching_robustness.csv)

## A3. Signal strength

The canonical checkpoints lack patient-score means `EL`, their second
moments `EL2` and coefficient second moments `EBeta2`. Loading means,
coefficient means and gene precisions alone cannot give the ratio used by
`share_targeted_ws()`. Even its upper-bound calculation needs `EL` and
`EBeta2`. We left the share missing for all three simulated cells.

For a pair with true log hazards $\eta_i,\eta_j$, the probability that
the higher-risk patient fails first, before censoring, is
$\operatorname{logit}^{-1}(|\eta_i-\eta_j|)$ under a common PH baseline.
Mean oracle concordance over validation pairs was 0.680 in primary, 0.675
in preservation and 0.923 in the very-strong-signal cell. PDAC within-cohort
CV C was 0.645 for EBMF plus Cox, 0.655 for unit-weight YFB and 0.636 for
the separate arm. Fitted PDAC CV C and uncensored oracle C measure
different quantities. Their comparison cannot establish a precision-share
difference.

[Oracle C and moment availability](../../results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/share_bridge.csv)

## A4. PDAC ridge direction

| Fold-pair metric | Observed mean | Null median | Null central 95% range | Null draws at or above observed |
|---|---:|---:|---:|---:|
| Absolute loading correlation | 0.514 | 0.488 | 0.411 to 0.523 | 6 of 20 |
| Top-50 overlap, genes | 8.4 | 6.85 | 5.18 to 9.14 | 1 of 20 |

Two independent lists of 50 among 2,218 genes would overlap by 1.13 genes
on average. The shared permutation is the relevant comparison for correlated
folds. Each timed event pair stays within its original cohort, outer fold
and pattern of discovery membership. One draw applies across all folds
and re-estimates the four-program Cox offset and the ridge direction on
fixed centered expression. It is a conditional benchmark, because the
original partitions were stratified on event status. Of 273 patients,
228 could exchange outcomes within the saved blocks.

The fifth direction had mean span R² of 0.017 against the four inherited
expression columns and 0.166 against the full EBMF span. Five-program C was
0.6355 and the refit four-program C was 0.6256. They used the same saved
coefficient-estimation subset, with within-cohort C scored on the original
held-out folds. The paired gain was 0.0099 (descriptive fold SE 0.0054).
Deletion at fixed coefficients gave a secondary gain of 0.0088 (SE 0.0090).
Fold SEs do not account for training overlap. The existing YFB CV difference
over EBMF is consistent with different coefficient estimation on nearly
the same loadings, though the comparison does not decompose the gain.

[Fold-level and null summaries](../../results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/pdac_direction_stability.csv)

## Checks and open questions

Run the two saved-fit commands from the [evaluation report](../findings/2026-11-28-survival-supervision-evaluation-report.qmd).
The simulation command reconstructs only the original designs and never
runs a model fitter. The PDAC command reproduces the saved directions and
CV scores before running the ridge permutation and four-program Cox refit.
Inputs and patient-level objects remain under ignored `data/`. The full
repository suite passed 886 tests.

The [draft registration](../plans/2026-11-29-supervision-fresh-simulation-plan.md)
sets out a proposed PDAC-calibrated cell and paired effects. Review the
minimum worthwhile gains, the design of the separate calibration pilot,
the treatment of fits without an active program, and the feasibility of
132 paired seeds per cell. The sample size targets 90% joint power for
three endpoints under the proposed planning alternatives. Smaller effects
would reduce power. The fresh simulation awaits approval.
