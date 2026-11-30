# Fresh paired simulation of survival supervision

Author: Andrew Walther

Status: draft, awaiting Andrew's approval

## Question and estimands

Does unit-weight signed YFB move the weak gene program toward its planted
loading more than EBMF followed by Cox? For each fresh seed and cell, fit
each arm on the same expression with the original survival outcomes and
with a shared permutation of the time and event pairs. Use the same
validation expression and keep its outcomes fixed for prediction.

For each metric $m$, calculate the four-way contrast within seed.

$$
D_m = (m_{\mathrm{YFB,real}}-m_{\mathrm{YFB,perm}})
      -(m_{\mathrm{EBMF,real}}-m_{\mathrm{EBMF,perm}}).
$$

The primary estimand is the mean of $D_m$ for Fisher z of the absolute
Pearson correlation between the planted weak loading and its assigned
column. Match the three planted columns jointly to distinct fitted
columns by maximizing their total absolute correlations. The November 28
result persisted under this assignment and fitted-span $R^2$. The
one-to-one rule also identifies a single gene list. Report span $R^2$
as a secondary check.

The co-primary estimands are the same paired contrasts in the fraction
of planted genes among the 50 and 300 highest absolute weights in the
matched column. The planted set has 300 of 2,000 genes. A random list has
expected precision 0.15 for either list length. Break exact weight ties by
the fixed simulation gene order, including zero weights for screened-out
genes. Report the real and permuted means alongside the contrasts.

## Signal grid and PDAC calibration

Use rank five, with log-hazard SD in {0.4, 0.6, 0.8} crossed with nominal
planted expression variance in {0.05%, 0.1%, 0.5%}. Add one PDAC-calibrated
cell. Its target is oracle single-program concordance of 0.62–0.65 and
a directional survival share closest to 0.015% at unit weight. Keep the
training and validation sizes and censoring convention from the November 28
design.

The saved checkpoints lack the posterior moments needed to place the
November 28 cells on the precision-share scale. In a calibration pilot on
separate seeds, lower the log-hazard SD if needed to reach the oracle C
target. Among inputs in that range, select the cell whose median over
seeds of the largest directional share among active programs is closest
to 0.015%. Save the posterior moments used by `share_targeted_ws()`.
Write down the pilot grid, seed range and availability requirement before
running it. Freeze the calibrated cell before testing contrasts on the
main seed range. If the pilot cannot produce eligible shares, return the
calibration for review before drawing confirmatory conclusions.

The PDAC-calibrated cell is the primary inferential cell. Report the
remaining grid as signal-response estimates. The expected pattern is
stronger alignment as survival signal increases, with little change in
the paired permutation reference.

## Proposed margins and sample size

On the primary cell, require each one-sided 95% lower paired Student t
confidence bound to exceed its proposed margin. The margins and planning
alternatives below are effect sizes for review before approval. For gene
precision, a margin of 0.02 at 50 genes is one extra planted gene per
list on average. At 300 genes, 0.01 is three extra planted genes.

| Estimand | Minimum gain | Planning alternative | Paired SD | Seeds needed |
|---|---:|---:|---:|---:|
| Fisher z | 0.025 | 0.060 | 0.08409 | 72 |
| Top-50 precision | 0.020 | 0.050 | 0.09850 | 132 |
| Top-300 precision | 0.010 | 0.018 | 0.02220 | 95 |

Use 132 fresh paired seeds per cell, 296001 through 296132, with the same
seed paired across methods and survival assignments. The planning target
is at least 90% probability of clearing all three margins under the listed
alternatives. Power each paired t test at $1 - 0.10/3$ with one-sided
alpha 0.05 and effect equal to the alternative minus the margin. The
largest resulting sample size gives the joint target by the union bound.
The first two SDs are the larger of the best-match SD and the corresponding
one-to-one SD. The top-300 SD comes from the one-to-one analysis. These are
pilot estimates. A shift smaller than the planning alternative, especially
at PDAC-like signal, would reduce power. Report failures and the effective
paired denominator for each metric, and leave the primary conclusion
unresolved if any planned contrast is undefined.

Reproduce the power calculation with `stats::power.t.test()` using the
unrounded `did_sd` values in the [paired contrast](https://github.com/andrew-walther/multiomicsGEP/blob/4243e15f4dfeb61587248f34e5d2423b0bf811e3/results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/permutation_contrast.csv)
and [matching robustness](https://github.com/andrew-walther/multiomicsGEP/blob/4243e15f4dfeb61587248f34e5d2423b0bf811e3/results/benchmark_sim/outputs/survival_gate_followup_2026-11-28/matching_robustness.csv) tables.

## Arms and secondary outcomes

Fit EBMF followed by Cox, signed YFB at unit weight, the separate ridge-Cox
direction and the Cox gene screen. Both candidates' November 28 paired
intervals excluded zero on Fisher z and top-50 precision. Their inclusion
in this draft does not change the November 28 advancement verdict. Treat
their fresh contrasts as exploratory comparisons.

Report coefficient activity and risk orientation separately, including the
false-active rate with permuted survival, convergence, held-out C and
calibration slope. For held-out C, report the one-sided lower paired bound
against a proposed non-inferiority margin of −0.015 relative to EBMF plus
Cox. Report the full count-by-cutoff curve as description. These outcomes
do not enter the primary decision.

Calibrate an additional ridge diagnostic in the simulation before using it
for a PDAC decision. Compare fold-pair loading correlations and top-50
overlaps against permutations that preserve the shared patients and
fixed discovery subsets. Compare each fitted direction with the full EBMF
span and re-estimate a four-program Cox score on the same coefficient
subset to assess incremental CV concordance. Use the simulated truth
and permutation cases to assess what those diagnostics can distinguish.

**Approval needed.** Confirm the effect sizes and the calibration pilot,
including what to do if too few unit-weight fits have an active program.
This registration has not been run.
