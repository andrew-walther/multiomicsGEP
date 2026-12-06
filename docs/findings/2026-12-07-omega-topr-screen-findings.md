# Rank-restricted survival design for YFB

Restricting the Cox design to the leading expression directions eliminated
the observed training separation across the registered grid. All 18
full-data fits converged, and the smallest matched gene-loading
correlation was 0.1413. The screen used 273 TCGA and CPTAC training patients,
2,218 genes and 139 deaths. [Registration](../plans/2026-12-07-omega-topr-screen-plan.md)

The Cox term, its gene-loading and coefficient updates, and its objective
trace used YVᵣVᵣᵀ. Expression reconstruction used the full Y with estimated
gene noise precision. Each CV fold computed Vᵣ from its own training rows
and used that basis for held-out scores.
[Derivation](../../derivations/SSBMF-YFB-model-derivations/components/omega_weight/2026-12-06-omega-weight-note.pdf)

## B2 full-data screen

All fits use K = 5. Concordance uses comparable pairs within cohorts.
Objective drops exceed 1e-5 times the absolute preceding objective.
The vectors list programs 1 through 5 in fitted order. Loading correlations
are matched one-to-one to the estimated-τ, ω = 0 reference.

| r | ω | Converged | Sweeps | Objective drops | Training C | Directional share (%) | Min matched \|r\| | E[β] | SD(β) | RMSE | CV eligible |
| ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| 10 | 0.05 | Yes | 15 | 0 | 0.668 | 0.04, 2.70, 0.47, 2.55, 5.16 | 0.9922 | 0.059, -0.371, 0.107, 0.267, 0.293 | 0.006, 0.006, 0.005, 0.006, 0.006 | 0.7534 | No |
| 10 | 0.08 | Yes | 13 | 0 | 0.668 | 0.07, 4.57, 0.81, 4.32, 8.78 | 0.9842 | 0.059, -0.377, 0.109, 0.274, 0.299 | 0.005, 0.004, 0.004, 0.005, 0.005 | 0.7538 | No |
| 10 | 0.10 | Yes | 13 | 0 | 0.669 | 0.09, 5.99, 1.10, 5.58, 11.35 | 0.9775 | 0.060, -0.384, 0.113, 0.278, 0.302 | 0.004, 0.004, 0.004, 0.004, 0.004 | 0.7540 | No |
| 10 | 0.15 | Yes | 13 | 0 | 0.670 | 0.15, 10.09, 1.97, 8.96, 18.18 | 0.9565 | 0.061, -0.400, 0.119, 0.287, 0.309 | 0.004, 0.003, 0.003, 0.004, 0.003 | 0.7548 | No |
| 10 | 0.20 | Yes | 14 | 0 | 0.669 | 0.22, 15.12, 3.14, 12.72, 25.55 | 0.9300 | 0.063, -0.420, 0.126, 0.296, 0.316 | 0.003, 0.003, 0.003, 0.003, 0.003 | 0.7557 | Yes |
| 10 | 0.30 | Yes | 17 | 0 | 0.668 | 0.43, 27.71, 6.34, 21.11, 41.19 | 0.8688 | 0.068, -0.462, 0.137, 0.309, 0.330 | 0.003, 0.002, 0.002, 0.003, 0.002 | 0.7577 | Yes |
| 25 | 0.05 | Yes | 15 | 0 | 0.670 | 0.05, 2.80, 0.54, 2.84, 5.97 | 0.9885 | 0.064, -0.377, 0.116, 0.282, 0.317 | 0.006, 0.006, 0.005, 0.006, 0.006 | 0.7537 | No |
| 25 | 0.08 | Yes | 14 | 0 | 0.673 | 0.09, 4.97, 1.06, 5.18, 11.38 | 0.9712 | 0.067, -0.392, 0.127, 0.300, 0.344 | 0.005, 0.004, 0.004, 0.005, 0.005 | 0.7545 | No |
| 25 | 0.10 | Yes | 14 | 0 | 0.676 | 0.12, 6.77, 1.54, 7.15, 16.14 | 0.9517 | 0.070, -0.406, 0.136, 0.314, 0.366 | 0.004, 0.004, 0.004, 0.004, 0.004 | 0.7553 | No |
| 25 | 0.15 | Yes | 19 | 0 | 0.683 | 0.30, 14.30, 3.81, 16.11, 39.91 | 0.8025 | 0.086, -0.478, 0.170, 0.385, 0.493 | 0.004, 0.003, 0.003, 0.004, 0.003 | 0.7609 | Yes |
| 25 | 0.20 | Yes | 25 | 0 | 0.702 | 0.69, 24.52, 5.40, 29.51, 78.30 | 0.4291 | 0.108, -0.547, 0.171, 0.466, 0.709 | 0.003, 0.003, 0.003, 0.003, 0.003 | 0.7697 | Yes |
| 25 | 0.30 | Yes | 26 | 0 | 0.706 | 1.08, 39.61, 12.96, 45.05, 89.22 | 0.3526 | 0.102, -0.581, 0.210, 0.503, 0.736 | 0.002, 0.002, 0.002, 0.002, 0.003 | 0.7714 | Yes |
| 50 | 0.05 | Yes | 15 | 0 | 0.672 | 0.05, 2.87, 0.60, 2.97, 6.52 | 0.9859 | 0.066, -0.381, 0.122, 0.287, 0.331 | 0.006, 0.006, 0.005, 0.006, 0.006 | 0.7538 | No |
| 50 | 0.08 | Yes | 14 | 0 | 0.678 | 0.10, 5.27, 1.28, 5.74, 13.61 | 0.9590 | 0.071, -0.403, 0.140, 0.313, 0.376 | 0.005, 0.004, 0.004, 0.005, 0.005 | 0.7551 | No |
| 50 | 0.10 | Yes | 15 | 0 | 0.682 | 0.15, 7.66, 2.12, 8.61, 21.82 | 0.9165 | 0.077, -0.431, 0.160, 0.342, 0.429 | 0.004, 0.004, 0.004, 0.004, 0.004 | 0.7569 | Yes |
| 50 | 0.15 | Yes | 28 | 0 | 0.748 | 0.15, 20.66, 5.76, 26.69, 94.10 | 0.1547 | 0.060, -0.577, 0.209, 0.512, 1.111 | 0.004, 0.003, 0.003, 0.003, 0.004 | 0.7758 | Yes |
| 50 | 0.20 | Yes | 29 | 0 | 0.747 | 0.15, 28.02, 10.67, 39.05, 95.85 | 0.1492 | 0.049, -0.588, 0.244, 0.575, 1.127 | 0.003, 0.003, 0.003, 0.003, 0.003 | 0.7759 | Yes |
| 50 | 0.30 | Yes | 36 | 0 | 0.747 | 0.30, 45.80, 26.47, 63.92, 97.63 | 0.1413 | 0.053, -0.648, 0.318, 0.745, 1.186 | 0.002, 0.002, 0.002, 0.002, 0.003 | 0.7762 | Yes |

Training C ranged from 0.6675 to 0.7476. All objective traces stayed within
the convergence rule, and the fits ran for 13 to 36 sweeps. Nine settings
entered CV. In each of those settings, program 5 met both the 5% directional
share and the matched |r| < 0.95 thresholds and was active.
[Fit metrics](../../results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/b2_fits.csv) ·
[Program metrics](../../results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/b2_programs.csv) ·
[Objective traces](../../results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/b2_trace.csv)

## B3 joint cross-validation

All 225 projected fits converged and had finite held-out C. Their traces
had zero objective drops above tolerance. All 25 two-step reference
scores were finite, including three whose expression-only fits missed
their convergence criterion. Each cell retains all five scheduled folds
in the convergence denominator and all finite paired scores in the
comparison.

Retention requires four or more converged folds, five finite pairs, and
mean paired ΔC of at least minus one paired SE.

| r | ω | K | Converged | Finite C | Finite pairs | Mean C | SE | Mean reference C | Paired ΔC | Paired SE | Retained |
| ---: | ---: | ---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: | ---: | :---: |
| 10 | 0.20 | 3 | 5/5 | 5/5 | 5/5 | 0.6340 | 0.0184 | 0.6214 | +0.0126 | 0.0060 | Yes |
| 10 | 0.20 | 4 | 5/5 | 5/5 | 5/5 | 0.6378 | 0.0226 | 0.6206 | +0.0171 | 0.0151 | Yes |
| 10 | 0.20 | 5 | 5/5 | 5/5 | 5/5 | 0.6455 | 0.0266 | 0.6444 | +0.0011 | 0.0053 | Yes |
| 10 | 0.20 | 6 | 5/5 | 5/5 | 5/5 | 0.6411 | 0.0232 | 0.6451 | -0.0040 | 0.0031 | No |
| 10 | 0.20 | 7 | 5/5 | 5/5 | 5/5 | 0.6426 | 0.0241 | 0.6457 | -0.0032 | 0.0072 | Yes |
| 10 | 0.30 | 3 | 5/5 | 5/5 | 5/5 | 0.6417 | 0.0253 | 0.6214 | +0.0204 | 0.0130 | Yes |
| 10 | 0.30 | 4 | 5/5 | 5/5 | 5/5 | 0.6416 | 0.0249 | 0.6206 | +0.0209 | 0.0196 | Yes |
| 10 | 0.30 | 5 | 5/5 | 5/5 | 5/5 | 0.6439 | 0.0254 | 0.6444 | -0.0005 | 0.0075 | Yes |
| 10 | 0.30 | 6 | 5/5 | 5/5 | 5/5 | 0.6434 | 0.0255 | 0.6451 | -0.0016 | 0.0054 | Yes |
| 10 | 0.30 | 7 | 5/5 | 5/5 | 5/5 | 0.6443 | 0.0261 | 0.6457 | -0.0015 | 0.0102 | Yes |
| 25 | 0.15 | 3 | 5/5 | 5/5 | 5/5 | 0.6217 | 0.0211 | 0.6214 | +0.0003 | 0.0085 | Yes |
| 25 | 0.15 | 4 | 5/5 | 5/5 | 5/5 | 0.6320 | 0.0198 | 0.6206 | +0.0114 | 0.0140 | Yes |
| 25 | 0.15 | 5 | 5/5 | 5/5 | 5/5 | 0.6339 | 0.0248 | 0.6444 | -0.0105 | 0.0121 | Yes |
| 25 | 0.15 | 6 | 5/5 | 5/5 | 5/5 | 0.6311 | 0.0243 | 0.6451 | -0.0140 | 0.0059 | No |
| 25 | 0.15 | 7 | 5/5 | 5/5 | 5/5 | 0.6367 | 0.0264 | 0.6457 | -0.0090 | 0.0044 | No |
| 25 | 0.20 | 3 | 5/5 | 5/5 | 5/5 | 0.6316 | 0.0247 | 0.6214 | +0.0102 | 0.0125 | Yes |
| 25 | 0.20 | 4 | 5/5 | 5/5 | 5/5 | 0.6260 | 0.0194 | 0.6206 | +0.0054 | 0.0166 | Yes |
| 25 | 0.20 | 5 | 5/5 | 5/5 | 5/5 | 0.6340 | 0.0255 | 0.6444 | -0.0104 | 0.0090 | No |
| 25 | 0.20 | 6 | 5/5 | 5/5 | 5/5 | 0.6331 | 0.0261 | 0.6451 | -0.0120 | 0.0076 | No |
| 25 | 0.20 | 7 | 5/5 | 5/5 | 5/5 | 0.6329 | 0.0267 | 0.6457 | -0.0129 | 0.0038 | No |
| 25 | 0.30 | 3 | 5/5 | 5/5 | 5/5 | 0.6367 | 0.0236 | 0.6214 | +0.0153 | 0.0119 | Yes |
| 25 | 0.30 | 4 | 5/5 | 5/5 | 5/5 | 0.6314 | 0.0250 | 0.6206 | +0.0108 | 0.0177 | Yes |
| 25 | 0.30 | 5 | 5/5 | 5/5 | 5/5 | 0.6342 | 0.0251 | 0.6444 | -0.0103 | 0.0107 | Yes |
| 25 | 0.30 | 6 | 5/5 | 5/5 | 5/5 | 0.6317 | 0.0255 | 0.6451 | -0.0134 | 0.0057 | No |
| 25 | 0.30 | 7 | 5/5 | 5/5 | 5/5 | 0.6349 | 0.0255 | 0.6457 | -0.0109 | 0.0052 | No |
| 50 | 0.10 | 3 | 5/5 | 5/5 | 5/5 | 0.6245 | 0.0142 | 0.6214 | +0.0031 | 0.0028 | Yes |
| 50 | 0.10 | 4 | 5/5 | 5/5 | 5/5 | 0.6299 | 0.0244 | 0.6206 | +0.0093 | 0.0099 | Yes |
| 50 | 0.10 | 5 | 5/5 | 5/5 | 5/5 | 0.6373 | 0.0177 | 0.6444 | -0.0071 | 0.0153 | Yes |
| 50 | 0.10 | 6 | 5/5 | 5/5 | 5/5 | 0.6360 | 0.0175 | 0.6451 | -0.0091 | 0.0093 | Yes |
| 50 | 0.10 | 7 | 5/5 | 5/5 | 5/5 | 0.6432 | 0.0229 | 0.6457 | -0.0025 | 0.0108 | Yes |
| 50 | 0.15 | 3 | 5/5 | 5/5 | 5/5 | 0.6311 | 0.0159 | 0.6214 | +0.0097 | 0.0056 | Yes |
| 50 | 0.15 | 4 | 5/5 | 5/5 | 5/5 | 0.6285 | 0.0206 | 0.6206 | +0.0079 | 0.0076 | Yes |
| 50 | 0.15 | 5 | 5/5 | 5/5 | 5/5 | 0.6405 | 0.0226 | 0.6444 | -0.0039 | 0.0157 | Yes |
| 50 | 0.15 | 6 | 5/5 | 5/5 | 5/5 | 0.6384 | 0.0249 | 0.6451 | -0.0066 | 0.0127 | Yes |
| 50 | 0.15 | 7 | 5/5 | 5/5 | 5/5 | 0.6425 | 0.0241 | 0.6457 | -0.0033 | 0.0102 | Yes |
| 50 | 0.20 | 3 | 5/5 | 5/5 | 5/5 | 0.6505 | 0.0258 | 0.6214 | +0.0292 | 0.0184 | Yes |
| 50 | 0.20 | 4 | 5/5 | 5/5 | 5/5 | 0.6406 | 0.0231 | 0.6206 | +0.0200 | 0.0097 | Yes |
| 50 | 0.20 | 5 | 5/5 | 5/5 | 5/5 | 0.6413 | 0.0233 | 0.6444 | -0.0032 | 0.0155 | Yes |
| 50 | 0.20 | 6 | 5/5 | 5/5 | 5/5 | 0.6427 | 0.0236 | 0.6451 | -0.0024 | 0.0129 | Yes |
| 50 | 0.20 | 7 | 5/5 | 5/5 | 5/5 | 0.6410 | 0.0239 | 0.6457 | -0.0047 | 0.0110 | Yes |
| 50 | 0.30 | 3 | 5/5 | 5/5 | 5/5 | 0.6417 | 0.0235 | 0.6214 | +0.0203 | 0.0184 | Yes |
| 50 | 0.30 | 4 | 5/5 | 5/5 | 5/5 | 0.6420 | 0.0234 | 0.6206 | +0.0214 | 0.0095 | Yes |
| 50 | 0.30 | 5 | 5/5 | 5/5 | 5/5 | 0.6410 | 0.0242 | 0.6444 | -0.0034 | 0.0158 | Yes |
| 50 | 0.30 | 6 | 5/5 | 5/5 | 5/5 | 0.6410 | 0.0237 | 0.6451 | -0.0041 | 0.0124 | Yes |
| 50 | 0.30 | 7 | 5/5 | 5/5 | 5/5 | 0.6410 | 0.0229 | 0.6457 | -0.0047 | 0.0113 | Yes |

[Fold-level scores and diagnostics](../../results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/b3_folds.csv) ·
[CV summaries](../../results/benchmark_sim/outputs/omega_topr_screen_2026-12-07/b3_summary.csv)

## Layered verdict

- **Engagement.** Program 5 had directional Cox precision share of 5.16% to
  97.63% across the grid. It met the activity criterion in all 18 full fits.
- **Movement.** Nine settings passed the 0.95 loading-correlation threshold.
  The change was concentrated in program 5, with matched |r| as low as 0.1413
  at r = 50 and ω = 0.30. Matched absolute correlations for programs 1–4 were
  0.970 or higher to three decimals.
- **Reconstruction balance.** Full-matrix RMSE ranged from 0.7534 to 0.7762,
  compared with 0.7531 at ω = 0. The largest increase was 3.06%.
  None of the projected fits reached training C = 1, including all
  12 fits at ω ≥ 0.10.
- **Generalization.** Eight of nine settings retained held-out concordance at
  K = 5 under the registered rule. All eight also met the same-program
  loading and directional-share criteria. At r = 50 and ω = 0.30,
  held-out C was 0.6410 versus 0.6444 for the two-step reference
  (paired ΔC −0.0034, SE 0.0158). The highest K = 5 mean C was 0.6455
  at r = 10 and ω = 0.20, with matched |r| = 0.9300 and paired
  ΔC +0.0011 (SE 0.0053). Seven of the eight retained K = 5 settings had
  negative mean paired differences. The r = 25, ω = 0.20 setting missed
  the retention margin (paired ΔC −0.0104, SE 0.0090). Across all K,
  37 of 45 cells met the retention rule.

Restricting the Cox design prevented the separation seen on the unrestricted
training grid and allowed substantial movement in one gene-loading program
while meeting the held-out retention rule. The largest movement came with a
small negative mean change in held-out C. These are conditional comparisons
using cached preprocessing and settings screened on the full training set.
The one-SE retention rule is descriptive. The simulation recovery,
false-active and convergence gate still governs adoption.

## Software and result checks

The full R suite passed 899 tests. The rank-one numerical coordinate check
had a maximum absolute discrepancy of 3.54 × 10⁻⁸ against a tolerance of
2 × 10⁻⁷. The aggregate audit recalculated the full-data objective-drop
counts and eligibility and all 45 CV summaries from the fold scores. A
separate check recomputed the training bases, held-out C, survival weights
and convergence diagnostics for all 225 fold fits.
