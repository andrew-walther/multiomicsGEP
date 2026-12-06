# Survival coefficient controls at large normalized Cox weights

Andrew Walther · 2026-12-06

All three controls still separated training survival at every tested ω ≥ 0.10. At ω = 0.08 the survival-block control moved the loadings further than either fixed-slab arm. At K = 5, none of the three settings met the held-out retention criterion.

The screen used the same 273 training patients, 2,218 D4 genes, and 139 deaths as the previous normalized-weight screen. All full fits estimated gene noise precision at K = 5. Arm A multiplied both the Cox surrogate and coefficient KL by w_S, and the coefficient update used unit Cox weight. Arm B kept coefficient KL at unit weight and used a shared point-Normal prior with fixed positive-mass slab SD of 0.05 or 0.25. The estimated slab probability exceeded 0.998 in every full Arm B fit. [Registration](../plans/2026-12-07-omega-separation-screen-plan.md)

For the shared prior, the monitored trace uses the coefficient KL against the prior used in that sweep. The mixture is refit after the coefficient updates. Canonicalization then rescales the returned coefficients when the score scale changes and keeps the shared slab SD fixed. Convergence here refers to the monitored trace criterion. Stationarity of the returned fixed-slab posterior would require a separate objective check.

## B2. Full-data fits

Training C is within-cohort concordance. Share is the largest directional survival precision share among active programs. The minimum matched absolute correlation uses all defined matches to the previous expression-only fit. Drops are relative objective decreases above 1e-5. A separated fit can meet the monitored convergence rule and is ineligible for CV.

| Control | ω | Sweeps | Drops | Trace converged | Training C | Separated | Active share (%) | Min. matched abs. r | RMSE | CV eligible |
|---|---:|---:|---:|:---:|---:|:---:|---:|---:|---:|:---:|
| A · survival block | 0.05 | 13 | 0 | Yes | 0.675 | No | 6.69 | 0.9666 | 0.7538 | No |
| B · slab 0.05 | 0.05 | 14 | 0 | Yes | 0.674 | No | 6.86 | 0.9835 | 0.7539 | No |
| B · slab 0.25 | 0.05 | 15 | 0 | Yes | 0.674 | No | 7.11 | 0.9833 | 0.7540 | No |
| A · survival block | 0.08 | 74 | 0 | Yes | 0.687 | No | 34.76 | 0.6844 | 0.7564 | Yes |
| B · slab 0.05 | 0.08 | 13 | 0 | Yes | 0.686 | No | 16.35 | 0.9418 | 0.7559 | Yes |
| B · slab 0.25 | 0.08 | 15 | 0 | Yes | 0.686 | No | 17.15 | 0.9392 | 0.7561 | Yes |
| A · survival block | 0.10 | 300 | 0 | No | 1.000 | Yes | 100.00 | 0.0269 | 0.7798 | No |
| B · slab 0.05 | 0.10 | 94 | 0 | Yes | 1.000 | Yes | 98.29 | 0.0282 | 0.7798 | No |
| B · slab 0.25 | 0.10 | 300 | 0 | No | 1.000 | Yes | 99.94 | 0.0268 | 0.7801 | No |
| A · survival block | 0.15 | 300 | 0 | No | 1.000 | Yes | 92.90 | 0.0217 | 0.7808 | No |
| B · slab 0.05 | 0.15 | 253 | 0 | Yes | 1.000 | Yes | 75.28 | 0.0281 | 0.7801 | No |
| B · slab 0.25 | 0.15 | 300 | 0 | No | 1.000 | Yes | 90.40 | 0.0206 | 0.7811 | No |
| A · survival block | 0.20 | 300 | 0 | No | 1.000 | Yes | 76.86 | 0.0322 | 0.7806 | No |
| B · slab 0.05 | 0.20 | 300 | 0 | No | 1.000 | Yes | 67.53 | 0.0330 | 0.7799 | No |
| B · slab 0.25 | 0.20 | 300 | 0 | No | 1.000 | Yes | 81.51 | 0.0034 | 0.7818 | No |
| A · survival block | 0.30 | 300 | 0 | No | 1.000 | Yes | 90.68 | 0.0051 | 2.7766 | No |
| B · slab 0.05 | 0.30 | 300 | 0 | No | 1.000 | Yes | 89.95 | 0.0053 | 3.2425 | No |
| B · slab 0.25 | 0.30 | 300 | 0 | No | 1.000 | Yes | 89.53 | 0.0345 | 3.7795 | No |

[Fit table](../../results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/b2_fits.csv) · [Program-level shares and loadings](../../results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/b2_programs.csv) · [Objective traces](../../results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/b2_trace.csv)

### Survival coefficient means and SDs

Vectors follow the fit's program order and canonical score orientation.

| Control | ω | E[β] | SD(β) |
|---|---:|---|---|
| A · survival block | 0.05 | 1.017e-09, -0.3367, 5.351e-09, 0.2528, 0.3288 | 2.732e-05, 0.08154, 2.994e-05, 0.08508, 0.08388 |
| B · slab 0.05 | 0.05 | 0.06418, -0.3664, 0.1211, 0.2856, 0.3394 | 0.006146, 0.005586, 0.005307, 0.006091, 0.005783 |
| B · slab 0.25 | 0.05 | 0.06919, -0.3837, 0.1259, 0.2947, 0.3457 | 0.006203, 0.005608, 0.005332, 0.006148, 0.005815 |
| A · survival block | 0.08 | -1.199e-10, -9.953e-10, 4.079e-10, 1.418e-09, 0.665 | 2.685e-05, 2.278e-05, 2.081e-05, 2.681e-05, 0.07881 |
| B · slab 0.05 | 0.08 | 0.0707, -0.3946, 0.1432, 0.326, 0.413 | 0.004887, 0.004388, 0.004218, 0.004799, 0.004526 |
| B · slab 0.25 | 0.08 | 0.07729, -0.4181, 0.1524, 0.3388, 0.4234 | 0.004916, 0.004397, 0.004231, 0.004829, 0.004538 |
| A · survival block | 0.10 | -3.803e-11, -6.207, -6.686e-11, -1.87e-10, 20.3 | 2.304e-05, 0.08104, 2.087e-05, 2.959e-05, 0.08862 |
| B · slab 0.05 | 0.10 | 0.3509, -4.044, 0.8588, 1.931, 10.1 | 0.004323, 0.003919, 0.003924, 0.004149, 0.004024 |
| B · slab 0.25 | 0.10 | 1.323, -7.547, 0.9979, 2.739, 19.74 | 0.004345, 0.003813, 0.004046, 0.004089, 0.004161 |
| A · survival block | 0.15 | -7.751e-09, -7.932, -8.003e-10, 5.254, 15.12 | 0.0003987, 0.08026, 0.0001757, 0.08667, 0.08594 |
| B · slab 0.05 | 0.15 | 0.8852, -7.381, 0.9584, 3.907, 11.75 | 0.003551, 0.003105, 0.003204, 0.003322, 0.003152 |
| B · slab 0.25 | 0.15 | 1.929, -8.038, 0.9625, 5.895, 13.8 | 0.003525, 0.003066, 0.003334, 0.003407, 0.003335 |
| A · survival block | 0.20 | -9.054e-10, -8.943, -6.546e-11, 9.526, 8.259 | 0.0001949, 0.0801, 2.315e-05, 0.08662, 0.08544 |
| B · slab 0.05 | 0.20 | 1.552, -8.476, 0.8102, 7.134, 6.942 | 0.003045, 0.002653, 0.002902, 0.002812, 0.00273 |
| B · slab 0.25 | 0.20 | 2.652, -9.168, 0.788, 8.833, 8.173 | 0.003017, 0.002668, 0.002958, 0.002916, 0.002902 |
| A · survival block | 0.30 | 6.713e-11, -14.05, -1.258e-10, 8.861, 3.028 | 2.792e-05, 0.08288, 2.587e-05, 0.09155, 0.08648 |
| B · slab 0.05 | 0.30 | 4.966, -11.57, 0.2071, 9.018, 3.061 | 0.002441, 0.002269, 0.002403, 0.002399, 0.002313 |
| B · slab 0.25 | 0.30 | 4.58, -13.21, 0.6773, 9.257, 3.546 | 0.002471, 0.002355, 0.002449, 0.002557, 0.002383 |

## B3. Five-fold training CV

All three controls qualified at ω = 0.08. The frozen two-step Cox reference used expression-only gene loadings from the corresponding training fold. All 25 rank-by-fold reference scores are finite. Three use expression fits that reached the earlier screen's iteration limit. Finite scores from nonconverged folds contribute to the means, and every convergence denominator is five.

| Control at ω = 0.08 | K | Converged | Scored | Mean C | Fold SE | Two-step C | Paired ΔC | Paired SE |
|---|---:|:---:|:---:|---:|---:|---:|---:|---:|
| A · survival block | 3 | 5/5 | 5/5 | 0.627 | 0.017 | 0.621 | +0.006 | 0.006 |
| A · survival block | 4 | 5/5 | 5/5 | 0.627 | 0.026 | 0.621 | +0.006 | 0.010 |
| A · survival block | 5 | 1/5 | 5/5 | 0.594 | 0.036 | 0.644 | -0.050 | 0.035 |
| A · survival block | 6 | 2/5 | 5/5 | 0.615 | 0.026 | 0.645 | -0.030 | 0.014 |
| A · survival block | 7 | 0/5 | 5/5 | 0.575 | 0.028 | 0.646 | -0.071 | 0.032 |
| B · slab 0.05 | 3 | 5/5 | 5/5 | 0.624 | 0.014 | 0.621 | +0.002 | 0.002 |
| B · slab 0.05 | 4 | 5/5 | 5/5 | 0.624 | 0.024 | 0.621 | +0.004 | 0.008 |
| B · slab 0.05 | 5 | 4/5 | 5/5 | 0.622 | 0.020 | 0.644 | -0.022 | 0.019 |
| B · slab 0.05 | 6 | 4/5 | 5/5 | 0.614 | 0.027 | 0.645 | -0.032 | 0.017 |
| B · slab 0.05 | 7 | 5/5 | 5/5 | 0.581 | 0.018 | 0.646 | -0.064 | 0.026 |
| B · slab 0.25 | 3 | 5/5 | 5/5 | 0.625 | 0.015 | 0.621 | +0.003 | 0.003 |
| B · slab 0.25 | 4 | 5/5 | 5/5 | 0.625 | 0.024 | 0.621 | +0.005 | 0.007 |
| B · slab 0.25 | 5 | 2/5 | 5/5 | 0.626 | 0.023 | 0.644 | -0.018 | 0.013 |
| B · slab 0.25 | 6 | 2/5 | 5/5 | 0.619 | 0.028 | 0.645 | -0.026 | 0.015 |
| B · slab 0.25 | 7 | 0/5 | 5/5 | 0.572 | 0.027 | 0.646 | -0.073 | 0.025 |

50 of 75 CV fits converged. The slab SD 0.05 arm accounted for all 462 objective decreases above tolerance. Its K = 5 fold 5 recorded 227 decreases, and its K = 6 fold 3 recorded 235. Both folds reached the 300-sweep cap. [Fold results](../../results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/b3_folds.csv) · [Rank summaries](../../results/benchmark_sim/outputs/omega_separation_screen_2026-12-07/b3_summary.csv)

## Layered verdict

- **Separation.** Every full fit at ω ≥ 0.10 had training C = 1.000. For slab SD 0.05, the fits at ω = 0.10 and 0.15 met the monitored convergence criterion while still separated. The other separated fits reached the 300-sweep cap. The first tested separated weight stayed at 0.10.
- **Engagement.** With survival-block weighting at ω = 0.08, survival supplied 34.76% of the directional loading precision of the sole active program, Program 5. The two fixed-slab controls supplied 16.35% and 17.15% at that weight. The previous estimated-τ fit supplied 17.16%.
- **Movement.** At ω = 0.08, Program 5 had matched absolute correlation 0.684 with survival-block weighting, versus 0.942 and 0.939 with slab SD 0.05 and 0.25. The previous estimated-τ fit gave 0.939.
- **Balance.** At ω = 0.08, full-fit RMSE was 0.7559 to 0.7564 across controls, close to 0.7561 in the previous fit. Lower coefficient magnitudes alone did not prevent separation. At ω = 0.10 the narrow slab reduced maximum |E[β]| to 10.10 compared with 20.09 in the previous fit, and both training concordances were 1.000.
- **Generalization.** At K = 5, none of the three settings met the held-out retention criterion. The highest mean C over all ranks was 0.6270 for A · survival block at K = 3, with 5/5 converged folds. At K = 5, the highest mean C was 0.6261 for B · slab 0.25, versus the two-step reference of 0.6444.

All three controls converged in every fold and retained concordance at K = 3 and K = 4. The full-data loading movement was measured at K = 5. Evidence for movement at the lower ranks would require a rank-matched loading comparison.

The CV contrasts are conditional on the cached preprocessing and full-training eligibility screen. The registered simulation recovery, false-active and convergence gate still governs adoption. Only training cohorts were used.

## Verification

The full R suite passed 893 tests. A synthetic check verified both fixed scales on positive-mass slab components. The aggregate audit recalculated objective drops, eligibility, and the paired fold summaries.
