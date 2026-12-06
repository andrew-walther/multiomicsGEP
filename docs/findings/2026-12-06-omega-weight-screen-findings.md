# Normalized YFB survival weight in pancreatic cancer training data

Andrew Walther · 2026-12-06

At rank 5, both precision arms converged through ω = 0.05 in the registered grid. Every registered full fit at ω ≥ 0.10 separated training survival at C = 1.000 and hit the 300-sweep limit. The post-registration refinement admitted 4 of 4 additional weights to CV. The lowest matched absolute loading correlation among all converged fits was 0.8687. No weight met the results-slide criteria.

The screen used 273 training patients, 2,218 D4 genes, and 139 deaths. The primary fit used expression weight 1 − ω and Cox weight ωNP/d. Both priors on patient weights and gene loadings were point-Laplace. Survival coefficient KL kept weight 1. The fixed precision vector came from the expression-only fit. The [registration](../plans/2026-12-06-omega-weight-screen-plan.md) records the grid and analysis criteria.

## B2. Full-data fits at K = 5

C is within-cohort training concordance. A constant joint score gives undefined C at ω = 0. Share is the largest directional survival-precision share among active programs. The minimum matched |r| uses all matched programs. The survival-only check has expression weight 1. The expected Gaussian log likelihood includes its normalizing constant. Drops count relative objective decreases greater than 1e-5. The separated
fits had zero such decreases and failed convergence at the sweep cap.

| Form | τ | ω | w_S | Sweeps | Drops | Result | C | Share (%) | Min. matched \|r\| | Min. τ | Expression log lik. | RMSE |
|---|---|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| primary | estimated | 0 | 0.00 | 53 | 0 | Converged | NA | NA | 1.0000 | 0.996 | -670,911 | 0.7531 |
| primary | fixed | 0 | 0.00 | 55 | 0 | Converged | NA | NA | 1.0000 | 0.996 | -670,911 | 0.7531 |
| primary | estimated | 0.005 | 21.78 | 42 | 0 | Converged | 0.666 | 0.44 | 0.9996 | 0.996 | -670,950 | 0.7531 |
| primary | fixed | 0.005 | 21.78 | 44 | 0 | Converged | 0.666 | 0.44 | 0.9995 | 0.996 | -670,948 | 0.7531 |
| primary | estimated | 0.01 | 43.56 | 33 | 0 | Converged | 0.667 | 0.94 | 0.9986 | 0.997 | -670,997 | 0.7532 |
| primary | fixed | 0.01 | 43.56 | 34 | 0 | Converged | 0.667 | 0.93 | 0.9983 | 0.996 | -670,994 | 0.7531 |
| primary | estimated | 0.02 | 87.12 | 21 | 0 | Converged | 0.668 | 2.10 | 0.9960 | 0.997 | -671,118 | 0.7533 |
| primary | fixed | 0.02 | 87.12 | 20 | 0 | Converged | 0.667 | 2.09 | 0.9948 | 0.996 | -671,110 | 0.7532 |
| primary | estimated | 0.03 | 130.69 | 17 | 0 | Converged | 0.669 | 3.48 | 0.9937 | 0.997 | -671,281 | 0.7534 |
| primary | fixed | 0.03 | 130.69 | 15 | 0 | Converged | 0.669 | 3.47 | 0.9925 | 0.996 | -671,265 | 0.7534 |
| primary | estimated | 0.05 | 217.81 | 15 | 0 | Converged | 0.675 | 7.11 | 0.9833 | 0.997 | -671,786 | 0.7540 |
| primary | fixed | 0.05 | 217.81 | 12 | 0 | Converged | 0.674 | 7.00 | 0.9845 | 0.996 | -671,737 | 0.7539 |
| primary | estimated | 0.1 | 435.62 | 300 | 0 | Separated, non-converged | 1.000 | 99.97 | 0.0263 | 0.987 | -693,262 | 0.7801 |
| primary | fixed | 0.1 | 435.62 | 300 | 0 | Separated, non-converged | 1.000 | 99.98 | 0.0315 | 0.996 | -696,514 | 0.7798 |
| primary | estimated | 0.2 | 871.24 | 300 | 0 | Separated, non-converged | 1.000 | 81.40 | 0.0031 | 0.819 | -695,192 | 0.7821 |
| primary | fixed | 0.2 | 871.24 | 300 | 0 | Separated, non-converged | 1.000 | 79.23 | 0.0349 | 0.996 | -698,308 | 0.7810 |
| primary | estimated | 0.3 | 1306.86 | 300 | 0 | Separated, non-converged | 1.000 | 89.83 | 0.0341 | 6.92e-05 | -703,459 | 3.8219 |
| primary | fixed | 0.3 | 1306.86 | 300 | 0 | Separated, non-converged | 1.000 | 91.11 | 0.0206 | 0.996 | -707,559 | 0.7908 |
| primary | estimated | 0.5 | 2178.11 | 300 | 0 | Separated, non-converged | 1.000 | 91.46 | 0.0053 | 2.37e-05 | -718,185 | 7.3238 |
| primary | fixed | 0.5 | 2178.11 | 300 | 0 | Separated, non-converged | 1.000 | 89.52 | 0.0225 | 0.996 | -737,150 | 0.8183 |
| primary | estimated | 0.7 | 3049.35 | 300 | 0 | Separated, non-converged | 1.000 | 99.33 | 0.0181 | 0.00013 | -760,348 | 4.0310 |
| primary | fixed | 0.7 | 3049.35 | 300 | 0 | Separated, non-converged | 1.000 | 97.94 | 0.0004 | 0.996 | -772,315 | 0.8531 |
| primary | estimated | 0.9 | 3920.59 | 300 | 0 | Separated, non-converged | 1.000 | 99.16 | 0.0084 | 0.0105 | -824,665 | 0.9565 |
| primary | fixed | 0.9 | 3920.59 | 300 | 0 | Separated, non-converged | 1.000 | 99.95 | 0.0105 | 0.996 | -853,471 | 0.9151 |
| survival only | estimated | 0.1 | 484.02 | 300 | 0 | Separated, non-converged | 1.000 | 99.82 | 0.0261 | 0.966 | -692,700 | 0.7800 |
| survival only | estimated | 0.3 | 1866.95 | 300 | 0 | Separated, non-converged | 1.000 | 85.05 | 0.0359 | 1.9e-05 | -701,707 | 6.4616 |
| Refinement | estimated | 0.06 | 261.37 | 14 | 0 | Converged | 0.677 | 9.55 | 0.9743 | 0.997 | -672,171 | 0.7544 |
| Refinement | estimated | 0.07 | 304.94 | 14 | 0 | Converged | 0.683 | 12.68 | 0.9611 | 0.996 | -672,711 | 0.7551 |
| Refinement | estimated | 0.08 | 348.50 | 15 | 0 | Converged | 0.686 | 17.16 | 0.9390 | 0.973 | -673,554 | 0.7561 |
| Refinement | estimated | 0.09 | 392.06 | 22 | 0 | Converged | 0.695 | 28.05 | 0.8687 | 0.887 | -675,916 | 0.7592 |

[Fit-level results](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b2_fits.csv), [program-level coefficients, SDs, loading norms and median, 90th-percentile and directional shares](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b2_programs.csv), and [all registered objective traces](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b2_trace.csv).

Refinement details are in its [fit table](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b2_refinement_fits.csv), [program table](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b2_refinement_programs.csv), and [objective traces](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b2_refinement_trace.csv).

### Coefficients for separated fits and refinement fits

The vectors are in the fitted program order. The coefficient signs use the fit's own canonical score orientation. All B2 program rows, including the stable registered fits, are in the linked program tables.

| Fit | τ | ω | E[β] | SD(β) | Drops |
|---|---|---:|---|---|---:|
| primary | estimated | 0.1 | 1.362, -7.329, 1.015, 2.701, 20.09 | 0.004344, 0.003814, 0.004043, 0.004102, 0.004201 | 0 |
| primary | fixed | 0.1 | 1.101, -7.007, 1.077, 2.333, 20.02 | 0.004355, 0.003834, 0.004018, 0.004073, 0.004219 | 0 |
| primary | estimated | 0.2 | 2.647, -9.181, 0.7647, 8.944, 8.164 | 0.003018, 0.002667, 0.002958, 0.002922, 0.002911 | 0 |
| primary | fixed | 0.2 | 2.628, -8.179, 0.6471, 8.757, 9.636 | 0.003032, 0.002648, 0.002936, 0.002953, 0.002903 | 0 |
| primary | estimated | 0.3 | 4.545, -13.33, 0.7209, 9.267, 3.552 | 0.002472, 0.002359, 0.002449, 0.002565, 0.002385 | 0 |
| primary | fixed | 0.3 | 5.606, -9.1, -0.1714, 11.58, 5.355 | 0.002309, 0.002283, 0.002419, 0.002458, 0.002404 | 0 |
| primary | estimated | 0.5 | 10.2, -11.39, 1.887, 3.806, 3.059 | 0.001739, 0.00192, 0.001938, 0.00194, 0.001848 | 0 |
| primary | fixed | 0.5 | 6.447, -13.6, 1.185, 5.779, 2.778 | 0.001802, 0.001763, 0.001823, 0.003224, 0.001882 | 0 |
| primary | estimated | 0.7 | 16.86, -4.114, 2.182, 2.154, 2.127 | 0.001475, 0.002065, 0.002026, 0.001706, 0.001679 | 0 |
| primary | fixed | 0.7 | 14.4, -6.378, 1.906, 5.056, 3.109 | 0.001468, 0.001556, 0.001606, 0.002533, 0.001604 | 0 |
| primary | estimated | 0.9 | 18.2, -1.569, 1.15, 1.915, 2.288 | 0.001281, 0.001394, 0.001693, 0.00397, 0.002404 | 0 |
| primary | fixed | 0.9 | 18.58, -1.674, 2.364, 1.865, 2.467 | 0.001331, 0.001502, 0.001831, 0.002304, 0.001667 | 0 |
| survival only | estimated | 0.1 | 1.444, -7.404, 1.045, 3.096, 19.83 | 0.004119, 0.00361, 0.003836, 0.003916, 0.003981 | 0 |
| survival only | estimated | 0.3 | 4.973, -12.63, 1.057, 9.32, 3.524 | 0.00207, 0.001978, 0.001937, 0.002132, 0.001984 | 0 |
| Refinement | estimated | 0.06 | 0.06822, -0.3907, 0.1304, 0.3056, 0.3647 | 0.00565, 0.005109, 0.004872, 0.005601, 0.005287 | 0 |
| Refinement | estimated | 0.07 | 0.07074, -0.4013, 0.1388, 0.3193, 0.3886 | 0.005239, 0.004717, 0.004516, 0.005176, 0.004872 | 0 |
| Refinement | estimated | 0.08 | 0.07471, -0.4187, 0.1517, 0.339, 0.4236 | 0.004906, 0.004397, 0.004231, 0.00483, 0.004539 | 0 |
| Refinement | estimated | 0.09 | 0.0866, -0.4697, 0.188, 0.3889, 0.5187 | 0.004618, 0.004118, 0.003996, 0.004521, 0.004272 | 0 |

## B3. Five-fold training CV

Both precision arms admitted the same five positive weights. The estimated τ arm went forward because its largest directional share on an active program was 7.11%, compared with 7.00% with fixed τ. The rank grid reused the seed-2026 folds. The normalization and coefficients used the training rows of each fold. The two-step reference fits a pooled Cox model to scores from the ω = 0 gene loadings. The joint ω = 0 score is constant, so its mean C is undefined. Finite scores from nonconverged folds contribute to the reported means. Convergence counts always use five folds.

The post-registration refinement tested ω = 0.06, 0.07, 0.08, and 0.09 with estimated τ. It used the same convergence rule and required training C below 1.000. The add-on CV evaluated ω = 0.06, 0.07, 0.08, 0.09 with the original fold assignment and expression-only references.

| Grid | K | ω | Converged folds | Scored folds | Mean joint C | Fold SE | Two-step C | Paired ΔC | Paired SE |
|---|---:|---:|:---:|:---:|---:|---:|---:|---:|---:|
| Registered | 3 | 0 | 5/5 | 0/5 | NA | NA | 0.621 | NA | NA |
| Registered | 3 | 0.005 | 5/5 | 5/5 | 0.623 | 0.016 | 0.621 | +0.002 | 0.002 |
| Registered | 3 | 0.01 | 5/5 | 5/5 | 0.622 | 0.015 | 0.621 | +0.000 | 0.002 |
| Registered | 3 | 0.02 | 5/5 | 5/5 | 0.622 | 0.016 | 0.621 | +0.001 | 0.003 |
| Registered | 3 | 0.03 | 5/5 | 5/5 | 0.622 | 0.017 | 0.621 | +0.001 | 0.004 |
| Registered | 3 | 0.05 | 5/5 | 5/5 | 0.619 | 0.017 | 0.621 | -0.002 | 0.004 |
| Registered | 4 | 0 | 5/5 | 0/5 | NA | NA | 0.621 | NA | NA |
| Registered | 4 | 0.005 | 5/5 | 5/5 | 0.623 | 0.026 | 0.621 | +0.002 | 0.001 |
| Registered | 4 | 0.01 | 5/5 | 5/5 | 0.622 | 0.026 | 0.621 | +0.001 | 0.002 |
| Registered | 4 | 0.02 | 5/5 | 5/5 | 0.622 | 0.025 | 0.621 | +0.001 | 0.002 |
| Registered | 4 | 0.03 | 5/5 | 5/5 | 0.620 | 0.027 | 0.621 | -0.001 | 0.003 |
| Registered | 4 | 0.05 | 5/5 | 5/5 | 0.623 | 0.026 | 0.621 | +0.002 | 0.003 |
| Registered | 5 | 0 | 5/5 | 0/5 | NA | NA | 0.644 | NA | NA |
| Registered | 5 | 0.005 | 5/5 | 5/5 | 0.649 | 0.027 | 0.644 | +0.004 | 0.001 |
| Registered | 5 | 0.01 | 5/5 | 5/5 | 0.649 | 0.027 | 0.644 | +0.004 | 0.002 |
| Registered | 5 | 0.02 | 5/5 | 5/5 | 0.650 | 0.028 | 0.644 | +0.006 | 0.003 |
| Registered | 5 | 0.03 | 5/5 | 5/5 | 0.652 | 0.027 | 0.644 | +0.008 | 0.004 |
| Registered | 5 | 0.05 | 5/5 | 5/5 | 0.658 | 0.025 | 0.644 | +0.014 | 0.008 |
| Registered | 6 | 0 | 4/5 | 0/5 | NA | NA | 0.645 | NA | NA |
| Registered | 6 | 0.005 | 4/5 | 5/5 | 0.647 | 0.023 | 0.645 | +0.002 | 0.002 |
| Registered | 6 | 0.01 | 5/5 | 5/5 | 0.648 | 0.023 | 0.645 | +0.003 | 0.001 |
| Registered | 6 | 0.02 | 5/5 | 5/5 | 0.648 | 0.023 | 0.645 | +0.003 | 0.001 |
| Registered | 6 | 0.03 | 5/5 | 5/5 | 0.648 | 0.024 | 0.645 | +0.002 | 0.002 |
| Registered | 6 | 0.05 | 5/5 | 5/5 | 0.647 | 0.023 | 0.645 | +0.002 | 0.002 |
| Registered | 7 | 0 | 3/5 | 0/5 | NA | NA | 0.646 | NA | NA |
| Registered | 7 | 0.005 | 4/5 | 5/5 | 0.650 | 0.024 | 0.646 | +0.004 | 0.004 |
| Registered | 7 | 0.01 | 4/5 | 5/5 | 0.649 | 0.025 | 0.646 | +0.003 | 0.002 |
| Registered | 7 | 0.02 | 4/5 | 5/5 | 0.648 | 0.024 | 0.646 | +0.002 | 0.003 |
| Registered | 7 | 0.03 | 5/5 | 5/5 | 0.646 | 0.024 | 0.646 | -0.000 | 0.005 |
| Registered | 7 | 0.05 | 5/5 | 5/5 | 0.644 | 0.026 | 0.646 | -0.002 | 0.008 |
| Refinement | 3 | 0.06 | 5/5 | 5/5 | 0.621 | 0.017 | 0.621 | -0.000 | 0.004 |
| Refinement | 3 | 0.07 | 5/5 | 5/5 | 0.622 | 0.015 | 0.621 | +0.001 | 0.003 |
| Refinement | 3 | 0.08 | 5/5 | 5/5 | 0.625 | 0.015 | 0.621 | +0.003 | 0.003 |
| Refinement | 3 | 0.09 | 5/5 | 5/5 | 0.623 | 0.015 | 0.621 | +0.002 | 0.003 |
| Refinement | 4 | 0.06 | 5/5 | 5/5 | 0.624 | 0.024 | 0.621 | +0.004 | 0.005 |
| Refinement | 4 | 0.07 | 5/5 | 5/5 | 0.624 | 0.024 | 0.621 | +0.004 | 0.008 |
| Refinement | 4 | 0.08 | 5/5 | 5/5 | 0.625 | 0.024 | 0.621 | +0.005 | 0.007 |
| Refinement | 4 | 0.09 | 5/5 | 5/5 | 0.626 | 0.025 | 0.621 | +0.005 | 0.009 |
| Refinement | 5 | 0.06 | 5/5 | 5/5 | 0.657 | 0.025 | 0.644 | +0.012 | 0.008 |
| Refinement | 5 | 0.07 | 5/5 | 5/5 | 0.653 | 0.026 | 0.644 | +0.009 | 0.007 |
| Refinement | 5 | 0.08 | 2/5 | 5/5 | 0.627 | 0.023 | 0.644 | -0.017 | 0.013 |
| Refinement | 5 | 0.09 | 0/5 | 5/5 | 0.575 | 0.028 | 0.644 | -0.070 | 0.029 |
| Refinement | 6 | 0.06 | 5/5 | 5/5 | 0.646 | 0.023 | 0.645 | +0.001 | 0.002 |
| Refinement | 6 | 0.07 | 4/5 | 5/5 | 0.633 | 0.030 | 0.645 | -0.012 | 0.014 |
| Refinement | 6 | 0.08 | 2/5 | 5/5 | 0.621 | 0.028 | 0.645 | -0.024 | 0.013 |
| Refinement | 6 | 0.09 | 0/5 | 5/5 | 0.566 | 0.024 | 0.645 | -0.079 | 0.026 |
| Refinement | 7 | 0.06 | 1/5 | 5/5 | 0.597 | 0.031 | 0.646 | -0.049 | 0.028 |
| Refinement | 7 | 0.07 | 0/5 | 5/5 | 0.577 | 0.029 | 0.646 | -0.069 | 0.027 |
| Refinement | 7 | 0.08 | 0/5 | 5/5 | 0.571 | 0.028 | 0.646 | -0.075 | 0.025 |
| Refinement | 7 | 0.09 | 0/5 | 5/5 | 0.574 | 0.025 | 0.646 | -0.072 | 0.026 |

143 of 150 registered fits converged under the screen rule. 64 of 100 refinement fits converged. The folds recorded 0 relative objective decreases above tolerance in total. See the [fold-level counts and scores](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b3_folds.csv) and [rank and weight summaries](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b3_summary.csv). The refinement has separate [fold results](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b3_refinement_folds.csv) and [rank and weight summaries](../../results/benchmark_sim/outputs/omega_weight_screen_2026-12-06/b3_refinement_summary.csv).

## Layered verdict

- **Engagement.** At ω = 0.005, the maximum directional share was about 0.44% in each precision arm. It reached 7.11% with estimated τ at ω = 0.05. In that program the gene-wise median share was 0.121% and the 90th percentile was 0.182%. Among all converged full fits, the largest active directional share was 28.05% at ω = 0.09.
- **Movement.** At ω = 0.05 the lowest matched absolute correlations were 0.9833 with estimated τ and 0.9845 with fixed τ. The lowest correlation among all converged fits was 0.8687 at ω = 0.09. At ω = 0.08 and 0.09, the same active program met the full-data precision-share and matched-correlation thresholds.
- **Balance.** Estimated-τ RMSE was 0.7531 at ω = 0 and 0.7540 at ω = 0.05. At ω = 0.30, fixing τ kept RMSE at 0.791 compared with 3.822 under estimated τ. Both fits reached training C of 1.000 and exhausted the sweep limit. Across the refinement, full-fit RMSE ranged from 0.7544 to 0.7592.
- **Generalization.** Across positive-weight cells with finite scores, the mean paired changes in C were -0.079 to +0.014 relative to the two-step reference. 15 of 45 cells exceeded the reference by more than one paired fold SE, and 8 fell below it by more than one paired fold SE. The largest mean joint C was 0.658 at K = 5 and ω = 0.05, with 5/5 converged folds.
  The highest refinement mean was 0.657 at K = 5 and ω = 0.06, also with 5/5 convergence.

## Results-slide criteria

The registered weights all missed the full-data |r| threshold. The table shows the K = 5 refinement cases that met both full-data program thresholds. The fold criterion requires at least four converged folds and a paired ΔC of at least minus one paired SE.

| ω | Active directional share (%) | Matched \|r\| | Converged folds | Paired ΔC | Paired SE | Qualifies |
|---:|---:|---:|:---:|---:|---:|:---:|
| 0.08 | 17.16 | 0.9390 | 2/5 | -0.017 | 0.013 | No |
| 0.09 | 28.05 | 0.8687 | 0/5 | -0.070 | 0.029 | No |

No weight met the results-slide criteria. At K = 5, the refinement weights
that substantially changed the gene loadings also had fewer converged folds
and lower held-out concordance than the expression-only reference. The CV
contrasts are conditional on the cached preprocessing and the full-training weight and precision screening. They do not estimate the performance of the complete selection procedure. External cohorts were outside this screen. The registered simulation recovery, false-active, and convergence gate still governs adoption.

## Software checks

The full suite passed 893 tests with zero failures after adding fixed τ. The default fit exactly reproduced the saved pre-change synthetic comparison. The fixed-τ tests checked every sweep against the supplied precision vector and verified the expression objective. The aggregate audit recalculated the trace decreases, full-fit eligibility, and fold summaries.
