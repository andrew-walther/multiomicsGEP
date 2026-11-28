# Evaluation of survival supervision in single-modality YFB

Andrew Walther, November 28, 2026. Registered before fitting the new candidate arms.

At the working weight $w_S=1$, the expression likelihood supplies almost all
of the precision in the loading update. The fitted programs are nearly
identical to those from unsupervised empirical Bayes matrix factorization
(EBMF). The November 19 simulation found an advantage from joint fitting at
strong survival signal. This study asks whether a change can recover a weak
prognostic program at a survival signal closer to what the PDAC data support.

## Fits

The primary comparators are the working signed YFB fit at $w_S=1$ and the
matched expression-only fit followed by a Cox model. All fits use rank five.
The matched expression-only fit also starts the comparison for designs with
one separate prognostic direction. The diagnostic fitter uses nonnegative
loadings and a point-exponential prior. Its controls use the same constant
training shifts and point-exponential prior as its candidate arms. Centered
scores remove those shifts. Effects from this fitter require comparison to its
own controls before a signed model extension can be considered.

| Candidate | Experimental arm |
|---|---|
| Restrict low-variance directions | Filter the survival design with a training spectral operator. Keep the expression likelihood on its original design. For each positive squared singular value $d^2$, multiply the corresponding right-singular component by $d^2/(d^2+a)$, where $a$ is 0.1 or 1 times the median positive squared singular value. The same operator maps the fitted structural loadings into effective Cox loadings for new patients. Compare to the unfiltered guarded fit. |
| Objective ascent | Compare guarded and unguarded updates at Cox power 10. Check the same normalized criterion at successive valid posterior sweeps. Record backtracking stalls separately from convergence. Initial variational moments lack matching KL values, so ascent is assessed from the first evaluated posterior state. |
| Fixed expression precision | Estimate gene precisions from the outcome-free diagnostic fit and hold them fixed in the guarded fit. Compare with estimated precisions at the same power and with the same initialization of precision. |
| Separate prognostic direction | Keep four expression-only directions and estimate one penalized Cox direction. Fit coefficients on an independent part of the training sample. Use penalty 1000 or 10000. |
| Share-targeted power | Use a unit-weight diagnostic pilot to target 1% or 5% of loading precision along a pilot program. Use observed Cox curvature for calibration and report unattainable targets and any cap. Use the guard at the resulting power. |
| Tempered expression likelihood | Multiply the Gaussian expected log likelihood by 0.1 or 0.5. Keep the prior KL terms at unit weight and Cox power at one. |
| Augmented Gaussian response | Use a fixed standardized null-Cox martingale residual as a weighted response feature in a low-rank approximation. Evaluate feature weights of 10 and 50. Estimate Cox coefficients on a different part of the training sample. |
| Cox gene screen | Rank genes by a standardized univariate Cox score within the loading-training split. Evaluate retaining 400 or 1000 genes. Estimate Cox coefficients on a different part of the training sample. |

Candidate 7 is a fixed working-response approximation. A refreshed response
would require a common criterion spanning residual and factor updates.
Candidates 4, 7 and 8 use training-only discovery and coefficient-estimation
subsets. Their screening statistics therefore also reflect the division of the
training sample.

## Evaluation

Use the November 19 generator with 400 training observations, 120 independent
validation observations and 2,000 genes. Fit feature centers, scales and other
preprocessing on the relevant training data. Convert the generator's prepared
validation matrix back to the training measurement scale before transforming it.
The generator's survival draws and planted effects stay as registered in November. Use independent calibration
datasets (seeds 101–102, two folds each) and training-split partial likelihood per event
to choose between the registered values. Prefer the setting that converges in
more calibration folds. Among settings with the same count, maximize mean Cox
partial likelihood per event on the converged folds. If both settings have
zero usable folds, run the smaller value as a descriptive failed calibration
case and retain its failures. Freeze that choice before paired evaluation on seeds 11–40.
Use four evaluation cells:

- Realistic survival signal and 0.05% planted expression variance, the primary cell.
- Realistic survival signal and 0.1% variance, to check preservation of recovery.
- Very strong survival signal and 0.05% variance, a positive control.
- Realistic survival and 0.05% variance with the observed time/event pairs permuted
  independently in training and validation, a specificity control.

Recovery requires absolute loading correlation at least 0.7, an active
coefficient at the 1.96 threshold, and the correct direction. Use structural
loadings for recovery and report effective loadings separately where they differ.
Also report continuous loading correlation, matched loading similarity to
the two-step fit, held-out Harrell C, and Cox calibration slope. Undefined
scores, stalls and failed fits remain in the denominator. Count recovery for
the advancement gate only when the fit converges.

Advance a candidate only if it recovers at least six more of 30 primary datasets
than the signed two-step fit and the signed unit-weight YFB fit, and loses at
most three recoveries versus either signed comparator in the 0.1% cell. Require
at least 27 of 30 converged fits in each signal cell, at most one false-active
program per fit on average under permuted survival, with mean null C within 0.02 of 0.5 and at least 27 defined null fits. Require
no increases in the
declared minimized loss or decreases in the declared maximized criterion above
the implemented numerical tolerance. Require defined C and slope on at least
27 of 30 fits per signal cell, mean held-out C within 0.02 of each signed
comparator, and mean absolute deviation of the calibration slope from one
within 0.20 of each signed comparator in the two realistic signal cells.
These are screening margins. Compare C and slope on datasets where both fits
converge and the metric is defined, with at least 27 usable pairs. Compute the
null means on converged fits. Report descriptive finite scores separately.

Advance only qualifying candidates to PDAC training CV. Compare converged
programs after accounting for sign and permutation, and assess fold stability.
The external cohorts are scored only after model selection and specification
are complete. All work remains on the supervision branch.
