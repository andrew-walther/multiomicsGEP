# What we tried

Preliminary: training cohorts only, simulation gate pending

| Change | Reason | What we observed |
|---|---|---|
| Raise the survival weight | Give survival more influence on the gene loadings. | All tested weights from ω = 0.10 reached training C = 1.000 and stopped at 300 sweeps. |
| Restrain the survival coefficients | Test whether large coefficients caused separation. | All 12 fits at the tested weights from ω = 0.10 still reached training C = 1.000. At K = 5 the highest held-out C was 0.626 versus 0.644 for two-step EBMF. |
| Restrict survival to the leading expression directions | Limit the expression directions available to the Cox model. | All 18 fits converged without separation. With 50 directions and ω = 0.15, program 5 had matched absolute r of 0.155 and a directional share of 94%. |
| Measure the cost to reconstruction and concordance | Check whether the change comes with worse expression reconstruction or held-out prediction. | RMSE rose from 0.7531 to 0.7758 (3.0%). At K = 5 held-out C was 0.641 versus 0.644 for two-step EBMF. |

See [NUMBER-SOURCES.md](NUMBER-SOURCES.md) for the aggregate rows behind this table.
