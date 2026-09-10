# clustinvar 0.0.0.9000 (development version)

## Behavior change: Default likelihood is now Wishart (N−1)

`cluster_fit()` now defaults to `likelihood = "wishart"`, which makes lavaan
report the (N−1)-based chi-square statistic natively. This is the correct
reference distribution for testing a single cluster's covariance structure
(Wishart with n_j − 1 degrees of freedom). The Swain small-sample correction
coherently uses (n_j − 1) as the effective sample size under Wishart.

To restore the previous N-based behavior, pass `likelihood = "normal"` via
`...`:

```r
cluster_fit(fit, likelihood = "normal")
```

This affects all `cluster_fit()` calls that don't explicitly set `likelihood`.
Pooled chi-square, p-value adjustments, and RMSEA all operate on the (N−1)
values automatically.

Note: for robust (MLR) references, each per-cluster fit is a single-level ML
model, so the *robust* chi-square (`chisq.scaled`) under the Wishart likelihood
is an approximation (typically within a few percent of a genuine
`cfa(estimator = "MLR", likelihood = "wishart")` fit). The *unscaled* (N−1)
chi-square and the Swain-corrected values are exact.

## New features

* `cluster_fit()` is now an S3 generic. The existing behavior (accepting a fitted `lavaan` MCFA object) is available via `cluster_fit.lavaan()`.

* Added `cluster_fit.data.frame()` method for fitting cluster-specific models from raw data. Users can supply a `data.frame`, a cluster column name, and a model specification (or pre-fitted lavaan object), along with an arbitrary `fit_function` (`cfa`, `sem`, `lavaan`, `efa`, etc.). This enables EFA cluster fits and removes the requirement for a two-level MCFA fit. (#Step 2)

* Added p-value adjustment across clusters via the new `adjust` argument (default `"BH"`). Adjusted p-values are added as `.adj` columns alongside every `pvalue`-like column present in the results. Set `adjust = "none"` to disable. (#Step 3)

## Breaking changes

* `cluster_fit()` now returns a `cluster_fit` object (inherits `data.frame`) rather than a plain data frame. All standard data frame operations (`$`, `subset()`, `nrow()`, etc.) continue to work. The object carries metadata attributes for constraint level, fit measures used, and adjustment method.

* `pool_cluster_chisq()` is now an S3 generic. Calling it on a plain data frame dispatches to `.default` (unchanged behavior). Calling it on a `cluster_fit` object returns a result with class `cluster_fit_pooled`.

## Other changes

* Added `print.cluster_fit()` for compact output with rounded numeric columns.

* Added `summary.cluster_fit()` as a thin wrapper around `pool_cluster_chisq()`, enabling the idiomatic `summary(cluster_fit_result)` workflow.

* Added `print.cluster_fit_pooled()` for one-line display of pooled chi-square results.
