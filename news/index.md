# Changelog

## clustinvar 0.0.0.9000 (development version)

### New features

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  gains a `chisq_col` argument to explicitly select the base chi-square
  column to pool: `"chisq"` (unscaled / ML) or `"chisq.scaled"` (robust
  / MLR). Default `NULL` auto-detects from the `chisq_family` attribute
  (backward compatible). Use `chisq_col = "chisq"` to pool the (N−1)
  Wishart omnibus statistic from a fit that also has `chisq.scaled`
  present.

- When the active chi-square family is `"scaled"` and an unscaled
  `"chisq"` column is also present in the `cluster_fit` results,
  `chisq.swain` (= `chisq * c.swain`), `pvalue.swain`, and `rmsea.swain`
  are now stored alongside the scaled Swain columns. This enables direct
  pooling of the (N−1) Wishart omnibus via
  `pool_cluster_chisq(cfg, chisq_col = "chisq")`.

### Behavior change: Default likelihood is now Wishart (N−1)

[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
now defaults to `likelihood = "wishart"`, which makes lavaan report the
(N−1)-based chi-square statistic natively. This is the correct reference
distribution for testing a single cluster’s covariance structure
(Wishart with n_j − 1 degrees of freedom). The Swain small-sample
correction coherently uses (n_j − 1) as the effective sample size under
Wishart.

To restore the previous N-based behavior, pass `likelihood = "normal"`
via `...`:

``` r

cluster_fit(fit, likelihood = "normal")
```

This affects all
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
calls that don’t explicitly set `likelihood`. Pooled chi-square, p-value
adjustments, and RMSEA all operate on the (N−1) values automatically.

Note: for robust (MLR) references, each per-cluster fit is a
single-level ML model, so the *robust* chi-square (`chisq.scaled`) under
the Wishart likelihood is an approximation (typically within a few
percent of a genuine `cfa(estimator = "MLR", likelihood = "wishart")`
fit). The *unscaled* (N−1) chi-square and the Swain-corrected values are
exact.

### New features

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  is now an S3 generic. The existing behavior (accepting a fitted
  `lavaan` MCFA object) is available via
  [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- Added
  [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  method for fitting cluster-specific models from raw data. Users can
  supply a `data.frame`, a cluster column name, and a model
  specification (or pre-fitted lavaan object), along with an arbitrary
  `fit_function` (`cfa`, `sem`, `lavaan`, `efa`, etc.). This enables EFA
  cluster fits and removes the requirement for a two-level MCFA fit.
  (#Step 2)

- Added p-value adjustment across clusters via the new `adjust` argument
  (default `"BH"`). Adjusted p-values are added as `.adj` columns
  alongside every `pvalue`-like column present in the results. Set
  `adjust = "none"` to disable. (#Step 3)

### Breaking changes

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  now returns a `cluster_fit` object (inherits `data.frame`) rather than
  a plain data frame. All standard data frame operations (`$`,
  [`subset()`](https://rdrr.io/r/base/subset.html),
  [`nrow()`](https://rdrr.io/r/base/nrow.html), etc.) continue to work.
  The object carries metadata attributes for constraint level, fit
  measures used, and adjustment method.

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  is now an S3 generic. Calling it on a plain data frame dispatches to
  `.default` (unchanged behavior). Calling it on a `cluster_fit` object
  returns a result with class `cluster_fit_pooled`.

### Other changes

- Added
  [`print.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit.md)
  for compact output with rounded numeric columns.

- Added
  [`summary.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summary.cluster_fit.md)
  as a thin wrapper around
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
  enabling the idiomatic `summary(cluster_fit_result)` workflow.

- Added
  [`print.cluster_fit_pooled()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit_pooled.md)
  for one-line display of pooled chi-square results.
