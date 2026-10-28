# Changelog

## clustinvar 0.0.0.9000 (development version)

### Correctness and maintenance

- Nonconverged cluster optimizations are no longer forced to report
  convergence. Failed clusters retain named `NULL` entries when lavaan
  fits are stored; constrained fits require a converged reference.
- `constraint = "all"` fixes covariance parameters for local degrees of
  freedom while retaining cluster-specific observed means.
- Data-frame fits use observations from `x`, including when a pre-fitted
  reference was estimated on another dataset. Missing cluster IDs are
  excluded with a warning, and missing-data filtering preserves row
  alignment. Successful fits report the sample size actually retained by
  lavaan.
- The lavaan method returns original cluster IDs and excludes
  between-only variables from within-level fits. Multiple-group
  references give a clear error.
- Wishart fits recompute the covariance-rescaling default. The original
  estimator is retained, and argument lists merge with `...` taking
  precedence.
- Pooled scaled RMSEA no longer divides by the scaling factor twice. Its
  sample size is `N - J` under Wishart and `N` under normal likelihood;
  plain data frames without likelihood metadata retain `N - J`.
- Robust scaling factors are validated, and saturated robust models
  retain their base statistics. Invalid Swain inputs return `NA` without
  numerical warnings.
- LRTs check data compatibility, use stored degrees of freedom when
  necessary, and correct positive difference df even when the larger
  model is saturated. Pooled constrained LRT df accounts for the
  difference in reused parameter counts.
- Equality-labeled reference parameters are counted once in
  `n_constrained`. Filtering missing admissibility values no longer
  creates `NA` rows.
- Summary methods forward pooling options. Result assembly is
  column-wise, LRT cluster matching is precomputed, and redundant data
  copies, baseline fits, and fallback fits have been removed.
  Log-likelihood is enabled when requested.
- Documentation distinguishes approximate chi-square inference from
  Wishart covariance scaling and corrects the robust and pooled RMSEA
  formulas. The alignment vignette uses the documented sirt output
  fields.
- `fit_function_args` with `NA` names is now rejected with the
  documented error instead of an opaque
  `missing value where TRUE/FALSE needed`.
- A fit that converged but produced an invalid robust scaling factor is
  now reported as such in the cluster diagnostics, rather than only “did
  not converge”.
- [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
  now verifies that the two models used the same estimator and robust
  test (via the original `estimator.orig` and `test` options), not just
  the scaled/unscaled flag. Comparing e.g. an MLR fit with an MLM fit is
  rejected with a clear error instead of yielding uninterpretable `NA`
  rows.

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

Per-cluster robust fits inherit the reference estimator, test, and
information settings, which can differ from a fresh lavaan call’s
defaults. General covariance-model chi-square tests and Swain
corrections remain approximations in finite samples under either
likelihood.

### Additional features

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  is now an S3 generic. The existing behavior (accepting a fitted
  `lavaan` MCFA object) is available via
  [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- Added
  [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  for fitting from raw data with a cluster column, model specification
  or reference fit, and a lavaan fitting function (`cfa`, `sem`,
  `lavaan`, or `efa`).

- Added p-value adjustment across clusters via `adjust` (default
  `"BH"`). Adjusted p-values appear in `.adj` columns. Set
  `adjust = "none"` or `NULL` to disable.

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
