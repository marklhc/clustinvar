# Create a cluster_fit object

Wraps a data frame of per-cluster fit results with metadata attributes
for printing and summary methods.

## Usage

``` r
new_cluster_fit(
  df,
  constraint,
  fit_measures,
  is_scaled,
  chisq_family,
  swain_correction,
  adjust,
  P,
  n_constrained = 0L,
  lavaan_fits = NULL,
  call = NULL,
  likelihood = NULL,
  provenance = NULL,
  robust_test = NULL,
  test_components = NULL
)
```

## Arguments

- df:

  Data frame with one row per cluster.

- constraint:

  Character. Constraint level used (`"none"`, `"loadings"`,
  `"intercepts"`, `"lv.means"`, `"lv.variances"`, `"residuals"`, or
  `"all"`).

- fit_measures:

  Character vector of fit measure names.

- is_scaled:

  Logical. Whether scaled (robust) fit measures are included.

- chisq_family:

  Named list with `chisq` and `df` column names.

- swain_correction:

  Logical. Whether Swain correction was applied.

- adjust:

  Character. P-value adjustment method used.

- P:

  Integer. Number of observed variables.

- n_constrained:

  Integer. Number of pooled parameters estimated once in the reference
  fit and reused across clusters (used for pooled df adjustment).
  Defaults to `0` for backward compatibility.

- lavaan_fits:

  Optional. Named list of per-cluster fitted lavaan objects (when
  `return_lavaan = TRUE`). Stored as an attribute if non-`NULL`.

- call:

  Optional. Call to capture for diagnostics.

- likelihood:

  Optional. The lavaan `likelihood` option used for the per-cluster fits
  (e.g., `"wishart"` or `"normal"`). Stored as an attribute if
  non-`NULL`.

- provenance:

  Optional. Named list (one element per cluster) of fitting provenance
  lists (estimator, robust test, likelihood, missing mode, categorical
  status) captured from the effective per-cluster fits. Stored as an
  attribute if non-`NULL`.

- robust_test:

  Optional. Named list (one element per cluster) of robust test
  information (test family, statistic, df, p-value, scaling factor, and
  shift parameter) read from lavaan's effective tests. Stored as an
  attribute if non-`NULL`.

- test_components:

  Optional named list of unrounded robust test moments.

## Value

A `data.frame` with additional class `"cluster_fit"` and metadata
attributes.
