# Pool Cluster-Level Chi-Square Statistics into an Omnibus Test

Combines cluster-specific chi-square test statistics into a single
omnibus test, handling both scaled (robust) and unscaled estimators.

## Usage

``` r
pool_cluster_chisq(cluster_results, use_swain = TRUE, chisq_col = NULL, ...)

# Default S3 method
pool_cluster_chisq(cluster_results, use_swain = TRUE, chisq_col = NULL, ...)

# S3 method for class 'cluster_fit'
pool_cluster_chisq(cluster_results, use_swain = TRUE, chisq_col = NULL, ...)

# S3 method for class 'cluster_lrt'
pool_cluster_chisq(cluster_results, use_swain = TRUE, chisq_col = NULL, ...)
```

## Arguments

- cluster_results:

  A data frame returned by
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  containing per-cluster fit statistics, or a `cluster_fit` object.

- use_swain:

  Logical. If `TRUE` (default) and a Swain-corrected column
  (`chisq.swain` / `chisq.scaled.swain`) is present, it is pooled
  instead of the uncorrected base column. Degrees of freedom are
  unaffected by the Swain correction and are always taken from the base
  `df`/`df.scaled` column. If `FALSE`, or if no `.swain` column is
  present, the uncorrected base column is pooled.

- chisq_col:

  Character. Name of the base chi-square column to pool from. One of
  `"chisq"` (unscaled / ML) or `"chisq.scaled"` (robust / MLR). The
  corresponding Swain-corrected column (`"chisq.swain"` or
  `"chisq.scaled.swain"`) is used when `use_swain = TRUE`. Defaults to
  `NULL`, which auto-detects the column from the `chisq_family`
  attribute (backward compatible). Use `"chisq"` to pool the unscaled
  (N-1) Wishart omnibus statistic.

- ...:

  Additional arguments (not used).

## Value

A one-row data frame containing:

- `n_clusters`: Number of valid clusters used in pooling

- `chisq_*`: Summed or pooled chi-square statistic (name matches input)

- `df`: Pooled degrees of freedom

- `scaling.factor`: df-weighted mean scaling factor if using a scaled
  estimator, otherwise `NA`

- `p.value`: Omnibus p-value from the pooled chi-square test

- `rmsea`: Pooled RMSEA (computed when `n_j` column is available), or
  `NA`

- `n_total`: Total sample size across valid clusters (from summing
  `n_j`)

When called on a `cluster_fit` object, the result additionally has class
`"cluster_fit_pooled"` and metadata attributes.

## Details

When per-cluster fits use the Wishart likelihood
(`likelihood = "wishart"` in
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)),
the unscaled `chisq` column holds the (N-1)-based chi-square, which is
the correct reference for testing a single cluster's covariance
structure. Pooling with `chisq_col = "chisq"` produces the (N-1) Wishart
omnibus test. By contrast, `chisq_col = "chisq.scaled"` (or the default
auto-detect for MLR fits) pools the scaled (MLR) omnibus.

Note: with `use_swain = TRUE` (default), each per-cluster chi-square is
shrunk by the Swain factor before summing, so the pooled statistic is
conservative relative to a chi-square reference. For an exact omnibus
test under cluster independence, use `use_swain = FALSE`.
