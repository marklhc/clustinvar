# Summarize the Distribution of Per-Cluster Fit Measures

Summarizes the distribution of one or more per-cluster fit measures from
a
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
result: one row per measure with counts (total clusters, eligible
clusters, values used, unusable values, admissibility counts),
distribution quantiles (`q25`, `median`, `q75`, `q90`, `iqr`), and, when
a cutoff is supplied, the proportion of used values at or below the
cutoff.

## Usage

``` r
summarize_cluster_fit(x, measures = NULL, admissible = TRUE, cutoffs = NULL)
```

## Arguments

- x:

  A `cluster_fit` object produced by
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- measures:

  Character or NULL. Measure (column) names to summarize. `NULL`
  (default) selects every RMSEA variant column present in `x` (the
  `.yuan2015` variants, `rmsea.sb.fiml.yuan2005`, `rmsea.sb.fiml.swain`,
  `rmsea.sb.fiml`, `rmsea.scaled.swain`, `rmsea.robust.swain`,
  `rmsea.swain`, `rmsea.yuan2005`, `rmsea.scaled`, `rmsea.robust`,
  `rmsea`), plus `srmr` when present. Each requested name must be an
  actual column of `x`; explicit names select exactly those columns and
  never silently fall back to another variant. Measure columns must be
  real numeric vectors; legacy untyped vectors consisting entirely of
  logical `NA` are also accepted.

- admissible:

  One non-missing logical. If `TRUE` (default), only rows where the
  `admissible` column is explicitly `TRUE` are eligible. Set to `FALSE`
  to make all rows eligible (the admissibility counts still describe the
  full input). Requires an `admissible` column when `TRUE`; if present,
  the column must be a logical vector even when filtering is disabled.

- cutoffs:

  Named numeric vector or NULL. Measure names mapped to thresholds; each
  named measure must be in `measures`. The reported
  `proportion_at_or_below` is the fraction of `n_used` values
  `<= cutoff`. Defaults to `NULL` (the `cutoff` and
  `proportion_at_or_below` columns are then `NA` for every measure).

## Value

A data frame with one row per measure and columns:

- `measure`: The measure (column) name.

- `n_total`: Number of rows in `x`.

- `n_eligible`: Rows remaining after the optional admissibility filter.

- `n_used`: Number of finite, valid values used in the summaries.

- `n_unusable`: Missing/nonfinite/invalid values among eligible rows
  (`n_used + n_unusable == n_eligible`).

- `n_inadmissible`: Rows in the full input whose `admissible` value is
  explicitly `FALSE` (0 when the column is absent).

- `n_admissibility_unknown`: Rows in the full input whose `admissible`
  value is missing (0 when the column is absent).

- `q25`, `median`, `q75`, `q90`: Quantiles of the used values
  (`quantile(..., type = 7)`); `NA` when no values are used.

- `iqr`: `q75 - q25`; `NA` when no values are used.

- `cutoff`: The supplied threshold, or `NA` when none was supplied for
  the measure.

- `proportion_at_or_below`: Fraction of `n_used` values at or below
  `cutoff`; `NA` when no cutoff applies or no values are used.

Negative values of the nonnegative measures (RMSEA variants and SRMR)
are treated as unusable. Other explicitly selected measures are
summarized as provided.

## Details

This is a descriptive distribution summary, distinct from the pooled
omnibus results returned by
[`summary.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summary.cluster_fit.md)
/
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md).
Measure names refer to the actual columns in `x`; `"rmsea"`,
`"rmsea.scaled"`, and `"rmsea.robust"` are treated as distinct measures
and are never substituted for one another.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- cfa(model, data = demo_subset, cluster = "cluster")
res <- cluster_fit(
  fit, constraint = "none",
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "srmr"),
  warn = FALSE
)
summarize_cluster_fit(res)

# Explicit measures with cutoffs
summarize_cluster_fit(
  res,
  measures = c("rmsea", "srmr"),
  cutoffs = c(rmsea = 0.10)
)
} # }
```
