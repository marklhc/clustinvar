# Evaluate cluster admissibility and return structured diagnostics

Determines whether a cluster fit is structurally admissible for
downstream pooling and filtering. Admissibility captures structural
validity — the fit must have converged, passed lavaan's post-fit checks
(no Heywood cases or negative variances), produced fit measures, and
returned non-missing chi-square and df values needed for pooling. Severe
misfit (e.g., very small p-values or high RMSEA) does not affect
admissibility; those are handled separately via
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md).

## Usage

``` r
.cluster_admissibility(fit, fm, is_scaled, chisq_family = NULL)
```

## Arguments

- fit:

  A fitted lavaan object or `try-error`, or `NULL` if fitting failed.

- fm:

  Named numeric vector of fit measures, or `NULL` if extraction failed.

- is_scaled:

  Logical. If `TRUE`, also check that the scaling factor is present and
  non-missing.

- chisq_family:

  Named list with `chisq` and `df` element names used to determine which
  columns are required for pooling. May be `NULL`.

## Value

A list with:

- `admissible`: Logical. `TRUE` if the cluster is structurally valid.

- `reason`: Character string explaining why inadmissible, or `""` if
  admissible.
