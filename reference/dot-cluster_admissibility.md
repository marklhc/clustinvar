# Evaluate cluster admissibility and return structured diagnostics

Checks convergence, requested test statistics, scaling, and lavaan
post-checks. Model fit quality is assessed separately by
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

  Logical. If `TRUE`, also check that the scaling factor is finite and
  positive unless the model is saturated.

- chisq_family:

  Named list with `chisq` and `df` element names used to determine which
  columns are required for pooling. May be `NULL`.

## Value

A list with:

- `admissible`: Logical. `TRUE` if the cluster is structurally valid.

- `reason`: Character string explaining why inadmissible, or `""` if
  admissible.
