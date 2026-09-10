# Resolve fit measures and lavaan options for per-cluster fits

Shared by both
[`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and
[`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
Resolves the requested (or default) fit measures, configures the
`baseline` and fast-fit lavaan options (with user-supplied `...`
arguments taking precedence), detects the chi-square family, and
determines whether the Swain correction can be applied (warning if
requested but not possible). Unless the user explicitly sets
`likelihood` via `...`, the per-cluster fits default to the Wishart
likelihood (`likelihood = "wishart"`), whose reference chi-square is
based on `n_j - 1` degrees of freedom.

## Usage

``` r
.resolve_fit_measures(
  fit_measures,
  is_scaled,
  lav_opts,
  swain_correction = TRUE,
  dots = list()
)
```

## Arguments

- fit_measures:

  Character vector of requested fit measure names, or `NULL` to use the
  defaults for the estimator type.

- is_scaled:

  Logical indicating if the estimator is robust/scaled.

- lav_opts:

  Cleaned lavaan options from
  [`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md).

- swain_correction:

  Logical. If `TRUE`, the Swain correction is requested (see
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)).

- dots:

  Named list of user-supplied additional arguments (from `...`) that
  override the fast-fit options.

## Value

A list with:

- `fit_measures`: The resolved fit measure names.

- `lav_opts`: The updated lavaan options (baseline, fast-fit options,
  and user overrides applied).

- `chisq_family`: Named list identifying the chi-square family, as
  returned by
  [`.detect_chisq_family()`](https://marklhc.github.io/clustinvar/reference/dot-detect_chisq_family.md)
  (with `NULL` entries for absent families).

- `swain_enabled`: Logical. `TRUE` if the Swain correction will be
  applied.

- `is_wishart`: Logical. `TRUE` if the per-cluster fits will use the
  Wishart likelihood (`likelihood = "wishart"`), whose reference
  chi-square is based on `n_j - 1` degrees of freedom.
