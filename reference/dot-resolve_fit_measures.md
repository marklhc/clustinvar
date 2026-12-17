# Resolve fit measures and lavaan options for per-cluster fits

Resolves measures, user overrides, and Wishart defaults for both fitting
methods.

## Usage

``` r
.resolve_fit_measures(
  fit_measures,
  lav_opts,
  swain_correction = TRUE,
  dots = list(),
  fiml_sb_test = FALSE,
  yuan2005_requested = FALSE,
  yuan2015_requested = FALSE,
  yuan2017_requested = FALSE
)
```

## Arguments

- fit_measures:

  Character vector of requested fit measure names, or `NULL` to use the
  defaults for the estimator type.

- lav_opts:

  Cleaned lavaan options from
  [`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md).

- swain_correction:

  Logical. If `TRUE`, the Swain correction is requested (see
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)).

- dots:

  Named list of user-supplied additional arguments (from `...`) that
  override the fast-fit options.

- fiml_sb_test:

  Logical. If `TRUE`, append the custom SB-FIML family after resolving
  ordinary lavaan measures.

- yuan2005_requested:

  Logical. If `TRUE`, collect the ordinary chi-square and its
  dependencies for Yuan 2005, even when not requested explicitly.

- yuan2015_requested:

  Logical. Whether to collect the ordinary test and resolve the active
  statistic family for Yuan, Tian, and Yanagihara (2015).

- yuan2017_requested:

  Logical. Whether to collect the base statistic for Yuan, Yang, and
  Jiang (2017).

## Value

A list with:

- `fit_measures`: The resolved fit measure names.

- `swain_measures`: Explicitly requested derived names to check after
  postprocessing.

- `yuan2005_measures`: Explicitly requested Yuan 2005-derived names.

- `yuan2017_indices`: Explicitly requested local Yuan 2017 indices.

- `lav_opts`: The updated lavaan options (baseline, fast-fit options,
  and user overrides applied).

- `chisq_family`: Named list identifying the chi-square family, as
  returned by
  [`.detect_chisq_family()`](https://marklhc.github.io/clustinvar/reference/dot-detect_chisq_family.md)
  (with `NULL` entries for absent families).

- `swain_enabled`: Logical. `TRUE` if the Swain correction will be
  applied.

- `is_wishart`: Logical. `TRUE` if the per-cluster fits will use the
  Wishart likelihood (`likelihood = "wishart"`).

- `is_scaled`: Logical indicating whether the resolved options use a
  robust test.
