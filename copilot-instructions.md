# Copilot Instructions for clustinvar

## Overview

`clustinvar` is an R package for **cluster-level measurement invariance
testing** using multilevel confirmatory factor analysis (MCFA). It is
built on top of `lavaan` and enables fitting cluster-specific CFA/EFA
models, performing likelihood ratio tests per cluster, pooling
chi-square statistics across clusters, and applying small-sample
corrections.

## Package Structure

    R/                        # All package source code
      fit_cluster_mcfa.R      # cluster_fit() generic + cluster_fit.lavaan() method + cluster_fit.default()
      fit_cluster_data.R      # cluster_fit.data.frame() method
      cluster-fit.R           # Internal helpers: .fit_one_cluster(), .unwrap_efa_fit(), .is_valid_cluster_fit()
      cluster-lrt.R           # cluster_lrt(): per-cluster likelihood ratio tests
      pool_cluster_chisq.R    # pool_cluster_chisq(): omnibus pooling of chi-squares; print.cluster_fit_pooled()
      classes.R               # S3 class constructors, print/summary methods for cluster_fit, cluster_lrt, etc.
      swain-correction.R      # .swain_correction_factor(), .apply_swain_correction(), .pooled_rmsea()
      p-adjust.R              # BH p-value adjustment helpers
      lavaan-options.R        # .clean_lavaan_options(), .fast_lavaan_options() for speed
      fit-measures.R          # .default_fit_measures(), .detect_chisq_family(), .identify_chisq_col()
      cluster-partable.R      # .prepare_cluster_partable(): parameter table for constraint levels
      data.R                  # Package data: sim_res
    tests/testthat/           # testthat edition 3 tests
      test-cluster_fit.R      # Main tests (cluster_fit, both methods, all constraints, Swain, LRT, etc.)
      test-pool_cluster_chisq.R
      test-swain-correction.R
    man/                      # Roxygen2-generated .Rd files
    vignettes/                # Package vignettes (knitr/rmarkdown)
    data-raw/                 # Raw data scripts
    dev/                      # Developer scratch scripts (not part of package)

## Key Functions and API

- **`cluster_fit(x, constraint, fit_measures, swain_correction, adjust, return_lavaan, ...)`**
  - `x` can be a fitted `lavaan` object (from
    [`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html) with
    `cluster=`) or a `data.frame`
  - `constraint`: `"none"` (configural), `"loadings"` (metric),
    `"intercepts"` (scalar), `"lv.means"` (scalar with fixed latent
    means), `"lv.variances"`, `"residuals"`, `"all"`
  - Returns a `cluster_fit` S3 object (inherits `data.frame`) with one
    row per cluster
  - Columns: `cluster`, `n_j`, fit measure columns (e.g. `chisq`, `df`,
    `pvalue`), and optionally Swain-corrected columns (`.swain` suffix)
    and BH-adjusted p-values (`.adj` suffix)
  - `return_lavaan = TRUE` stores per-cluster lavaan objects in
    `attr(result, "lavaan_fits")`; access via
    `cluster_lavaan_fits(result)`
- **`cluster_lrt(fit_constrained, fit_free, ...)`**
  - Compares two `cluster_fit` objects (nested models) via per-cluster
    likelihood ratio tests
  - Returns a `cluster_lrt` S3 object (inherits `data.frame`)
- **`pool_cluster_chisq(x, ...)`**
  - Pools chi-square statistics across clusters (methods for
    `cluster_fit` and `cluster_lrt`)
  - Returns a one-row `cluster_fit_pooled` object
- **`cluster_lavaan_fits(x)`** — accessor for the `lavaan_fits`
  attribute

## S3 Classes

| Class                | Inherits     | Description             |
|----------------------|--------------|-------------------------|
| `cluster_fit`        | `data.frame` | Per-cluster fit results |
| `cluster_fit_pooled` | `data.frame` | One-row pooled result   |
| `cluster_lrt`        | `data.frame` | Per-cluster LRT results |

Each class has [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) methods defined in
`classes.R`.

## Design Patterns and Conventions

- **Internal helpers** are prefixed with a dot (`.function_name`) and
  not exported
- **S3 dispatch** is used for
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  and
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  generics
- **Swain correction**: adds new columns with `.swain` suffix; never
  overwrites original columns
- **P-value adjustment**: adds new columns with `.adj` suffix; never
  overwrites originals
- **Chi-square column detection**: use
  [`.identify_chisq_col()`](https://marklhc.github.io/clustinvar/reference/dot-identify_chisq_col.md)
  (in `fit-measures.R`) — do NOT do ad-hoc grep/regex
- **Scaled estimator detection**: use
  [`.is_scaled_estimator()`](https://marklhc.github.io/clustinvar/reference/dot-is_scaled_estimator.md)
  — do NOT duplicate the `robust_tests` vector
- **`%||%` operator**: defined conditionally (only if base R \< 4.4.0)
  to avoid shadowing base R’s version
- **Cluster ID type**: cluster IDs may be numeric or character; always
  convert to character when indexing lavaan fit lists (a past bug was
  caused by this)
- **Fast lavaan fits**: use
  [`.fast_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-fast_lavaan_options.md)
  and
  [`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md)
  to speed up per-cluster fitting
- **EFA support**:
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  supports [`lavaan::efa()`](https://rdrr.io/pkg/lavaan/man/efa.html)
  via
  [`.unwrap_efa_fit()`](https://marklhc.github.io/clustinvar/reference/dot-unwrap_efa_fit.md)
  which extracts the single `lavaan` object from an `efaList`

## Dependencies

- **Required**: `lavaan`, `stats` (no other runtime deps)
- **Suggests** (testing/vignettes only): `testthat >= 3.0.0`, `knitr`,
  `rmarkdown`
- R \>= 3.5 required

## Running Tests

``` r

# From R, with package installed or loaded via devtools:
testthat::test_local()
# or
devtools::test()
```

Tests use
[`lavaan::Demo.twolevel`](https://rdrr.io/pkg/lavaan/man/Demo.twolevel.html)
dataset. They are self-contained — do not require external data files.

When editing or adding tests, follow the pattern in
`tests/testthat/test-cluster_fit.R`: - Always
`skip_if_not_installed("lavaan")` - Use a subset of `Demo.twolevel`
(e.g. `cluster <= 5`) for speed - Pass `warn = FALSE` to
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
for speed in tests

## Building / Checking

``` r

devtools::document()   # Rebuild NAMESPACE and man/ from Roxygen
devtools::check()      # Full R CMD check
devtools::build()      # Build tarball
pkgdown::build_site()  # Build documentation website
```

The CI workflow (`.github/workflows/pkgdown.yaml`) builds the pkgdown
site and deploys to GitHub Pages on push to `main`.

## Common Pitfalls and Known Issues

1.  **Numeric vs character cluster IDs**: When indexing the
    `lavaan_fits` list (named by character cluster IDs), always convert
    numeric cluster IDs to character first. This was a past bug fix.
2.  **Saturated cluster models (df \<= 0)**: Swain correction is skipped
    (`c.swain = NA`) for these clusters.
3.  **Small clusters (n_j \<= P)**: The model may fail due to a singular
    covariance matrix; the `note` column will indicate `"n_j <= P"`.
4.  **EFA with multiple factor solutions**:
    [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
    requires `nfactors` to be a single value (not a vector) when using
    [`lavaan::efa()`](https://rdrr.io/pkg/lavaan/man/efa.html).
5.  **`%||%` shadowing**: The operator is defined conditionally to avoid
    conflicting with base R 4.4.0+.
6.  **Chi-square column detection**: Always use
    [`.identify_chisq_col()`](https://marklhc.github.io/clustinvar/reference/dot-identify_chisq_col.md)
    — direct regex matching is fragile.
7.  **Do not add columns to `cluster_fit` that start with `chisq`**
    unless they are the primary statistic — this would confuse
    [`.identify_chisq_col()`](https://marklhc.github.io/clustinvar/reference/dot-identify_chisq_col.md).

## Roxygen and Documentation

- All exported functions are documented with Roxygen2 (markdown enabled,
  `Roxygen: list(markdown = TRUE)` in DESCRIPTION)
- Run `devtools::document()` after changing any Roxygen comments
- Parameter tables (`@param`), return value (`@return`), and examples
  (`@examples`) are required for exported functions
