# clustinvar Package - Memory File

## Overview

R package for cluster-level measurement invariance testing using
multilevel confirmatory factor analysis (MCFA). Built on lavaan, enables
fitting cluster-specific models, likelihood ratio tests, and pooling
chi-square statistics.

## Key Functions

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) -
  Main function with two methods:
  - [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) -
    Works with pre-fitted MCFA lavaan objects
  - [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) -
    Works directly with data frames and model specifications
- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md) -
  Pools chi-square statistics across clusters for omnibus tests; has
  methods for `cluster_fit` and `cluster_lrt` objects
- [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md) -
  Performs cluster-level likelihood ratio tests comparing two nested
  models fitted via
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
- [`cluster_lavaan_fits()`](https://marklhc.github.io/clustinvar/reference/cluster_lavaan_fits.md) -
  Accessor for per-cluster lavaan objects stored as attribute

## Package Structure (R/)

- `fit_cluster_mcfa.R` -
  [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  method and generic, `cluster_fit.default()`
- `fit_cluster_data.R` -
  [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  method
- `cluster-fit.R` - Core cluster fitting logic
  ([`.fit_one_cluster()`](https://marklhc.github.io/clustinvar/reference/dot-fit_one_cluster.md),
  [`.unwrap_efa_fit()`](https://marklhc.github.io/clustinvar/reference/dot-unwrap_efa_fit.md),
  [`.is_valid_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/dot-is_valid_cluster_fit.md))
- `cluster-lrt.R` - Likelihood ratio tests:
  [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md),
  helper functions,
  [`new_cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/new_cluster_lrt.md)
- `pool_cluster_chisq.R` - Chi-square pooling implementation and
  [`print.cluster_fit_pooled()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit_pooled.md)
- `classes.R` - S3 classes (`cluster_fit`, `cluster_fit_pooled`,
  `cluster_lrt`) and print/summary methods
- `swain-correction.R` - Small-sample chi-square corrections:
  [`.swain_correction_factor()`](https://marklhc.github.io/clustinvar/reference/dot-swain_correction_factor.md),
  [`.pooled_rmsea()`](https://marklhc.github.io/clustinvar/reference/dot-pooled_rmsea.md),
  [`.swain_rmsea()`](https://marklhc.github.io/clustinvar/reference/dot-swain_rmsea.md),
  [`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md)
- `p-adjust.R` - Multiple testing p-value adjustments (BH method
  default)
- `lavaan-options.R` - Lavaan option handling for fast fits
  ([`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md),
  [`.fast_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-fast_lavaan_options.md))
- `fit-measures.R` - Dynamic fit measure resolution logic
  ([`.default_fit_measures()`](https://marklhc.github.io/clustinvar/reference/dot-default_fit_measures.md),
  [`.detect_chisq_family()`](https://marklhc.github.io/clustinvar/reference/dot-detect_chisq_family.md),
  etc.)
- `cluster-partable.R` - Parameter table preparation for constraint
  levels
  ([`.prepare_cluster_partable()`](https://marklhc.github.io/clustinvar/reference/dot-prepare_cluster_partable.md))
- `data.R` - Package data (`sim_res`)

## Dependencies

- **Required**: lavaan (core dependency), stats
- **Testing**: testthat \>= 3.0.0, knitr, rmarkdown

## Test Setup

- Uses testthat edition 3
- Tests in `tests/testthat/` directory
- Primary test file: `test-cluster_fit.R` with comprehensive coverage of
  both methods, constraint levels, Swain corrections, p-value
  adjustments, print/summary methods, return_lavaan functionality, and
  cluster LRT
- Tests use lavaan’s `Demo.twolevel` dataset for MCFA models

## S3 Classes

- `cluster_fit` - Per-cluster fit results data frame with attributes
  (constraint, fit_measures, is_scaled, chisq_family, swain_correction,
  adjust, P, lavaan_fits)
- `cluster_fit_pooled` - One-row pooled result from
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
- `cluster_lrt` - Per-cluster LRT results data frame with attributes
  (swain_correction, adjust)

## Code Quality Improvements (August 2026 - Complete)

All 11 issues from the code review have been resolved:

1.  ✅ **Removed dead code in `cluster-lrt.R`**:

    - Removed unused `c_swain_r` and `c_swain_u` variables from
      [`.apply_swain_to_lrt()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_to_lrt.md)
    - Removed unreachable `.swain` suffix checks in
      [`.get_df_from_fit()`](https://marklhc.github.io/clustinvar/reference/dot-get_df_from_fit.md)
      and
      [`.get_df_column()`](https://marklhc.github.io/clustinvar/reference/dot-get_df_column.md)

2.  ✅ **Fixed fragile chi-square column detection**:

    - Created
      [`.identify_chisq_col()`](https://marklhc.github.io/clustinvar/reference/dot-identify_chisq_col.md)
      helper with positive pattern matching and priority ordering
    - Updated
      [`pool_cluster_chisq.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
      and
      [`print.cluster_fit_pooled()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit_pooled.md)
      to use it
    - Now robust to future column additions

3.  ✅ **Simplified conditional logic**: Combined duplicate
    NULL/try-error checks into single condition in main loop

4.  ✅ **Extracted
    [`.is_scaled_estimator()`](https://marklhc.github.io/clustinvar/reference/dot-is_scaled_estimator.md)
    helper**:

    - Removed duplicated `robust_tests` vector and detection logic
    - Updated
      [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
      and
      [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
      to use it

5.  ✅ **Improved `%||%` definition**: Made conditional to avoid
    shadowing base R 4.4.0+ operator

6.  ✅ **Removed unnecessary `na.rm = TRUE`**: Cleaned up
    [`pool_cluster_chisq.cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)

7.  ✅ **Simplified `n_total` assignment**: Removed unnecessary
    [`ifelse()`](https://rdrr.io/r/base/ifelse.html) wrapper

8.  ✅ **Minor style improvements**: Cleaner variable removal in
    `swain_info` handling

All tests pass without modification. See
CODE_REVIEW_IMPLEMENTATION_SUMMARY.md for details.

## Recent Changes (August 2026 - Earlier)

1.  Added
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    function for cluster-level likelihood ratio tests with
    auto-detection of nesting order, Swain corrections, and BH p-value
    adjustments
2.  Added pooled RMSEA to
    [`pool_cluster_chisq.default()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    results (`rmsea` column)
3.  Fixed numeric cluster ID bug in
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    where list indexing failed due to type mismatch between numeric
    cluster IDs and character-named lavaan fit lists

## Older Changes (July 2026)

1.  Removed dead code `.prepare_within_partable()` from
    cluster-partable.R
2.  Added EFA rotation speed optimization (`rotation = "none"` in fast
    options)
3.  Improved small cluster note message to explain singular covariance
    matrix issue
4.  Added `return_lavaan` parameter to store per-cluster lavaan objects
    as attribute
