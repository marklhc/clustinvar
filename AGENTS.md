# clustinvar Package - Memory File

## Overview
R package for cluster-level measurement invariance testing using multilevel confirmatory factor analysis (MCFA). Built on lavaan, enables fitting cluster-specific models, likelihood ratio tests, and pooling chi-square statistics.

## Key Functions
- `cluster_fit()` - Main function with two methods:
  - `cluster_fit.lavaan()` - Works with pre-fitted MCFA lavaan objects
  - `cluster_fit.data.frame()` - Works directly with data frames and model specifications
- `pool_cluster_chisq()` - Pools chi-square statistics across clusters for omnibus tests; has methods for `cluster_fit` and `cluster_lrt` objects. For constrained fits, adjusts pooled df downward by subtracting `n_constrained` (number of pooled parameters estimated once in reference fit and reused across clusters).
- `cluster_lrt()` - Performs cluster-level likelihood ratio tests comparing two nested models fitted via `cluster_fit()`
- `cluster_lavaan_fits()` - Accessor for per-cluster lavaan objects stored as attribute

## Package Structure (R/)
- `fit_cluster_mcfa.R` - `cluster_fit.lavaan()` method and generic, `cluster_fit.default()`
- `fit_cluster_data.R` - `cluster_fit.data.frame()` method
- `cluster-fit.R` - Core cluster fitting logic (`.fit_one_cluster()`, `.unwrap_efa_fit()`, `.is_valid_cluster_fit()`)
- `cluster-lrt.R` - Likelihood ratio tests: `cluster_lrt()`, helper functions, `new_cluster_lrt()`
- `pool_cluster_chisq.R` - Chi-square pooling implementation and `print.cluster_fit_pooled()`
- `classes.R` - S3 classes (`cluster_fit`, `cluster_fit_pooled`, `cluster_lrt`) and print/summary methods
- `swain-correction.R` - Small-sample chi-square corrections: `.swain_correction_factor()`, `.pooled_rmsea()`, `.swain_rmsea()`, `.apply_swain_correction()`
- `p-adjust.R` - Multiple testing p-value adjustments (BH method default)
- `lavaan-options.R` - Lavaan option handling for fast fits (`.clean_lavaan_options()`, `.fast_lavaan_options()`)
- `fit-measures.R` - Dynamic fit measure resolution logic (`.default_fit_measures()`, `.detect_chisq_family()`, etc.)
- `cluster-partable.R` - Parameter table preparation for constraint levels (`.prepare_cluster_partable()`). Also computes `n_constrained` by counting distinct pooled free parameters from reference fit, using saved original `free` values before modifications.
- `data.R` - Package data (`sim_res`)

## Dependencies
- **Required**: lavaan (core dependency), stats
- **Testing**: testthat >= 3.0.0, knitr, rmarkdown

## Test Setup
- Uses testthat edition 3
- Tests in `tests/testthat/` directory
- Primary test file: `test-cluster_fit.R` with comprehensive coverage of both methods, constraint levels, Swain corrections, p-value adjustments, print/summary methods, return_lavaan functionality, and cluster LRT
- `test-n_constrained.R` - Tests for pooled df adjustment: correct `n_constrained` counts per constraint level, df subtraction in pooling, p-value/RMSEA recomputation, backward compatibility with `"none"` and plain data frames
- Tests use lavaan's `Demo.twolevel` dataset for MCFA models

## S3 Classes
- `cluster_fit` - Per-cluster fit results data frame with attributes (constraint, fit_measures, is_scaled, chisq_family, swain_correction, adjust, P, n_constrained, lavaan_fits). The `n_constrained` attribute stores the count of distinct pooled within-level free parameters fixed to reference estimates (used for pooled df adjustment).
- `cluster_fit_pooled` - One-row pooled result from `pool_cluster_chisq()`, with `n_constrained` forwarded as attribute. For constrained fits, pooled df equals sum of cluster dfs minus `n_constrained`, and p-value/RMSEA are recomputed using adjusted df.
- `cluster_lrt` - Per-cluster LRT results data frame with attributes (swain_correction, adjust)

## Code Quality Improvements (August 2026 - Complete)
All 11 issues from the code review have been resolved:

1. ✅ **Removed dead code in `cluster-lrt.R`**: 
   - Removed unused `c_swain_r` and `c_swain_u` variables from `.apply_swain_to_lrt()`
   - Removed unreachable `.swain` suffix checks in `.get_df_from_fit()` and `.get_df_column()`

2. ✅ **Fixed fragile chi-square column detection**: 
   - Created `.identify_chisq_col()` helper with positive pattern matching and priority ordering
   - Updated `pool_cluster_chisq.cluster_fit()` and `print.cluster_fit_pooled()` to use it
   - Now robust to future column additions

3. ✅ **Simplified conditional logic**: Combined duplicate NULL/try-error checks into single condition in main loop

4. ✅ **Extracted `.is_scaled_estimator()` helper**: 
   - Removed duplicated `robust_tests` vector and detection logic
   - Updated `cluster_fit.lavaan()` and `cluster_fit.data.frame()` to use it

5. ✅ **Improved `%||%` definition**: Made conditional to avoid shadowing base R 4.4.0+ operator

6. ✅ **Removed unnecessary `na.rm = TRUE`**: Cleaned up `pool_cluster_chisq.cluster_lrt()`

7. ✅ **Simplified `n_total` assignment**: Removed unnecessary `ifelse()` wrapper

8. ✅ **Minor style improvements**: Cleaner variable removal in `swain_info` handling

All tests pass without modification. See CODE_REVIEW_IMPLEMENTATION_SUMMARY.md for details.

## Recent Changes (August 2026 - Latest)
1. Added pooled df adjustment for constrained models: `pool_cluster_chisq.cluster_fit()` now subtracts `n_constrained` from pooled df, and recomputes p-value and RMSEA using adjusted df
2. Added `n_constrained` attribute to `cluster_fit` objects, computed in `.prepare_cluster_partable()` by counting distinct pooled free parameters fixed to reference estimates
3. Fixed bug in `.prepare_cluster_partable()`: saved original `pta$free` as `orig_free` before modifications, so constrained parameter counts use correct values instead of returning 0 after parameters were zeroed out
4. Updated vignettes to document pooled df adjustment: added detailed section in technical vignette with formulas and constraint-level table; added practical example comparing configural vs metric pooling
5. Added `test-n_constrained.R` with comprehensive coverage of the df correction feature

## Recent Changes (August 2026 - Earlier)
1. Added `cluster_lrt()` function for cluster-level likelihood ratio tests with auto-detection of nesting order, Swain corrections, and BH p-value adjustments
2. Added pooled RMSEA to `pool_cluster_chisq.default()` results (`rmsea` column)
3. Fixed numeric cluster ID bug in `cluster_lrt()` where list indexing failed due to type mismatch between numeric cluster IDs and character-named lavaan fit lists

## Older Changes (July 2026)
1. Removed dead code `.prepare_within_partable()` from cluster-partable.R
2. Added EFA rotation speed optimization (`rotation = "none"` in fast options)
3. Improved small cluster note message to explain singular covariance matrix issue
4. Added `return_lavaan` parameter to store per-cluster lavaan objects as attribute
