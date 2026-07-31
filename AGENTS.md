# clustinvar Package - Memory File

## Overview
R package for cluster-level measurement invariance testing using multilevel confirmatory factor analysis (MCFA). Built on lavaan, enables fitting cluster-specific models and pooling chi-square statistics.

## Key Functions
- `cluster_fit()` - Main function with two methods:
  - `cluster_fit.lavaan()` - Works with pre-fitted MCFA lavaan objects
  - `cluster_fit.data.frame()` - Works directly with data frames and model specifications
- `pool_cluster_chisq()` - Pools chi-square statistics across clusters for omnibus tests

## Package Structure (R/)
- `fit_cluster_mcfa.R` - `cluster_fit.lavaan()` method and generic
- `fit_cluster_data.R` - `cluster_fit.data.frame()` method
- `cluster-fit.R` - Core cluster fitting logic (`.fit_one_cluster()`)
- `pool_cluster_chisq.R` - Chi-square pooling implementation
- `classes.R` - S3 classes (`cluster_fit`, `cluster_fit_pooled`) and printers
- `swain-correction.R` - Small-sample chi-square corrections
- `p-adjust.R` - Multiple testing p-value adjustments (BH method default)
- `lavaan-options.R` - Lavaan option handling for fast fits
- `fit-measures.R` - Dynamic fit measure resolution logic
- `cluster-partable.R` - Parameter table preparation for constraint levels
- `data.R` - Package data

## Dependencies
- **Required**: lavaan (core dependency), stats
- **Testing**: testthat >= 3.0.0, knitr, rmarkdown

## Test Setup
- Uses testthat edition 3
- Tests in `tests/testthat/` directory
- Primary test file: `test-cluster_fit.R` with comprehensive coverage of both methods, constraint levels, Swain corrections, p-value adjustments, print/summary methods, and return_lavaan functionality
- Tests use lavaan's `Demo.twolevel` dataset for MCFA models

## Recent Changes (July 2026)
1. Removed dead code `.prepare_within_partable()` from cluster-partable.R
2. Added EFA rotation speed optimization (`rotation = "none"` in fast options)
3. Improved small cluster note message to explain singular covariance matrix issue
4. Added `return_lavaan` parameter to store per-cluster lavaan objects as attribute; accessible via `cluster_lavaan_fits()` accessor or `attr(x, 'lavaan_fits')`
