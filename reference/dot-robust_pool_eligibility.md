# Check robust-index provenance for the selected cluster cohort

Robust pooled indices require configural, independent fits with known
effective/original estimators, test family, likelihood, missing-data
mode, and categorical status. The accepted original estimators are
ML/MLM/MLR with effective ML and one homogeneous supported mean-bias
test.

## Usage

``` r
.robust_pool_eligibility(results, rows)
```

## Arguments

- results:

  A `cluster_fit` data frame with provenance metadata.

- rows:

  Integer row indices in the fixed target pooling cohort.

## Value

A list with `eligible` and `reason`.
