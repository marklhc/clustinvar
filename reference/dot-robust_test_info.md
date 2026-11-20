# Extract robust test information from a fitted lavaan object

Reads lavaan's effective test list rather than guessing from fit-measure
column names. Returns `NULL` when the fit does not expose the robust
test expected for its estimator.

## Usage

``` r
.robust_test_info(fit, estimator = NULL)
```

## Arguments

- fit:

  A fitted lavaan object.

- estimator:

  Optional estimator name; defaults to the fit's original estimator.

## Value

A list with `estimator`, `test`, `statistic`, `df`, `p_value`,
`scaling_factor`, and `shift_parameter`, or `NULL`.
