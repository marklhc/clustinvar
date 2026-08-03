# Compute standard RMSEA from chi-square, degrees of freedom, and sample size

Applies the standard RMSEA formula. When `c_hat != 1`, the corrected
chi-square is divided by `c_hat` first (e.g., for robust estimators).

## Usage

``` r
.pooled_rmsea(chisq, df, n, c_hat = 1)
```

## Arguments

- chisq:

  Numeric. Chi-square statistic (may be Swain-corrected or pooled).

- df:

  Numeric. Degrees of freedom.

- n:

  Numeric. Total sample size.

- c_hat:

  Numeric. Scaling/correction factor. Default `1` gives standard RMSEA;
  for robust estimators, use the scaling factor.

## Value

Numeric RMSEA value (single value or NA if inputs are invalid).
