# Compute Swain-corrected RMSEA

The Swain correction adjusts chi-square for small samples; this function
computes the corresponding RMSEA value. When `c_hat != 1`, the corrected
chi-square is divided by `c_hat` before computing RMSEA, allowing robust
RMSEA (e.g., for MLR estimators).

## Usage

``` r
.swain_rmsea(chisq_swain, df, n, c_hat = 1)
```

## Arguments

- chisq_swain:

  Numeric vector of Swain-corrected chi-square values.

- df:

  Numeric vector of degrees of freedom.

- n:

  Numeric vector of sample sizes.

- c_hat:

  Correction factor. Default `1` gives standard RMSEA; for robust
  estimators, use the scaling factor (e.g., `chisq.scaling.factor`) to
  compute a Swain-corrected *robust* RMSEA.

## Value

Numeric vector of Swain-corrected RMSEA values.
