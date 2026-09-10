# Compute Swain-corrected RMSEA

The Swain correction adjusts chi-square for small samples; this function
computes the corresponding RMSEA value. The formula is
`sqrt(max(0, (chi2 - df * c_hat) / (df * N)))`, which matches lavaan's
`rmsea` when `c_hat = 1` and `rmsea.robust` when `c_hat` is the scaling
factor. In the robust case (`c_hat != 1`), `chi2` must be the *unscaled*
(standard) chi-square, since `rmsea.robust` is defined in terms of the
unscaled statistic. With `c_hat = 1` the chi-square is used as-is.

## Usage

``` r
.swain_rmsea(chisq_swain, df, n, c_hat = 1, n_minus = FALSE)
```

## Arguments

- chisq_swain:

  Numeric vector of Swain-corrected chi-square values. When
  `c_hat != 1`, this must be the *unscaled* (not scaled) chi-square;
  when `c_hat = 1` the value is used as-is.

- df:

  Numeric vector of degrees of freedom.

- n:

  Numeric vector of sample sizes.

- c_hat:

  Correction factor. Default `1` gives standard RMSEA; for robust
  estimators, pass the scaling factor (e.g., `chisq.scaling.factor`) to
  compute a Swain-corrected *robust* RMSEA, matching lavaan's
  `rmsea.robust`.

- n_minus:

  Logical. If `TRUE`, the effective sample size is `n - 1` instead of
  `n` in the RMSEA denominator. Use `TRUE` when the chi-square statistic
  is based on the Wishart likelihood (`likelihood = "wishart"`), whose
  reference distribution uses `n_j - 1` degrees of freedom.

## Value

Numeric vector of Swain-corrected RMSEA values.
