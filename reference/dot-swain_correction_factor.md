# Swain (1975) small-sample correction factor for chi-square statistics

Computes the correction factor `c_swain` used to adjust a chi-square
statistic for the finite-sample bias that arises when testing hypotheses
about a covariance structure with a small sample size. The factor
depends only on the degrees of freedom, sample size, and number of
observed variables; it does not depend on the chi-square value itself.

## Usage

``` r
.swain_correction_factor(df, n, p, n_minus = FALSE)
```

## Arguments

- df:

  Numeric vector of degrees of freedom (recycled against `n` and `p`).

- n:

  Numeric vector of sample sizes (recycled against `df` and `p`).

- p:

  Numeric vector giving the number of observed variables (recycled
  against `df` and `n`).

- n_minus:

  Logical. If `TRUE`, the effective sample size is `n - 1` instead of
  `n` in the denominator. Use `TRUE` when the chi-square statistic is
  based on the Wishart likelihood (`likelihood = "wishart"`), whose
  chi-square multiplier is `n_j - 1`.

## Value

Numeric vector of correction factors, with length equal to the longest
of `df`, `n`, and `p`. Returns `NA` for nonfinite inputs, nonpositive
effective sample sizes or factors, or df outside `(0, p * (p + 1) / 2]`.
