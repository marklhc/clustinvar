# Swain (1975) small-sample correction factor for chi-square statistics

Computes the correction factor `c_swain` used to adjust a chi-square
statistic for the finite-sample bias that arises when testing hypotheses
about a covariance structure with a small sample size. The factor
depends only on the degrees of freedom, sample size, and number of
observed variables; it does not depend on the chi-square value itself.

## Usage

``` r
.swain_correction_factor(df, n, p)
```

## Arguments

- df:

  Numeric vector of degrees of freedom (recycled against `n` and `p`).

- n:

  Numeric vector of sample sizes (recycled against `df` and `p`).

- p:

  Numeric vector giving the number of observed variables (recycled
  against `df` and `n`).

## Value

Numeric vector of correction factors, with length equal to the longest
of `df`, `n`, and `p`. `NA` is returned wherever `df` is missing or
`df <= 0` (saturated/just-identified models).
