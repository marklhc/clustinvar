# Bartlett (1950) small-sample correction factor for chi-square statistics

Computes the Bartlett correction factor used as the reference point for
Yuan's (2005) correction. For a covariance structure model with `k`
latent variables, `p` observed variables, and `n` effective
observations, the factor is `1 - (4k + 2p + 5) / (6n)`.

## Usage

``` r
.bartlett_correction_factor(df, n, p, k, n_minus = FALSE)
```

## Arguments

- df:

  Numeric vector of degrees of freedom (recycled against `n`, `p`, and
  `k`).

- n:

  Numeric vector of sample sizes (recycled against `df`, `p`, and `k`).

- p:

  Numeric vector giving the number of observed variables (recycled
  against `df`, `n`, and `k`).

- k:

  Numeric vector giving the number of latent variables (recycled against
  `df`, `n`, and `p`).

- n_minus:

  Logical. If `TRUE`, the effective sample size is `n - 1` instead of
  `n` in the denominator. Use `TRUE` when the chi-square statistic is
  based on the Wishart likelihood (`likelihood = "wishart"`), whose
  chi-square multiplier is `n_j - 1`.

## Value

Numeric vector of correction factors, with length equal to the longest
of `df`, `n`, `p`, and `k`. Returns `NA` for nonfinite inputs, negative
latent-variable counts, nonpositive effective sample sizes or factors,
or df outside `(0, p * (p + 1) / 2]`.

## Details

Yuan (2005) replaced the coefficient `4k` by `2k` on the grounds that an
ordinary covariance structure model estimates fewer parameters than an
exploratory factor model with the same number of factors. The two
factors therefore coincide when `k = 1` and satisfy `b < y` when
`k > 1`.
