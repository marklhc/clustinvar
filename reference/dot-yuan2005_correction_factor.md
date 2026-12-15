# Yuan (2005) small-sample correction factor for chi-square statistics

Computes the "ad hoc" Yuan 2005 correction factor for a covariance
structure model with `k` latent variables, `p` observed variables, and
`n` effective observations: `1 - (2k + 2p + 7) / (6n)`. The derivation
is reported by Herzog and Boomsma (2009, Equation 10) alongside
Bartlett's and Swain's corrections.

## Usage

``` r
.yuan2005_correction_factor(df, n, p, k, n_minus = FALSE)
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

Numeric vector of correction factors, with the same recycling and
missing-value rules as
[`.bartlett_correction_factor()`](https://marklhc.github.io/clustinvar/reference/dot-bartlett_correction_factor.md).

## Details

For a model with one latent variable the Yuan 2005 factor equals the
Bartlett factor exactly. For `k > 1` it is less corrective than
Bartlett. Its ordering relative to Swain's factor depends on the model
dimensions and degrees of freedom; neither factor is uniformly more
corrective.
