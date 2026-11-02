# Compute standard RMSEA from chi-square, degrees of freedom, and sample size

Computes `sqrt(n_groups * max(chisq / c_hat - df, 0) / (df * n))`. The
group count follows the multigroup RMSEA convention. Using `c_hat`
scales the chi-square; it does not compute robust RMSEA.

## Usage

``` r
.pooled_rmsea(chisq, df, n, c_hat = 1, n_groups = 1)
```

## Arguments

- chisq:

  Numeric. Chi-square statistic (may be Swain-corrected or pooled).

- df:

  Numeric. Degrees of freedom.

- n:

  Numeric. Effective sample size: `N - J` under Wishart or `N` under
  normal likelihood, for total sample size `N` and cluster count `J`.

- c_hat:

  Numeric. Chi-square scaling factor. Default `1` leaves the supplied
  statistic unchanged.

- n_groups:

  Numeric. Number of independent groups whose statistics were summed
  into `chisq`. Must be a single finite positive integer; the default
  `1` reproduces the single-group formula. Invalid values raise an
  error, even when the other inputs are invalid.

## Value

Numeric RMSEA value (single value or NA if inputs are invalid).
