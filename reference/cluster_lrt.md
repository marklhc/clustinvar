# Cluster-Level Likelihood Ratio Tests

Performs likelihood ratio tests (LRT) for each cluster, comparing two
nested models fitted via
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
Both inputs must be `cluster_fit` objects created with
`return_lavaan = TRUE`.

## Usage

``` r
cluster_lrt(fit0, fit1, swain_correction = TRUE, adjust = "BH")
```

## Arguments

- fit0:

  A `cluster_fit` object produced with `return_lavaan = TRUE`. Typically
  the more restricted (e.g., fewer factors) model.

- fit1:

  A `cluster_fit` object produced with `return_lavaan = TRUE`. Typically
  the less restricted (e.g., more factors) model.

- swain_correction:

  Logical. If `TRUE` (default), applies Swain's (1975) small-sample
  correction to the difference chi-square. The correction factor is
  computed from the difference degrees of freedom (`df.diff`), the
  cluster sample size (`n_j`), and the number of observed variables
  (`P`): `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)`.

- adjust:

  Character. Method for p-value adjustment across clusters, passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Defaults
  to `"BH"` (Benjamini-Hochberg). Set to `NULL` to skip adjustment.

## Value

A data frame with class `"cluster_lrt"` and one row per cluster,
containing:

- cluster:

  Cluster identifier

- n_j:

  Sample size in the cluster (taken from `fit0`)

- chisq.diff:

  Chi-square difference between models

- df.diff:

  Degrees of freedom difference

- pvalue:

  P-value for the LRT

- note:

  Diagnostics; empty string if no issues

If `swain_correction = TRUE`, additional columns are appended:

- chisq.diff.swain:

  Swain-corrected chi-square difference

- pvalue.swain:

  Swain-corrected p-value

If `adjust` is not `NULL`, adjusted p-value columns (`pvalue.adj` and/or
`pvalue.swain.adj`) are also added.

## Details

The function automatically determines which model is more restricted by
comparing the base degrees of freedom from each fit, so it is safe to
call as either `cluster_lrt(fit_restricted, fit_unrestricted)` or
`cluster_lrt(fit_unrestricted, fit_restricted)`. Only clusters with
valid lavaan objects in both fits are included; clusters with failed
fits appear with `NA` values and an appropriate note.

## Examples

``` r
library(lavaan)
data(Demo.twolevel)
demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

efa_1 <- cluster_fit(
  demo_subset[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
  cluster = "cluster",
  fit_function = lavaan::efa,
  fit_function_args = list(nfactors = 1),
  constraint = "none",
  return_lavaan = TRUE,
  warn = FALSE
)
efa_2 <- cluster_fit(
  demo_subset[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
  cluster = "cluster",
  fit_function = lavaan::efa,
  fit_function_args = list(nfactors = 2),
  constraint = "none",
  return_lavaan = TRUE,
  warn = FALSE
)

cluster_lrt(efa_1, efa_2)
#> <cluster_lrt>  5  clusters, Swain correction = TRUE, adjust = 'BH'
#>  cluster n_j chisq.diff df.diff chisq.diff.swain pvalue pvalue.adj pvalue.swain
#>        1  NA         NA      NA               NA     NA         NA           NA
#>        2  10       8.18       5             5.44  0.147      0.229        0.365
#>        3  15       8.06       5             6.32  0.153      0.229        0.276
#>        4  20       5.31       5             4.46  0.380      0.380        0.485
#>        5  NA         NA      NA               NA     NA         NA           NA
#>  pvalue.swain.adj                     note
#>                NA Cluster not in both fits
#>             0.485                         
#>             0.485                         
#>             0.485                         
#>                NA Cluster not in both fits
```
