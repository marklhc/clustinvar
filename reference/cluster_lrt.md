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

  A single `TRUE` or `FALSE`. If `TRUE` (default), applies
  Swain's (1975) small-sample correction to the difference chi-square.
  The correction factor is computed from the difference degrees of
  freedom (`df.diff`), the cluster sample size (`n_j`), and the number
  of observed variables (`P`):
  `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)`. Under
  Wishart likelihood the effective sample size is `n_j - 1`. This
  difference-df correction is a heuristic extension of Swain's
  covariance-model correction, including when applied to robust LRTs.
  Both endpoint tests must be verified covariance-only tests. Mean-only
  differences and endpoints with restricted or unverified means do not
  receive the correction: the corrected columns are `NA` for those
  clusters, with an explanation in `note`. The lavaan LRT is unchanged.

- adjust:

  `NULL` or a single p-value adjustment method (or unambiguous prefix)
  across clusters, passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Defaults
  to `"BH"` (Benjamini-Hochberg). Set to `NULL` or `"none"` to skip
  adjustment. Each p-value column is adjusted separately over its
  nonmissing values without an explicit `n`. Missing entries remain
  missing; selecting or filtering results later does not recompute the
  adjustment.

## Value

A data frame with class `"cluster_lrt"` and one row per cluster,
containing:

- cluster:

  Cluster identifier

- n_j:

  Sample size shared by the two per-cluster fits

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

If adjustment is enabled, adjusted p-value columns (`pvalue.adj` and/or
`pvalue.swain.adj`) are also added.

## Details

Orders models by their median degrees of freedom and delegates each
comparison to
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html).
The caller must supply nested models; degrees of freedom alone do not
establish nesting. Models must use the same observed variables,
observations or sample moments, likelihood, and compatible estimators.
For covariance-input fits, sufficient statistics (covariance, means when
present, and sample size) must match. Auxiliary Browne residual tests do
not affect compatibility. If a Browne test is selected as
`standard.test` or `scaled.test`, that role must match between models.
With common scaled tests, the first common family in the less restricted
fit's test order is passed to lavaan by name. Without a scaled test,
matched Browne selections still give the ordinary likelihood ratio for
ML fits, not a difference of Browne residual statistics. The reported
endpoint statistics and retained fits are not changed. To request a
Browne residual difference test for eligible models, call
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html)
with the corresponding `type` on the retained fits. Failed or unmatched
clusters appear with `NA` statistics and a diagnostic note. If lavaan's
NET check indicates non-nesting, the warning is also recorded in `note`
for the affected cluster without changing its results. Stored lavaan
fits supply df even when it was not requested as a fit measure. The
result records likelihood and the difference in `n_constrained` counts
for subsequent pooling. It also verifies provenance for the optional
multigroup RMSEA-D in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md).
Subsetting with `[` retains cluster IDs and this metadata whenever the
result is still a `cluster_lrt` data frame, even if the `cluster` column
is dropped.

Cluster IDs are matched exactly as character keys and returned as
character labels. If both inputs have numeric IDs, rows are ordered
numerically; if both have factor IDs, rows follow the first input's
factor levels, then any additional levels from the second. Otherwise
rows are ordered by character key. Column subsetting that retains the
`cluster_fit` class preserves the IDs and their type, even if the
`cluster` column is dropped.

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
#>  pvalue.swain.adj                                note
#>                NA One or both per-cluster fits failed
#>             0.485                                    
#>             0.485                                    
#>             0.485                                    
#>                NA One or both per-cluster fits failed
```
