# Compute and Pool Cluster-Level Modification Indices

Computes lavaan modification indices for the per-cluster fits retained
by
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and sums indices for each candidate parameter across clusters. Also
reports parameter-change summaries that help identify modifications
recurring in a consistent direction. Set `clusters` to pool only a
selected subset of cluster IDs.

## Usage

``` r
pool_cluster_mi(
  x,
  op = NULL,
  admissible = TRUE,
  adjust = "BH",
  information = "expected",
  ...,
  clusters = NULL
)
```

## Arguments

- x:

  A `cluster_fit` object created with `return_lavaan = TRUE`.

- op:

  Optional character vector of lavaan operators to retain, such as
  `"~~"` or `"=~"`. Defaults to all operators returned by
  [`lavaan::modindices()`](https://rdrr.io/pkg/lavaan/man/modificationIndices.html).

- admissible:

  Logical. If `TRUE` (default), use only clusters marked admissible in
  `x`, when that column is available. Set to `FALSE` to use all clusters
  with stored fits.

- adjust:

  P-value adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Defaults
  to `"BH"`; set to `NULL` or `"none"` to skip adjustment.

- information:

  Information matrix used by
  [`lavaan::modindices()`](https://rdrr.io/pkg/lavaan/man/modificationIndices.html):
  `"expected"` (default) or `"observed"`.

- ...:

  Additional arguments passed to
  [`lavaan::modindices()`](https://rdrr.io/pkg/lavaan/man/modificationIndices.html).
  Arguments are matched to lavaan's formal argument names. Arguments
  that select or truncate rows (`minimum_value`, `maximum_number`) and
  `free_remove` values other than `TRUE` are rejected. MI rows are
  retained internally, including unavailable (`NA`) indices, so they can
  be diagnosed before pooling. With `power = TRUE`, `delta_std` settings
  that remove `sepc.all` (`"std.lv"` and `"std.nox"`, including aliases)
  are unsupported.

- clusters:

  Optional character or numeric vector of cluster IDs to consider. IDs
  are matched exactly after character conversion; duplicates are ignored
  and input row order is retained. Unknown IDs are an error.

## Value

A data frame with parameter identity, number of contributing clusters,
pooled MI and degrees of freedom, pooled p-value (and adjusted p-value
when requested), sample-size and expected-parameter-change summaries,
the contributing cluster IDs, and an inference note. The `mi_failures`
attribute contains cluster IDs, candidate parameter identities, and
reasons for failed or unavailable MI calculations. Non-finite indices
for parameters already fixed in the fitted model (such as the marker
loading or latent mean used for identification) are omitted.

## Details

For each candidate parameter, `mi.pooled` is the sum of its
cluster-specific modification indices and `df.pooled` is the number of
contributing clusters. Under independent clusters and the usual
regularity conditions, this sum has an approximate chi-square reference
distribution under the joint null that each candidate equals its value
constrained in the corresponding cluster. For parameters omitted from
the model, that constrained value is zero; for parameters explicitly
fixed in the model, it may be a nonzero value and may differ across
clusters. This additionally requires a candidate specified independently
of the observed MI values. The returned p-values are approximate
diagnostics, not a generally calibrated inferential test. This function
pools the ordinary `mi` column, not lavaan's optional scaled indices,
and does not apply the Swain correction. For robust estimators,
constrained fits that reuse estimated reference parameters, or dependent
observations, p-values should be treated as descriptive. FIML alone does
not invalidate score tests, but validity depends on the likelihood,
missingness assumptions, and information matrix.

The result includes median signed and absolute standardized expected
parameter changes, the proportion with positive expected change, and
mean MI divided by cluster sample size. The latter is descriptive only.
With `standardized = FALSE`, the standardized summaries are unavailable.
Multiple testing adjustment is applied across returned candidate
parameters.

## Examples

``` r
if (FALSE) { # \dontrun{
config <- cluster_fit(fit, constraint = "none", return_lavaan = TRUE)
pooled_mi <- pool_cluster_mi(config, op = "~~")
selected_mi <- pool_cluster_mi(config, op = "~~", clusters = c(1, 3, 5))
} # }
```
