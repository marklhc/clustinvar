# Filter Clusters by Admissibility and Fit Thresholds

Keeps clusters from a
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
result that meet user-specified criteria, including structural
admissibility and optional fit-quality thresholds (RMSEA or p-value),
with optional selection by cluster ID. This is the recommended way to
remove failed fits before downstream analysis like pooling or likelihood
ratio testing.

## Usage

``` r
filter_clusters(
  x,
  admissible = TRUE,
  rmsea_cutoff = NULL,
  p_cutoff = NULL,
  verbose = TRUE,
  ...,
  clusters = NULL
)
```

## Arguments

- x:

  A `cluster_fit` object produced by
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- admissible:

  A single non-missing logical value. If `TRUE` (default), also require
  that clusters are structurally admissible (`admissible == TRUE`). Set
  to `FALSE` to skip the admissibility filter and only apply fit-quality
  thresholds. Older objects without an `admissible` column skip the
  admissibility filter.

- rmsea_cutoff:

  `NULL` or a single finite real number. If supplied, also require RMSEA
  at or below this threshold. Yuan 2005 fits use `rmsea.yuan2005` (or
  `rmsea.sb.fiml.yuan2005` for custom SB-FIML), which must be present to
  apply the cutoff. Otherwise the column priority is
  `rmsea.sb.fiml.swain` \> `rmsea.scaled.swain` \> `rmsea.robust.swain`
  \> `rmsea.swain` \> `rmsea.sb.fiml` \> `rmsea.scaled` \>
  `rmsea.robust` \> `rmsea` (first found is used). Available `.yuan2015`
  columns take precedence, in the same family order as `.swain` columns.
  Yuan 2017 local RMSEA columns are never used for filtering. Defaults
  to `NULL` (no filter).

- p_cutoff:

  `NULL` or a single finite real number. If supplied, also require
  p-value at or above this threshold. Yuan 2005 fits use
  `pvalue.yuan2005` (or `pvalue.sb.fiml.yuan2005` for custom SB-FIML),
  which must be present to apply the cutoff. Otherwise
  `pvalue.sb.fiml.yuan2017` takes precedence, followed by `.yuan2015`
  columns in the same family order as `.swain` columns, then
  `pvalue.scaled.yuan2017`. If none are present, use
  `pvalue.sb.fiml.swain` \> `pvalue.scaled.swain` \> `pvalue.swain` \>
  `pvalue.sb.fiml` \> `pvalue.scaled` \> `pvalue` (first found is used).
  Missing values in the selected column are excluded without falling
  back to another column. Multiplicity-adjusted columns are not used for
  filtering, and existing adjustments are retained. Defaults to `NULL`
  (no filter).

- verbose:

  A single non-missing logical value. If `TRUE` (default), prints a
  brief summary of how many clusters were retained and dropped, broken
  down by reason.

- ...:

  Unused, including extra positional arguments.

- clusters:

  Optional character or numeric vector of cluster IDs to retain before
  applying admissibility or fit thresholds. IDs are matched exactly
  after character conversion; duplicates are ignored, and unknown IDs
  error. Supply this argument by name.

## Value

A subsetted `cluster_fit` object preserving class and attributes. The
number of rows will be reduced to only the retained clusters.

## Details

Admissibility reflects structural validity — whether the cluster's model
converged, passed lavaan's post-fit checks (no Heywood cases or negative
variances), and produced the chi-square and degrees of freedom needed
for pooling. Poor model fit (e.g., very small p-values or high RMSEA)
does not affect admissibility; use `rmsea_cutoff` and `p_cutoff` to
filter by fit quality separately.

## Examples

``` r
if (FALSE) { # \dontrun{
library(lavaan)
demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 10, ]
model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'
fit <- cfa(model, data = demo_subset, cluster = "cluster")
config_res <- cluster_fit(fit, constraint = "none", warn = FALSE)

# Keep only admissible clusters
valid_res <- filter_clusters(config_res)
# Select clusters 1, 3, and 5, then retain admissible ones
selected_res <- filter_clusters(config_res, clusters = c(1, 3, 5))

# Skip admissibility filter, only apply fit thresholds
loose_res <- filter_clusters(
  config_res,
  admissible = FALSE,
  rmsea_cutoff = 0.15
)

# Also drop clusters with RMSEA > 0.10 or p < 0.001
good_res <- filter_clusters(
  config_res,
  rmsea_cutoff = 0.10,
  p_cutoff = 0.001
)
} # }
```
