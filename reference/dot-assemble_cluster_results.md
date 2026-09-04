# Assemble per-cluster result rows into a data frame

Shared by both
[`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and
[`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
Builds the results data frame with one row per cluster and the fixed
column layout (cluster ID, sample size, fit measures, diagnostics),
filling in each cluster's values and defaulting `note`/`admissible`/
`admissibility_note` for rows where a cluster produced no values.

## Usage

``` r
.assemble_cluster_results(result_rows, n_clusters, fit_measures)
```

## Arguments

- result_rows:

  List of per-cluster result lists (one element per cluster, in cluster
  order), as built in the fitting loop.

- n_clusters:

  Number of clusters (number of rows in the result).

- fit_measures:

  Character vector of fit measure column names.

## Value

A data frame with one row per cluster and columns
`c("cluster", "n_j", fit_measures, "note", "admissible", "admissibility_note")`.
