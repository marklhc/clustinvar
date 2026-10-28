# Assemble per-cluster result rows into a data frame

Builds typed columns and fills unavailable fit measures with `NA`.

## Usage

``` r
.assemble_cluster_results(result_rows, fit_measures)
```

## Arguments

- result_rows:

  List of per-cluster result lists (one element per cluster, in cluster
  order), as built in the fitting loop.

- fit_measures:

  Character vector of fit measure column names.

## Value

A data frame with one row per cluster and columns
`c("cluster", "n_j", fit_measures, "note", "admissible", "admissibility_note")`.
