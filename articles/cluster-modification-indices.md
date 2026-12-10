# Pooling Cluster-Level Modification Indices

``` r

library(clustinvar)
library(lavaan)
```

Modification indices (MIs) suggest which omitted parameters, if freed,
would improve fit the most in a given model. In clustered data,
[`pool_cluster_mi()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_mi.md)
sums those indices across clusters and ranks candidates by their summed
values. Inspect each cluster’s contribution and the signs and sizes of
expected parameter changes to see whether a candidate has broad support
or is driven by a few clusters.

This vignette walks through the practical workflow on the Westhoff
experience-sampling data (clusters are participants): fit the per-person
configural models, pool candidate residual-covariance indices, inspect
one candidate’s participant-level contributions, refit with that
candidate freed, and compare the pooled fit. Pooled MIs are exploratory
leads for follow-up work, not confirmatory tests of the model.

This vignette displays archived outputs from an earlier package version.
The unevaluated fitting chunks show how to rerun the analysis; current
estimates may differ from the archived results.

## 1. Fit the reference model and per-person configural fits

The four affect items are divided by 20. The reference model estimates a
within-person factor and allows covariances among the between-person
components of the items. Each participant then gets a configural fit
with the lavaan object retained (`return_lavaan = TRUE`), which is what
the pooling and inspection steps need.

``` r

westhoff_dat <- openesm::get_dataset("0008_westhoff")$data
# Drop rows with missing id
westhoff_dat <- westhoff_dat[!is.na(westhoff_dat$id), ]
# Rescale the items by dividing by 20 to bring them close to the 0-5 range
items <- c("depressed", "anxious", "stressed", "angry")
westhoff_dat[items] <- westhoff_dat[items] / 20
```

``` r

model <- '
  level: 1
    fw =~ depressed + anxious + stressed + angry
  level: 2
    depressed ~~ anxious + stressed + angry
    anxious ~~ stressed + angry
    stressed ~~ angry
'
fit <- cfa(model, data = westhoff_dat, cluster = "id", missing = "fiml", estimator = "MLR")
```

``` r

config_results <- cluster_fit(
  fit,
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE,
  likelihood = "normal",
  return_lavaan = TRUE
)
saveRDS(config_results, "westhoff_config_results2.rds")
```

    #> 
    #> FALSE  TRUE 
    #>    25    88

## 2. Pool the candidate modification indices

One loading is fixed as a marker; residual covariances are among the
omitted within-person parameters. Restricting `op` to `"~~"` focuses on
these paths:

``` r

pooled_mi <- pool_cluster_mi(config_results, op = "~~", admissible = FALSE)
#> Warning: 11 of 113 selected cluster(s) had failed or unavailable candidate
#> modification indices; see the 'mi_failures' attribute.
pooled_mi[, c(
  "lhs", "op", "rhs", "n_clusters", "mi.pooled", "df.pooled",
  "p.value", "p.value.adj", "median_sepc.all",
  "n_sepc", "proportion_epc_positive"
)]
#>         lhs op      rhs n_clusters mi.pooled df.pooled      p.value
#> 1 depressed ~~    angry        104  483.4818       104 2.990684e-50
#> 2   anxious ~~ stressed        103  483.3495       103 1.447390e-50
#> 3   anxious ~~    angry        104  238.9158       104 1.272659e-12
#> 4 depressed ~~ stressed        104  238.9148       104 1.273041e-12
#> 5  stressed ~~    angry        104  209.7376       104 3.986494e-09
#> 6 depressed ~~  anxious        102  206.1606       102 4.893222e-09
#>    p.value.adj median_sepc.all n_sepc proportion_epc_positive
#> 1 8.972053e-50      0.12326053    104               0.7115385
#> 2 8.684342e-50      0.23536467    103               0.7378641
#> 3 1.909562e-12     -0.15819429    104               0.2980769
#> 4 1.909562e-12     -0.15891445    104               0.3461538
#> 5 4.783793e-09     -0.02450067    104               0.4615385
#> 6 4.893222e-09     -0.06799393    102               0.4607843
```

How to read the table:

- `mi.pooled` sums the finite cluster MIs for that candidate;
  `df.pooled` counts the contributing clusters. The default
  `admissible = TRUE` keeps only admissible clusters; here `FALSE` asks
  the function to try every stored fit. Clusters without finite MIs
  still do not contribute.
- Under the joint null that the candidate covariance is zero in each
  contributing cluster, independent, valid one-df score tests have an
  approximate chi-square reference with `df.pooled` degrees of freedom.
  The reference is approximate: BH adjustment (`p.value.adj`) is
  computed across the returned candidates, but it does not validate the
  reference distribution or undo selection of a candidate based on these
  same data.
- `median_sepc.all` is the median finite fully standardized expected
  parameter change (EPC); `n_sepc` counts those values.
  `proportion_epc_positive` is the proportion of finite unstandardized
  EPCs above zero. These denominators may differ from `n_clusters`.

You can restrict the pool to specific IDs with `clusters`; values are
cluster IDs, not row positions. Numeric and character forms match
exactly after conversion to character, repeated IDs are ignored, and
unknown IDs error. The requested set is filtered by admissibility
(unless `admissible = FALSE`) and then by MI availability, so each
candidate can have its own contributing clusters.

## 3. Inspect one candidate in detail

For this archived example, inspect the candidate `anxious ~~ stressed`
and summarize its participant-level contributions. The candidate is
fixed here for reproducibility; it is not selected dynamically from the
current ranking.

``` r

candidate_index <- which(
  pooled_mi$lhs == "anxious" & pooled_mi$op == "~~" &
    pooled_mi$rhs == "stressed"
)
stopifnot(length(candidate_index) == 1L)
top_candidate <- pooled_mi[candidate_index, c("lhs", "op", "rhs")]
```

The `stopifnot` guards the rest of the workflow: it fails loudly if the
candidate is missing from the pooled table, which would happen if the
archived data or code changed.

``` r

fits <- cluster_lavaan_fits(config_results)
contributing_clusters <- pooled_mi$clusters[[candidate_index]]

participant_mi <- do.call(rbind, lapply(contributing_clusters, function(id) {
  fit <- fits[[id]]
  mi <- lavaan::modindices(fit, op = top_candidate$op)
  keep <- mi$lhs == top_candidate$lhs &
    mi$op == top_candidate$op &
    mi$rhs == top_candidate$rhs
  if (!any(keep)) return(NULL)
  data.frame(
    cluster = id,
    mi = mi$mi[keep][1],
    sepc.all = mi$sepc.all[keep][1]
  )
}))

participant_mi <- participant_mi[is.finite(participant_mi$mi), ]
summary(participant_mi[, c("mi", "sepc.all")])
#>        mi               sepc.all         
#>  Min.   : 0.000001   Min.   :-11.003645  
#>  1st Qu.: 0.183197   1st Qu.: -0.006659  
#>  Median : 1.245589   Median :  0.235365  
#>  Mean   : 4.692713   Mean   :  0.790790  
#>  3rd Qu.: 5.881388   3rd Qu.:  0.753496  
#>  Max.   :50.651335   Max.   : 15.745952
```

``` r

old_par <- par(mfrow = c(2, 1))
participant_id <- as.numeric(as.character(participant_mi$cluster))
plot(
  participant_id, participant_mi$mi,
  xlab = "Archived cluster number", ylab = "Modification index",
  main = paste(top_candidate$lhs, top_candidate$op, top_candidate$rhs),
  type = "h", col = "steelblue"
)
points(participant_id, participant_mi$mi, pch = 1, col = "steelblue")
plot(
  participant_id, participant_mi$sepc.all,
  xlab = "Archived cluster number", ylab = "Standardized EPC",
  type = "h", col = "darkorange"
)
points(participant_id, participant_mi$sepc.all, pch = 1, col = "darkorange")
```

![](cluster-modification-indices_files/figure-html/participant-mi-plot-1.png)

``` r

par(old_par)
```

The plot is descriptive: MI magnitude also reflects participant sample
size and information, and does not test effect heterogeneity.

## 4. Refit after freeing the suggested path

Refit the model with the candidate covariance free, then pool each model
over all clusters with usable fit statistics. The cached refit frees
`anxious ~~ stressed`; each model can have a different contributing
cohort. Swain correction applies to fit statistics, not MIs; its use
with MLR/FIML here is heuristic and does not establish calibrated
inference.

``` r

fits <- cluster_lavaan_fits(config_results)
fits <- fits[vapply(fits, inherits, logical(1), what = "lavaan")]
westhoff_cluster_data <- do.call(rbind, lapply(names(fits), function(id) {
  participant_data <- as.data.frame(lavaan::lavInspect(fits[[id]], "data"))
  participant_data <- participant_data[, items, drop = FALSE]
  participant_data$participant <- id
  participant_data
}))
rownames(westhoff_cluster_data) <- NULL

freed_path <- paste(top_candidate$lhs, top_candidate$op, top_candidate$rhs)
model_freed <- paste(
  "fw =~ depressed + anxious + stressed + angry",
  freed_path,
  sep = "\n"
)

westhoff_freed <- cluster_fit(
  westhoff_cluster_data,
  cluster = "participant",
  model = model_freed,
  constraint = "none",
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  swain_correction = TRUE,
  estimator = "MLR",
  missing = "fiml",
  likelihood = "normal",
  warn = FALSE,
  check.gradient = FALSE
)
```

## 5. Compare the pooled fit

``` r

stopifnot(identical(
  paste(top_candidate$lhs, top_candidate$op, top_candidate$rhs),
  "anxious ~~ stressed"
))

base_pooled <- pool_cluster_chisq(
  config_results,
  chisq_col = "chisq.scaled", use_swain = TRUE
)
freed_pooled <- pool_cluster_chisq(
  westhoff_freed,
  chisq_col = "chisq.scaled", use_swain = TRUE
)

rbind(
  data.frame(model = "original", base_pooled),
  data.frame(model = "freed path", freed_pooled)
)
#>        model n_clusters chisq.scaled.swain  df scaling.factor      p.value
#> 1   original        104           704.3966 208      1.0623315 3.274020e-55
#> 2 freed path         97           238.0301  97      0.9235478 7.391281e-14
#>       rmsea n_total
#> 1 0.1514908   10919
#> 2 0.1227424    9361
```

The `stopifnot` pins the refit to the archived candidate, so the
comparison stays reproducible. The comparison is a side-by-side look at
pooled absolute fit, not a likelihood-ratio test. Because each model
uses all clusters with usable statistics, their contributing cohorts can
differ; changes cannot be attributed to freeing the path alone. The
archived baseline counts input rows rather than retained observations in
`n_j`, and the two archived pools also differ in likelihood and RMSEA
normalization. Their pooled RMSEAs are therefore not a like-for-like
estimate of the effect of freeing the path.

## 6. Check which indices were unavailable

Only finite MIs enter the pool. `mi_failures` records missing fits,
calculation failures, and reportable nonfinite indices; it is not a
complete inventory of every missing cluster–candidate combination:

``` r

attr(pooled_mi, "mi_failures")
#>    cluster       lhs   op      rhs                                      reason
#> 1       27      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 2       36      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 3       52      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 4       63      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 5       72      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 6       73      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 7       81      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 8      102      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 9      106      <NA> <NA>     <NA>   No stored lavaan fit for selected cluster
#> 10      43 depressed   ~~  anxious Modification index unavailable (non-finite)
#> 11      85 depressed   ~~  anxious Modification index unavailable (non-finite)
#> 12      85   anxious   ~~ stressed Modification index unavailable (non-finite)
```

A final word on interpretation. MIs are one-at-a-time diagnostics, not
joint tests of adding several paths. They do not test whether effects
differ across participants. Unmodeled serial dependence can invalidate
participant-level score tests; MLR does not robustly scale ordinary MIs.
BH adjustment and admissibility checks do not fix invalid tests. Treat
the pooled results as exploratory leads that narrow the list of
candidates worth investigating, and interpret each candidate for its own
contributing subset only.
