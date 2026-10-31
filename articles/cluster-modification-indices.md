# Pooling Cluster-Level Modification Indices

``` r

library(clustinvar)
library(lavaan)
```

This vignette displays archived outputs from an earlier package version.
The unevaluated fitting chunks show how to rerun the analysis; current
estimates may differ from the archived results.

## Prepare the Westhoff data and fit participant models

The four affect items are divided by 20. The model estimates a
within-person factor and allows covariances among the between-person
components of the items.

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

## Pool residual-covariance modification indices

One loading is fixed as a marker; residual covariances are among the
omitted within-person parameters. Restricting `op` to `"~~"` focuses on
these paths:

``` r

pooled_mi <- pool_cluster_mi(config_results, op = "~~")
pooled_mi[, c(
  "lhs", "op", "rhs", "n_clusters", "mi.pooled", "df.pooled",
  "p.value", "p.value.adj", "median_sepc.all",
  "n_sepc", "proportion_epc_positive"
)]
#>         lhs op      rhs n_clusters mi.pooled df.pooled      p.value
#> 1   anxious ~~ stressed         88  469.2543        88 2.163986e-53
#> 2 depressed ~~    angry         88  469.2543        88 2.164016e-53
#> 3   anxious ~~    angry         88  217.9503        88 5.134544e-13
#> 4 depressed ~~ stressed         88  217.9501        88 5.134896e-13
#> 5  stressed ~~    angry         88  183.5729        88 1.054901e-08
#> 6 depressed ~~  anxious         88  183.5726        88 1.054980e-08
#>    p.value.adj median_sepc.all n_sepc proportion_epc_positive
#> 1 6.492049e-53      0.25293773     88               0.7727273
#> 2 6.492049e-53      0.16101627     88               0.7500000
#> 3 7.702344e-13     -0.16073821     88               0.3068182
#> 4 7.702344e-13     -0.16591727     88               0.3295455
#> 5 1.054980e-08     -0.05281995     88               0.4204545
#> 6 1.054980e-08     -0.09588658     88               0.4431818
```

`mi.pooled` sums the finite cluster MIs; `df.pooled` counts the
contributing clusters. Under the joint null that the candidate
covariance is zero in every contributing cluster, valid independent
one-df score tests give an approximate chi-square reference with
`df.pooled` degrees of freedom. BH adjustment is computed across the
returned candidates.

`median_sepc.all` is the median finite fully standardized EPC; `n_sepc`
counts those values. `proportion_epc_positive` is the proportion of
finite unstandardized EPCs above zero. These denominators may differ
from `n_clusters`.

Select the highest-ranked candidate and summarize its participant-level
contributions:

``` r

top_candidate <- pooled_mi[1, c("lhs", "op", "rhs")]
top_candidate
#>       lhs op      rhs
#> 1 anxious ~~ stressed
```

``` r

fits <- cluster_lavaan_fits(config_results)
contributing_clusters <- pooled_mi$clusters[[1]]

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
#>  1st Qu.: 0.196506   1st Qu.:  0.007489  
#>  Median : 1.550791   Median :  0.252938  
#>  Mean   : 5.332436   Mean   :  1.040306  
#>  3rd Qu.: 6.766426   3rd Qu.:  0.773725  
#>  Max.   :50.651335   Max.   : 15.745952
```

``` r

old_par <- par(mfrow = c(2, 1))
participant_id <- as.numeric(as.character(participant_mi$cluster))
plot(
  participant_id, participant_mi$mi,
  xlab = "Participant (cluster ID)", ylab = "Modification index",
  main = paste(top_candidate$lhs, top_candidate$op, top_candidate$rhs),
  type = "h", col = "steelblue"
)
points(participant_id, participant_mi$mi, pch = 1, col = "steelblue")
plot(
  participant_id, participant_mi$sepc.all,
  xlab = "Participant (cluster ID)", ylab = "Standardized EPC",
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

## Refit after freeing a suggested path

Refit only the model with the selected covariance, then pool both models
over clusters admissible in both. The cached refit frees
`anxious ~~ stressed`. Swain correction applies to fit statistics, not
MIs; its use with MLR/FIML here is heuristic.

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

``` r

stopifnot(identical(
  paste(top_candidate$lhs, top_candidate$op, top_candidate$rhs),
  "anxious ~~ stressed"
))

common_ids <- intersect(
  as.character(config_results$cluster[config_results$admissible]),
  as.character(westhoff_freed$cluster[westhoff_freed$admissible])
)

base_pooled <- pool_cluster_chisq(
  config_results[as.character(config_results$cluster) %in% common_ids, , drop = FALSE],
  chisq_col = "chisq.scaled", use_swain = TRUE
)
freed_pooled <- pool_cluster_chisq(
  westhoff_freed[as.character(westhoff_freed$cluster) %in% common_ids, , drop = FALSE],
  chisq_col = "chisq.scaled", use_swain = TRUE
)

rbind(
  data.frame(model = "original", base_pooled),
  data.frame(model = "freed path", freed_pooled)
)
#>        model n_clusters chisq.scaled.swain  df scaling.factor      p.value
#> 1   original         64          376.25087 128      1.1686400 2.927626e-26
#> 2 freed path         64           99.72575  64      0.9657899 2.840024e-03
#>         rmsea n_total
#> 1 0.017071292    6719
#> 2 0.009522509    6156
```

This compares pooled absolute fit over the same participants; it is not
a likelihood-ratio test. The selected path and refit are exploratory.
The archived baseline counts input rows rather than retained
observations in `n_j`, which also affects the sample-size-based Swain
correction and RMSEA.

## Inspect unavailable indices

Unavailable candidate MIs are omitted from pooling and recorded in
`mi_failures`:

``` r

attr(pooled_mi, "mi_failures")
#> [1] cluster lhs     op      rhs     reason 
#> <0 rows> (or 0-length row.names)
```

MIs are one-at-a-time diagnostics, not joint tests of adding several
paths. Unmodeled serial dependence can invalidate both the
participant-level MI and pooled-fit reference distributions. MLR does
not robustly scale ordinary MIs, and neither BH adjustment nor
admissibility checks fix invalid tests. Treat the output as exploratory
and interpret it for the contributing subset only.
