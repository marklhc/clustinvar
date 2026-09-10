# How clustinvar Computes Cluster-Specific Fit

## Why cluster-specific fit is needed

Multilevel confirmatory factor analysis (MCFA) provides an overall test
of model fit by pooling information across clusters. When the pooled
within-level chi-square test is non-significant, the model appears
adequate *on average*. But that conclusion can be misleading for three
related reasons:

1.  **Misfit can be localized.** A model may fit well in most clusters
    but poorly in one or a few others. The pooled statistic averages
    over this heterogeneity, potentially masking meaningful local
    misfit.

2.  **Misfit can cancel out.** If some clusters show positive residual
    patterns and others show negative ones (e.g., loadings are too high
    in half the clusters and too low in the other half), the pooled fit
    index may appear acceptable even though no cluster fits well
    individually.

3.  **Substantively heterogeneous clusters demand separate scrutiny.**
    When clusters represent distinct groups (schools, clinics, time
    points), researchers often care about whether the measurement model
    holds in each group, not just in aggregate.

The `clustinvar` package addresses this gap by re-evaluating the MCFA
model separately within each cluster. Essentially, it refits the MCFA
model as a multiple-group model, but does not directly use the
multiple-group SEM representation as the latter tends to run into
convergence issues due to the need to handle large matrices. Rather than
replacing the overall fit test, it complements it: pooled fit answers
*“Does the model work on average?”*, while cluster-specific fit answers
*“Where does it hold (or break)?”*.

If you are new to `clustinvar`, the [main usage
vignette](https://marklhc.github.io/clustinvar/articles/clustinvar.md)
walks through practical workflows. This vignette focuses on the
reasoning behind the package’s design choices and the statistical
details of its implementation.

## What `cluster_fit()` is actually evaluating

The function takes a reference MCFA fit (or fits one internally) and
then evaluates cluster-specific models under five constraint levels.
Each level corresponds to an increasingly restrictive set of assumptions
about measurement invariance across clusters.

| Constraint | Parameters re-estimated per cluster | Fixed from MCFA | Inferential question |
|----|----|----|----|
| `"none"` | All (configural) | None | Does the model structure hold within each cluster? |
| `"loadings"` | Latent covariances, residuals | Factor loadings | Is metric invariance tenable per cluster? |
| `"lv.variances"` | Latent covariances, residuals | Loadings + latent variances | Does the latent scale stay stable per cluster? |
| `"residuals"` | Latent variances, covariances | Loadings + residual variances | Is residual variance invariance plausible per cluster? |
| `"all"` | None (evaluate only) | All parameters | What does MCFA imply at the cluster level without refitting? |

The `"none"` constraint strips all estimates and frees every parameter,
effectively re-fitting a single-level CFA within each cluster using the
same factor structure. This is the least restrictive test of model
adequacy per cluster.

Constraints `"loadings"`, `"lv.variances"`, and `"residuals"` fix
selected parameters to their MCFA estimates while freeing others. The
function constructs a modified lavaan parameter table (using
[`partable()`](https://rdrr.io/pkg/lavaan/man/parTable.html)) where
fixed parameters have `free = 0` and start values set to the MCFA
estimate, while free parameters are renumbered sequentially and left
with `NA` start values.

The `"all"` constraint is different: it sets `do.fit = FALSE`, meaning
lavaan evaluates the model at the reference estimates without
optimization. This provides a diagnostic snapshot of how well the pooled
MCFA solution fits each cluster under its own covariance structure,
without any local parameter adjustment. When missing data are handled
via FIML, intercept values are injected using observed cluster means
before evaluation to avoid spurious convergence failures.

## Core algorithm

The per-cluster fitting pipeline follows these steps:

1.  **Extract the within-level structure.** The function reads the
    within-level (Level 1) parameter table from the MCFA fit and
    identifies the observed variables involved. For single-level fits,
    the full parameter table is used directly.

2.  **Prepare a cluster-specific model.** Based on `constraint`, the
    function builds a modified parameter table by fixing or freeing
    selected parameters (see Section 2). The level/block/group columns
    are reset to 1 so lavaan treats each cluster fit as a single-level
    problem.

3.  **Split the data by cluster.** The original data are subsetted to
    each cluster’s rows, keeping only the observed variables.

4.  **Skip clusters that are too small.** If a cluster has
    $`n_j \leq P`$ observations (where $`P`$ is the number of observed
    variables), it is skipped because the sample covariance matrix would
    be singular and estimation would fail. The cluster appears in the
    results with `NA` fit values and an informative note.

5.  **Fit or evaluate the model.** For constraints that require
    re-estimation (`"none"`, `"loadings"`, `"lv.variances"`,
    `"residuals"`), lavaan optimizes the likelihood within each cluster.
    For `"all"`, it evaluates at the reference estimates.

6.  **Fall back to expected information if needed.** If the initial fit
    fails or yields invalid robust scaling information (e.g., under
    MLR), the function retries with `information = "expected"`. This
    often succeeds because the expected Fisher information matrix is
    numerically more stable than the observed version in small samples.

7.  **Extract requested fit measures.** The function pulls chi-square,
    degrees of freedom, p-values, and any other requested indices from
    each cluster’s lavaan object.

8.  **Apply Swain correction and p-value adjustment.** If enabled (both
    are `TRUE` by default), the function computes small-sample
    corrections to chi-square and derived p-values, then adjusts for
    multiple testing across clusters using the Benjamini-Hochberg
    procedure.

9.  **Optionally pool chi-squares.** Calling
    [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    on the result combines per-cluster statistics into an omnibus test
    (see Section 6).

## Implementation choices

Several design decisions in `clustinvar` are worth explaining
explicitly, as they affect how results should be interpreted.

### Why very small clusters are skipped

When $`n_j \leq P`$, the cluster’s sample covariance matrix is
necessarily singular, making maximum likelihood estimation impossible.
Rather than letting lavaan fail with opaque error messages, the function
pre-checks this condition and marks such clusters with a note
(`"n_j <= P (covariance matrix would be singular)"`). These clusters
still appear in the results data frame, so you can see which clusters
were dropped and why.

### Why the package inherits and cleans lavaan options

Each cluster fit should use the same estimator and missing-data handling
as the reference MCFA model. The function extracts options from the
lavaan object (estimator type, `missing` method, etc.) and then
overrides only those settings that improve speed: gradient checks are
disabled, warnings are suppressed, and optimization is configured for
convergence in small samples. User-supplied arguments via `...` can
override these defaults.

### Why expected-information fallback exists

Robust estimators (MLR, Yuan-Bentler) rely on robust scaling factors
derived from the information matrix. In very small clusters, the
observed information matrix can be singular or produce invalid scaling
factors, causing the fit to be marked as failed. The function detects
this and retries using `information = "expected"`, which computes
standard errors from the expected Fisher information instead. This
fallback is flagged in the `note` column so you can distinguish clean
fits from fallback cases.

### Why robust pooling reconstructs rather than sums scaled chi-squares directly

Scaled (robust) chi-square values are not additive on their reported
scale, because each cluster’s statistic has been divided by its own
scaling factor. To pool them correctly, the function back-calculates
unadjusted chi-squares
($`\chi^2_{j,\text{raw}} = \chi^2_{j,\text{scaled}} \times c_j`$), sums
them, and then divides by a degrees-of-freedom-weighted mean scaling
factor:

``` math
c_{\text{pooled}} = \frac{\sum_j c_j \cdot df_j}{\sum_j df_j}
```

This yields an omnibus scaled chi-square that approximates what you
would obtain from fitting the model to all cluster data simultaneously.
When scaling factors are identical across clusters, simple summation is
equivalent and the pooled factor equals that common value.

### Why p-values are adjusted across clusters by default

Each cluster-level test is a separate hypothesis test. Testing $`J`$
clusters without correction inflates the family-wise error rate and the
false discovery rate. By default,
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
applies Benjamini-Hochberg adjustment to control the FDR. Adjusted
p-values appear alongside original p-values with an `.adj` suffix. Set
`adjust = NULL` to skip adjustment if you prefer unadjusted values.

## Swain correction in clustinvar

### The problem it addresses

Chi-square statistics from maximum likelihood estimation are known to be
inflated in small samples, leading to anti-conservative p-values
(rejection rates that exceed the nominal $`\alpha`$). Swain (1975)
derived a multiplicative correction factor that depends only on the
model’s degrees of freedom ($`df`$), the cluster sample size ($`n_j`$),
and the number of observed variables ($`P`$). The corrected statistic
is:

``` math
\chi^2_{\text{swain}} = \chi^2 \times c_{\text{swain}}
```

where $`c_{\text{swain}} \leq 1`$, so the correction always reduces (or
leaves unchanged) the chi-square value. Degrees of freedom are **not**
affected by the correction.

### The formula used by the package

The correction factor follows Swain’s original derivation:

``` math
c_{\text{swain}} = 1 - \frac{P(2P^2 + 3P - 1) - h_q(2h_q^2 + 3h_q - 1)}{12 \cdot df \cdot n_j}
```

where the intermediate quantities are:

- $`q_{\text{cov}} = \frac{P(P+1)}{2} - df`$ (the number of freely
  estimated covariance parameters)
- $`h_q = \frac{\sqrt{1 + 8 \cdot q_{\text{cov}}} - 1}{2}`$ (the implied
  number of latent dimensions)

The factor depends only on $`(df, n_j, P)`$ and not on the chi-square
value itself. When $`df \leq 0`$ (saturated or just-identified models),
the correction is undefined and returns `NA`. Under the default Wishart
likelihood, the effective sample size is $`n_j - 1`$ rather than
$`n_j`$, reflecting the Wishart reference distribution for a single
cluster’s covariance matrix.

### How the package applies it

When `swain_correction = TRUE` (the default), the function:

1.  Computes $`c_{\text{swain}}`$ for each cluster using its
    $`(df, n_j, P)`$.
2.  Multiplies the raw chi-square by this factor to produce a corrected
    value.
3.  Recomputes p-values from the corrected chi-square and original
    degrees of freedom.
4.  Adds the corrected values as new columns with a `.swain` suffix
    (e.g., `chisq.swain`, `pvalue.swain`), leaving the original columns
    untouched.

A `cluster_fit` object with Swain correction enabled therefore contains
both the uncorrected and corrected columns, letting you compare results
side by side.

By default,
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
uses `likelihood = "wishart"`, so the chi-square values are (N−1)-based
and the Swain correction uses $`n_j - 1`$ as the effective sample size.
In the formulas below, interpret $`n_j`$ as this effective sample size:
$`n_j - 1`$ under Wishart, otherwise $`n_j`$. Set
`likelihood = "normal"` via `...` to use the standard N-based chi-square
values.

For robust (MLR) references, note that each per-cluster fit is a
single-level ML model inheriting the reference’s robust test, so under
the Wishart likelihood the robust chi-square (`chisq.scaled`) and its
scaling factor ($`c_{\text{hat}}`$) are approximations (typically within
a few percent of a genuine
`cfa(estimator = "MLR", likelihood = "wishart")` fit). The unscaled
(N−1) chi-square (`chisq`) and all Swain-corrected columns are exact.

### Swain correction and robust RMSEA

For standard RMSEA, the formula uses the corrected chi-square directly:

``` math
\text{RMSEA}_{\text{swain}} = \sqrt{\max\left(0, \frac{\chi^2_{\text{swain}} - df}{df \cdot n_j}\right)}
```

For robust estimators that report a scaling factor ($`c_{\text{hat}}`$),
the package computes an approximate Swain-corrected robust RMSEA:

``` math
\text{RMSEA}_{\text{robust, swain}} = \sqrt{\max\left(0, \frac{\chi^2_{\text{swain}} / c_{\text{hat}} - df}{df \cdot n_j}\right)}
```

This approximation works well for `satorra.bentler` and
`yuan.bentler.mplus`-type robust tests. It does **not** exactly
reproduce lavaan’s `rmsea.robust` under `scaled.shifted` tests, which
apply an additional shift-parameter correction to $`c_{\text{hat}}`$.

## Pooled chi-square and pooled RMSEA

### Degrees of freedom adjustment for constrained pooling

When `constraint` is `"none"`, the pooled degrees of freedom are simply
the sum of per-cluster dfs, as each cluster’s model is fully
independent:

``` math
df_{\text{pooled}} = \sum_{j=1}^{J} df_j
```

For constrained models (`"loadings"`, `"lv.variances"`, `"residuals"`,
or `"all"`), this formula overstates the true degrees of freedom. The
reason is that the cluster-specific chi-square values are conditional on
parameter estimates taken from the pooled MCFA reference fit —
parameters that were estimated once and then reused across all clusters.
When you sum these chi-squares, the omnibus test should account for the
fact that some degrees of freedom were effectively “spent” estimating
those shared constrained values.

The package corrects for this by subtracting `q`, the number of distinct
pooled within-level free parameters fixed to reference estimates:

``` math
df_{\text{pooled}} = \sum_{j=1}^{J} df_j - q
```

where `q` depends on the constraint level:

| Constraint | What is constrained | Typical `q` for one-factor, 4-indicator model |
|----|----|----|
| `"none"` | Nothing (all free) | 0 |
| `"loadings"` | Factor loadings (excluding marker) | 3 |
| `"lv.variances"` | Loadings + latent variances | 4 |
| `"residuals"` | Loadings + residual variances | 7 |
| `"all"` | All within-level parameters | 8 |

The corrected `p.value` is computed from
`pchisq(chisq_pooled, df = df_pooled_adjusted, lower.tail = FALSE)`, and
the pooled RMSEA is recomputed using the adjusted degrees of freedom.
The correction applies uniformly regardless of whether scaled or
unscaled estimators are used, because it addresses a degrees-of-freedom
accounting issue rather than a scaling issue.

The `n_constrained` attribute on `cluster_fit` objects stores the value
of `q` for transparency, and
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
forwards this attribute to its pooled result so you can inspect the
adjustment post hoc via `attr(pooled_result, "n_constrained")`.

### Unscaled pooling

When using standard ML estimation and `constraint = "none"`, the omnibus
pooled chi-square is the simple sum of valid cluster chi-squares:

``` math
\chi^2_{\text{pooled}} = \sum_{j=1}^{J} \chi^2_j
```

and the pooled degrees of freedom are the sum of cluster dfs:

``` math
df_{\text{pooled}} = \sum_{j=1}^{J} df_j
```

If Swain-corrected values are present and `use_swain = TRUE` (default),
the summation uses the corrected chi-squares, but degrees of freedom
remain unchanged.

### Scaled pooling

For robust estimators, scaled chi-squares cannot be summed directly
because each is divided by a different scaling factor. Instead, the
function reconstructs an omnibus statistic in three steps:

1.  **Back-calculate unadjusted chi-squares** for each cluster:
    $`\chi^2_{j,\text{raw}} = \chi^2_{j,\text{scaled}} \times c_j`$
2.  **Sum the raw values**:
    $`\chi^2_{\text{pooled, raw}} = \sum_j \chi^2_{j,\text{raw}}`$
3.  **Apply the df-weighted mean scaling factor**:
    $`c_{\text{pooled}} = \frac{\sum_j c_j \cdot df_j}{\sum_j df_j}`$

The final pooled scaled chi-square is:

``` math
\chi^2_{\text{pooled, scaled}} = \frac{\chi^2_{\text{pooled, raw}}}{c_{\text{pooled}}}
```

When scaling factors are identical across clusters (a common case), this
reduces to simple summation and $`c_{\text{pooled}}`$ equals that common
factor.

### Pooled RMSEA

The pooled RMSEA uses the standard formula but with a corrected sample
size:

``` math
\text{RMSEA}_{\text{pooled}} = \sqrt{\max\left(0, \frac{\chi^2_{\text{pooled}} / c_{\text{hat}} - df_{\text{pooled}}}{df_{\text{pooled}} \cdot (N - J)}\right)}
```

where $`N`$ is the total valid sample size and $`J`$ is the number of
valid clusters. The subtraction $`N - J`$ accounts for degrees of
freedom lost to estimating cluster-specific means at the between level,
which is a standard adjustment in two-level SEM. For unscaled models,
$`c_{\text{hat}} = 1`$.

RMSEA is unavailable (returns `NA`) when there are no valid clusters,
when the pooled $`df \leq 0`$, or when the total sample size cannot be
determined.

These pooling formulas reflect the package’s current implementation
choices and may differ from approaches used in other software for
multilevel SEM.

### Examples

``` r

library(lavaan)
library(clustinvar)

data(Demo.twolevel)

# Use a subset with fewer clusters for modest runtime
demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'
ref_fit <- cfa(model, data = demo_subset, cluster = "cluster")
#> Warning: lavaan->lav_model_vcov():  
#>    The variance-covariance matrix of the estimated parameters (vcov) does not 
#>    appear to be positive definite! The smallest eigenvalue (= -5.318029e-03) 
#>    is smaller than zero. This may be a symptom that the model is not 
#>    identified.
```

**Configural invariance (no constraints):**

``` r

config_res <- cluster_fit(
  ref_fit,
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)
config_res
#> <cluster_fit> 5 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j  chisq df rmsea chisq.swain c.swain rmsea.swain  pvalue pvalue.adj
#>        1   5  0.253  2 0.000       0.121   0.478      0.0000 0.88120     0.8812
#>        2  10  2.744  2 0.203       2.108   0.768      0.0775 0.25359     0.6340
#>        3  15  0.281  2 0.000       0.239   0.851      0.0000 0.86885     0.8812
#>        4  20  1.003  2 0.000       0.893   0.890      0.0000 0.60569     0.8812
#>        5   5 10.564  2 1.035       5.055   0.478      0.6179 0.00508     0.0254
#>  pvalue.swain pvalue.swain.adj admissible
#>        0.9413            0.941      FALSE
#>        0.3485            0.871      FALSE
#>        0.8872            0.941       TRUE
#>        0.6400            0.941      FALSE
#>        0.0799            0.399      FALSE
#>                                     admissibility_note note
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>                                                            
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)
```

Notice that each cluster gets its own chi-square, p-value, and
Swain-corrected counterparts. The `c.swain` column shows the correction
factor applied per cluster.

**Metric invariance (loadings fixed):**

``` r

metric_res <- cluster_fit(
  ref_fit,
  constraint = "loadings",
  check.gradient = FALSE,
  warn = FALSE
)
metric_res
#> <cluster_fit> 5 clusters, constraint = 'loadings', likelihood = wishart (N-1)
#>  cluster n_j chisq df  rmsea chisq.swain c.swain rmsea.swain pvalue pvalue.adj
#>        1   5  3.37  5 0.0000        1.78   0.528       0.000 0.6431     0.8039
#>        2  10  5.11  5 0.0504        4.04   0.790       0.000 0.4021     0.7593
#>        3  15  1.35  5 0.0000        1.17   0.865       0.000 0.9295     0.9295
#>        4  20  4.68  5 0.0000        4.22   0.901       0.000 0.4556     0.7593
#>        5   5 13.64  5 0.6573        7.20   0.528       0.331 0.0181     0.0903
#>  pvalue.swain pvalue.swain.adj admissible
#>         0.879            0.948      FALSE
#>         0.544            0.906      FALSE
#>         0.948            0.948       TRUE
#>         0.518            0.906       TRUE
#>         0.206            0.906      FALSE
#>                                     admissibility_note note
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>                                                            
#>                                                            
#>  Post-check failed (negative variance or Heywood case)
```

With loadings constrained, degrees of freedom increase and chi-square
values generally rise compared to the configural case, reflecting the
added restriction.

**Pooled chi-square:**

``` r

pool_cluster_chisq(config_res)
#> Pooled chi-square(10) = 8.42, p = 0.588, RMSEA = 0
#>  n_clusters chisq.swain df scaling.factor p.value rmsea n_total
#>           5        8.42 10             NA   0.588     0      55
```

The pooled result combines per-cluster statistics into a single omnibus
test. With Swain correction enabled, it pools the corrected chi-squares.

**Pooled chi-square with constrained model (df adjustment):**

``` r

pooled_config <- pool_cluster_chisq(config_res)
pooled_metric <- pool_cluster_chisq(metric_res)

# The df difference should equal n_constrained
data.frame(
  constraint = c("none", "loadings"),
  sum_of_cluster_df = c(sum(config_res$df, na.rm = TRUE), sum(metric_res$df, na.rm = TRUE)),
  pooled_df = c(pooled_config$df, pooled_metric$df),
  n_constrained = c(attr(pooled_config, "n_constrained"), attr(pooled_metric, "n_constrained"))
)
#>   constraint sum_of_cluster_df pooled_df n_constrained
#> 1       none                10        10             0
#> 2   loadings                25        22             3
```

For the configural model (`"none"`), the pooled df equals the sum of
cluster dfs because no parameters are shared. For the metric model
(`"loadings"`), the pooled df is reduced by `q` — the number of loadings
fixed to MCFA estimates. The difference between `sum_of_cluster_df` and
`pooled_df` should equal `n_constrained`.

### Robust estimator example

``` r

ref_fit_r <- cfa(
  model,
  data = demo_subset,
  cluster = "cluster",
  estimator = "MLR"
)
#> Warning: lavaan->lav_model_vcov():  
#>    The variance-covariance matrix of the estimated parameters (vcov) does not 
#>    appear to be positive definite! The smallest eigenvalue (= -3.857998e-15) 
#>    is smaller than zero. This may be a symptom that the model is not 
#>    identified.

robust_res <- cluster_fit(
  ref_fit_r,
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)
robust_res
#> <cluster_fit> 5 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j chisq.scaled df.scaled rmsea.scaled chisq.scaling.factor
#>        1   5        0.545         2        0.000                0.464
#>        2  10        3.240         2        0.262                0.847
#>        3  15        0.618         2        0.000                0.455
#>        4  20           NA        NA           NA                   NA
#>        5   5       19.258         2        1.469                0.549
#>  chisq.scaled.swain c.swain rmsea.scaled.swain pvalue.scaled pvalue.scaled.adj
#>               0.261   0.478              0.000         0.761             0.761
#>               2.489   0.768              0.165         0.198             0.396
#>               0.526   0.851              0.000         0.734             0.761
#>                  NA      NA                 NA            NA                NA
#>               9.214   0.478              0.950        <0.001            <0.001
#>  pvalue.scaled.swain pvalue.scaled.swain.adj admissible
#>              0.87769                  0.8777      FALSE
#>              0.28812                  0.5762      FALSE
#>              0.76865                  0.8777       TRUE
#>                   NA                      NA      FALSE
#>              0.00998                  0.0399      FALSE
#>                                     admissibility_note
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
#>                                                       
#>                                             Fit failed
#>  Post-check failed (negative variance or Heywood case)
#>                                        note
#>                                            
#>                                            
#>                                            
#>  Fit failed (Singular information matrices)
#> 

pool_cluster_chisq(robust_res)
#> Pooled chi-square(8) = 13, p = 0.112, RMSEA = 0.242
#>  n_clusters chisq.scaled.swain df scaling.factor p.value rmsea n_total
#>           4                 13  8          0.579   0.112 0.242      35
```

With an MLR estimator, the results include scaled chi-square columns
(`chisq.scaled`, `df.scaled`) and their Swain-corrected versions. The
pooled chi-square reconstructs the omnibus statistic from these scaled
values.

## Relationship to `cluster_lrt()`

The
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
function extends the same per-cluster logic to likelihood ratio tests
between two nested models fitted via
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
It requires both inputs to be created with `return_lavaan = TRUE`, so it
can access the underlying lavaan objects for each cluster.

Unlike standard LRT workflows where you manually specify which model is
restricted,
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
determines nesting order automatically by comparing the median degrees
of freedom across clusters. The difference chi-square and p-values are
computed per cluster using
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html).

Swain correction in this context applies to the *difference* degrees of
freedom rather than each model’s individual df. Pooled LRT chi-squares
use simple summation (as there is no scaling-factor reconstruction for
difference tests). A pooled RMSEA from the LRT output uses the same
$`N - J`$ sample size adjustment.

## Cluster Admissibility and Filtering

### What admissibility means

When you call
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md),
the results now include two new columns:

- **`admissible`**: A logical column (`TRUE`/`FALSE`) indicating whether
  each cluster’s fit is *structurally valid*.
- **`admissibility_note`**: A short text explanation of why a cluster is
  inadmissible (empty if admissible).

Admissibility captures whether the cluster-level model converged and
produced the chi-square and degrees-of-freedom values needed for
downstream pooling. It reflects *structural validity*, not model fit
quality.

### Admissibility versus model fit

These are distinct concepts:

|  | Structural validity | Model adequacy |
|----|----|----|
| **What it asks** | Did estimation succeed? | Does the model describe the data? |
| **Indicator** | `admissible` column | p-value, RMSEA, CFI, etc. |
| **Typical problems** | Non-convergence, Heywood cases, singular matrices | Large chi-square, high RMSEA, small p-value |

A model can be admissible but fit poorly (converged with significant
misfit), or inadmissible but theoretically sound (failed to converge due
to small sample size). The package treats these separately.

### How admissibility is determined

A cluster is marked `admissible = TRUE` when all of the following hold:

1.  A valid lavaan fit object exists (not a `try-error`).
2.  The optimizer converged (`lavInspect(fit, "converged") == TRUE`).
3.  The requested fit measures (chi-square and df) are available and
    non-missing.
4.  For scaled estimators (MLR, Yuan-Bentler), the scaling factor is
    present and valid.
5.  Lavaan’s post-check passes (no Heywood cases, negative variances, or
    non-positive-definite matrices).

Clusters skipped due to small sample size ($`n_j \leq P`$) or that fail
entirely remain `admissible = FALSE` with an explanatory note in
`admissibility_note`.

### How pooling handles admissibility

When you call
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
on a `cluster_fit` object, the function filters to only clusters with
non-missing chi-square and df values before summing. Clusters marked as
inadmissible (e.g., post-check failures) are **not** excluded from
pooling if they have valid chi-square and df values — admissibility
reflects structural concerns that may be worth inspecting but do not
automatically disqualify a cluster from the omnibus test. For plain data
frames (without an `admissible` column), the same non-missing
chi-square/df rule applies.

### Using `filter_clusters()`

The
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
helper provides a convenient way to keep only usable clusters before
downstream analysis:

``` r

# Keep only admissible clusters
valid_res <- filter_clusters(config_res)
#> filter_clusters: 1 of 5 clusters retained
#>   - 4 dropped for inadmissibility
```

You can also apply fit-quality thresholds on top of the admissibility
filter:

``` r

# Also drop clusters with RMSEA > 0.15 or p < 0.001
strict_res <- filter_clusters(
  config_res,
  rmsea_cutoff = 0.15,
  p_cutoff = 0.001
)
```

By default,
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
filters out non-admissible clusters (those that failed to converge, had
Heywood cases, or produced missing fit statistics). If you want to keep
structurally invalid clusters and only apply fit-quality thresholds, set
`admissible = FALSE`:

``` r

# Skip admissibility filter, only check RMSEA threshold
loose_res <- filter_clusters(
  config_res,
  admissible = FALSE,
  rmsea_cutoff = 0.15
)
```

When Swain correction is enabled, the function prefers corrected columns
(`rmsea.swain`, `pvalue.swain`) for threshold comparisons. Setting
`verbose = TRUE` (the default) prints a summary of how many clusters
were dropped and why.

**Recommended practice:** Apply
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
before running
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
or
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
if you want to exclude clusters with structural validity concerns from
the omnibus test. Without explicit filtering,
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
includes all clusters that have non-missing chi-square and df values,
regardless of admissibility status.

## Practical interpretation guidance

Cluster-specific fit results are diagnostic tools, not definitive
verdicts. A few principles:

- **A single poorly-fitting cluster does not automatically invalidate
  the model.** It may reflect a genuinely atypical group, an outlier
  pattern, or a small-sample artifact. Swain correction mitigates but
  does not eliminate small-sample bias.

- **Pooled and per-cluster fit answer different questions.** A
  significant pooled chi-square tells you that misfit exists somewhere
  across clusters; examining per-cluster results helps locate it.
  Conversely, non-significant pooled fit does not guarantee all clusters
  fit well individually.

- **Adjusted p-values reflect multiplicity.** The Benjamini-Hochberg
  procedure controls the false discovery rate across clusters. If you
  reject a constraint at the adjusted level in most clusters, the
  evidence against that constraint is stronger than if rejections
  cluster in one or two groups.

- **RMSEA thresholds should be applied cautiously at small $`n_j`$.**
  Even with Swain correction, RMSEA estimates from very small clusters
  are imprecise and may exceed conventional thresholds ($`> 0.08`$)
  without implying meaningful misfit.

- **Cluster-specific misfit is diagnostic, not automatically
  substantive.** Identifying which clusters show poor fit is a starting
  point for investigation, not proof of theoretical heterogeneity.
  Follow up with examination of modified indices, residual patterns, or
  alternative model specifications in the affected clusters.
