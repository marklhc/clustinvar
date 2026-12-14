# Compare nested cluster invariance models

Compare nested cluster invariance models

## Usage

``` r
# S3 method for class 'cluster_invariance'
anova(object, ...)
```

## Arguments

- object:

  The least restricted
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  result.

- ...:

  One or two more `cluster_invariance` results, in order of increasing
  restriction: configural, metric, scalar. Levels may be skipped, so
  configural versus scalar is also supported.

## Value

An `anova` data frame with one row per model, global `Df` and `Chisq`,
and the sequential `Chisq diff`, `Df diff`, and `Pr(>Chisq)`. Difference
columns are `NA` for the first model.

## Details

All endpoints must have retained, admissible ordinary ML Wishart
configural fits for the same cluster IDs, supported single-factor model
and mean structure. Within each cluster, the modeled values of the
retained complete cases must match for raw inputs, or the effective
covariance, means (if used) and sample size must match for moment
inputs. Raw and moment inputs cannot be mixed. Cluster and observation
order do not matter. Constrained endpoints must be regular, admissible,
score-converged `method = "profile"` fits with verified LR tests. Their
final common and nuisance score decrements must satisfy the default
profile tolerances, even if looser controls were used for fitting. MD,
robust ML, and unrestricted sensitivity profiles are not supported.
Conditional fits need not be retained for profiles that recorded
final-fit interiority. Different normalization markers are allowed if
both fitted loading patterns can be expressed stably using either
marker.

The test subtracts consecutive unrounded global discrepancies and
degrees of freedom, counting common parameters just once. In particular,
metric versus scalar tests the additional intercept restrictions, not
the scalar model against the configural model. It does not compare
conditional lavaan fits as joint models or use Swain or Yuan corrections
or adjusted p-values. The chi-square reference is asymptotic and assumes
independent clusters and regular, locally identified interior solutions.
