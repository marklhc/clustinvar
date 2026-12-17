# SB-type mean correction for a single FIML fit

Computes the mean-scaled statistic of Savalei and Rosseel (2022,
Equations 30, 35-37, and 39) with expected information evaluated at the
structured model for the projection matrix `U`, and a sandwich
covariance `Omega` evaluated at the saturated model. The sandwich uses
expected information and the outer product of casewise scores. The
statistic is `T / c`, where `T` is the standard ML statistic and
`c = trace(U %*% Omega) / df`. This extends the complete-data
Satorra-Bentler mean correction; it does not request lavaan's
`test = "satorra.bentler"`, which uses listwise deletion when asked to
handle incomplete data.

## Usage

``` r
fiml_sb(fit, swain_correction = TRUE)
```

## Arguments

- fit:

  A converged, single-group, single-level lavaan fit to raw, continuous,
  unweighted observations, with `missing = "ml"` (or `"fiml"`), normal
  ML likelihood, a saturated H1 model, and a mean structure. Use
  `test = "standard"`; the function does not use any stored scaled
  statistic. Clustered fits, exogenous covariates, standardization of
  observed variables, bounds, and equality/inequality constraints are
  unsupported. The model must have positive degrees of freedom and an
  unforced, stationary H0 solution. For partially observed data, the
  saturated H1 EM step is rerun to verify the stored moments. H1
  estimation warnings, including exhaustion of the EM iteration limit,
  invalidate the result even if they were suppressed during fitting.

- swain_correction:

  Logical; multiply the mean-scaled statistic by the package's Swain
  factor based on the retained sample size `N`. Applied only when all
  model degrees of freedom come from covariance restrictions; otherwise
  the Swain outputs are `NA` and the SB outputs are unchanged. This is
  an empirical extension of a correction for normal-theory covariance
  models, not a general finite-sample calibration. Wishart likelihood
  (`N - 1`) is not supported for this FIML diagnostic.

## Value

A one-row data frame with the retained sample size (`n`), model `df`,
unscaled `chisq.raw`, `trace.u.omega`, `c.sb.fiml`, `chisq.sb.fiml`, and
`pvalue.sb.fiml`. If requested, adds `c.swain`, `chisq.sb.fiml.swain`,
and `pvalue.sb.fiml.swain` (`NA` if the Swain factor is unavailable).
The p-values use an approximate chi-square reference. The output is not
a
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
object or an input to
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md).
To calculate and pool this diagnostic across clusters, use
`cluster_fit(..., test = "fiml.sb")`.

## Details

Table 6 of Savalei and Rosseel (2022) places the expected-information
matrices used here in the complete-data or missing-completely-at-random
case, not general missing at random. Treat this variant as a sensitivity
analysis outside those conditions. This diagnostic does not adjust for
serial dependence, compare nested fits, or provide an omnibus invariance
test. It relies on private information-matrix interfaces in lavaan
(tested with 0.7-3 and 0.7-4). The expected internal signatures are
verified before computation; if they change, the function stops with
guidance instead of returning a number. Refit objects saved with any
other version using the installed version before calling this function.
The complete-data Yuan 2017 extension is available separately through
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md);
this function does not return the e20 correction.

## References

Savalei, V., & Rosseel, Y. (2022). Computational options for standard
errors and test statistics with incomplete normal and nonnormal data in
SEM. *Structural Equation Modeling*, 29(2), 163-181.
[doi:10.1080/10705511.2021.1877548](https://doi.org/10.1080/10705511.2021.1877548)
