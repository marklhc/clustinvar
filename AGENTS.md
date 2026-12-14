# clustinvar Maintainer Guide

`clustinvar` is an R package built on lavaan for evaluating
cluster-specific model fit and measurement invariance. It supports both
fits that reuse estimates from a multilevel reference model and
distributed invariance estimation from independent configural fits.

## Git & Pull Requests

- Always open pull requests as drafts: `gh pr create --draft`.
- Never merge a pull request. Leave merging to the maintainer, even
  after checks pass and review is complete.

## Fitting and Invariance

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  accepts raw data, a fitted lavaan reference, or covariance moments
  (`sample.cov`, `sample.mean`, `sample.nobs`). The default Wishart
  likelihood uses N−1 scaling; the chi-square reference is still
  approximate in finite samples. `likelihood = "normal"` is available
  for raw-data and fitted-lavaan inputs. Moment input is Wishart-only
  and supports only `constraint = "none"`.
- Swain corrections add `.swain` columns alongside the base statistics,
  using each statistic family’s own df. Outside SB-FIML, the correction
  requires a verified covariance-only test. A mean structure is allowed
  if all observed means vary freely at fixed covariance. An unavailable
  correction leaves the base statistic and admissibility unchanged. See
  [`R/fit_cluster_mcfa.R`](https://marklhc.github.io/clustinvar/R/fit_cluster_mcfa.R)
  and
  [`R/swain-correction.R`](https://marklhc.github.io/clustinvar/R/swain-correction.R).
- `small_sample_correction = "yuan"` is opt-in for ordinary
  covariance-only ML. Verified complete normal-ML FIML uses the same
  correction as normal listwise ML; incomplete FIML and custom SB-FIML
  instead use retained-N empirical sensitivity with nominal p-values and
  descriptive RMSEA. Do not call this a Yuan–Bentler test or extend it
  to scaled lavaan tests. Experimental `cfi.yuan`/`tli.yuan` use
  matching uncorrected ordinary independence baselines for eligible
  complete/listwise ML. See
  [`R/yuan-correction.R`](https://marklhc.github.io/clustinvar/R/yuan-correction.R).
- `cluster_fit(test = "fiml.sb")` uses
  [`fiml_sb()`](https://marklhc.github.io/clustinvar/reference/fiml_sb.md)
  to compute a custom Satorra–Bentler correction for normal-ML FIML
  fits. It requires raw observations (which can come from a fitted
  lavaan object), preserves the raw ML statistics, and reports the
  custom family separately. Moment input, `constraint = "all"`, nested
  LRTs, and distributed invariance are unsupported for this test.
- [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  is the entry point for independent configural, metric, and scalar
  models. Use `cluster.equal = "none"` (or `character(0)`),
  `"loadings"`, or `c("loadings", "intercepts")`, respectively. It
  accepts raw data, moments, or an existing configural `cluster_fit`. It
  returns `configural`, `configural_test` (exploratory robust omnibus or
  diagnostics; `NULL` for ordinary ML), and `result` (metric/scalar
  result or `NULL`). At least two selected clusters are required.
  Selection precedes fitting and p-value adjustment for fresh inputs;
  selection of stored fits preserves existing adjustments.
- [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  and
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  use retained configural lavaan fits. `method = "md"` gives an
  asymptotic Wald equality test from the full delta-method covariance,
  including loading–intercept cross-covariances for scalar models.
  Robust MD accepts continuous listwise fits (`MLM`, `MLR`, `MLMV`,
  `MLMVS`), or retained normal-likelihood `MLR` FIML fits with the
  default Huber–White covariance. The latter do not enable a configural
  omnibus or fresh FIML fitting in
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md).
  Profiles require ordinary ML/Wishart and report an LR only after score
  convergence and valid endpoints. Metric profiles support
  `control$retry_markers` and `admissibility = "allow"` for a
  variance-only sensitivity analysis. The unrestricted LR and its
  nominal tails are reported separately; a covariance-free start does
  not restore MD inference.
- [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
  compares nested per-cluster models with compatible estimator, test,
  likelihood, and data.
  [`cluster_lavaan_fits()`](https://marklhc.github.io/clustinvar/reference/cluster_lavaan_fits.md)
  retrieves fits retained with `return_lavaan = TRUE`.
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  selects by ID, admissibility, or fit thresholds without recomputing
  stored p-value adjustments.
  [`summarize_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summarize_cluster_fit.md)
  describes distributions of per-cluster fit measures.

## Pooling

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  defaults to `pooling = "legacy"`. `chisq_col` selects the base
  statistic family; `use_swain` selects the correction within that
  family. Legacy pooling checks statistic validity; use
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  to require admissibility explicitly. Verified saturated configural
  ordinary-ML fits can contribute zero chi-square and df under Swain
  pooling. Reused reference parameters affect legacy pooled df;
  constrained scaled p-values are nominal.
- Legacy scaled pooling rejects known MLMV/MLMVS inputs. The exploratory
  `cluster_invariance()$configural_test` instead sums independent
  clusters’ corrected statistics and reported dfs; it is not a joint
  multigroup test. The separate experimental `pooling = "satterthwaite"`
  path pools unrounded trace moments from eligible independent
  configural ML/MLMVS fits. It requires `chisq_col = "chisq.scaled"` and
  `use_swain = FALSE`; eligible fresh fits retain `test_components`
  without retaining lavaan objects.
- SB-FIML pooling (`chisq_col = "chisq.sb.fiml"`) sums the selected
  statistics descriptively. Its p-values are nominal reference tail
  areas, and fits that reuse estimated reference parameters are
  rejected. A missing requested Swain column triggers a warning and
  falls back to the base statistic; when the correction is only partly
  available, omitted clusters are reported rather than filled with base
  values.
- See the roxygen in
  [`R/pool_cluster_chisq.R`](https://marklhc.github.io/clustinvar/R/pool_cluster_chisq.R)
  for eligibility and diagnostics for optional pooled fit indices
  (`fit_indices`, including experimental robust-plus-Swain indices),
  RMSEA intervals (`rmsea_ci`), and multigroup RMSEA-D
  (`fit_indices = "rmsea.diff.multigroup"` for eligible LRTs).
- [`pool_cluster_mi()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_mi.md)
  sums modification indices by candidate parameter across retained
  lavaan fits and summarizes expected parameter changes. Its p-values
  are approximate diagnostics; see
  [`R/pool_cluster_mi.R`](https://marklhc.github.io/clustinvar/R/pool_cluster_mi.R)
  and the [modification indices
  vignette](https://marklhc.github.io/clustinvar/vignettes/cluster-modification-indices.Rmd).

## Source Map

| Area | Main files |
|----|----|
| Fit dispatch and input | `R/fit_cluster_mcfa.R`, `R/fit_cluster_data.R`, `R/cluster-fit-moments.R` |
| Per-cluster fitting and diagnostics | `R/cluster-fit.R`, `R/cluster-fit-shared.R`, `R/cluster-partable.R`, `R/lavaan-options.R`, `R/fit-measures.R` |
| Result classes, row selection, and metadata | `R/classes.R`, `R/filter-valid-clusters.R`, `R/summarize-cluster-fit.R` |
| Distributed invariance and profiles | `R/cluster-invariance.R`, `R/cluster-metric.R`, `R/cluster-scalar.R`, `R/metric-profile.R`, `R/scalar-profile.R` |
| Nested comparisons, corrections, and adjustment | `R/cluster-lrt.R`, `R/swain-correction.R`, `R/fiml-sb.R`, `R/p-adjust.R` |
| Pooling and intervals | `R/pool_cluster_chisq.R`, `R/pooled-rmsea-ci.R`, `R/pool_cluster_mi.R` |

`cluster_fit` and `cluster_lrt` are per-cluster data frames;
`cluster_fit_pooled` is a one-row summary. Preserve cluster IDs and
row-aligned metadata when subsetting, including when a column projection
drops `cluster`. Fit provenance, robust test records, and trace
components can be available independently of retained lavaan fits. Keep
structural admissibility distinct from fit quality and from the
availability of an optional correction.

## Development and Tests

- [`DESCRIPTION`](https://marklhc.github.io/clustinvar/DESCRIPTION) is
  the source of truth for dependencies: R ≥ 4.0.0, lavaan ≥ 0.7-3, and
  imports `stats` and `utils`. Tests use testthat edition 3.
- From the repository root, run
  [`testthat::test_local()`](https://testthat.r-lib.org/reference/test_package.html)
  or target a test file with
  `testthat::test_local(filter = "cluster-metric")`. For a package
  check, build with `R CMD build .` and run `R CMD check --no-manual` on
  the resulting tarball.
- Tests live in
  [`tests/testthat/`](https://marklhc.github.io/clustinvar/tests/testthat/).
  Use `test-cluster_fit.R`, `test-cluster-lrt.R`, and
  `test-pool_cluster_chisq.R` for the core paths. Focused suites cover
  SB-FIML (`test-cluster-fit-fiml-sb.R`), Satterthwaite pooling
  (`test-global-satterthwaite.R`), robust invariance
  (`test-robust-invariance.R`), and profile retries
  (`test-metric-profile-retries.R`).
- `tests/testthat/helper-fixtures.R` provides the lazy, process-local
  `test_fixture()` cache and shared `Demo.twolevel` helpers. The cache
  returns independent copies; do not use cached evaluations for warning
  or call-count assertions or mocked code. Use `test_demo_control` only
  for Demo variants already verified against default optimizer results.
- Edit roxygen in `R/` and regenerate `man/` and `NAMESPACE` when
  changing package documentation. See
  [`vignettes/`](https://marklhc.github.io/clustinvar/vignettes/) for
  worked examples and
  [`NEWS.md`](https://marklhc.github.io/clustinvar/NEWS.md) for release
  history.
