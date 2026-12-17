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
- Per-cluster Swain corrections add `.swain` columns alongside the base
  statistics, using each statistic family’s own df. Outside SB-FIML,
  these corrections require a verified covariance-only test. A mean
  structure is allowed if all observed means vary freely at fixed
  covariance. An unavailable correction leaves the base statistic and
  admissibility unchanged. See
  [`R/fit_cluster_mcfa.R`](https://marklhc.github.io/clustinvar/R/fit_cluster_mcfa.R)
  and
  [`R/swain-correction.R`](https://marklhc.github.io/clustinvar/R/swain-correction.R).
- `small_sample_correction = "yuan2005"` is the legacy correction for
  independent configural covariance-only ML and retains `.yuan2005`
  columns. Verified complete normal-ML FIML uses the same correction as
  normal listwise ML; incomplete FIML with verified saturated H1
  estimation and custom SB-FIML instead use retained-N empirical
  sensitivity with nominal p-values and descriptive RMSEA. Do not call
  this a Yuan–Bentler test or extend it to scaled lavaan tests.
  Experimental `cfi.yuan2005`/`tli.yuan2005` use matching uncorrected
  ordinary independence baselines for eligible complete/listwise ML. See
  [`R/yuan-correction.R`](https://marklhc.github.io/clustinvar/R/yuan-correction.R).
- `small_sample_correction = "yuan"` aliases `"yuan2015"`, the
  correction by Yuan, Tian & Yanagihara (2015). It adds `.yuan2015`
  columns for converged, verified covariance-only ML-family fits.
  Otherwise eligible structurally inadmissible fits receive the
  correction with an extrapolation note; the study excluded them, so its
  calibration evidence does not validate this extension. Scaled tests
  are heuristic extensions; incomplete FIML and SB-FIML use retained-N
  sensitivity with nominal tails and descriptive RMSEA. Retained
  `N < max(50, 2*p)` or `p < 6` triggers one aggregate warning and row
  notes, not automatic exclusion.
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  still excludes inadmissible fits by default and prioritizes corrected
  p-values and RMSEA, as it does with Swain.
- `small_sample_correction = "yuan2017"` implements Yuan, Yang &
  Jiang’s (2017) e20 empirical correction of the mean-scaled
  Satorra–Bentler statistic. It supports independent configural,
  unweighted, continuous listwise MLM fits with Wishart likelihood,
  expected information, a verified covariance-only test, and raw
  retained cases; observed means may vary freely. The published
  calibration covers correctly specified CFAs with unidimensional
  indicators; path models, free-mean models, and misspecified models are
  extrapolations. It adds `chisq.scaled.yuan2017`,
  `pvalue.scaled.yuan2017`, and `c.yuan2017` with nominal p-values. For
  `cluster_fit(test = "fiml.sb")`, the extension requires complete
  retained data and freely varying observed means at fixed covariance;
  the SB-FIML trace sets its information options internally. Its
  Wishart-scale conversion assumes a scale-equivariant model; other
  models are an extrapolation. It adds `chisq.sb.fiml.yuan2017`,
  `pvalue.sb.fiml.yuan2017`, and `c.sb.fiml.yuan2017`; incomplete
  retained data yield `NA` with a note, and no corrected fit indices are
  available for SB-FIML. Corrected p-values receive the usual
  cross-cluster adjustment for both families. Both paths leave base
  statistics, admissibility, and RMSEA cutoffs unchanged;
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  uses the corrected p-value when present. For Wishart only, request
  `rmsea.scaled.yuan2017`, `rmsea.robust.yuan2017`,
  `cfi.scaled.yuan2017`, or `cfi.robust.yuan2017` through `fit_measures`
  for local sensitivity indices. CFI requires a separate, verified
  same-case `e20` independence baseline; failure affects only CFI. To
  pool the verified corrected statistics, select
  `chisq_col = "chisq.scaled.yuan2017"` or `"chisq.sb.fiml.yuan2017"`
  with `use_swain = FALSE`; pooling sums the corrected statistics
  directly, requires independent configural fits, omits unavailable
  corrections with `yuan2017_omitted`, flags out-of-range contributors
  in `yuan2017_extrapolated`, and reports a nominal exploratory tail.
  Pooled scaled CFI/TLI and robust indices are unsupported for e20
  except experimental target-only robust-plus-Yuan2017
  `rmsea.robust.yuan2017`, `cfi.robust.yuan2017`, and
  `tli.robust.yuan2017` for Wishart MLM (raw baseline, not SB-FIML); no
  pooled RMSEA confidence interval is validated. Moment input,
  MLR/MLMV/MLMVS, and serial-dependence adjustments are unsupported.
  Fresh robust configural fits in
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  require explicit `likelihood = "wishart"`;
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  already defaults to it for MLM.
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
  Both profiles support ordinary ML and continuous listwise unweighted
  MLM under Wishart likelihood and report an LR only after score
  convergence and valid endpoints. MLM unscaled LR tails are nominal.
  Both compute their joint SB traces by projecting out cluster nuisance
  directions and pooling the shared derivatives without multigroup
  refits. Scalar uses the full mean–covariance Gamma and fits its metric
  reference internally. Robust endpoints optimize with `n_j` weights and
  report Wishart discrepancies with `n_j - 1` weights; nominal profiles
  use `n_j - 1` for both. Scalar MLM can start from median configural
  ratios and contrasts if MD covariance is unavailable; it does not drop
  selected clusters or report an MD test. The independent opt-ins
  `metric_rmsea_swain` and `scalar_rmsea_swain` add absolute RMSEA
  sensitivity estimates only; scalar extrapolates the covariance-only
  rule to mean restrictions without scalar simulation validation.
  `cfi_robust` reports absolute robust CFI against an analytic same-case
  independence baseline, and `cfi_robust_swain` adds a target-only Swain
  sensitivity estimate; both are off by default, independent of the
  RMSEA and configural Swain switches, and a baseline failure affects
  only CFI. Metric alone offers `control$retry_markers` and
  `admissibility = "allow"`. The unrestricted LR has nominal tails and
  no scaled test; a covariance-free start does not restore MD inference.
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
- `cluster_invariance(small_sample_correction = "yuan")` adds Yuan 2015
  diagnostics to the configural stage, including robust fits and
  otherwise eligible inadmissible fits, without relaxing metric/scalar
  admissibility requirements.
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  and
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  expose selected stored results with `configural_diagnostics = "yuan"`
  or `"yuan2015"` (`diagnostics$configural_yuan2015`), or `"yuan2005"`
  (legacy Yuan 2005, `diagnostics$configural_yuan2005`). The omnibus,
  MD, profile LR, and nested tests are unchanged.
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  uses the Yuan 2005 statistic family for cutoffs on Yuan 2005 fits.

## Pooling

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  defaults to `pooling = "legacy"`. For base statistic families,
  `use_swain` controls Swain selection; choose
  `chisq_col = "chisq.yuan2005"` or `"chisq.sb.fiml.yuan2005"` with
  `use_swain = FALSE` to pool Yuan 2005. Eligible configural Yuan 2005
  pools, including verified complete ordinary FIML, can give approximate
  RMSEA intervals. Legacy pooling checks statistic validity; use
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  to require admissibility explicitly. Verified saturated configural
  ordinary-ML fits can contribute zero chi-square and df under Swain or
  Yuan 2005 pooling. Reused reference parameters affect legacy pooled
  df; constrained scaled p-values are nominal.
- To pool Yuan 2015, select `chisq_col = "chisq.yuan2015"`,
  `"chisq.scaled.yuan2015"`, or `"chisq.sb.fiml.yuan2015"` with
  `use_swain = FALSE`. Pooling verifies keyed records, reports
  omissions, and gives nominal tails. Finite verified statistics from
  structurally inadmissible fits are included, with their IDs in
  `yuan2015_inadmissible` and an extrapolation note. Verified saturated
  ordinary configural fits contribute zero chi-square and df.
  Approximate RMSEA intervals require eligible complete, ordinary
  configural ML; corrected robust indices are experimental, for eligible
  unshifted robust fits only.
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
| Distributed invariance and profiles | `R/cluster-invariance.R`, `R/cluster-metric.R`, `R/cluster-scalar.R`, `R/metric-profile.R`, `R/scalar-profile.R`, `R/profile-mlm.R` |
| Nested comparisons, corrections, and adjustment | `R/cluster-lrt.R`, `R/swain-correction.R`, `R/yuan2017-correction.R`, `R/fiml-sb.R`, `R/p-adjust.R` |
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
