# clustinvar Package - Memory File

## Overview

R package for cluster-level measurement invariance testing using
multilevel confirmatory factor analysis (MCFA). Built on lavaan, enables
fitting cluster-specific models, likelihood ratio tests, and pooling
chi-square statistics. Also supports separate-cluster distributed
metric/scalar invariance from independent configural fits, either via
the single
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
entry point or the
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)/[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
estimators directly.

## Key Functions

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) -
  Main function with methods:
  - [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) -
    Works with pre-fitted MCFA lavaan objects
  - [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) -
    Works directly with data frames and model specifications
  - [`cluster_fit.default()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) -
    Handles lavaan-style `sample.cov`/`sample.mean`/`sample.nobs` moment
    input (single or named per-cluster covariance matrices)
  - [`cluster_fit.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.cluster_fit.md) -
    Errors with guidance to use
    [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
    or
    [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
    Defaults to `likelihood = "wishart"` (N−1-based chi-square, the
    correct reference for a single cluster’s covariance matrix); pass
    `likelihood = "normal"` via `...` to opt out. Under Wishart the
    Swain correction uses (n_j − 1) as the effective sample size,
    otherwise n_j. `test = "fiml.sb"` requests the first-class FIML
    Satorra–Bentler correction (raw data / fitted lavaan only; see
    Recent Changes).
- [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md) -
  Single entry point for separate-cluster invariance. `cluster.equal`
  selects `"none"`/`character(0)` (configural), `"loadings"` (metric),
  or `c("loadings", "intercepts")` (scalar); accepts raw data, moment
  input, or a configural
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  object. Returns a `cluster_invariance` list with `configural`,
  optional `configural_test` (approximate robust omnibus for
  `"MLM"`/`"MLR"`/`"MLMV"`/`"MLMVS"`), and, for metric/scalar, `result`.
  `estimator`/`likelihood` control raw configural fits; robust aliases
  default to normal likelihood and require raw continuous data.
- [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md) -
  Distributed metric invariance: estimates common single-factor loading
  ratios from independent configural fits. `method = "md"` pools
  delta-method covariances (asymptotic Wald equality test); it accepts
  ordinary ML/Wishart or robust MLM/MLR/MLMV/MLMVS parameter covariance.
  `"profile"` refits clusters conditionally and uses damped
  expected-information scoring, reporting an LR test only after score
  convergence; it remains ordinary ML/Wishart only.
- [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md) -
  Distributed scalar invariance: estimates common loading ratios and
  marker-identified intercept contrasts, with cluster-specific factor
  means and variances free. Same MD/profile machinery as
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md);
  robust MD uses the full joint loading/intercept covariance including
  cross-blocks.
- [`summarize_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summarize_cluster_fit.md) -
  Descriptive distribution summary of per-cluster fit measures (counts,
  quantiles, optional cutoff proportion).
- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md) -
  Pools chi-square statistics across clusters for omnibus tests; has
  methods for `cluster_fit` and `cluster_lrt` objects. `chisq_col` param
  selects the base column: `"chisq"` (unscaled, gives the (N−1) Wishart
  omnibus) or `"chisq.scaled"` (robust MLR omnibus); `NULL`
  auto-detects. For constrained fits, adjusts pooled df downward by
  subtracting `n_constrained` (number of pooled parameters estimated
  once in reference fit and reused across clusters).
- [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md) -
  Performs cluster-level likelihood ratio tests comparing two nested
  models fitted via
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
  Verifies both fits used the same estimator and robust test (via
  `estimator.orig`/`test`); mismatches (e.g. MLR vs MLM) are rejected
  with an error.
- [`cluster_lavaan_fits()`](https://marklhc.github.io/clustinvar/reference/cluster_lavaan_fits.md) -
  Accessor for per-cluster lavaan objects stored as attribute

## Package Structure (R/)

- `fit_cluster_mcfa.R` -
  [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  method and generic,
  [`cluster_fit.default()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  (moment input),
  [`cluster_fit.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.cluster_fit.md)
  guard
- `fit_cluster_data.R` -
  [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  method
- `cluster-fit.R` - Core cluster fitting logic
  ([`.fit_one_cluster()`](https://marklhc.github.io/clustinvar/reference/dot-fit_one_cluster.md),
  [`.unwrap_efa_fit()`](https://marklhc.github.io/clustinvar/reference/dot-unwrap_efa_fit.md),
  [`.is_valid_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/dot-is_valid_cluster_fit.md),
  [`.cluster_admissibility()`](https://marklhc.github.io/clustinvar/reference/dot-cluster_admissibility.md),
  `.valid_scaling_factor()` — validates robust c-hat; invalid factors
  make the cluster inadmissible with a specific note)
- `cluster-fit-shared.R` - Shared post-loop helpers used by both
  `cluster_fit` methods: `.within_names()`,
  [`.resolve_fit_measures()`](https://marklhc.github.io/clustinvar/reference/dot-resolve_fit_measures.md),
  [`.assemble_cluster_results()`](https://marklhc.github.io/clustinvar/reference/dot-assemble_cluster_results.md)
  (column-wise),
  [`.post_process_cluster_results()`](https://marklhc.github.io/clustinvar/reference/dot-post_process_cluster_results.md)
- `filter-valid-clusters.R` - Exported helper
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  for filtering clusters by admissibility and fit thresholds (default
  `admissible = TRUE`; set to `FALSE` to skip admissibility check)
- `cluster-lrt.R` - Likelihood ratio tests:
  [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md),
  [`.lrt_estimator_signature()`](https://marklhc.github.io/clustinvar/reference/dot-lrt_estimator_signature.md)
  (estimator/test compatibility guard),
  [`.apply_swain_to_lrt()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_to_lrt.md),
  [`new_cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/new_cluster_lrt.md)
- `pool_cluster_chisq.R` - Chi-square pooling implementation:
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  generic + `.default`/`.cluster_fit`/`.cluster_lrt` methods, helpers
  `.pool_effective_n()` (RMSEA N: `N − J` under Wishart, `N` under
  normal), `.pool_chisq_columns()`,
  [`.identify_chisq_col()`](https://marklhc.github.io/clustinvar/reference/dot-identify_chisq_col.md),
  and
  [`print.cluster_fit_pooled()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit_pooled.md)
- `classes.R` - S3 classes (`cluster_fit`, `cluster_fit_pooled`,
  `cluster_lrt`), print/summary methods,
  [`cluster_lavaan_fits()`](https://marklhc.github.io/clustinvar/reference/cluster_lavaan_fits.md),
  [`.is_scaled_estimator()`](https://marklhc.github.io/clustinvar/reference/dot-is_scaled_estimator.md),
  [`.format_cluster_fit_column()`](https://marklhc.github.io/clustinvar/reference/dot-format_cluster_fit_column.md)
- `swain-correction.R` - Small-sample chi-square corrections:
  [`.swain_correction_factor()`](https://marklhc.github.io/clustinvar/reference/dot-swain_correction_factor.md),
  [`.pooled_rmsea()`](https://marklhc.github.io/clustinvar/reference/dot-pooled_rmsea.md),
  [`.swain_rmsea()`](https://marklhc.github.io/clustinvar/reference/dot-swain_rmsea.md),
  [`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md).
  Swain correction ADDS `.swain`-suffixed columns alongside base columns
  (does not overwrite or rename).
- `p-adjust.R` - Multiple testing p-value adjustments (BH method
  default)
- `lavaan-options.R` - Lavaan option handling for fast fits
  ([`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md),
  [`.fast_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-fast_lavaan_options.md))
- `fit-measures.R` - Dynamic fit measure resolution logic
  ([`.default_fit_measures()`](https://marklhc.github.io/clustinvar/reference/dot-default_fit_measures.md),
  [`.detect_chisq_family()`](https://marklhc.github.io/clustinvar/reference/dot-detect_chisq_family.md),
  etc.)
- `cluster-partable.R` - Parameter table preparation for constraint
  levels
  ([`.prepare_cluster_partable()`](https://marklhc.github.io/clustinvar/reference/dot-prepare_cluster_partable.md)).
  Also computes `n_constrained` by counting distinct pooled free
  parameters from reference fit, using saved original `free` values
  before modifications.
- `cluster-fit-moments.R` - Covariance-moment input pipeline
  (`.cluster_fit_moments()`) used by
  [`cluster_fit.default()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  for `sample.cov`/`sample.mean`/`sample.nobs` fits; validates
  per-cluster matrices and aligns means/sizes.
- `cluster-invariance.R` - Exported
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  single entry point plus `print`/`summary` methods; resolves
  `cluster.equal` to configural/metric/scalar and applies cluster
  selection.
- `cluster-metric.R` - Exported
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  distributed metric invariance (MD and profile methods), input
  validation, `print`/`summary`.
- `cluster-scalar.R` - Exported
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  distributed scalar invariance (MD and profile methods),
  `print`/`summary`.
- `metric-profile.R` - Internal metric profile machinery:
  `.metric_score_components()`, `.metric_profile_once()`,
  `.metric_control()`, `.metric_run_profile()`.
- `scalar-profile.R` - Internal scalar profile machinery:
  `.scalar_score_components()`, `.scalar_profile_once()`,
  `.scalar_run_profile()`.
- `data.R` - Package data (`sim_res`, `sim_res_mlr`,
  `ess4_trust_moments`)

## Dependencies

- **Required**: lavaan (core dependency), stats, utils
- **Testing**: testthat \>= 3.0.0, knitr, rmarkdown

## Test Setup

- Uses testthat edition 3
- Tests in `tests/testthat/` directory
- `helper-fixtures.R` provides a lazy, process-local `test_fixture()`
  cache keyed by exact inputs and options; it returns an independent
  copy per retrieval. Shared helpers: `test_demo_data()`,
  `test_demo_reference()`, `test_demo_fit()`, `test_tiny_cluster_fit()`,
  and `test_demo_control` (`iter.max = 250L`, only for non-optimizer
  Demo variants verified against default results). Do not cache
  warning/call-count assertions or mocked code.
- Primary test file: `test-cluster_fit.R` with comprehensive coverage of
  both methods, constraint levels, Swain corrections, p-value
  adjustments, print/summary methods, return_lavaan functionality, and
  cluster LRT
- `test-n_constrained.R` - Tests for pooled df adjustment: correct
  `n_constrained` counts per constraint level, df subtraction in
  pooling, p-value/RMSEA recomputation, backward compatibility with
  `"none"` and plain data frames
- `test-admissibility.R` - Tests for cluster admissibility diagnostics:
  admissible/admissibility_note columns, post-check integration (Check
  6), pooling uses non-missing chi-square/df filter (not admissibility),
  and
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  helper functionality including `admissible = FALSE` parameter
- `test-swain-columns.R` - Tests for Swain column coexistence: base and
  `.swain` columns both present, base columns unchanged, correction
  factor math, p-value adjustment on both, pooling with `use_swain`
  TRUE/FALSE
- `test-wishart.R` - Tests for Wishart default: likelihood attribute,
  N-1 vs N chi-square ratio, Swain `n_minus` coherence, RMSEA with N-1,
  pooling with Wishart, print indicator
- `test-cluster-lrt.R` - Tests for
  [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md):
  basic LRT correctness, nesting auto-detection, Swain correction math
  (Wishart N-1), BH p-value adjustment, Wishart vs Normal comparison,
  estimator/test mismatch guard (incl. positive controls and edge
  cases), `swain_correction=FALSE`, `adjust=NULL`
- `test-review-regressions.R` - Regression tests for every fix from the
  October 2026 review correctness pass (convergence reporting,
  `constraint = "all"`, data-frame observation handling, cluster ID
  handling, pooled RMSEA N, scaling-factor validation, LRT df handling,
  `n_constrained` equality labels, `fit_function_args` NA names)
- `test-cluster-fit-moments.R` - Tests for
  `sample.cov`/`sample.mean`/`sample.nobs` input: named per-cluster
  matrices, mean/size alignment, saturated fits, baseline measures, and
  [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
  compatibility
- `test-cluster-invariance.R` - Tests for
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md):
  configural/metric/scalar dispatch, raw-data and moment input,
  configural-object reuse, cluster selection, and rejection of
  unsupported `cluster.equal` levels
- `test-cluster-metric.R` - Tests for
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md):
  MD ratio estimates and equality test, profile scoring and
  mean-structure refits, cluster selection, and input validation
- `test-cluster-scalar.R` - Tests for
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md):
  MD loading-ratio/intercept-contrast estimates, profile refinement, and
  configural-versus-scalar LR reporting
- Tests use lavaan’s `Demo.twolevel` dataset for MCFA models; the
  metric/scalar/invariance tests use small simulated single-factor data

## S3 Classes

- `cluster_fit` - Per-cluster fit results data frame with attributes
  (constraint, fit_measures, is_scaled, chisq_family, swain_correction,
  adjust, P, n_constrained, lavaan_fits, likelihood). The
  `n_constrained` attribute stores the count of distinct pooled
  within-level free parameters fixed to reference estimates (used for
  pooled df adjustment). The `likelihood` attribute records the lavaan
  `likelihood` option used (defaults to `"wishart"`).
- `cluster_fit_pooled` - One-row pooled result from
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
  with `n_constrained` forwarded as attribute. For constrained fits,
  pooled df equals sum of cluster dfs minus `n_constrained`, and
  p-value/RMSEA are recomputed using adjusted df.
- `cluster_lrt` - Per-cluster LRT results data frame with attributes
  (swain_correction, adjust)
- `cluster_metric` - Distributed metric result: `common` (MD/final
  ratios and uncertainty), `md` (Q, df, p-values, covariance,
  contributions), `profile` (status, trace, LR test after score
  convergence), `diagnostics`, optional `lavaan_fits`
- `cluster_scalar` - Distributed scalar result: `common` (loading ratios
  and intercept contrasts), `md`, `profile`, `trace`, optional
  `lavaan_fits`
- `cluster_invariance` - List with `level`, `method`, `configural`
  (`cluster_fit`), and for metric/scalar `result`
  (`cluster_metric`/`cluster_scalar`); `print`/`summary` methods

## Recent Changes (Post-PR \#16 review)

- [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  selects raw and moment inputs before fitting and adjustment; reused
  configural fits retain their original adjustments.
- Fresh raw MLMVS configural fits carry named `test_components` without
  needing to retain lavaan objects, enabling experimental Satterthwaite
  pooling for eligible inputs.
- Metric/scalar profiles share an LR roundoff policy and a
  Kronecker-free covariance-information calculation. Baseline fits are
  skipped when conditional fits are not returned.
- Raw and scaled Swain statistics use their own df. Moment fits populate
  both diagnostic columns when inadmissible.

## Recent Changes (November 2026 - First-Class FIML Satorra–Bentler Test)

1.  **`cluster_fit(..., test = "fiml.sb")`**: SB-FIML is a first-class
    per-cluster test for raw-data and fitted-lavaan input. Per-cluster
    fits use `test = "standard"`;
    [`fiml_sb()`](https://marklhc.github.io/clustinvar/reference/fiml_sb.md)
    (R/fiml-sb.R) then supplies the reported statistic. Required
    settings are forced (`ML`, `missing = "ml"`,
    `likelihood = "normal"`, meanstructure, saturated H1); conflicting
    user options stop with clear errors. Covariance-moment input and
    `constraint = "all"` are rejected up front.
2.  **Columns**: raw ML `chisq`/`pvalue` are preserved; SB-FIML
    statistics live under their own names (`chisq.sb.fiml`,
    `pvalue.sb.fiml`, `df`, `c.sb.fiml`, Swain columns
    `chisq.sb.fiml.swain`/`pvalue.sb.fiml.swain`/`c.swain`,
    `rmsea.sb.fiml`). No generic
    [`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md)
    on the SB family (no double correction). BH adjustment covers SB
    p-values; `chisq_family` maps the SB-FIML family.
3.  **Failure handling**:
    [`fiml_sb()`](https://marklhc.github.io/clustinvar/reference/fiml_sb.md)
    per-cluster failures (forced convergence, gradients, H1 EM warnings,
    bounds) become inadmissible rows with `admissibility_note` messages,
    not package errors. Westhoff: 103/113 finite, 88 admissible, 7
    rejected.
4.  **Pooling/filtering**:
    `pool_cluster_chisq(..., chisq_col = "chisq.sb.fiml", use_swain = TRUE)`
    sums available Swain-corrected statistics (sum_adjusted rule);
    pooled RMSEA uses the same multigroup convention as other families
    (J contributors, total retained N under normal likelihood; Westhoff:
    .1235 raw / .1213 Swain, 103 clusters, df 206, N 9,961). Per-cluster
    RMSEA is single-group with retained `n_j`.
    [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
    recognizes `rmsea.sb.fiml`/`rmsea.sb.fiml.swain` and SB p-value
    columns.
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)/[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)/moment
    paths reject SB-FIML provenance.
5.  **Tests**: `tests/testthat/test-cluster-fit-fiml-sb.R` (equivalence
    vs manual
    [`fiml_sb()`](https://marklhc.github.io/clustinvar/reference/fiml_sb.md),
    pooled sum_adjusted + RMSEA convention pins, double-Swain guard,
    failure-mode inadmissibility, rejections, BH adjustment, backward
    compatibility). Full suite: 1,870 pass, 0 fail.
    `R CMD check --no-manual`: Status OK.
6.  **Vignette**: `vignettes/example-esm.Rmd` sensitivity section now
    uses the first-class path (`cluster_fit(test = "fiml.sb")` +
    `pool_cluster_chisq(chisq_col = "chisq.sb.fiml")`), kept
    `eval = FALSE` with archived MLR sections separate.

## Recent Changes (November 2026 - Robust Estimator Support for Separate-Cluster Invariance)

1.  **Robust configural fitting**:
    [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
    gains `estimator` (`"MLM"`, `"MLR"`, `"MLMV"`, `"MLMVS"`) and
    `likelihood` controls. Robust aliases default to normal likelihood;
    ordinary ML stays Wishart-only. Raw configural fits store lavaan
    raw/scaled statistics, provenance, and a per-cluster `robust_test`
    attribute.
2.  **Approximate configural omnibus**:
    `cluster_invariance()$configural_test` sums independent per-cluster
    corrected statistics and reported dfs for a supported homogeneous
    robust cohort. It is not a joint multigroup test; it requires unique
    IDs, admissible fits, and verified continuous/listwise ML
    provenance, and returns unavailable for unsupported/mixed provenance
    or malformed test records. Saturated `(0, 0)` blocks contribute
    zero.
3.  **Robust metric/scalar MD**:
    [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)/[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
    accept robust aliases with `method = "md"`, using the complete
    robust parameter covariance from `lavInspect(fit, "vcov")`
    (including loading-intercept cross-blocks for scalar). Q is an
    asymptotic Wald/MD test; no configural scaling, shift, Swain, or BH
    adjustment is applied. The profile method remains ordinary-ML
    Wishart only.
4.  **Shared inspector**: `.metric_collect()` and
    `.md_covariance_mode()` in `R/cluster-metric.R` replace
    [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)’s
    call to the public metric estimator, separating structural checks
    from estimation.
5.  **Pooling guard**:
    [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    rejects scaled pooling for `scaled.shifted`/`mean.var.adjusted`
    tests identified by provenance, `robust_test` metadata, or retained
    lavaan options and directs users to `configural_test` or explicit
    unscaled pooling. Genuinely provenance-free legacy objects retain
    backward-compatible pooling.
6.  **Review fixes**: the no-fit configural fallback now requires stored
    provenance to name the expected robust test family (no relabeling
    from column names);
    [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
    aligns the `robust_test` attribute; explicit
    `swain_correction = TRUE` on reused robust objects errors.
7.  **Probes**: lavaan 0.7.3; MLM → satorra.bentler, MLR →
    yuan.bentler.mplus, MLMV → scaled.shifted, MLMVS →
    mean.var.adjusted; MLM/MLMV/MLMVS use `robust.sem` + expected
    information, MLR uses `robust.huber.white` + observed information.
    All expose usable `vcov`.
8.  **Tests**: `test-robust-invariance.R` covers direct-lavaan
    configural agreement (raw/scaled columns and scaling factors),
    omnibus sums, saturated/invalid blocks, MLMVS fractional df,
    mixed-family diagnostics, selection/filter metadata alignment,
    retained-fit reuse, profile rejection, independent metric/scalar
    Wald reconstructions (including shifted scalar), cross-block
    sensitivity, correction-independence, robust-vs-model covariance
    contrast, pooling guards, moment rejection, and ordinary-ML
    regression.

## Recent Changes (November 2026 - PR \#14: Separate-Cluster Invariance)

1.  **[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
    entry point**: One call runs configural, metric, or scalar analysis
    via `cluster.equal` (`"none"`/`character(0)`, `"loadings"`,
    `c("loadings", "intercepts")`); accepts raw data, moment input, or a
    configural
    [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
    object, and supports `clusters` selection.
2.  **[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)**:
    Distributed metric invariance from independent configural fits.
    `"md"` uses complete delta-method covariances and a Wald equality
    test with `(P-1)(J-1)` df; `"profile"` refits clusters conditionally
    with damped expected-information scoring and reports an LR test only
    after score convergence.
3.  **[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)**:
    Distributed scalar invariance for common loading ratios and
    marker-identified intercept contrasts; cluster-specific factor
    means/variances remain free; same MD/profile machinery.
4.  **Covariance-moment input**:
    [`cluster_fit.default()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
    now accepts lavaan-style `sample.cov`/`sample.mean`/`sample.nobs`
    (single or named per-cluster), with alignment, baseline fit
    measures, and
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    support;
    [`cluster_fit.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.cluster_fit.md)
    errors with guidance.
5.  **New files**: `cluster-invariance.R`, `cluster-metric.R`,
    `cluster-scalar.R`, `metric-profile.R`, `scalar-profile.R`,
    `cluster-fit-moments.R`; new exported classes and print/summary
    methods.
6.  **Data**: Added `ess4_trust_moments` (28-country ESS Round 4
    political-trust moments) and the metric/scalar invariance vignette.
7.  **Tests**: Added `test-cluster-fit-moments.R`,
    `test-cluster-invariance.R`, `test-cluster-metric.R`,
    `test-cluster-scalar.R`. Full suite passes (warnings only).

## Code Quality Improvements (August 2026 - Complete)

All 11 issues from the code review have been resolved:

1.  ✅ **Removed dead code in `cluster-lrt.R`**:

    - Removed unused `c_swain_r` and `c_swain_u` variables from
      [`.apply_swain_to_lrt()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_to_lrt.md)
    - Removed unreachable `.swain` suffix checks in `.get_df_from_fit()`
      and `.get_df_column()`

2.  ✅ **Fixed fragile chi-square column detection**:

    - Created
      [`.identify_chisq_col()`](https://marklhc.github.io/clustinvar/reference/dot-identify_chisq_col.md)
      helper with positive pattern matching and priority ordering
    - Updated
      [`pool_cluster_chisq.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
      and
      [`print.cluster_fit_pooled()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit_pooled.md)
      to use it
    - Now robust to future column additions

3.  ✅ **Simplified conditional logic**: Combined duplicate
    NULL/try-error checks into single condition in main loop

4.  ✅ **Extracted
    [`.is_scaled_estimator()`](https://marklhc.github.io/clustinvar/reference/dot-is_scaled_estimator.md)
    helper**:

    - Removed duplicated `robust_tests` vector and detection logic
    - Updated
      [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
      and
      [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
      to use it

5.  ✅ **Improved `%||%` definition**: Made conditional to avoid
    shadowing base R 4.4.0+ operator

6.  ✅ **Removed unnecessary `na.rm = TRUE`**: Cleaned up
    [`pool_cluster_chisq.cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)

7.  ✅ **Simplified `n_total` assignment**: Removed unnecessary
    [`ifelse()`](https://rdrr.io/r/base/ifelse.html) wrapper

8.  ✅ **Minor style improvements**: Cleaner variable removal in
    `swain_info` handling

All tests pass without modification. See
CODE_REVIEW_IMPLEMENTATION_SUMMARY.md for details.

## Recent Changes (October 2026 - Review Correctness Pass, PR \#7)

1.  **Package-wide correctness pass**: ~20 issues found in a full
    package review were fixed (net code reduction across all R files).
    See the “Correctness and maintenance” section of `NEWS.md` for the
    full list. Highlights:
    - Nonconverged fits are no longer forced to report convergence;
      failed clusters retain named `NULL` entries in `return_lavaan`
      results, and constrained fits require a converged reference.
    - `constraint = "all"` correctly fixes within-level covariance
      parameters (implied fit) while retaining cluster-specific observed
      means.
    - [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
      uses the observations in `x` (even when a pre-fitted reference
      came from another dataset), warns and excludes missing cluster
      IDs, preserves row alignment under missing-data filtering, and `n`
      reports the sample size lavaan actually retained.
    - [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
      returns original cluster IDs and excludes between-only variables
      from within-level fits; multiple-group references give a clear
      error.
    - Pooled scaled RMSEA no longer divides by the scaling factor twice;
      effective N is `N − J` under Wishart, `N` under normal
      (`.pool_effective_n()`).
    - LRT data-compatibility checks, stored-df fallback, positive
      difference df correction (incl. saturated larger model), and
      pooled constrained LRT df adjustment for the difference in reused
      parameter counts.
    - Equality-labeled reference parameters counted once in
      `n_constrained`; missing admissibility values no longer create
      `NA` rows in
      [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md).
    - `utils` added to DESCRIPTION Imports; package Description
      rewritten.
2.  **[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    estimator guard**:
    [`.lrt_estimator_signature()`](https://marklhc.github.io/clustinvar/reference/dot-lrt_estimator_signature.md)
    compares the original `estimator.orig` and robust `test` options of
    both fits (not just the scaled/unscaled flag); mismatches are
    rejected with a clear error instead of uninterpretable `NA` rows.
3.  **Scaling-factor validation**: `.valid_scaling_factor()` added; a
    converged fit with an invalid (non-finite/non-positive) robust
    scaling factor is reported specifically in the admissibility
    diagnostics, and saturated robust models retain base statistics.
    Invalid Swain inputs return `NA` without numerical warnings.
4.  **`fit_function_args` with `NA` names** is rejected with the
    documented error instead of an opaque
    `missing value where TRUE/FALSE needed`.
5.  **Performance/simplification**: column-wise result assembly,
    precomputed LRT cluster matching, removal of redundant data copies,
    baseline fits, and fallback fits;
    `.get_df_from_fit()`/`.get_df_column()` helpers removed.
6.  **Tests**: new `test-review-regressions.R` (one regression test per
    fixed issue) plus LRT guard positive controls and edge cases in
    `test-cluster-lrt.R`. Suite: 416 passing, 0 failures.
7.  **Docs**: README output example updated for fit-failure notes;
    vignettes revised (approximate chi-square inference vs Wishart
    covariance scaling, corrected robust/pooled RMSEA formulas,
    documented sirt fields in the alignment vignette).

## Recent Changes (August 2026 - Admissibility Diagnostics)

1.  Added
    [`.cluster_admissibility()`](https://marklhc.github.io/clustinvar/reference/dot-cluster_admissibility.md)
    function to evaluate cluster fit structural validity, returning
    `admissible` (logical) and `admissibility_note` (character) columns
2.  Extended
    [`.fit_one_cluster()`](https://marklhc.github.io/clustinvar/reference/dot-fit_one_cluster.md)
    to propagate admissibility info through early-return paths (small
    cluster, H1 fit failed, fit failed, fitMeasures failed)
3.  [`pool_cluster_chisq.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    filters by non-missing chi-square/df before pooling (does not
    exclude inadmissible clusters); for Swain-corrected results, checks
    whichever chi-square column exists (`.swain` or base). Helper
    `.poolable_cluster_rows()` was removed as part of this reversion.
4.  Added exported helper with optional RMSEA/p-value cutoffs and
    verbose output; renamed from `filter_valid_clusters()` to
    [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
    with `admissible = TRUE` parameter (set `FALSE` to skip
    admissibility filter)
5.  Integrated lavaan’s `post.check` as Check 6 in
    [`.cluster_admissibility()`](https://marklhc.github.io/clustinvar/reference/dot-cluster_admissibility.md)
    — clusters with negative variances or Heywood cases are marked
    inadmissible; wrapped in
    [`suppressWarnings()`](https://rdrr.io/r/base/warning.html) since
    lavaan prints diagnostic warnings for post-check failures
6.  Fixed bug where post-check was never caught:
    `lavInspect("post.check")` returns a scalar TRUE/FALSE, but old code
    used `names(postcheck)[postcheck]` which always failed because the
    scalar has no names; corrected to test `!isTRUE(postcheck)` directly
7.  Updated
    [`.reorder_pval_adj_columns()`](https://marklhc.github.io/clustinvar/reference/dot-reorder_pval_adj_columns.md)
    to place diagnostic columns (`admissible`, `admissibility_note`) at
    end alongside `note`
8.  Added “Cluster Admissibility and Filtering” section to technical
    vignette explaining admissibility vs model fit concepts

## Recent Changes (August 2026 - Pooling Reversion)

1.  Reverted
    [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    to filter by non-missing chi-square/df instead of admissibility:
    removed `.poolable_cluster_rows()` helper and updated `cluster_fit`
    method to check whichever chi-square column exists (`.swain` or
    base), since Swain-corrected results may only have `.swain` columns
2.  Updated technical vignette section on pooling/admissibility to
    reflect that inadmissible clusters with valid chi-square/df are
    included in pooling
3.  Updated test assertions and data used for admissibility tests

## Recent Changes (September 2026 - chisq_col + Wishart Omnibus)

1.  **[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    gains `chisq_col` parameter**: Explicitly select the base chi-square
    column to pool: `"chisq"` (unscaled / (N−1) Wishart omnibus) or
    `"chisq.scaled"` (robust MLR omnibus). Default `NULL` auto-detects
    (backward compatible).
2.  **`chisq.swain` stored when scaled family is active**: When the raw
    `"chisq"` and `"df"` columns are also present,
    [`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md)
    corrects them using raw df rather than the active family’s `c.swain`
    factor (which uses scaled df). This enables
    `pool_cluster_chisq(cfg, chisq_col = "chisq")` to pool the raw
    family under the fitted likelihood convention.

## Recent Changes (September 2026 - RMSEA Fix + LRT Tests)

1.  **Fixed robust RMSEA formula in
    [`.swain_rmsea()`](https://marklhc.github.io/clustinvar/reference/dot-swain_rmsea.md)**:
    The formula was dividing by `c_hat` twice (once because
    `chisq.scaled = chisq/c_hat`, and again in the formula). Correct
    formula matches lavaan’s `rmsea.robust`:
    `sqrt(max(0, (chi2 - df*c_hat) / (df*N_eff)))` where `chi2` is the
    unscaled chi-square. Also fixed the robust block in
    [`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md)
    to multiply `chisq_swain_vec` by `c_hat` to recover the unscaled
    chi-square before passing to
    [`.swain_rmsea()`](https://marklhc.github.io/clustinvar/reference/dot-swain_rmsea.md).
2.  **Added `test-cluster-lrt.R`**: 10 tests, 48 assertions covering
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    — basic correctness, nesting auto-detection, Swain math (Wishart
    N-1), BH adjustment, Wishart vs Normal, likelihood mismatch guard,
    `swain_correction=FALSE`, `adjust=NULL`.

## Recent Changes (September 2026 - Wishart Default)

1.  **Default `likelihood` is now `"wishart"` (N−1 chi-square)**:
    [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
    now passes `likelihood = "wishart"` to the per-cluster lavaan fits
    by default, so lavaan natively reports the (N−1)-based chi-square —
    the correct reference distribution for testing a single cluster’s
    covariance structure. Pass `likelihood = "normal"` via `...` to
    restore the previous N-based behavior.
2.  **Swain correction is coherent with the Wishart reference**:
    [`.swain_correction_factor()`](https://marklhc.github.io/clustinvar/reference/dot-swain_correction_factor.md),
    [`.swain_rmsea()`](https://marklhc.github.io/clustinvar/reference/dot-swain_rmsea.md),
    and
    [`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md)
    gained an `n_minus` argument; when the fits use the Wishart
    likelihood the effective sample size is (n_j − 1) instead of n_j.
3.  **`cluster_fit` object stores a `likelihood` attribute**:
    [`new_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/new_cluster_fit.md)
    records the `likelihood` option used, and
    [`print.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit.md)
    appends `", likelihood = wishart (N-1)"` to the header when the
    Wishart likelihood is active.
4.  **Documentation**: Added a “Behavior change” entry to `NEWS.md`,
    documented the Wishart default in `man/cluster_fit.Rd` (via
    roxygen), and added notes to both vignettes.

## Recent Changes (September 2026 - Maintenance Pass)

1.  **Fixed Swain correction to preserve base columns**:
    [`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md)
    now ADDS `.swain`-suffixed columns alongside the base columns
    instead of overwriting and renaming them. Both `chisq` and
    `chisq.swain` (etc.) now coexist in the result. This matches the
    documented behavior.
2.  **Fixed
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    Swain documentation**: Roxygen now correctly states the formula as
    `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)` instead
    of the incorrect `chisq0.swain - chisq1.swain`.
3.  **Fixed
    [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
    documentation**: Documented the full column priority chains for
    RMSEA and p-value thresholds.
4.  **Extracted shared helpers** (`R/cluster-fit-shared.R`):
    [`.resolve_fit_measures()`](https://marklhc.github.io/clustinvar/reference/dot-resolve_fit_measures.md),
    [`.assemble_cluster_results()`](https://marklhc.github.io/clustinvar/reference/dot-assemble_cluster_results.md),
    [`.post_process_cluster_results()`](https://marklhc.github.io/clustinvar/reference/dot-post_process_cluster_results.md)
    eliminate ~50 lines of duplication between
    [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
    and
    [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
5.  **Pre-split cluster data**: Replaced O(n\*J)
    [`which()`](https://rdrr.io/r/base/which.html) scans with O(n+J)
    [`split()`](https://rdrr.io/r/base/split.html)-based approach in
    both `cluster_fit` methods.
6.  **Fixed `fitMeasures()` edge case**:
    [`.fit_one_cluster()`](https://marklhc.github.io/clustinvar/reference/dot-fit_one_cluster.md)
    now normalizes `fitMeasures` output to a proper named numeric
    vector, preventing crashes when lavaan silently drops unavailable
    measures.
7.  **Fixed `rotation.args` deprecation warning**: Excluded deprecated
    `rotation.args` from
    [`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md)
    pass-through (inert since cluster fits always use
    `rotation = "none"`).
8.  **Added `test-swain-columns.R`**: 22 new assertions verifying column
    coexistence, base column preservation, correction math, p-adj on
    both columns, and pooling behavior.
9.  **Updated `.gitignore` and `.Rbuildignore`**: Excluded working docs
    and vignette build artifacts.

## Recent Changes (August 2026 - Latest)

1.  Added pooled df adjustment for constrained models:
    [`pool_cluster_chisq.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    now subtracts `n_constrained` from pooled df, and recomputes p-value
    and RMSEA using adjusted df
2.  Added `n_constrained` attribute to `cluster_fit` objects, computed
    in
    [`.prepare_cluster_partable()`](https://marklhc.github.io/clustinvar/reference/dot-prepare_cluster_partable.md)
    by counting distinct pooled free parameters fixed to reference
    estimates
3.  Fixed bug in
    [`.prepare_cluster_partable()`](https://marklhc.github.io/clustinvar/reference/dot-prepare_cluster_partable.md):
    saved original `pta$free` as `orig_free` before modifications, so
    constrained parameter counts use correct values instead of returning
    0 after parameters were zeroed out
4.  Updated vignettes to document pooled df adjustment: added detailed
    section in technical vignette with formulas and constraint-level
    table; added practical example comparing configural vs metric
    pooling
5.  Added `test-n_constrained.R` with comprehensive coverage of the df
    correction feature

## Recent Changes (August 2026 - Earlier)

1.  Added
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    function for cluster-level likelihood ratio tests with
    auto-detection of nesting order, Swain corrections, and BH p-value
    adjustments
2.  Added pooled RMSEA to
    [`pool_cluster_chisq.default()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    results (`rmsea` column)
3.  Fixed numeric cluster ID bug in
    [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
    where list indexing failed due to type mismatch between numeric
    cluster IDs and character-named lavaan fit lists

## Older Changes (July 2026)

1.  Removed dead code `.prepare_within_partable()` from
    cluster-partable.R
2.  Added EFA rotation speed optimization (`rotation = "none"` in fast
    options)
3.  Improved small cluster note message to explain singular covariance
    matrix issue
4.  Added `return_lavaan` parameter to store per-cluster lavaan objects
    as attribute
