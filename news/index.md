# Changelog

## clustinvar 0.1.0.9000 (development version)

- `profile_e20 = TRUE` adds experimental same-cohort metric–configural
  and scalar–metric e20 diagnostics for eligible MLM Wishart profiles.
  The differences are signed and have nominal chi-square tails only for
  nonnegative values; they are not likelihood-ratio tests and do not
  change standard inference. Scalar e20 extrapolates to mean
  restrictions.
- Verified metric and scalar e20 profiles also report descriptive
  absolute robust RMSEA and, with `cfi_robust = TRUE`, absolute robust
  CFI. Both use the corrected target on the raw Wishart scale and the
  unchanged joint MLM trace. Only CFI uses the uncorrected same-case
  independence baseline.
- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  and the configural stage of
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  accept `small_sample_correction = "yuan2017"` for eligible raw-data
  MLM Wishart fits. The Yuan, Yang, and Jiang `e20` adjustment adds
  local Satorra–Bentler chi-square and nominal p-value columns.
- `cluster_fit(test = "fiml.sb")` now also supports Yuan 2017 e20 for
  eligible complete retained data. Incomplete retained data get `NA`
  with a reason; the base test is unchanged. Corrected p-values receive
  the usual cross-cluster adjustment. No corrected fit indices are
  available for the SB-FIML e20 family.
- Eligible Yuan 2017 fits can also report opt-in scaled and robust RMSEA
  and CFI sensitivity diagnostics through `fit_measures`. CFI uses a
  separately corrected same-case independence fit. The local indices
  themselves are not pooled and do not affect the base results or
  cutoffs.
- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  can pool the verified per-cluster Yuan 2017 e20 statistics
  (`chisq_col = "chisq.scaled.yuan2017"` or `"chisq.sb.fiml.yuan2017"`,
  `use_swain = FALSE`) by direct summation with a nominal, exploratory
  reference tail. Unavailable corrections are omitted and reported;
  clusters outside the Table 2 calibration ranges are flagged as
  extrapolations. Pooled scaled CFI/TLI and ordinary robust indices are
  withheld; Wishart MLM pooling supports experimental target-only
  robust-plus-Yuan2017 RMSEA, CFI, and TLI indices, and no pooled RMSEA
  interval is validated.

## clustinvar 0.1.0

### lavaan compatibility

- Supports lavaan 0.7-4. Robust LRTs select the common scaled test by
  name so auxiliary Browne residual tests cannot change which difference
  test is used. Explicit Browne selections must match in role. Legacy
  pooled RMSEA intervals require evidence that any Browne test was
  auxiliary. Undefined robust LRTs are reported as unavailable when
  lavaan falls back to an unscaled test. Cluster-level sampling weights
  are explicitly rejected, MI pooling uses ordinary indices even when
  scaled indices are present, and unavailable categorical robust fit
  indices no longer discard base fit statistics.

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  reconciles dotted and snake-case lavaan arguments before applying
  overrides. Long-panel preprocessing, casewise references, external
  backends, and data-defined parameters are rejected explicitly;
  ordinary wide repeated-measures CFA remains supported. Custom fitters
  can consume their own declared `panel` and `backend` arguments without
  bypassing checks on the lavaan fit they return.

- The ESM vignette uses native lavaan alignment when available in 0.7-4,
  with a `sirt` fallback for 0.7-3.

### Measurement invariance

- [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  and metric
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  profiles support continuous, unweighted listwise MLM fits with Wishart
  likelihood. The joint trace is calculated from the exact retained
  cases and distributed fits, without multigroup refits. The
  Satorra-Bentler configural-versus-metric difference test is reported
  separately from the unscaled profile LR, whose MLM tail areas are
  nominal. The robust metric endpoint matches lavaan’s sample-size
  optimization weights while reporting the Wishart discrepancy with
  sample-size-minus-one weights. The same robust endpoint reports robust
  metric RMSEA and robust RMSEA-D point estimates with Wishart
  normalization. `metric_rmsea_swain = TRUE` adds a separate
  experimental Swain-adjusted absolute robust metric RMSEA; it does not
  adjust RMSEA-D or inference. The profile uncertainty remains
  model-based.

- [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  and scalar
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  profiles also support continuous, unweighted listwise MLM with Wishart
  likelihood. Distributed traces from the full empirical mean–covariance
  Gamma provide separate Satorra-Bentler tests and robust RMSEA-D
  estimates against configural and an internal distributed metric
  endpoint, plus absolute robust scalar RMSEA. No multigroup refits are
  required. If scalar MD covariance is unavailable, median configural
  coordinates start the profile without dropping clusters or reporting
  MD inference. The unscaled scalar-versus-configural LR has nominal
  tail areas under MLM. `scalar_rmsea_swain = TRUE` reports a separate
  experimental absolute robust RMSEA estimate, extrapolating Swain’s
  covariance-only algebra to scalar mean restrictions without scalar
  simulation validation. The default indices, RMSEA-D, and tests are
  unchanged.

- Metric and scalar MLM Wishart profiles optionally report absolute
  robust CFI (`cfi_robust = TRUE`) and experimental target-only Swain
  CFI (`cfi_robust_swain = TRUE`, which also requests robust CFI). The
  two estimates share an analytic same-case independence baseline and
  its empirical trace, without additional fits. The Swain estimate is
  independent of the RMSEA and configural Swain switches and
  extrapolates to scalar mean restrictions without scalar validation.
  Baseline failures affect only CFI; a failed nested comparison does not
  suppress verified absolute fit indices. Metric fit indices also report
  a stable `vs_configural` comparison entry, and the print methods show
  requested CFI estimates or their unavailability.

- [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  and
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  support minimum-distance tests from retained normal-likelihood MLR
  FIML configural fits with the default Huber–White covariance. This
  does not enable fresh FIML fitting or a configural omnibus test in
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md).

- [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  accepts `swain_correction = TRUE` for fresh robust configural fits
  (MLM, MLR, MLMV, and MLMVS). This opt-in sensitivity analysis adds
  per-cluster diagnostics using the
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  heuristic without changing the configural omnibus or invariance tests.

- [`anova()`](https://rdrr.io/r/stats/anova.html) compares nested
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  results using unrounded ML Wishart profile discrepancies. Compare
  metric and scalar models directly to test the added intercept
  constraints, or include the configural model for sequential tests.

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  supports reference-based scalar constraints: `"intercepts"` fixes
  loadings and observed intercepts while allowing local factor means;
  `"lv.means"` also fixes the factor means. Two-level references supply
  between-level intercepts and align factor means using a shared marker.
  Locally unidentified scalar fits do not report fit statistics. Pooled
  inference is unavailable for `"intercepts"` and for `"lv.means"` with
  explicit reference equality or inequality constraints.

### Pooling and fit diagnostics

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  offers experimental `rmsea.robust.swain` and `cfi.robust.swain` for
  supported pure-scaling configural fits when a Swain-corrected target
  is pooled. Both adjust only the target statistic; CFI uses the
  uncorrected robust baseline over the same clusters. These opt-in
  descriptive indices do not change defaults or omnibus inference.

- Swain-corrected absolute-fit pooling retains verified saturated
  configural ordinary-ML fits as zero contributions and reports their
  cluster IDs. They count toward pooled RMSEA and can contribute
  matching baselines to CFI/TLI. Printed MLMVS fits identify the
  fractional-df Swain calculation as a heuristic.

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  optionally reports multigroup RMSEA-D for verified unscaled,
  uncorrected ML comparisons without reused reference estimates
  (`fit_indices = "rmsea.diff.multigroup"`). The existing LRT `rmsea`
  and omnibus inference are unchanged. LRT projections retain cluster
  IDs for later selection and pooling.

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  records the statistic actually pooled and any Swain fallback without
  changing fallback rules. Pooled LRT RMSEA now requires finite positive
  sample sizes for every contributor and is labeled as an LRT
  difference. Printed ordinary scaled CFI/TLI are distinguished from
  robust indices, and constrained scaled p-values are labeled nominal.

- Column projections of `cluster_lrt` results retain the likelihood and
  constraint adjustment used for pooling. Legacy pooling leaves omnibus
  inference unchanged when a malformed sample-size column makes RMSEA
  unavailable. Swain omission diagnostics report both invalid and
  unavailable corrections and use retained cluster IDs after
  `cluster_fit` column selection.

### Small-sample corrections

- `"yuan"` and `"yuan2015"` select Yuan, Tian & Yanagihara (2015) and
  add `.yuan2015` chi-square, p-value, and available RMSEA columns for
  verified ML-family fits, including heuristic scaled tests and
  retained-N sensitivities for incomplete FIML and SB-FIML. Small
  retained samples (`N < max(50, 2*p)`) and `p < 6` trigger one warning
  and row notes, without discarding the correction. Swain remains the
  default for ordinary ML; invariance inference is unchanged.
- Converged, verified covariance-only fits that are structurally
  inadmissible now receive Yuan 2015 corrections with an extrapolation
  note. The study excluded these fits, so its calibration evidence does
  not validate this extension. Structural admissibility and
  metric/scalar eligibility are unchanged.
- Pool Yuan 2015 with `use_swain = FALSE` and
  `chisq_col = "chisq.yuan2015"`, `"chisq.scaled.yuan2015"`, or
  `"chisq.sb.fiml.yuan2015"`. Eligible results provide pooled RMSEA,
  approximate intervals, or experimental robust indices; pooled tails
  are nominal. Pooling includes finite verified statistics from
  structurally inadmissible fits, records their IDs in
  `yuan2015_inadmissible`, and prints an extrapolation note.
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  still drops such rows by default and prioritizes corrected p-values
  and RMSEA and no longer has a `p_value_family` argument.
  `configural_diagnostics = "yuan"` or `"yuan2015"` exposes stored 2015
  diagnostics without changing estimation in
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  and
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md).
- Swain- and Yuan 2015-corrected robust RMSEA now require finite base
  robust RMSEA and verified pure scaling with unchanged degrees of
  freedom. Shifted and otherwise unsupported tests return `NA` with a
  row diagnostic; corrected ordinary and scaled RMSEA are unchanged.
  Yuan 2015 no longer treats FIML fits as complete when originally
  incomplete rows were dropped.
- Select `"yuan2005"` for the legacy Yuan (2005)/Herzog–Boomsma
  correction and its `.yuan2005` columns. This includes legacy FIML
  sensitivities, approximate pooled RMSEA intervals for eligible
  complete fits, and experimental `cfi.yuan2005`/`tli.yuan2005` against
  uncorrected independence baselines.
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  and
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  use `configural_diagnostics = "yuan2005"` to report stored Yuan 2005
  diagnostics. Unversioned columns and pre-rename saved Yuan results are
  rejected with migration guidance rather than silently interpreted as
  uncorrected output.

### Profile estimation

- `cluster_metric(method = "profile")` supports deterministic alternate
  MD starts via `control$retry_markers`. Retries preserve the
  requested-marker MD test, conditional parameterization, and cluster
  cohort. If MD is unavailable, profiling can start from median
  configural ratios and reports why the MD test is missing. Under
  `admissibility = "allow"`, a variance-only configural failure
  withholds the MD covariance but permits a covariance-free
  alternate-marker median start for the sensitivity profile; MD
  inference stays unavailable.
- Metric profiles can use `admissibility = "allow"` for an unrestricted
  sensitivity analysis with nonpositive variances. Unrelated row and
  post-check failures still block the comparison. Both policies require
  numerically valid, score-converged endpoints. The relaxed LR, variance
  diagnostics, and nominal reference tails are reported separately from
  the regular `profile$likelihood_ratio`.
- Both metric profile policies reject forced convergence and verify the
  configural optimizer gradient before using the configural discrepancy
  in an LR, even when no MD covariance is available.
- If a reusable parameter table errors during a conditional profile fit,
  the fit retries with the original model syntax and warm start.

## clustinvar 0.0.1

### Post-review fixes and improvements

- `cluster_fit(test = "fiml.sb")` now computes per-cluster SB-FIML and
  optional Swain statistics on raw data, preserving raw ML fit measures.
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  can sum the custom statistics descriptively; nested LRTs and
  distributed invariance remain unsupported for this test. A requested
  Swain correction that is unavailable for the selected column warns
  instead of silently pooling the uncorrected statistic, and a partially
  available Swain column reports which clusters leave the cohort. An
  unavailable Swain factor is informational: the SB statistic stays
  valid and the fit stays admissible. Pooling constrained
  (`n_constrained > 0`) SB-FIML results is rejected because reusing
  reference estimates does not give a valid pooled reference df;
  constraint levels that fix no estimated parameter remain poolable. The
  pooled SB-FIML p-value is labeled as a nominal reference tail area,
  not a calibrated joint test, and a scaled or SB-FIML pooled RMSEA is
  labeled as a scaled-statistic RMSEA. `data-raw/sim_fiml_sb_missing.R`
  reports a targeted MCAR/MAR calibration study showing that the
  correction restores nominal rejection under MCAR but drifts under MAR.

- [`fiml_sb()`](https://marklhc.github.io/clustinvar/reference/fiml_sb.md)
  provides a person-level SB-type mean correction from
  expected/structured information for normal ML FIML fits, with an
  optional empirical Swain correction. It does not change pooling or
  invariance tests.

- [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  applies `clusters` before fitting raw or covariance inputs.
  Per-cluster p-values are adjusted over the selected cohort; selecting
  stored fits does not refit them or recompute their adjustments. All
  input modes require at least two clusters.

- Fresh MLMVS configural fits retain the unrounded `test_components`
  needed for experimental Satterthwaite pooling, even with
  `return_lavaan = FALSE`. This does not change `configural_test` or the
  pooling eligibility rules.

- Metric and scalar profile fits report an LR statistic of zero for tiny
  negative differences due to roundoff and give a diagnostic for
  materially negative differences. Profile fitting avoids an explicit
  Kronecker matrix and skips unused baseline fits when conditional fits
  are not returned.

- When both raw and scaled statistics are present, Swain corrections use
  each family’s own df. Inadmissible moment fits now populate `note`.

- Added `sim_res_ordinal`, the bundled ordinal-score robustness summary.
  Schema-2 ordinal checkpoints now require usable results to have
  verified provenance and no recorded error.

### New features (robust separate-cluster invariance)

- [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  gains `estimator` and `likelihood` controls for continuous-data robust
  ML fitting. Supported aliases are `"MLM"`, `"MLR"`, `"MLMV"`, and
  `"MLMVS"`; robust aliases default to the normal likelihood and
  ordinary ML remains Wishart-only. Raw-data configural fits store
  lavaan’s raw and corrected statistics and a `configural_test` element:
  an approximate exploratory sum of independent per-cluster corrected
  statistics and their reported degrees of freedom. MLM/SB and
  MLR/YB-Mplus are mean-matched only (tails may be miscalibrated even
  asymptotically); MLMV and MLMVS are first-two-moment approximations
  under the supported convention, not calibrated p-values or joint
  multigroup tests. All-saturated cohorts are `not_testable`.
- [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  and
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  now support robust estimators with `method = "md"`, using the complete
  delta-method covariance from lavaan’s robust parameter covariance
  (including loading-intercept cross-blocks for scalar). The Q statistic
  is an asymptotic Wald/minimum-distance equality test and is not scaled
  by configural factors, shifts, Swain, or multiple-testing adjustments.
  The profile method remains ordinary-ML Wishart only and rejects robust
  input with guidance to use `method = "md"`.
- Robust fitting requires raw continuous data with listwise handling;
  covariance moments alone cannot identify a robust covariance and are
  rejected.
- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  now rejects scaled pooling for `"MLMV"`/`"MLMVS"` provenance
  (including retained `robust_test` metadata or lavaan fit options)
  because MLMV’s shift prevents raw-T recovery by multiplication,
  whereas MLMVS is unshifted but legacy df-weighted rescaling does not
  generally preserve its mean/variance match. Explicit raw pooling is
  not robust-scaled; set `use_swain = FALSE` to use the uncorrected raw
  statistic. Genuinely provenance-free legacy objects keep
  backward-compatible pooling.
- The no-fit configural omnibus now verifies the stored provenance’s
  robust test family instead of inferring it from the estimator alias.
  It rejects duplicate IDs, malformed test records,
  unsupported/inadmissible fits, and only aggregates when all selected
  fits have verified continuous, listwise robust-ML provenance.
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  keeps the `robust_test` attribute aligned with retained clusters.
- Retained fit options/structure take precedence over metadata,
  including for explicit reuse settings. Measurement invariance rejects
  `std.ov = TRUE`; robust inference verifies effective ML,
  continuous/listwise, unweighted, single-group/single-level, unbounded
  fits. Legacy no-fit robust objects with unverifiable structural
  provenance return unavailable. MLMV requires shift metadata or a
  retained fit. MD validates covariance dimensions, free-index
  alignment, finiteness and symmetry before transformation; formulas are
  unchanged.

### Experimental global Satterthwaite pooling

- `pool_cluster_chisq(..., pooling = "satterthwaite", use_swain = FALSE)`
  adds an opt-in global moment-matched test for independently fitted,
  configural ML/MLMVS clusters. It sums raw discrepancies and their
  first/second trace moments, then uses the resulting global scale and
  fractional reference df. The default `pooling = "legacy"` is
  unchanged. This experimental mode requires admissible fits with
  unbounded parameter spaces, complete continuous data, and homogeneous
  unrounded ML/MLMVS components; constrained/reference-reuse, shifted,
  FIML, Swain, LRT, fit-index, and provenance-free cases are
  unsupported. RMSEA is returned as unavailable. The calculation is
  asymptotic and is not established as a generally calibrated
  finite-sample procedure.

### Compatibility

- The minimum required versions are now `R (>= 4.0.0)` and
  `lavaan (>= 0.7-3)`, set from the compatibility matrix for the robust
  (`"MLM"`/`"MLR"`/`"MLMV"`/`"MLMVS"`) estimators and the
  `mean.var.adjusted` (MLMVS) test components.

### New features (separate-cluster invariance entry point)

- New
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  fits measurement-invariance models separately within each cluster,
  without a pooled reference or multilevel fit, as an alternative to
  joint multigroup lavaan estimation. The `cluster.equal` argument uses
  the names of lavaan’s `group.equal` values but is interpreted by this
  package: `character(0)`/`"none"` for configural, `"loadings"` for
  metric, and `c("loadings", "intercepts")` for scalar, estimated
  through
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)/[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md).
  Raw-data input fits each cluster directly with a mean structure (no
  preliminary pooled CFA); moment input (`sample.cov`, `sample.mean`,
  `sample.nobs`) reuses the covariance-input pipeline. A configural
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  object is also accepted. Additional `cluster.equal` levels, such as
  `"residuals"`, are rejected until dedicated distributed estimators
  exist.
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  accepts `clusters` to select cluster IDs before the configural early
  return; at least two selected clusters are required.
- Calling
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  on an existing `cluster_fit` object now errors with guidance to use
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  or
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md).

### New features (distributed metric invariance)

- New
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  estimates common single-factor loading ratios from independent
  configural fits. It propagates the full loading covariance through the
  ratio Jacobian and reports the asymptotic equality-test statistic
  separately from existing pooled LRTs. The profile method independently
  refits conditional cluster models and uses damped expected-information
  scoring; LR inference is reported only after score convergence.

### New features (covariance-input cluster fitting)

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  now accepts lavaan-style `sample.cov`, `sample.mean`, and
  `sample.nobs` inputs for single- or multiple-cluster configural CFA
  fits. Named covariance lists set the cluster IDs and align named means
  and sample sizes. The method retains standard-ML Wishart provenance,
  supports baseline fit measures and Swain corrections, and marks valid
  saturated fits admissible.
  [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
  can compare covariance-input fits when their sufficient statistics
  match.

### New features (distributed scalar invariance)

- New
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  estimates common loading ratios and marker-identified intercept
  contrasts across independent configural fits. Its MD method pools
  their complete joint covariance; its profile method independently
  refits clusters and uses damped expected-information scoring.
  Cluster-specific factor means and variances remain free. A
  configural-versus-scalar LR test is reported only after score
  convergence. Supports continuous, complete-data, single-factor
  ordinary ML Wishart fits with a mean structure and stored
  expected-information covariance matrices; this is an asymptotic
  model-based procedure and does not establish finite-sample
  calibration.

### New features (scaled MLR omnibus simulation)

- Added `sim_res_mlr`, a Monte Carlo evaluation of the scaled (MLR /
  Yuan-Bentler Mplus variant) omnibus measurement-invariance procedure —
  the robust analogue of the unscaled `sim_res` archive. The ML
  simulation was not rerun for this study; its eight RMSEA columns were
  separately migrated to the current normalization as documented below.
  It crosses normal/Wishart likelihoods, configural/metric constraints,
  and uncorrected/Swain-corrected statistics, pooled on `chisq.scaled`,
  and also reports configural robust-RMSEA means. Rejection rates
  decrease with larger cluster sizes, but many cells retain inflation
  relative to 0.05: the four base-500 conditions range from 0.0536 to
  0.1092, and the largest observed rate is 0.9888 (Wishart metric,
  `J = 50`, unbalanced base-50). Swain correction lowers but does not
  eliminate the largest inflation (corrected rate 0.8172). The bundled
  run’s source-tree identity and cause of its one incomplete task were
  not captured; see the dataset help.

### New features (cluster selection)

- [`pool_cluster_mi()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_mi.md),
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md),
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md),
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md),
  and
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  accept `clusters` to select exact cluster IDs before their existing
  admissibility, fit-statistic, MI-availability, or estimation filters.
  Numeric and character IDs match after character conversion; repeated
  requests are ignored, unknown IDs error, and result row order is
  preserved. Selecting a subset of constrained pooled fits warns that
  the original reference estimates and df adjustment are kept.

### New features (pooled RMSEA intervals)

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  gains opt-in `rmsea_ci = TRUE` and `conf_level` for approximate
  noncentral-chi-square confidence limits (`rmsea.ci.lower` and
  `rmsea.ci.upper`). Supported only for configural, unscaled,
  uncorrected, standard ML fits with complete continuous data and
  homogeneous fitting provenance. Scaled, Swain-corrected, constrained,
  and provenance-free cases return unavailable limits with a diagnostic;
  `cluster_lrt` requests error because its RMSEA has a different
  normalization. The method is approximate and its limited calibration
  does not establish general finite-sample coverage.

### New features (pooled fit indices, stage D)

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  now computes optional `rmsea.robust`, `cfi.robust`, and `tli.robust`
  indices for the conservative, methodologist-approved configural
  support table. They use raw target and baseline statistics with each
  model’s own overall scaling factors and additive mean-bias terms
  (`c_j * df_j`); robust RMSEA uses the Stage A multigroup normalization
  and Wishart `E = N - J` / normal `E = N`. `rmsea` remains the
  selected-statistic scaled/unscaled index. A truly saturated
  zero-statistic/zero-df block contributes zero bias without an
  estimable factor and remains in the cohort.
- Robust pooling requires effective ML with homogeneous original
  estimator ML/MLM/MLR and one homogeneous supported `satorra.bentler`,
  `yuan.bentler`, or `yuan.bentler.mplus` test, continuous
  complete/listwise data, known homogeneous likelihood, and a known
  configural fit with `n_constrained = 0`. Shifted tests, FIML/other
  missing-data paths, categorical data, constrained or
  incompatible/unknown-provenance fits, and effective robust-plus-Swain
  selection return `NA` with explicit diagnostics. Robust RMSEA does not
  require baseline inputs; robust CFI/TLI require a complete matched
  baseline cohort. These are approximate descriptive indices, not exact
  finite-sample corrections or validated joint multigroup inference.

### New features (pooled fit indices, stage E)

- New exported helper
  [`summarize_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summarize_cluster_fit.md)
  summarizes the distribution of per-cluster fit measures from a
  `cluster_fit` result: one row per measure with `n_total`,
  `n_eligible`, `n_used`, `n_unusable`, `n_inadmissible`, and
  `n_admissibility_unknown` counts, quantiles (`q25`, `median`, `q75`,
  `q90`, `iqr`, `quantile(type = 7)`), and an optional `cutoff` /
  `proportion_at_or_below` (fraction of used values at or below the
  cutoff). `measures = NULL` selects every RMSEA variant column present
  plus `srmr`; explicit names select exactly those columns (RMSEA
  variants are never substituted for one another). `admissible = TRUE`
  (default) restricts eligible rows to explicitly `admissible == TRUE`
  clusters, while the admissibility counts always describe the full
  input. This is a descriptive distribution summary, separate from
  [`summary.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summary.cluster_fit.md),
  which remains unchanged.

### New features (pooled fit indices, stage C)

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  now computes optional pooled fit indices via `fit_indices`: `"cfi"`
  and `"tli"` are calculated from pooled target and baseline totals over
  the same matched cluster IDs (not by averaging per-cluster values),
  with `CFI = 1 - max(T - D, 0) / max(T - D, T0 - D0, 0)` (CFI is 1 when
  the denominator is zero) and `TLI = 1 - ((T - D)/D) / ((T0 - D0)/D0)`
  (TLI is `NA` when a required df or the baseline excess ratio is
  nonpositive/undefined, and is not truncated to \[0, 1\]). With
  `use_swain = TRUE` the target statistics come from the Swain-corrected
  columns and a separate, model-specific baseline Swain factor is
  computed at pooling time from the baseline dfs (the target factor is
  never reused for the baseline). `"srmr.rms"` is a sample-size-weighted
  RMS summary of per-cluster SRMR (`w_j = n_j - 1` under Wishart, `n_j`
  under normal likelihood) computed over its own cohort of clusters with
  finite, nonnegative SRMR values; it is a weighted residual summary,
  not automatically the conventional multilevel SRMR-within, and it
  reports its own cluster count and total weight. The `"rmsea.robust"`,
  `"cfi.robust"`, and `"tli.robust"` names, reserved at this stage, are
  computed by the Stage D support table described above. Pooled results
  carry `fit_index_methods` and `fit_index_notes` attributes describing
  how each index was computed and why unavailable ones are `NA`; the
  pooled print method shows optional indices and these notes. Ordinary
  pooled CFI/TLI require unique cluster IDs and homogeneous
  likelihood/test provenance whenever provenance metadata is available;
  incompatible inputs return `NA` with a diagnostic, and a scaled target
  statistic is never combined with raw baseline statistics.

### New features (pooled fit indices, stage B groundwork)

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  now collects per-cluster baseline chi-square and df statistics
  whenever baseline-relative measures (e.g., `cfi`, `tli`) are
  requested, from the same per-cluster fits — no additional model refits
  are triggered. For robust (scaled) estimators, the baseline scaled
  statistics and baseline scaling factor are collected as well. These
  columns support the pooled CFI/TLI computation described under stage
  C.
- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  results now carry a `"provenance"` attribute capturing the fitting
  identity of each cluster’s effective fit (original estimator, robust
  test family, likelihood convention, missing-data mode, and categorical
  status), retained regardless of `return_lavaan`. A conservative robust
  eligibility guard
  ([`.robust_provenance_guard()`](https://marklhc.github.io/clustinvar/reference/dot-robust_provenance_guard.md))
  verifies that robust pooled indices only combine supported
  multiplicative robust tests on complete, continuous data.

### Behavior change: pooled RMSEA

- Pooled RMSEA now accounts for the number of clusters, following the
  multigroup RMSEA convention. Earlier versions underestimated pooled
  RMSEA when combining multiple clusters. Results for a single cluster
  and RMSEA from
  [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
  are unchanged.
- Pooled RMSEA is `NA` if any included cluster has a missing, nonfinite,
  or nonpositive sample size.
- The eight bundled `sim_res` mean RMSEA columns now use the current
  pooled normalization. They were updated without rerunning the ML
  simulation by exact condition-wise rescaling: `sqrt(J*)` under Wishart
  and `sqrt(J* * (N* - J*) / N*)` under normal likelihood, accounting
  for the historical use of `N* - J*` in both arms. The retained cohort
  is constant within each condition; unbalanced base-20 conditions
  retain only the size-36 half. Test statistics, rejection rates, df,
  and original completion metadata are unchanged. The update script and
  a dataset attribute record provenance.

### Correctness and maintenance

- Nonconverged cluster optimizations are no longer forced to report
  convergence. Failed clusters retain named `NULL` entries when lavaan
  fits are stored; constrained fits require a converged reference.
- `constraint = "all"` fixes covariance parameters for local degrees of
  freedom while retaining cluster-specific observed means.
- Data-frame fits use observations from `x`, including when a pre-fitted
  reference was estimated on another dataset. Missing cluster IDs are
  excluded with a warning, and missing-data filtering preserves row
  alignment. Successful fits report the sample size actually retained by
  lavaan.
- The lavaan method returns original cluster IDs and excludes
  between-only variables from within-level fits. Multiple-group
  references give a clear error.
- Wishart fits recompute the covariance-rescaling default. The original
  estimator is retained, and argument lists merge with `...` taking
  precedence.
- Pooled scaled RMSEA no longer divides by the scaling factor twice. Its
  sample size is `N - J` under Wishart and `N` under normal likelihood;
  plain data frames without likelihood metadata retain `N - J`.
- Robust scaling factors are validated, and saturated robust models
  retain their base statistics. Invalid Swain inputs return `NA` without
  numerical warnings.
- LRTs check data compatibility, use stored degrees of freedom when
  necessary, and correct positive difference df even when the larger
  model is saturated. Pooled constrained LRT df accounts for the
  difference in reused parameter counts.
- Equality-labeled reference parameters are counted once in
  `n_constrained`. Filtering missing admissibility values no longer
  creates `NA` rows.
- Summary methods forward pooling options. Result assembly is
  column-wise, LRT cluster matching is precomputed, and redundant data
  copies, baseline fits, and fallback fits have been removed.
  Log-likelihood is enabled when requested.
- Documentation distinguishes approximate chi-square inference from
  Wishart covariance scaling and corrects the robust and pooled RMSEA
  formulas. The alignment vignette uses the documented sirt output
  fields.
- `fit_function_args` with `NA` names is now rejected with the
  documented error instead of an opaque
  `missing value where TRUE/FALSE needed`.
- A fit that converged but produced an invalid robust scaling factor is
  now reported as such in the cluster diagnostics, rather than only “did
  not converge”.
- [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
  now verifies that the two models used the same estimator and robust
  test (via the original `estimator.orig` and `test` options), not just
  the scaled/unscaled flag. Comparing e.g. an MLR fit with an MLM fit is
  rejected with a clear error instead of yielding uninterpretable `NA`
  rows.

### New features

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  gains a `chisq_col` argument to explicitly select the base chi-square
  column to pool: `"chisq"` (unscaled / ML) or `"chisq.scaled"` (robust
  / MLR). Default `NULL` auto-detects from the `chisq_family` attribute
  (backward compatible). Use `chisq_col = "chisq"` to pool the (N−1)
  Wishart omnibus statistic from a fit that also has `chisq.scaled`
  present.

- When the active chi-square family is `"scaled"` and an unscaled
  `"chisq"` column is also present in the `cluster_fit` results,
  `chisq.swain` (= `chisq * c.swain`), `pvalue.swain`, and `rmsea.swain`
  are now stored alongside the scaled Swain columns. This enables direct
  pooling of the (N−1) Wishart omnibus via
  `pool_cluster_chisq(cfg, chisq_col = "chisq")`.

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  is now an S3 generic. The existing behavior (accepting a fitted
  `lavaan` MCFA object) is available via
  [`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- Added
  [`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  for fitting from raw data with a cluster column, model specification
  or reference fit, and a lavaan fitting function (`cfa`, `sem`,
  `lavaan`, or `efa`).

- Added p-value adjustment across clusters via `adjust` (default
  `"BH"`). Adjusted p-values appear in `.adj` columns. Set
  `adjust = "none"` or `NULL` to disable.

### Behavior change: Default likelihood is now Wishart (N−1)

[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
now defaults to `likelihood = "wishart"`, which makes lavaan report the
(N−1)-based chi-square statistic natively. This is the correct reference
distribution for testing a single cluster’s covariance structure
(Wishart with n_j − 1 degrees of freedom). The Swain small-sample
correction coherently uses (n_j − 1) as the effective sample size under
Wishart.

To restore the previous N-based behavior, pass `likelihood = "normal"`
via `...`:

``` r

cluster_fit(fit, likelihood = "normal")
```

This affects all
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
calls that don’t explicitly set `likelihood`. Pooled chi-square, p-value
adjustments, and RMSEA all operate on the (N−1) values automatically.

Per-cluster robust fits inherit the reference estimator, test, and
information settings, which can differ from a fresh lavaan call’s
defaults. General covariance-model chi-square tests and Swain
corrections remain approximations in finite samples under either
likelihood.

### Breaking changes

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  now returns a `cluster_fit` object (inherits `data.frame`) rather than
  a plain data frame. All standard data frame operations (`$`,
  [`subset()`](https://rdrr.io/r/base/subset.html),
  [`nrow()`](https://rdrr.io/r/base/nrow.html), etc.) continue to work.
  The object carries metadata attributes for constraint level, fit
  measures used, and adjustment method.

- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  is now an S3 generic. Calling it on a plain data frame dispatches to
  `.default` (unchanged behavior). Calling it on a `cluster_fit` object
  returns a result with class `cluster_fit_pooled`.

### Other changes

- Added
  [`print.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit.md)
  for compact output with rounded numeric columns.

- Added
  [`summary.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summary.cluster_fit.md)
  as a thin wrapper around
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
  enabling the idiomatic `summary(cluster_fit_result)` workflow.

- Added
  [`print.cluster_fit_pooled()`](https://marklhc.github.io/clustinvar/reference/print.cluster_fit_pooled.md)
  for one-line display of pooled chi-square results.
