# How clustinvar Computes Cluster-Specific Fit

This vignette explains how
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
work and what their numbers mean: what is fitted in each cluster, how
the Swain correction adjusts per-cluster tests, how the pooled
chi-square, RMSEA, and incremental indices are built, and how
admissibility and filtering decide which clusters contribute. For
step-by-step usage, see the [main usage
vignette](https://marklhc.github.io/clustinvar/articles/clustinvar.md);
for configural, metric, and scalar invariance without an MCFA reference,
see the [metric and scalar invariance
vignette](https://marklhc.github.io/clustinvar/articles/metric-scalar-invariance.md).

## Why cluster-specific fit is needed

Multilevel confirmatory factor analysis (MCFA) pools information across
clusters into one overall fit test. That test does not show whether the
model fits every cluster:

1.  **Misfit can be localized.** A model may fit most clusters well and
    a few poorly; the pooled statistic averages over this heterogeneity
    and can mask meaningful local misfit.
2.  **Pooled covariances can hide opposing patterns.** Opposing
    cluster-specific covariance or loading patterns can cancel when
    covariance information is pooled before fitting.
    [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    instead sums nonnegative cluster discrepancy statistics, which do
    not cancel algebraically.
3.  **Heterogeneous clusters deserve separate scrutiny.** When clusters
    are schools, clinics, or time points, researchers often care whether
    the measurement model holds in each one, not just in aggregate.

`clustinvar` addresses this by evaluating the MCFA model separately
within each cluster. Pooled fit summarizes discrepancy across clusters;
cluster-specific results help locate it. Neither a non-significant
pooled test nor an acceptable pooled fit index establishes adequate fit
in every cluster.

## What `cluster_fit()` evaluates

The function takes a reference MCFA fit (or fits a pooled single-level
reference from a data frame) and evaluates cluster-specific models under
seven constraint levels.

| Constraint | Parameters re-estimated per cluster | Fixed from MCFA | Inferential question |
|----|----|----|----|
| `"none"` | Reference model’s free parameters | Identification and original fixed values | Does the model structure hold within each cluster? |
| `"loadings"` | Latent covariances, residuals | Factor loadings | Is metric invariance tenable per cluster? |
| `"intercepts"` | Latent means, latent covariances, residuals | Loadings + observed intercepts | Is scalar invariance tenable per cluster? |
| `"lv.means"` | Latent covariances, residuals | Loadings + observed intercepts + latent means | Are cluster factor locations also equal? |
| `"lv.variances"` | Latent covariances, residuals | Loadings + latent variances | Does the latent scale stay stable per cluster? |
| `"residuals"` | Latent variances, covariances | Loadings + residual variances | Is residual variance invariance plausible per cluster? |
| `"all"` | Eligible local intercepts if the plug-in is unavailable | All covariance parameters | What does MCFA imply at the cluster level without refitting covariances? |

`"none"` refits the reference structure while retaining identification
constraints, fixed covariance parameters, and equality labels; it does
not free marker loadings. When a mean structure is present, free
observed intercepts are estimated locally. The constrained levels fix
selected parameters at their reference estimates; the remaining
parameters are estimated locally where reference restrictions allow.

`"all"` evaluates the reference-implied covariance in each cluster.
Local degrees of freedom treat those covariance parameters as fixed.
With unrestricted observed means, it plugs in cluster-specific sample
means (saturated H1 means under FIML). Under FIML with incomplete data,
these means need not maximize the likelihood at the fixed covariance. If
mean restrictions prevent the plug-in, fixed intercepts are preserved
and only eligible local intercepts are re-estimated.

Supply one `constraint` level. `"lv.variances"` and `"residuals"` each
extend `"loadings"` independently of the scalar levels.

For distributed invariance without an MCFA reference,
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
and
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
estimate common measurement parameters from independent configural fits
— without using a joint multigroup fit — offering a minimum-distance
(MD) asymptotic equality test and an optional profile method whose
likelihood-ratio test is reported only after score convergence. For
scalar models, MD uses the joint covariance of loading ratios and
intercept contrasts, including their cross-covariances.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
runs these from a single entry point; see its help page and the [metric
and scalar invariance
vignette](https://marklhc.github.io/clustinvar/articles/metric-scalar-invariance.md).

For the reference-based scalar constraints, fit a continuous reference
with `meanstructure = TRUE` and freely estimated observed intercepts. A
two-level reference supplies within-level loadings and between-level
intercepts. `"intercepts"` frees automatically fixed latent means but
retains explicit fixed-mean restrictions. `"lv.means"` uses a shared
fixed marker to align estimated or nonzero between-level latent means to
the within-level scale. Scalar fits with unverified local identification
do not report fit statistics.

## How a cluster fit proceeds

Each cluster is fitted as a single-level model:

1.  **Extract the within-level structure.** The within-level (Level 1)
    parameter table of the reference fit is used; for single-level fits,
    the full table is used directly.
2.  **Build the cluster model.** Selected parameters are fixed at their
    reference values and the rest are re-estimated, according to
    `constraint`.
3.  **Split the data.** The data are subset to the cluster’s rows,
    keeping only the observed variables.
4.  **Skip clusters that are too small.** If a cluster has
    $`n_j \leq P`$ observations (where $`P`$ is the number of observed
    variables), it is skipped because for complete continuous data the
    sample covariance matrix would be singular. This is a conservative
    screening rule, applied also under FIML; it is not a general
    impossibility result for every estimator or missing-data pattern.
    Skipped clusters appear in the results with `NA` fit values and an
    informative note.
5.  **Fit or evaluate.** For constraints other than `"all"`, lavaan
    optimizes the likelihood within the cluster. For `"all"`, it
    evaluates the fixed reference covariance using a mean plug-in where
    permitted, or re-estimates eligible local intercepts if needed.
6.  **Fall back to expected information if needed.** If the fit fails or
    yields invalid robust scaling information (e.g., under MLR), it is
    retried with `information = "expected"`, unless that setting was
    already used; the expected Fisher information matrix is numerically
    more stable than the observed version in small samples. A successful
    retry is flagged in `note`.
7.  **Extract and adjust.** Requested fit measures are extracted, and by
    default the Swain correction (next section) and Benjamini–Hochberg
    p-value adjustment are applied.

Cluster fits inherit the reference’s estimator, test, information, and
missing-data options. Standard-error computation and optional checks are
disabled for speed; convergence is still checked. `...` arguments
override these defaults. The likelihood defaults to Wishart, and its
covariance-rescaling default is recomputed rather than inherited from a
normal-likelihood reference.

### P-value adjustment across clusters

Each cluster-level test is a separate hypothesis test. By default,
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
applies Benjamini–Hochberg (BH) adjustment and adds adjusted p-values
with an `.adj` suffix. Formal FDR control requires valid p-values and
suitable dependence conditions; adjustment does not correct invalid or
approximate tests. Set `adjust = NULL` to skip adjustment. Each p-value
column is adjusted separately with
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) without an
explicit `n`, so only nonmissing p-values in that column count toward
its adjustment and missing positions stay missing. This also applies to
the per-cluster p-values from
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md).
Subsequent selection or filtering does not adjust the p-values again;
reusing stored fits in
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
preserves their adjustments.

## Swain correction

### The problem

Chi-square statistics from maximum likelihood estimation are inflated in
small samples, leading to anti-conservative p-values. Swain (1975)
derived a multiplicative correction that depends only on the model’s
degrees of freedom ($`df`$), the cluster sample size ($`n_j`$), and the
number of observed variables ($`P`$):

``` math
\chi^2_{\text{swain}} = \chi^2 \times c_{\text{swain}}, \qquad c_{\text{swain}} \leq 1
```

The correction always reduces (or leaves unchanged) the chi-square;
degrees of freedom are **not** affected.

### The factor

``` math
c_{\text{swain}} = 1 - \frac{P(2P^2 + 3P - 1) - h_q(2h_q^2 + 3h_q - 1)}{12 \cdot df \cdot n_j}
```

where

- $`q_{\text{cov}} = \frac{P(P+1)}{2} - df`$ (the number of freely
  estimated covariance parameters), and
- $`h_q = \frac{\sqrt{1 + 8 \cdot q_{\text{cov}}} - 1}{2}`$ (an
  algebraic quantity, not the model’s number of factors).

The factor returns `NA` for invalid inputs, $`df \leq 0`$,
$`df > P(P+1)/2`$, or nonpositive correction factors. By default
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
uses `likelihood = "wishart"`, so chi-square values are (N−1)-based and
the factor uses $`n_j - 1`$ as the effective sample size. Set
`likelihood = "normal"` via `...` for the N-based chi-square and
$`n_j`$. In the formulas below, $`n_j`$ means this effective sample
size.

### How it is applied

With `swain_correction = TRUE` (the default), the package computes
$`c_{\text{swain}}`$ for each cluster from its $`(df, n_j, P)`$ and
multiplies the selected chi-square statistic by it, recomputes p-values
at that family’s degrees of freedom, and adds the results as
`.swain`-suffixed columns (`chisq.swain`, `pvalue.swain`, …), leaving
the original columns untouched so you can compare them side by side.
When raw and scaled families coexist, each is corrected with its own
$`df`$; `c.swain` records the factor used for the active family.
Corrected values are `NA` when the covariance-only requirement cannot be
verified. With a mean structure, all observed item means must be free at
fixed covariance.

For standard RMSEA, the corrected chi-square enters the usual formula:

``` math
\text{RMSEA}_{\text{swain}} = \sqrt{\max\left(0, \frac{\chi^2_{\text{swain}} - df}{df \cdot n_j}\right)}
```

For robust estimators that report a scaling factor $`c_{\text{hat}}`$,
the package computes an approximate Swain-corrected robust RMSEA from
the corrected scaled statistic multiplied by $`c_{\text{hat}}`$, written
$`\chi^2_{\text{raw, swain}}`$ below:

``` math
\text{RMSEA}_{\text{robust, swain}} = \sqrt{\max\left(0, \frac{\chi^2_{\text{raw, swain}} - df \cdot c_{\text{hat}}}{df \cdot n_j}\right)}
```

This puts the corrected statistic back on the raw scale only for pure
scaling with unchanged degrees of freedom. If this cannot be verified or
lavaan does not report a finite base `rmsea.robust`, the corrected
robust RMSEA is `NA` with a row note. The same restriction applies to
Yuan 2015.

`rmsea.scaled.swain` instead puts the corrected *scaled* statistic into
the standard RMSEA formula. Swain was developed for continuous
covariance models. Applying it to robust-adjusted statistics, including
tests with MLMVS’s fractional degrees of freedom, is a heuristic and has
not been separately validated. For MLMVS, report the uncorrected test
statistic and treat its reference distribution as approximate.

Per-cluster fits inherit the reference’s estimator, robust test, and
information settings, which may differ from the defaults of a fresh
lavaan fit after changing likelihood. Wishart scaling does not make a
general covariance-model test exact in finite samples, and Swain
correction remains an approximation even for ML fits.

## Yuan corrections

Swain is the default for
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and fresh ordinary-ML
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
fits. Use `small_sample_correction = "yuan"` (or `"yuan2015"`) for Yuan,
Tian & Yanagihara (2015). It adds `.yuan2015` chi-square, p-value, and
available RMSEA columns to converged, verified covariance-only ML-family
fits. An otherwise eligible structurally inadmissible fit gets corrected
statistics and an extrapolation note without changing its admissibility.
The study excluded inadmissible fits, so its calibration does not
validate this extension. Their Table 8 example gives
`355.700 → 330.458`. Scaled tests are heuristic extensions, not
calibrated Yuan 2015 tests. Incomplete FIML and custom SB-FIML use
retained-N sensitivity, with nominal p-values and descriptive RMSEA.
Retained `N < max(50, 2*p)` or fewer than six observed variables
triggers one warning and row notes without discarding the correction. In
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md),
it affects only configural diagnostics; metric and scalar comparisons
still require admissible endpoints.

For a `cluster_fit` result with Yuan 2015 statistics:

``` r

pool_cluster_chisq(fit, chisq_col = "chisq.yuan2015", use_swain = FALSE)
filter_clusters(fit, p_cutoff = 0.05)
```

Pooling uses the matching statistic family, with nominal p-values and
pooled RMSEA; choose `"chisq.scaled.yuan2015"` for eligible scaled tests
(MLMV and MLMVS are excluded), or `"chisq.sb.fiml.yuan2015"` for custom
SB-FIML. Pooling includes verified finite statistics from structurally
inadmissible fits, records their IDs in `yuan2015_inadmissible`, and
prints an extrapolation note. To exclude them before pooling, use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
with its default `admissible = TRUE`. Filtering prioritizes available
corrected p-values and RMSEA, including for inadmissible rows if you set
`admissible = FALSE`. Use `"yuan2005"` for the legacy Yuan
(2005)/Herzog–Boomsma correction and its `.yuan2005` columns. For stored
diagnostics, `configural_diagnostics = "yuan"` or `"yuan2015"` selects
2015, and `"yuan2005"` selects 2005.

## Pooled chi-square and pooled RMSEA

[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
combines usable per-cluster statistics into a one-row omnibus summary.
In Swain-corrected absolute-fit pooling, verified saturated configural
ordinary-ML fits contribute zero chi-square and df and still count
toward the pooled cluster count and sample size; no cluster-level Swain
factor, p-value, or RMSEA is defined for these fits (matching baseline
statistics can still contribute to pooled CFI and TLI). If every
contributing fit is saturated, there is no pooled p-value or RMSEA.

### What is exact, approximate, nominal, or experimental?

| Result | Status |
|----|----|
| Per-cluster ML chi-square (default Wishart, N−1 scaling) | approximate chi-square reference in finite samples |
| Swain-corrected chi-square, p-value, RMSEA | small-sample approximation; heuristic for robust tests |
| BH-adjusted p-values (`.adj` columns) | no more valid than the underlying p-values |
| Pooled configural chi-square (ML, `constraint = "none"`) | sum of per-cluster statistics; inherits their approximate reference |
| Constrained pooled chi-square and p-value | reference-parameter df adjustment, not a guarantee of calibrated inference |
| Constrained scaled pooled p-value | nominal chi-square tail area from an approximate reference distribution |
| Scaled (robust) pooled chi-square | approximate reconstruction; need not equal a joint multigroup fit |
| Pooled RMSEA and incremental indices (CFI/TLI/SRMR.rms) | descriptive summaries of approximate misfit |
| Pooled RMSEA confidence interval (`rmsea_ci = TRUE`) | opt-in and approximate; calibration covers a limited design |
| Robust pooled indices (`rmsea.robust`, `cfi.robust`, `tli.robust`) | approximate; support limited to listed estimator/test families |
| `rmsea.robust.swain`, `cfi.robust.swain` | experimental |
| Satterthwaite pooling | experimental; asymptotic moment approximation |
| SB-FIML pooled p-value | nominal reference tail area |
| Pooled LRT and LRT-difference RMSEA | sum of per-cluster difference statistics with approximate or nominal reference tails; the RMSEA describes the comparison, not overall fit |

### Degrees of freedom under constraints

When `constraint` is `"none"`, each cluster’s model is fully
independent, so the pooled degrees of freedom are simply the sum of the
per-cluster dfs:

``` math
df_{\text{pooled}} = \sum_{j=1}^{J} df_j
```

For supported constrained models, the cluster chi-squares condition on
estimates from the reference model that are reused across clusters. The
package subtracts `q`, the number of distinct reference-free parameters
fixed at those estimates. `"intercepts"` is excluded from pooling
because local latent means can absorb changes in shared intercepts. For
`"lv.means"`, `q` includes freely estimated reference intercepts and
latent means fixed locally. Pooling `"lv.means"` is unavailable with
explicit reference equality or inequality constraints.

``` math
df_{\text{pooled}} = \sum_{j=1}^{J} df_j - q
```

where `q` depends on the constraint level:

| Constraint | What is constrained | Typical `q` for one-factor, 4-indicator model |
|----|----|----|
| `"none"` | Nothing (all free) | 0 |
| `"loadings"` | Factor loadings (excluding marker) | 3 |
| `"intercepts"` | Loadings + observed intercepts | Pooled inference unavailable |
| `"lv.means"` | Loadings + observed intercepts + latent means | 7 if the reference latent mean is fixed |
| `"lv.variances"` | Loadings + latent variances | 4 |
| `"residuals"` | Loadings + residual variances | 7 |
| `"all"` | All within-level parameters | 8 |

`p.value` and RMSEA are recomputed with the adjusted degrees of freedom.
This is the package’s reference-parameter df adjustment, not a guarantee
of calibrated inference: separate cluster fits need not equal a jointly
estimated multigroup model, and counting the shared parameters does not
by itself establish a calibrated pooled statistic. Treat constrained
pooled RMSEA as descriptive. When you select a subset of clusters, the
reference estimates and the full `q` adjustment are retained; the
reference is not refit for that subset. The value of `q` is stored in
the `n_constrained` attribute and forwarded to the pooled result, so you
can inspect the adjustment post hoc via
`attr(pooled_result, "n_constrained")`. Repeated equality labels are
counted once; explicit algebraic constraints and alternative
factor-scale identification can change the effective number of shared
covariance parameters beyond this count, and such models need separate
validation of the omnibus df adjustment.

### Unscaled pooling

For standard ML estimation and `constraint = "none"`, the omnibus pooled
chi-square is the simple sum of the valid cluster chi-squares, with
pooled df the sum of the cluster dfs:

``` math
\chi^2_{\text{pooled}} = \sum_{j=1}^{J} \chi^2_j, \qquad df_{\text{pooled}} = \sum_{j=1}^{J} df_j
```

If the Swain-corrected column is present and `use_swain = TRUE` (the
default), pooling uses its available values with the original df of
those contributors. There is no substitution of uncorrected values for
missing corrected rows, and a wholly unusable corrected column is an
error. A saturated `(0, 0)` absolute-fit result may contribute to
uncorrected pooling but leave the corrected cohort when its Swain
correction is unavailable; this can change the contributing count and
effective sample size even when the pooled chi-square and df are
unchanged. If the corrected column is absent, pooling uses the
uncorrected column (with a warning for SB-FIML). If `use_swain = FALSE`
but only the corrected column exists, ordinary fit pooling warns and
uses that column, while LRT pooling errors. The result records the
effective `chisq_source`, any `swain_fallback_note`, and the
`included_clusters` when IDs are available; the printed pooled-fit
summary reports the source, fallbacks, and any Swain omissions.

### Scaled (robust) pooling

Scaled (robust) chi-square values are not additive on their reported
scale, because each cluster’s statistic has been divided by its own
scaling factor $`c_j`$. The function reconstructs an omnibus statistic
in three steps. The steps operate on the selected statistic: when a
Swain-corrected column is selected, the reconstructed values retain that
correction rather than recovering the original uncorrected chi-squares.

1.  **Back-calculate unadjusted chi-squares:**
    $`\chi^2_{j,\text{raw}} = \chi^2_{j,\text{scaled}} \times c_j`$
2.  **Sum the raw values:**
    $`\chi^2_{\text{pooled, raw}} = \sum_j \chi^2_{j,\text{raw}}`$
3.  **Divide by the degrees-of-freedom-weighted mean scaling factor:**
    $`c_{\text{pooled}} = \frac{\sum_j c_j \, df_j}{\sum_j df_j}`$

``` math
\chi^2_{\text{pooled, scaled}} = \frac{\chi^2_{\text{pooled, raw}}}{c_{\text{pooled}}}
```

This is an approximate pooled robust statistic. It need not equal the
result of a joint multigroup fit, especially when parameters are shared.
When scaling factors are identical across clusters, simple summation is
equivalent and $`c_{\text{pooled}}`$ equals that common factor. Legacy
scaled pooling is not available for MLMV or MLMVS. For constrained
legacy scaled pooling, the scaling factor is calculated from the
original cluster dfs, and only then is the number of reused reference
parameters subtracted from the pooled reference df; the resulting
constrained scaled p-value is a nominal chi-square tail area from an
approximate reference distribution, not a calibrated joint test.

### Pooled RMSEA

Pooled RMSEA is a summary of approximate misfit across the clusters
contributing valid statistics. It is calculated from the pooled
chi-square and degrees of freedom, rather than by averaging
cluster-specific RMSEA values:

``` math
\text{RMSEA}_{\text{pooled}} = \sqrt{\max\left(0, \frac{J \cdot (\chi^2_{\text{pooled}} - df_{\text{pooled}})}{df_{\text{pooled}} \cdot N_{\text{eff}}}\right)}
```

where

- $`J`$ is the number of contributing clusters and $`N`$ their total
  sample size,
- $`N_{\text{eff}} = N - J`$ under the default Wishart likelihood, or
  $`N`$ under normal likelihood (plain data frames without a
  `likelihood` attribute use $`N - J`$), and
- $`df_{\text{pooled}}`$ includes the adjustment for reference
  parameters described above.

The chi-square and degrees of freedom are combined before applying the
lower bound of zero. The factor $`J`$ prevents RMSEA from becoming
smaller merely because more clusters with the same fit are included,
when each cluster is fitted independently (`constraint = "none"`). For
scaled pooling, the formula uses the pooled scaled chi-square directly,
giving **scaled RMSEA**, which differs from lavaan’s robust RMSEA. If
Swain-corrected chi-squares are selected, RMSEA uses those corrected
values. RMSEA is `NA` if any included cluster has a missing, nonfinite,
or nonpositive sample size, or if pooled degrees of freedom or effective
sample size is nonpositive. Pooling stops with an error when no usable
clusters remain.

### Approximate pooled RMSEA confidence interval

For eligible configural fits,
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
can optionally return an approximate confidence interval by inverting
the noncentral chi-square distribution:

``` r

pool_cluster_chisq(
  config_results,
  chisq_col = "chisq",
  use_swain = FALSE,
  rmsea_ci = TRUE,
  conf_level = 0.90
)
```

This adds `rmsea.ci.lower` and `rmsea.ci.upper`. If `T` is the pooled
chi-square, `D` the pooled degrees of freedom, `J` the number of
included clusters, and `E` the effective sample size (`N - J` under
Wishart, `N` under normal likelihood), the method inverts
`T ~ chi-square(D, lambda)` and transforms the noncentrality limits as
`sqrt(J * lambda / (D * E))`. The lower endpoint is clipped to zero when
the inversion reaches the parameter boundary. If `T` is exactly zero,
both limits are `NA` with a diagnostic, because noncentrality inversion
is undefined at that value.

For eligible continuous configural ML fits with verified common fitting
settings, use `chisq_col = "chisq"` (uncorrected), `"chisq.yuan2005"`
(Yuan 2005), or `"chisq.yuan2015"` with `use_swain = FALSE`. Ordinary
FIML is eligible only with a Yuan 2005 or Yuan 2015 correction and
verified complete observations. Unavailable limits are `NA` with an
`rmsea_ci_note`. Likelihood-ratio intervals are unsupported.
Zero-boundary clipping can yield above-nominal coverage under exact fit.

### Pooled CFI, TLI, and SRMR

When the per-cluster fits collected baseline statistics (request a
baseline-relative measure such as `cfi` or `tli` in `fit_measures`),
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
can compute pooled incremental indices via its `fit_indices` argument.
These are computed from pooled target and baseline totals over the same
matched cluster IDs — clusters enter the CFI/TLI cohort only when both
their target and baseline statistics are complete — and not by averaging
per-cluster CFI/TLI values:

``` math
\text{CFI}_{\text{pooled}} = 1 - \frac{\max(T - D, 0)}{\max(T - D,\; T_0 - D_0,\; 0)}, \qquad \text{TLI}_{\text{pooled}} = 1 - \frac{(T - D)/D}{(T_0 - D_0)/D_0}
```

where $`T, D`$ are the pooled target statistic and df (including the
`n_constrained` adjustment for constrained fits) and $`T_0, D_0`$ are
the pooled baseline statistic and df over the same cohort. CFI is 1 when
the denominator is zero; TLI is `NA` when a required df or the baseline
excess ratio $`(T_0 - D_0)/D_0`$ is nonpositive or undefined, and is not
truncated to $`[0, 1]`$. For scaled (robust) families the totals follow
the same df-weighted scaling reconstruction as the pooled omnibus
statistic, and the baseline uses its own scaling factor — raw and scaled
families are never mixed. Ordinary CFI/TLI from this scaled statistic
are labeled as such in the printed summary and are distinct from
`cfi.robust` and `tli.robust`. When the selected target column is
Swain-corrected, its totals come from that column, and a separate,
model-specific baseline Swain factor (computed from the baseline dfs,
the cluster sample sizes, and $`P`$) is applied to the baseline
statistic; the target-model factor is never reused for the baseline.

The `srmr.rms` index summarizes the per-cluster SRMR values as a
sample-size-weighted root mean square:

``` math
\text{SRMR}_{\text{RMS}} = \sqrt{\frac{\sum_j w_j \, \text{SRMR}_j^2}{\sum_j w_j}}, \qquad w_j = \begin{cases} n_j - 1 & \text{Wishart} \\ n_j & \text{normal} \end{cases}
```

It is computed over its own cohort (clusters with finite, nonnegative
SRMR values and positive finite weights). The pooled result’s
`fit_index_methods` metadata reports both the number of contributing
clusters and the total weight for this cohort, which can differ from the
omnibus pooling cohort. This is a weighted residual summary across
clusters, not automatically the conventional multilevel SRMR-within, and
it is not immune to residual sampling variability.

### Robust pooled indices

For complete continuous data and independent configural fits, the robust
indices use each per-cluster model’s raw statistic and its own overall
robust scaling factor. Let $`c_j`$ and $`c_{0j}`$ be the target and
baseline scaling factors, and $`d_j`$ and $`d_{0j}`$ their original
model dfs:

``` math
A = \sum_j (T_j - c_j d_j), \qquad A_0 = \sum_j (T_{0j} - c_{0j}d_{0j})
```

Then `rmsea.robust` is

``` math
\sqrt{\frac{J\max(A,0)}{D E}}, \qquad E=N-J \text{ (Wishart)},\quad E=N \text{ (normal)}
```

and robust CFI/TLI use the pooled excess terms:

``` math
\text{CFI}_{\text{robust}}=1-\frac{\max(A,0)}{\max(A,A_0,0)}, \qquad
\text{TLI}_{\text{robust}}=1-\frac{A/D}{A_0/D_0}
```

The target and baseline bias terms are computed separately; a target
scaling factor is never substituted for a baseline factor. Truncation is
applied after summing, and robust TLI is not truncated. A saturated
block with raw statistic and df both zero contributes zero bias without
a scaling factor and remains in the matched cohort; zero df with a
nonzero statistic is invalid.

This implementation supports effective lavaan estimator `ML` with
homogeneous original estimator `ML`, `MLM`, or `MLR`; one homogeneous
`satorra.bentler`, `yuan.bentler`, or `yuan.bentler.mplus` test; known
homogeneous Wishart/normal likelihood; continuous complete/listwise
data; and known `n_constrained = 0`. Shifted tests, FIML/other
missing-data paths, categorical data, and constrained or
unknown-provenance fits return `NA` with a diagnostic. Use
`fit_measures` to collect the ingredients: raw `chisq`, original `df`,
and `chisq.scaling.factor` for robust RMSEA, plus the baseline
equivalents for robust CFI/TLI, all from the same fits and matched
cohort. Request `use_swain = FALSE` for these uncorrected robust
indices:

``` r

robust_res <- cluster_fit(
  ref_fit,
  constraint = "none",
  fit_measures = c("chisq", "df", "cfi", "tli"),
  estimator = "MLR",
  swain_correction = FALSE,
  warn = FALSE
)
pool_cluster_chisq(
  robust_res,
  fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"),
  use_swain = FALSE
)
```

The experimental `rmsea.robust.swain` and `cfi.robust.swain` instead
require an actually selected Swain-corrected target, with the same
provenance requirements and exactly the omnibus cohort. They apply Swain
to the raw target total, not to its robust mean-bias term or to either
baseline term. See
[`?pool_cluster_chisq`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
for full eligibility and diagnostics; the pooled result carries
`fit_index_methods` (how each index was computed) and `fit_index_notes`
(why an unavailable index is `NA`) attributes, and the print method
shows both.

These are approximate descriptive pooled indices. The mean-bias
representation is supported for the listed robust test families under
their regularity conditions, and the `yuan.bentler.mplus`
trace-difference correction is itself an approximation. Nothing here
establishes exact finite-sample correction or equivalence to a jointly
estimated multigroup model.

## Worked examples

The examples below use the built-in `Demo.twolevel` dataset with five
clusters and a one-factor model, the same setup as the [main usage
vignette](https://marklhc.github.io/clustinvar/articles/clustinvar.md).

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

**Configural fit** (`constraint = "none"`) gives each cluster its own
chi-square, p-value, and RMSEA, plus Swain-corrected counterparts. The
`c.swain` column shows the correction factor applied per cluster:

``` r

config_res <- cluster_fit(
  ref_fit,
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)
config_res
#> <cluster_fit> 5 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea chisq.swain c.swain rmsea.swain  pvalue pvalue.adj
#>        1   5 0.253  2     0       0.121   0.478           0 0.88120     0.8812
#>        2  10  2.74  2 0.203        2.11   0.768      0.0775 0.25359     0.5072
#>        3  15 0.281  2     0       0.239   0.851           0 0.86885     0.8812
#>        4  20    NA NA    NA          NA      NA          NA      NA         NA
#>        5   5  10.6  2  1.03        5.05   0.478       0.618 0.00508     0.0203
#>  pvalue.swain pvalue.swain.adj admissible
#>        0.9413            0.941      FALSE
#>        0.3485            0.697      FALSE
#>        0.8872            0.941       TRUE
#>            NA               NA      FALSE
#>        0.0799            0.319      FALSE
#>                                     admissibility_note
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
#>                                                       
#>                                             Fit failed
#>  Post-check failed (negative variance or Heywood case)
#>                                                                        note
#>                                                                            
#>                                                                            
#>                                                                            
#>  Fit failed, did not converge, or produced an invalid robust scaling factor
#> 
```

**Metric fit** (`constraint = "loadings"`) fixes the factor loadings at
their MCFA estimates. Degrees of freedom increase and chi-square values
generally rise compared to the configural case, reflecting the added
restriction:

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
#>        1   5  3.37  5      0        1.78   0.528           0 0.6431     0.8039
#>        2  10  5.11  5 0.0504        4.04    0.79           0 0.4021     0.7593
#>        3  15  1.35  5      0        1.17   0.865           0 0.9295     0.9295
#>        4  20  4.68  5      0        4.22   0.901           0 0.4556     0.7593
#>        5   5  13.6  5  0.657         7.2   0.528       0.331 0.0181     0.0903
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

**Pooled chi-square** combines the per-cluster statistics into a single
omnibus test. With Swain correction enabled (the default), it pools the
corrected chi-squares:

``` r

pool_cluster_chisq(config_res)
#> Pooled chi-square(8) = 7.52, p = 0.481, RMSEA = 0
#>  n_clusters chisq.swain df scaling.factor p.value rmsea n_total
#>           4        7.52  8             NA   0.481     0      35
#> 
#> Pooled from `chisq.swain`.
```

For the constrained model, the pooled df is reduced by `q`, the number
of parameters fixed to MCFA estimates:

``` r

pooled_config <- pool_cluster_chisq(config_res)
pooled_metric <- pool_cluster_chisq(metric_res)

data.frame(
  constraint = c("none", "loadings"),
  sum_of_cluster_df = c(sum(config_res$df, na.rm = TRUE), sum(metric_res$df, na.rm = TRUE)),
  pooled_df = c(pooled_config$df, pooled_metric$df),
  n_constrained = c(attr(pooled_config, "n_constrained"), attr(pooled_metric, "n_constrained"))
)
#>   constraint sum_of_cluster_df pooled_df n_constrained
#> 1       none                 8         8             0
#> 2   loadings                25        22             3
```

For the configural model (`"none"`), the pooled df equals the sum of
cluster dfs because no parameters are shared. For the metric model
(`"loadings"`), the difference between `sum_of_cluster_df` and
`pooled_df` equals `n_constrained`.

**Pooled incremental indices** require the per-cluster result to have
collected baseline statistics:

``` r

config_res_cfi <- cluster_fit(
  ref_fit,
  constraint = "none",
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "tli", "srmr"),
  check.gradient = FALSE,
  warn = FALSE
)
pooled_idx <- pool_cluster_chisq(
  config_res_cfi,
  fit_indices = c("cfi", "tli", "srmr.rms")
)
pooled_idx
#> Pooled chi-square(8) = 7.52, p = 0.481, RMSEA = 0, cfi = 1, tli = 1.05, srmr.rms = 0.103
#>  n_clusters chisq.swain df scaling.factor p.value rmsea n_total cfi  tli
#>           4        7.52  8             NA   0.481     0      35   1 1.05
#>  srmr.rms
#>     0.103
#> 
#> Pooled from `chisq.swain`.
#> 
#> Fit-index notes:
#>   - srmr.rms: srmr.rms uses 4 of 5 clusters (excludes missing/nonfinite/invalid srmr or weights).
```

**Robust estimators** add scaled chi-square columns (`chisq.scaled`,
`df.scaled`) and, where eligible, Swain-corrected versions of the
chi-square and p-value. Pooling reconstructs the omnibus statistic from
the scaled values:

``` r

ref_fit_r <- cfa(
  model,
  data = demo_subset,
  cluster = "cluster",
  estimator = "MLR"
)
#> Warning: lavaan->lav_model_vcov():  
#>    The variance-covariance matrix of the estimated parameters (vcov) does not 
#>    appear to be positive definite! The smallest eigenvalue (= -1.467478e-15) 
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
#>        1   5        0.985         2            0                0.257
#>        2  10         4.06         2        0.338                0.676
#>        3  15        0.718         2            0                0.392
#>        4  20           NA        NA           NA                   NA
#>        5   5           34         2            2                0.311
#>  chisq.scaled.swain c.swain rmsea.scaled.swain pvalue.scaled pvalue.scaled.adj
#>               0.471   0.478                  0         0.611             0.698
#>                3.12   0.768              0.249         0.131             0.263
#>               0.611   0.851                  0         0.698             0.698
#>                  NA      NA                 NA            NA                NA
#>                16.2   0.478               1.33        <0.001            <0.001
#>  pvalue.scaled.swain pvalue.scaled.swain.adj admissible
#>                0.790                 0.79007      FALSE
#>                0.210                 0.42071      FALSE
#>                0.737                 0.79007       TRUE
#>                   NA                      NA      FALSE
#>               <0.001                 0.00119      FALSE
#>                                     admissibility_note
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
#>                                                       
#>                                             Fit failed
#>  Post-check failed (negative variance or Heywood case)
#>                                                                        note
#>                                                                            
#>                                                                            
#>                                                                            
#>  Fit failed, did not converge, or produced an invalid robust scaling factor
#> 

pool_cluster_chisq(robust_res)
#> Pooled chi-square(8) = 18.4, p = 0.0184, RMSEA (scaled statistic) = 0.41
#>  n_clusters chisq.scaled.swain df scaling.factor p.value rmsea n_total
#>           4               18.4  8          0.409  0.0184  0.41      35
#> 
#> Pooled from `chisq.scaled.swain`.
```

**Filtering** keeps only usable clusters before downstream analysis:

``` r

valid_res <- filter_clusters(config_res)
#> filter_clusters: 1 of 5 clusters retained
#>   - 4 dropped for inadmissibility
```

## Relationship to `cluster_lrt()`

[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
extends the same per-cluster logic to likelihood ratio tests between two
nested models. It requires both inputs to be created with
`return_lavaan = TRUE`, so it can access the underlying lavaan objects
for each cluster. It orders the models using median degrees of freedom
and calls
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html)
per cluster; ordering does not establish nesting, so the caller must
supply nested models fitted to the same observations or matching
moments, with the same observed variables and compatible likelihoods and
estimators.

The optional Swain correction uses the difference in degrees of freedom.
It is an approximate extension of the covariance-model correction and
applies when `df.diff > 0`, including when the larger model is
saturated. Swain also requires covariance-only tests at both endpoints;
a positive difference in degrees of freedom alone is not enough. Pooled
LRTs sum the difference statistics and adjust pooled df for the
difference in reused reference-parameter counts. The printed **RMSEA
(LRT difference)** describes the model comparison rather than overall
model fit: it uses the same effective sample size as pooled RMSEA but
omits the cluster-count multiplier $`J`$. A missing, nonfinite, or
nonpositive sample size for any contributing cluster makes only RMSEA
unavailable; it does not change the statistic, df, or p-value.

For independently fitted, standard unscaled ML comparisons where both
endpoints are verified `constraint = "none"` fits with zero reused
reference parameters (a zero *difference* in reuse counts is not
sufficient), verified continuous listwise input, one group and one
level, and unbounded parameter spaces, request
`fit_indices = "rmsea.diff.multigroup"` and `use_swain = FALSE` in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
to also report multigroup RMSEA-D. It multiplies the legacy difference
RMSEA by $`\sqrt{J}`$, where $`J`$ counts the clusters that actually
contribute. This is an index based on the pooled difference statistic
and df, not a subtraction of the endpoint RMSEAs. As above, the
effective sample size is $`N`$ under normal likelihood and $`N - J`$
under Wishart;
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html)
uses $`N`$ even under Wishart. Unsupported comparisons return `NA` for
this optional index with a diagnostic. Confidence intervals are not
provided.

## Cluster admissibility and filtering

### What admissibility means

[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
includes two diagnostic columns:

- **`admissible`**: a logical (`TRUE`/`FALSE`) indicating whether each
  cluster’s fit is *structurally valid*.
- **`admissibility_note`**: a short text explanation of why a cluster is
  inadmissible (empty if admissible).

Admissibility captures whether the cluster-level model converged and
produced the chi-square and degrees-of-freedom values needed for
downstream pooling. It reflects *structural validity*, not model fit
quality:

|  | Structural validity | Model adequacy |
|----|----|----|
| **What it asks** | Did estimation succeed? | Does the model describe the data? |
| **Indicator** | `admissible` column | p-value, RMSEA, CFI, etc. |
| **Typical problems** | Non-convergence, Heywood cases, singular matrices | Large chi-square, high RMSEA, small p-value |

A model can be admissible but fit poorly (converged with significant
misfit), or inadmissible but theoretically sound (failed to converge due
to small sample size). The package treats these separately.

A cluster is marked `admissible = TRUE` when all of the following hold:
a valid lavaan fit object exists (not a `try-error`); the optimizer
converged (`lavInspect(fit, "converged") == TRUE`); the requested fit
measures (chi-square and df) are available and non-missing; for
nonsaturated scaled models (MLR, Yuan–Bentler), the scaling factor is
finite and positive; and lavaan’s post-check passes (no Heywood cases,
negative variances, or non-positive-definite matrices). Clusters skipped
for small sample size ($`n_j \leq P`$) or that fail entirely remain
`admissible = FALSE` with an explanatory note.

### How pooling handles admissibility

Legacy pooling requires finite, nonnegative chi-square and df values;
scaled pooling also requires a finite positive scaling factor, except
for saturated clusters with zero chi-square and df. It does not
otherwise filter by `admissible`. Use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to exclude post-check failures explicitly. Experimental Satterthwaite
pooling is stricter: it requires every selected cluster to be admissible
with an unbounded parameter space.

You can select cluster IDs with `clusters` in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
[`pool_cluster_mi()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_mi.md),
or
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md):

``` r

pool_cluster_chisq(config_res, clusters = c(1, 3, 5))
filter_clusters(config_res, clusters = c(1, 3, 5), admissible = FALSE)
```

IDs are matched exactly after conversion to character; they are not row
positions. Repeated IDs are ignored, input row order is retained, and
unknown IDs cause an error. The requested set can be larger than the
contributing set because clusters with unusable statistics are excluded.

### Using `filter_clusters()`

[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
keeps only usable clusters before downstream analysis. By default it
drops non-admissible clusters; fit-quality thresholds apply on top:

``` r

# Also drop clusters with RMSEA > 0.15 or p < 0.001
strict_res <- filter_clusters(
  config_res,
  rmsea_cutoff = 0.15,
  p_cutoff = 0.001
)
```

Set `admissible = FALSE` to keep structurally invalid clusters and apply
only the fit-quality thresholds. When Swain correction is enabled, the
function chooses one column for the whole result using a fixed priority
order, usually a Swain column such as `rmsea.swain` or `pvalue.swain`;
within each correction tier, scaled RMSEA precedes robust RMSEA. It does
not fall back to another column when the chosen one has missing values;
those rows fail the filter. The p-value filter uses unadjusted values.
`verbose = TRUE` (the default) prints a summary of how many clusters
were dropped and why. Filtering a result does not recompute any existing
adjusted p-values; the adjustment still refers to the original family of
tests.

**Recommended practice:** use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
before pooling when you intend to exclude clusters for structural
reasons. Filtering on observed fit is also possible, but the pooled
result then describes the selected subset; do not interpret the ordinary
pooled tail as a post-selection test. Otherwise,
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
uses clusters with usable statistics regardless of their `admissible`
status. For
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md),
filter both input results to the intended comparison set before running
the test; its multiplicity adjustment is then calculated over those
comparisons.

### Experimental Satterthwaite pooling

For independently estimated, configural ML/MLMVS cluster fits, an
experimental alternative can moment-match the sum of the raw cluster
discrepancies. It uses the unrounded trace moments retained by current
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
results:

``` r

pooled_mlmvs <- pool_cluster_chisq(
  mlmvs_configural_fit,
  pooling = "satterthwaite",
  use_swain = FALSE
)
```

The global scale is `scaling.factor` = `sum(trace2) / sum(trace1)`, and
the global reference df is `df` = `sum(trace1)^2 / sum(trace2)`. The
output also reports `structural.df` (the sum of per-cluster model dfs)
and `local.effective.df` (the sum of per-cluster local Satterthwaite
dfs). This mode requires complete continuous data, homogeneous unrounded
MLMVS components, and known independent fits. Constraints/reference
reuse, shifted tests, FIML, Swain correction, LRTs, RMSEA intervals, and
optional fit indices are not supported (RMSEA is reported as
unavailable), and unsupported inputs error rather than silently falling
back to legacy pooling. This is an asymptotic moment approximation, not
a finite-sample calibration guarantee; treat results as experimental and
validate the intended design independently. The default
`pooling = "legacy"` is unchanged. See the [metric and scalar invariance
vignette](https://marklhc.github.io/clustinvar/articles/metric-scalar-invariance.md)
for the surrounding workflow.

### Summarizing per-cluster fit measures

Beyond the pooled omnibus result, it is often useful to describe how a
fit measure is distributed *across* clusters.
[`summarize_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summarize_cluster_fit.md)
provides that summary, one row per measure:

``` r

# Default: every RMSEA variant column present (plus srmr when collected)
dist <- summarize_cluster_fit(config_res)

# Explicit measures with an RMSEA cutoff
dist <- summarize_cluster_fit(
  config_res_cfi,
  measures = c("rmsea", "srmr"),
  cutoffs = c(rmsea = 0.10)
)
```

The result is a data frame containing `n_total`, `n_eligible`, `n_used`,
`n_unusable`, `n_inadmissible`, `n_admissibility_unknown`, quantiles
(`q25`, `median`, `q75`, `q90`, `iqr`, from `quantile(..., type = 7)`),
and, when a cutoff is supplied, `proportion_at_or_below` (the fraction
of used values at or below the cutoff). `measures = NULL` selects every
RMSEA variant column present in the result plus `srmr`; explicit names
select exactly those columns, so `"rmsea"`, `"rmsea.scaled"`, and
`"rmsea.robust"` are never substituted for one another. With
`admissible = TRUE` (default), only clusters whose `admissible` column
is explicitly `TRUE` are eligible; the admissibility counts always
describe the full input independently of whether the filter is applied.
This is a descriptive distribution summary and is separate from
[`summary.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summary.cluster_fit.md),
which continues to return the pooled omnibus result.

## Practical interpretation guidance

Cluster-specific fit results are diagnostic tools, not definitive
verdicts:

- **A single poorly-fitting cluster does not automatically invalidate
  the model.** It may reflect a genuinely atypical group, an outlier
  pattern, or a small-sample artifact. Swain correction mitigates but
  does not eliminate small-sample bias.

- **Pooled and per-cluster fit answer different questions.** For
  independent configural fits under a supported reference approximation,
  a small pooled p-value is evidence against joint fit, not proof of
  misfit in a particular cluster; examining per-cluster results helps
  locate it. Conversely, non-significant pooled fit does not guarantee
  all clusters fit well individually.

- **Adjusted p-values address multiplicity, subject to their
  assumptions.** BH adjustment does not make invalid or approximate
  p-values valid. If clusters were selected using observed fit, the
  results describe that selected set and selection may affect inference.

- **RMSEA thresholds should be applied cautiously at small $`n_j`$.**
  Even with Swain correction, RMSEA estimates from very small clusters
  are imprecise and may exceed conventional thresholds (e.g., 0.08)
  without implying meaningful misfit.

- **Cluster-specific misfit is a starting point, not proof of
  heterogeneity.** Identifying which clusters show poor fit is a
  starting point for investigation, not evidence of theoretical
  heterogeneity. Follow up with modification indices, residual patterns,
  or alternative model specifications in the affected clusters (see the
  [modification indices
  vignette](https://marklhc.github.io/clustinvar/articles/cluster-modification-indices.md)).

## References

- Swain, A. J. (1975). *Analysis of parametric structures for variance
  matrices* \[Unpublished doctoral dissertation\]. Department of
  Statistics, University of Adelaide, Australia.
