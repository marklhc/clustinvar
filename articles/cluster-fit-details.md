# How clustinvar Computes Cluster-Specific Fit

## Why cluster-specific fit is needed

Multilevel confirmatory factor analysis (MCFA) provides an overall test
of model fit by pooling information across clusters. A non-significant
pooled within-level test does not establish that the model fits every
cluster. Cluster-specific checks are useful for several reasons:

1.  **Misfit can be localized.** A model may fit well in most clusters
    but poorly in one or a few others. The pooled statistic averages
    over this heterogeneity, potentially masking meaningful local
    misfit.

2.  **Pooled covariance fit can hide heterogeneity.** Opposing patterns
    in cluster-specific covariances or loadings can be obscured when
    covariance information is pooled before fitting. By contrast,
    [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    sums nonnegative cluster discrepancy statistics; those statistics do
    not cancel algebraically.

3.  **Substantively heterogeneous clusters demand separate scrutiny.**
    When clusters represent distinct groups (schools, clinics, time
    points), researchers often care about whether the measurement model
    holds in each group, not just in aggregate.

The `clustinvar` package addresses this gap by evaluating the MCFA model
separately within each cluster. It complements the overall test: pooled
fit summarizes discrepancy across clusters, while cluster-specific
results help locate it. Neither a non-significant pooled test nor an
acceptable pooled fit index proves adequate fit in every cluster.

If you are new to `clustinvar`, the [main usage
vignette](https://marklhc.github.io/clustinvar/articles/clustinvar.md)
walks through practical workflows. This vignette focuses on the
reasoning behind the package’s design choices and the statistical
details of its implementation.

## What `cluster_fit()` is actually evaluating

The function takes a reference MCFA fit (or fits a pooled single-level
reference from a data frame) and evaluates cluster-specific models under
five constraint levels. The latent-variance and residual-variance
constraints are alternative extensions of the loading constraint.

| Constraint | Parameters re-estimated per cluster | Fixed from MCFA | Inferential question |
|----|----|----|----|
| `"none"` | Reference model’s free parameters | Identification and original fixed values | Does the model structure hold within each cluster? |
| `"loadings"` | Latent covariances, residuals | Factor loadings | Is metric invariance tenable per cluster? |
| `"lv.variances"` | Latent covariances, residuals | Loadings + latent variances | Does the latent scale stay stable per cluster? |
| `"residuals"` | Latent variances, covariances | Loadings + residual variances | Is residual variance invariance plausible per cluster? |
| `"all"` | Observed means, when present | All covariance parameters | What does MCFA imply at the cluster level without refitting covariances? |

The `"none"` constraint refits the reference structure while retaining
identification constraints, fixed covariance parameters, and equality
labels. It does not free marker loadings. Observed intercepts are
estimated locally when a mean structure is present.

Constraints `"loadings"`, `"lv.variances"`, and `"residuals"` fix
selected parameters to their MCFA estimates while freeing others. The
function constructs a modified lavaan parameter table (using
[`partable()`](https://rdrr.io/pkg/lavaan/man/parTable.html)) where
fixed parameters have `free = 0` and start values set to the MCFA
estimate, while free parameters are renumbered sequentially and left
with `NA` start values.

The `"all"` constraint fixes covariance parameters at the reference
estimates and sets `do.fit = FALSE`. Local degrees of freedom therefore
do not subtract those fixed covariance parameters. Observed intercepts,
when present, use cluster-specific means. For incomplete data fitted by
FIML, these are plug-in means from lavaan’s saturated H1 fit. They need
not maximize the likelihood at the fixed reference covariance, so the
reported fit is a plug-in evaluation, not a conditional likelihood
optimum.

## Core algorithm

### Distributed metric and scalar invariance

[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
and
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
estimate common measurement parameters from independent configural fits,
without using a joint multigroup fit in their estimation. Both offer a
minimum-distance (MD) estimate and an optional profile method that
independently refits each cluster while updating the shared parameters
by damped expected-information scoring. The MD quadratic statistic is an
asymptotic equality test; a profile likelihood-ratio test is reported
only after score convergence.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
provides a single entry point that runs the configural stage and these
analyses; see its help page and
[`vignette("metric-scalar-invariance", "clustinvar")`](https://marklhc.github.io/clustinvar/articles/metric-scalar-invariance.md).

For scalar invariance,
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
jointly estimates loading ratios `lambda_i/lambda_marker` and intercept
contrasts `nu_i - (lambda_i/lambda_marker) * nu_marker`. It uses
marker-loading-one, marker-intercept-zero identification and leaves each
cluster’s factor mean and variance free. The MD covariance includes the
cross-covariance between loading ratios and intercept contrasts. Inputs
need continuous complete-data ordinary ML Wishart configural fits with a
mean structure, free observed intercepts, expected-information standard
errors, and stored covariance matrices. Robust estimators, bounds, and
unsupported model structures are rejected. As with the metric method,
numerical agreement with a joint fit is a computational check, not
evidence of finite-sample calibration.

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

8.  **Apply Swain correction and p-value adjustment.** By default, the
    function applies Swain correction and Benjamini-Hochberg adjustment
    (`adjust = "BH"`). Corrected columns are added alongside the base
    statistics.

9.  **Optionally pool chi-squares.** Calling
    [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
    on the result combines per-cluster statistics into an omnibus test
    (see Section 6).

## Implementation choices

Several design decisions in `clustinvar` are worth explaining
explicitly, as they affect how results should be interpreted.

### Why very small clusters are skipped

For complete continuous data, $`n_j \leq P`$ implies a singular sample
covariance. The package uses this as a conservative screening rule,
including for FIML, and retains skipped clusters with `NA` statistics
and an explanatory note. It is not a general impossibility result for
every estimator or missing-data pattern.

### Why the package inherits and cleans lavaan options

Cluster fits inherit estimator, test, information, and missing-data
options. Standard-error computation and optional checks are disabled for
speed; convergence is still checked. `...` overrides these defaults. The
likelihood defaults to Wishart, and its covariance-rescaling default is
recomputed rather than inherited from a normal-likelihood reference.

### Why expected-information fallback exists

Invalid robust fits are retried with `information = "expected"`, unless
that setting was already used. This can stabilize the robust test
calculation; standard errors are disabled by default. A successful retry
is flagged in `note`.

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

This is an approximate pooled robust statistic. It need not equal the
result of a joint multigroup fit, especially when parameters are shared.
When scaling factors are identical across clusters, simple summation is
equivalent.

### Why p-values are adjusted across clusters by default

Each cluster-level test is a separate hypothesis test. By default,
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
applies Benjamini-Hochberg (BH) adjustment and adds adjusted p-values
with an `.adj` suffix. Formal FDR control requires valid p-values and
suitable dependence conditions; adjustment does not correct invalid or
approximate tests. Set `adjust = NULL` to skip adjustment.

Each p-value column is adjusted separately using
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) without an
explicit `n`, so only nonmissing p-values in that column count toward
its adjustment and missing positions stay missing. This also applies to
the per-cluster p-values from
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md).
Subsequent selection or filtering does not adjust the p-values again;
reusing stored fits in
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
preserves their adjustments.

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
- $`h_q = \frac{\sqrt{1 + 8 \cdot q_{\text{cov}}} - 1}{2}`$ (an
  algebraic quantity, not the model’s number of factors)

The factor depends only on $`(df, n_j, P)`$. It returns `NA` for invalid
inputs, $`df \leq 0`$, $`df > P(P+1)/2`$, or nonpositive correction
factors. Under Wishart the denominator uses $`n_j - 1`$ rather than
$`n_j`$. Swain correction was developed for continuous covariance
models; applying it to robust tests is a heuristic extension.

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

Per-cluster fits inherit the reference’s estimator, robust test, and
information settings, which may differ from the defaults of a fresh
lavaan fit after changing likelihood. Wishart scaling does not make a
general covariance-model test exact in finite samples, and Swain
correction remains an approximation.

### Swain correction and robust RMSEA

For standard RMSEA, the formula uses the corrected chi-square directly:

``` math
\text{RMSEA}_{\text{swain}} = \sqrt{\max\left(0, \frac{\chi^2_{\text{swain}} - df}{df \cdot n_j}\right)}
```

For robust estimators that report a scaling factor ($`c_{\text{hat}}`$),
the package computes an approximate Swain-corrected robust RMSEA:

``` math
\text{RMSEA}_{\text{robust, swain}} = \sqrt{\max\left(0, \frac{\chi^2_{\text{raw, swain}} - df \cdot c_{\text{hat}}}{df \cdot n_j}\right)}
```

Here $`\chi^2_{\text{raw, swain}}`$ is the **unscaled** corrected
statistic. `rmsea.scaled.swain` instead uses the corrected scaled
statistic in the standard RMSEA formula.

This is a heuristic extension of the Swain correction for robust tests,
not a generally calibrated procedure. It does **not** exactly reproduce
lavaan’s `rmsea.robust` under `scaled.shifted` tests, which apply an
additional shift-parameter correction to $`c_{\text{hat}}`$.

Per-cluster Swain calculations can use fractional degrees of freedom
from MLMVS. Neither the use with fractional df nor the application to
robust-adjusted test statistics has been separately validated. Use MLMVS
without Swain for robust inference.

## Pooled chi-square and pooled RMSEA

In Swain-corrected absolute-fit pooling, verified saturated configural
ordinary-ML fits contribute zero chi-square and df and still count
toward the pooled cluster count and sample size. No cluster-level Swain
factor, p-value, or RMSEA is defined for these fits. Matching baseline
statistics can contribute to pooled CFI and TLI. If every contributing
fit is saturated, there is no pooled p-value or RMSEA.

### Degrees of freedom adjustment for constrained pooling

When `constraint` is `"none"`, the pooled degrees of freedom are simply
the sum of per-cluster dfs, as each cluster’s model is fully
independent:

``` math
df_{\text{pooled}} = \sum_{j=1}^{J} df_j
```

For constrained models (`"loadings"`, `"lv.variances"`, `"residuals"`,
or `"all"`), the package applies a reference-parameter
degrees-of-freedom adjustment. Cluster-specific chi-square values
condition on parameter estimates from the MCFA reference fit, which are
reused across clusters. Counting these parameters does not by itself
establish that the resulting pooled statistic has a calibrated
chi-square reference distribution.

The package subtracts `q`, the number of distinct pooled within-level
free parameters fixed to reference estimates:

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

The package recomputes `p.value` and RMSEA using the adjusted degrees of
freedom. This is the package’s reference-parameter df adjustment, not a
guarantee of calibrated inference: separate cluster fits need not equal
a jointly estimated multigroup model. Treat constrained pooled RMSEA as
descriptive. When you select clusters, the reference estimates and the
full `q` adjustment are retained; the reference is not refitted for that
subset.

The `n_constrained` attribute on `cluster_fit` objects stores the value
of `q` for transparency, and
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
forwards this attribute to its pooled result so you can inspect the
adjustment post hoc via `attr(pooled_result, "n_constrained")`.

Repeated equality labels are counted once. Explicit algebraic
constraints and alternative factor-scale identification can change the
effective number of shared covariance parameters beyond this count; such
models need separate validation of the omnibus df adjustment.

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

If the Swain-corrected column is present and `use_swain = TRUE`
(default), pooling uses its available values and the original df of
those contributors. There is no substitution of uncorrected values for
missing corrected rows, and a wholly unusable corrected column is an
error. A saturated `(0, 0)` absolute-fit result may contribute to
uncorrected pooling but leave the corrected cohort when its Swain
correction is unavailable. This can change the count and effective
sample size even if omitting that zero statistic leaves the pooled
chi-square and df unchanged.

If the corrected column is absent, pooling uses the uncorrected column
(with a warning for SB-FIML). If `use_swain = FALSE` but only the
corrected column exists, ordinary fit pooling warns and uses that
column; LRT pooling errors. The result records the effective
`chisq_source`, any `swain_fallback_note`, and the `included_clusters`
when IDs are available. The printed pooled-fit summary reports the
source, fallbacks, and any reported Swain omissions.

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

For constrained legacy scaled pooling, the scaling factor is calculated
from the original cluster dfs. Only then is the number of reused
reference parameters subtracted from the pooled reference df. The
resulting constrained scaled p-value is a nominal chi-square tail area
from an approximate reference distribution, not a calibrated joint test.

### Pooled RMSEA

Pooled RMSEA is a summary of approximate misfit across the clusters
contributing valid statistics. It is calculated from pooled chi-square
and degrees of freedom, rather than by averaging cluster-specific RMSEA
values. The calculation accounts for the number of contributing
clusters, following the multigroup RMSEA convention:

``` math
\text{RMSEA}_{\text{pooled}} = \sqrt{\max\left(0, \frac{J \cdot (\chi^2_{\text{pooled}} - df_{\text{pooled}})}{df_{\text{pooled}} \cdot N_{\text{eff}}}\right)}
```

Here:

- $`J`$ is the number of contributing clusters and $`N`$ their total
  sample size.
- $`N_{\text{eff}} = N - J`$ under the default Wishart likelihood, or
  $`N`$ under normal likelihood. Plain data frames without a
  `likelihood` attribute use $`N - J`$.
- $`df_{\text{pooled}}`$ includes the adjustment for reference
  parameters described above.

The chi-square and degrees of freedom are combined before applying the
lower bound of zero. The factor $`J`$ prevents RMSEA from becoming
smaller merely because more clusters with the same fit are included,
when each cluster is fitted independently (`constraint = "none"`).

For scaled pooling, the formula uses the pooled scaled chi-square
directly. This gives **scaled RMSEA**, which differs from lavaan’s
robust RMSEA. If Swain-corrected chi-squares are selected, RMSEA uses
those corrected values.

RMSEA is `NA` if any included cluster has a missing, nonfinite, or
nonpositive sample size, or if pooled degrees of freedom or effective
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
Wishart or `N` under normal likelihood), the method inverts
`T ~ chi-square(D, lambda)` and transforms the noncentrality limits as
`sqrt(J * lambda / (D * E))`. The lower endpoint is clipped to zero when
the inversion reaches the parameter boundary. If `T` is exactly zero,
both limits are `NA` with a diagnostic because noncentrality inversion
is undefined at that value.

The interval is opt-in and approximate. It is currently restricted to
configural, unscaled, uncorrected, standard ML fits with complete
continuous data and known homogeneous fitting provenance. It is
unavailable for Swain-corrected or scaled statistics, constrained fits,
and inputs without fitting provenance; unavailable limits are `NA` with
an `rmsea_ci_note` attribute. Requests on likelihood-ratio objects error
because their RMSEA uses a different normalization. Existing calibration
covers a limited design and does not establish general finite-sample
coverage. In particular, zero-boundary clipping can yield coverage above
the nominal level under exact fit. Interpret these limits as an
inferential approximation, not a universally calibrated interval.

### Optional pooled CFI/TLI and SRMR summary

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
Swain-corrected, its totals come from that column and a separate,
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
it is not immune to residual sampling variability. `"rmsea.robust"`,
`"cfi.robust"`, and `"tli.robust"` are available for the conservative
configural support described below.

### Robust pooled indices

For complete continuous data and independent configural fits, the robust
indices use each per-cluster model’s raw statistic and its own overall
robust scaling factor. Let $`c_j`$ and $`c_{0j}`$ be the target and
baseline factors, respectively, and let $`d_j`$ and $`d_{0j}`$ be their
original model dfs:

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
a scaling factor and remains in the matched cohort. Zero df with a
nonzero statistic is invalid.

This implementation supports effective lavaan estimator `ML` with
homogeneous original estimator `ML`, `MLM`, or `MLR`; one homogeneous
`satorra.bentler`, `yuan.bentler`, or `yuan.bentler.mplus` test; known
homogeneous Wishart/normal likelihood; continuous complete/listwise
data; and known `n_constrained = 0`. Shifted tests, FIML/other
missing-data paths, categorical data, constrained or unknown-provenance
fits return `NA` with a diagnostic. Use `fit_measures` to collect raw
`chisq`, original `df`, and `chisq.scaling.factor` for robust RMSEA.
Robust CFI/TLI additionally require baseline raw chi-square, baseline
df, and baseline scaling factors from the same fits and same matched
cohort. Request `use_swain = FALSE` for these uncorrected robust
indices.

The experimental `rmsea.robust.swain` and `cfi.robust.swain` instead
require an actually selected Swain-corrected target, with the same
provenance requirements and exactly the omnibus cohort. They apply Swain
to the raw target total, not to its robust mean-bias term or to either
baseline term. See
[`?pool_cluster_chisq`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
for details and limitations.

These are approximate descriptive pooled indices. The mean-bias
representation is supported for the listed robust test families under
their regularity conditions; the `yuan.bentler.mplus` trace-difference
correction is itself an approximation. This does not establish exact
finite-sample correction or equivalence to a jointly estimated
multigroup model.

For robust pooling, request raw target ingredients and (for robust
CFI/TLI) baseline ingredients in `fit_measures`; for example:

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

The pooled result carries `fit_index_methods` (how each index was
computed) and `fit_index_notes` (why an unavailable index is `NA`)
attributes, and the print method shows the optional indices and any
notes:

### Examples

``` r

library(lavaan)
library(clustinvar)
```

The pooled CFI/TLI/SRMR example below reuses the `ref_fit` object
defined in the setup chunk.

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

``` r

# (Re-established here so later examples are self-contained.)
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

With loadings constrained, degrees of freedom increase and chi-square
values generally rise compared to the configural case, reflecting the
added restriction.

**Pooled chi-square:**

``` r

pool_cluster_chisq(config_res)
#> Pooled chi-square(8) = 7.52, p = 0.481, RMSEA = 0
#>  n_clusters chisq.swain df scaling.factor p.value rmsea n_total
#>           4        7.52  8             NA   0.481     0      35
#> 
#> Pooled from `chisq.swain`.
```

The pooled result combines per-cluster statistics into a single omnibus
test. With Swain correction enabled, it pools the corrected chi-squares.

**Pooled chi-square with constrained model (df adjustment):**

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
#>    appear to be positive definite! The smallest eigenvalue (= -2.809088e-15) 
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
#>                0.790                 0.79013      FALSE
#>                0.210                 0.42071      FALSE
#>                0.737                 0.79013       TRUE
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

[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md)
orders models using median degrees of freedom and calls
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html)
per cluster. Ordering does not establish nesting: the caller must supply
nested models fitted to the same observations and observed variables
with compatible likelihoods and estimators.

The optional Swain correction uses the difference in degrees of freedom.
This is an approximate extension of the covariance-model correction and
applies when `df.diff > 0`, including when the larger model is
saturated. Pooled LRTs sum the difference statistics and adjust pooled
df for the difference in reused reference-parameter counts. Their
printed **RMSEA (LRT difference)** describes the model comparison,
rather than overall model fit: it uses the same effective sample size as
above but omits the cluster-count multiplier $`J`$. A missing,
nonfinite, or nonpositive sample size for any contributing cluster makes
only RMSEA unavailable; it does not change the statistic, df, or
p-value.

For independently fitted, standard unscaled ML comparisons with no
reused reference estimates, request
`fit_indices = "rmsea.diff.multigroup"` and `use_swain = FALSE` in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
to also report multigroup RMSEA-D. It multiplies the legacy difference
RMSEA by `sqrt(J)`, where `J` counts the clusters that actually
contribute. This is an index based on the pooled difference statistic
and df, not a subtraction of the endpoint RMSEAs. As above, the
effective sample size is `N` under normal likelihood and `N - J` under
Wishart;
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html)
uses `N` even under Wishart. Unsupported comparisons return `NA` for
this optional index with a diagnostic. Confidence intervals are not
provided.

## Cluster Admissibility and Filtering

### What admissibility means

[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
includes two diagnostic columns:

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
4.  For nonsaturated scaled models (MLR, Yuan-Bentler), the scaling
    factor is finite and positive.
5.  Lavaan’s post-check passes (no Heywood cases, negative variances, or
    non-positive-definite matrices).

Clusters skipped due to small sample size ($`n_j \leq P`$) or that fail
entirely remain `admissible = FALSE` with an explanatory note in
`admissibility_note`.

### How pooling handles admissibility

Legacy pooling requires finite, nonnegative chi-square and df values;
scaled pooling also requires a finite positive scaling factor, except
for saturated clusters with zero chi-square and df. It does not
otherwise filter by `admissible`. Use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to exclude post-check failures explicitly. Experimental Satterthwaite
pooling is stricter: it requires every selected cluster to be admissible
with an unbounded parameter space.

### Experimental global Satterthwaite pooling for MLMVS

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

The global scale is `sum(trace2) / sum(trace1)` and the reference df is
`sum(trace1)^2 / sum(trace2)`. The returned `structural.df` and
`local.effective.df` are separately reported for interpretation. This
mode requires complete continuous data, homogeneous unrounded MLMVS
components, and known independent fits; unsupported inputs error rather
than silently falling back to legacy pooling. Constraints/reference
reuse, shifted tests, FIML, Swain correction, LRTs, RMSEA intervals, and
optional fit indices are not supported. RMSEA is reported as
unavailable. This is an asymptotic moment approximation, not a
finite-sample calibration guarantee; treat results as experimental and
validate the intended design independently. The default
`pooling = "legacy"` is unchanged.

Use `clusters` to choose cluster IDs before those checks. IDs are
matched exactly after conversion to character; they are not row
positions. Repeated IDs are ignored, input row order is retained, and
unknown IDs cause an error. The requested set can be larger than the
contributing set because clusters with unusable statistics are excluded.
For example:

``` r

pool_cluster_chisq(config_res, clusters = c(1, 3, 5))
filter_clusters(config_res, clusters = c(1, 3, 5), admissible = FALSE)
```

[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
applies its admissibility and fit-quality filters after ID selection.
[`pool_cluster_mi()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_mi.md)
also supports `clusters`; by default it then keeps only admissible
clusters and pools each candidate over the clusters with finite
modification indices.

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
were dropped and why. Filtering a result does not recompute any existing
adjusted p-values; the adjustment still refers to the original family of
tests.

**Recommended practice:** Use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
before pooling when you intend to exclude clusters for structural or
fit-quality reasons. Otherwise,
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
uses clusters with usable statistics regardless of their `admissible`
status. For
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md),
filter both input results to the intended comparison set before running
the test; its multiplicity adjustment is then calculated over those
comparisons.

### Summarizing the distribution of per-cluster fit measures

Beyond the pooled omnibus result, it is often useful to describe how a
fit measure is distributed *across* clusters.
[`summarize_cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summarize_cluster_fit.md)
provides that summary:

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

The result is a data frame with one row per measure containing
`n_total`, `n_eligible`, `n_used`, `n_unusable`, `n_inadmissible`,
`n_admissibility_unknown`, quantiles (`q25`, `median`, `q75`, `q90`,
`iqr`, from `quantile(..., type = 7)`), and, when a cutoff is supplied,
`proportion_at_or_below` (the fraction of used values at or below the
cutoff). `measures = NULL` selects every RMSEA variant column present in
the result plus `srmr`; explicit names select exactly those columns, so
`"rmsea"`, `"rmsea.scaled"`, and `"rmsea.robust"` are never substituted
for one another. With `admissible = TRUE` (default), only clusters whose
`admissible` column is explicitly `TRUE` are eligible; the admissibility
counts always describe the full input independently of whether the
filter is applied. This is a descriptive distribution summary and is
separate from
[`summary.cluster_fit()`](https://marklhc.github.io/clustinvar/reference/summary.cluster_fit.md),
which continues to return the pooled omnibus result.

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

- **Adjusted p-values address multiplicity, subject to their
  assumptions.** BH adjustment does not make invalid or approximate
  p-values valid. If clusters were selected using observed fit, the
  results describe that selected set and selection may affect inference.

- **RMSEA thresholds should be applied cautiously at small $`n_j`$.**
  Even with Swain correction, RMSEA estimates from very small clusters
  are imprecise and may exceed conventional thresholds ($`> 0.08`$)
  without implying meaningful misfit.

- **Cluster-specific misfit is diagnostic, not automatically
  substantive.** Identifying which clusters show poor fit is a starting
  point for investigation, not proof of theoretical heterogeneity.
  Follow up with examination of modified indices, residual patterns, or
  alternative model specifications in the affected clusters.
