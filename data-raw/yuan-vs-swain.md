# Yuan vs Swain vs Bartlett small-sample corrections

This note documents the research scripts that compare Yuan's (2005) small-sample
chi-square correction, as reported by Herzog and Boomsma (2009), with the package's
existing Swain (1975) correction and Bartlett's (1950) reference factor.

## Correction factors

For a covariance structure model with `k` latent variables, `p` observed variables,
`d` degrees of freedom, and `n = N - 1`:

```latex
b = 1 - \frac{4k + 2p + 5}{6n} \qquad \text{(Bartlett)}
```

```latex
y = 1 - \frac{2k + 2p + 7}{6n} \qquad \text{(Yuan)}
```

```latex
s = 1 - \frac{p(2p^2 + 3p - 1) - q(2q^2 + 3q - 1)}{12dn}
```

where

```latex
q = \frac{\sqrt{1 + 4p(p + 1) - 8d} - 1}{2}
```

Each factor multiplies the ordinary ML chi-square: `T_c = c * T_ML`. Because
`4k + 2p + 5 > 2k + 2p + 7` for `k > 1`, the factors satisfy
`b < y`. Yuan and Bartlett coincide exactly when `k = 1`. Swain does not use
`k`; its factor depends on `p`, `d`, and `n`. In the models studied by Herzog
and Boomsma the ordering is `b < y < s < 1`, so Swain is the least corrective
of the three (`T_MLb < T_MLy < T_MLs < T_ML`); that ordering is not universal.

The package's Swain factor is `.swain_correction_factor(df, n, p, n_minus)`. The new
internal helpers are `.bartlett_correction_factor()` and
`.yuan_correction_factor()`, with `.with_yuan_correction()` and
`.with_bartlett_correction()` adding `.yuan` / `.bartlett` columns to a retained
`cluster_fit`. `pool_cluster_chisq()` accepts `chisq.yuan`, `chisq.bartlett`,
`chisq.scaled.yuan`, and `chisq.scaled.bartlett`.

## Herzog and Boomsma (2009) worked example

Their application has `p = 25`, `d = 265`, and `N = 54` (`n = 53`). With
`T_ML = 398.291`, the Swain factor is `0.819`, giving `T_MLs = 326.240`,
`RMSEA_s = 0.066`, and a 90% CI `[0.037, 0.089]`. These values are reproduced
exactly by `.swain_correction_factor()` and `.pooled_rmsea_ci()`, and are checked
in `tests/testthat/test-yuan-correction.R` and by
`validate_hb_example()` in `data-raw/sim_hb2009_yuan.R`.

## Study families

All scripts run from the package root and write replicate-level provenance to the
gitignored `data-local/` directory. `SIM_DEFINE_ONLY=true` loads definitions
without running the grid; `SIM_REPS=100` runs a pilot; `SIM_PRODUCTION=true
SIM_REPS=2500 SIM_SEED=12345` runs the production grid. `SIM_CORES` controls
forking.

| Script | Family | Arms | Notes |
| --- | --- | --- | --- |
| `sim_res_yuan.R` | ordinary ML, clustered two-level CFA | raw, swain, yuan, bartlett | `k` in `{1, 2}`; `k = 1` makes Yuan equal Bartlett, so the `k = 2` arm is the informative comparison |
| `sim_res_mlr_yuan.R` | robust MLR, scaled omnibus | raw, swain, yuan, bartlett | Yuan/Bartlett applied to the scaled statistic are labelled heuristic; the `k = 2` arm again separates Yuan from Bartlett |
| `sim_res_ordinal_yuan.R` | ordinal category codes, ML and MLR | raw, swain, yuan, bartlett | categorical data violate the continuous-ML derivation, so all corrected arms are empirical extrapolations |
| `sim_hb2009_yuan.R` | faithful H&B (2009) single-level study | T_ML, T_MLb, T_MLy, T_MLs | 24 indicators, four factors, M0-M4, `N` in `{50, 75, 100, 150, 200}`; validates the reported example and reproduces relative bias and coverage |

The clustered studies are correctly specified under the configural and metric
nulls, so rejection rates at `alpha = .05` are size estimates. The H&B study
uses the population misspecifications in their Table 1 and reports relative mean
bias, relative SD bias, RMSEA, and 90% CI coverage for each estimator.

## The `k = 2` design

Yuan and Bartlett are identical for `k = 1`. To make the comparison
informative, `sim_res_yuan.R` and `sim_res_mlr_yuan.R` add an eight-indicator,
two-factor within model (`fw1 =~ y1 + y2 + y3 + y4`, `fw2 =~ y5 + y6 + y7 +
y8`) with correlated within factors (`rho = .30`). The grid keeps `J` in `{10, 50}`
and `n_j` in `{20, 50}` for `k = 2`, and the full `n_j = 500` cells for `k = 1`,
so the two arms are comparable in cost.

## Pilot check of the H&B design

A 100-replication pilot (`SIM_REPS=100 SIM_CORES=16`) reproduces the ordering in
H&B: the correction factors satisfy `b < y < s < 1` in every M0-M4 condition, and
the empirical relative mean bias satisfies `T_MLb < T_MLy < T_MLs` in all 25 cells.
At the null model (M0) with `N = 50`, the 90% CI coverage of the true RMSEA is
0.19 for uncorrected ML, 0.88 for Bartlett, 0.91 for Yuan, and 0.88 for Swain;
at `N = 200` it is 0.89, 0.95, 0.97, and 0.96. The uncorrected statistic is
badly anticonservative at small `N`. The package's lower bound is truncated at
zero, so the ideal coverage at M0 is 95%, not 90%; the M0 rows are therefore not
directly comparable to H&B's Tables 3-5, which use an untruncated noncentrality
interval. For the misspecified models (M1-M4), where the ideal is 90%, the pilot
tracks H&B's ordering and approximate coverage (for example M4 at `N = 50`: 0.70,
0.80, and 0.89 versus H&B's 0.76, 0.83, and 0.89 for Bartlett, Yuan, and
Swain). The pilot fits use the Wishart likelihood with `n = N - 1`, matching the
`N - 1` statistic in H&B; bias and coverage are evaluated against the minimum
discrepancy of the implemented population model (0.239, 0.469, 1.340, 2.266 for
M1-M4), which is close to but not identical to H&B's rounded Table 1 values
(0.241, 0.480, 1.349, 2.264). This is the pattern H&B report, and it is the
reason Swain remains the package's default. Fits with nonconvergence or an
improper solution are dropped and reported through `Valid_Reps` rather than
replaced by fresh draws as in H&B. The fits start from lavaan's defaults;
H&B started from population values.
`validate_hb_example()` reproduces the reported Swain factor, statistic, RMSEA, and
interval before the grid runs. The full production grid (2500
replications) is not bundled; the pilot output stays in `data-local/`.

## Pilot check of the clustered studies

### Robust MLR

A 100-replication pilot of the robust MLR generator produced a usable raw
pooled draw in all 20 design cells. Strict four-arm paired validity (all four
corrected pools on the same cohort with matching `J`, `df`, and `N`) is 0.934 overall
and is lowest in the severely unbalanced `J = 50, n_j = 50` conditions (0.23
at `k = 2` and 0.78 at `k = 1`); the
summary reports `Valid_<arm>` and `Valid_Reps` separately so raw availability is not
mistaken for a complete four-arm comparison. At `J = 10, n_j = 20, balanced` the
rejection rates at `alpha = .05` are:

| Arm | normal config | wishart config | normal metric | wishart metric |
| --- | --- | --- | --- | --- |
| raw | 0.310 | 0.360 | 0.380 | 0.470 |
| Swain | 0.190 | 0.230 | 0.200 | 0.310 |
| Yuan | 0.160 | 0.190 | 0.150 | 0.200 |
| Bartlett | 0.160 | 0.190 | 0.150 | 0.200 |

The `k = 1` rows confirm Yuan equals Bartlett. In the `k = 2` two-factor model the
same cell gives configural rejection rates of 1.000 (raw), 0.727 (Swain),
0.566 (Yuan), and 0.444 (Bartlett) under the normal likelihood.

### Ordinal scores

The 100-replication rerun completed all 56 cells. Every arm produced a pooled
result in every replication when pooling over available clusters. Requiring
every planned cluster to contribute was more restrictive: in only 22 of the 48
latent-response cells did every method retain at least 95% of replications under
that requirement. For some small, unbalanced conditions, no replication retained
every cluster. All usable MLR pools reported finite positive scaling factors.
At `k = 1`, Yuan and Bartlett produced identical statistics and contributing
clusters throughout the grid.

The table gives equal-cell averages of rejection rates at `alpha = .05` over
the 48 latent-response cells, using the available-cluster policy. Each rate is
computed on its arm's contributing clusters. Thresholding can change the
observed-score covariance model, so these rates are descriptive.

| Estimator | Likelihood | Constraint | Raw | Swain | Yuan = Bartlett |
| --- | --- | --- | --- | --- | --- |
| ML | normal | configural | 0.568 | 0.505 | 0.477 |
| ML | normal | metric | 0.810 | 0.756 | 0.722 |
| ML | Wishart | configural | 0.537 | 0.462 | 0.431 |
| ML | Wishart | metric | 0.785 | 0.721 | 0.691 |
| MLR | normal | configural | 0.392 | 0.317 | 0.288 |
| MLR | normal | metric | 0.834 | 0.780 | 0.746 |
| MLR | Wishart | configural | 0.420 | 0.339 | 0.314 |
| MLR | Wishart | metric | 0.856 | 0.806 | 0.771 |

### Ordinary ML

A 100-replication pilot of the ordinary-ML generator produced a usable raw
pooled draw in all 20 design cells. Averaged over the cells, the Wishart configural
rejection rates are 0.372 (raw), 0.337 (Swain), 0.325 (Yuan), and 0.325
(Bartlett) at `k = 1`, and 0.834, 0.522, 0.448, and 0.424 at `k = 2`. The
ordering `raw > Swain > Yuan > Bartlett` holds at `k = 2`; at `k = 1` Yuan and
Bartlett coincide. In the smallest cell (`J = 10, n_j = 20`, balanced) the
corrections overcorrect sharply because the between-cluster sample is tiny: the
Wishart configural rates are 0.090 (raw), 0.040 (Swain), 0.020 (Yuan), and
0.020 (Bartlett) at `k = 1`, and 0.850, 0.060, 0.010, and 0.000 at `k = 2`.

## Interpretation caveats

Yuan's factor is derived for ordinary ML covariance structure models. Applying it to
the robust scaled statistic (`sim_res_mlr_yuan.R`) or to ordinal category codes
(`sim_res_ordinal_yuan.R`) is a labelled heuristic; those arms are descriptive and
do not establish a valid robust or categorical correction. Swain is the package's
established correction, and the H&B single-level study is the direct validation of
the formulas.
