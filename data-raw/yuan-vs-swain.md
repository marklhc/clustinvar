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
q = \frac{1}{2}\left(1 + \sqrt{4p(p + 1) - 8d - 1}\right)
```

Each factor multiplies the ordinary ML chi-square: `T_c = c * T_ML`. Because
`4k + 2p + 5 > 2k + 2p + 7` for `k > 1`, the factors satisfy
`b < y`. Yuan and Bartlett coincide exactly when `k = 1`. Swain does not use
`k`; its factor can be smaller or larger than one depending on `p`, `d`, and `n`,
but for the models studied by Herzog and Boomsma it is the most corrective
(`T_MLb < T_MLy < T_MLs < T_ML`).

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

A 100-replication pilot (`SIM_REPS=100 SIM_CORES=8`) reproduces the ordering in
H&B: for every M0-M4 condition the relative mean bias satisfies
`T_MLb < T_MLy < T_MLs < T_ML`. At the null model (M0) with `N = 50`, the
90% CI coverage of the true RMSEA is 0.13 for uncorrected ML, 0.97 for Bartlett
and Yuan, and 0.90 for Swain; at `N = 200` it is 0.88, 1.00, 1.00, and 0.98.
The uncorrected statistic is badly anticonservative at small `N`, Swain is close to
nominal, and Bartlett/Yuan overcorrect at `N = 50`. This is the pattern H&B
report, and it is the reason Swain remains the package's default. The full
production grid (2500 replications) is not bundled; the pilot output stays in
`data-local/`.

## Pilot check of the clustered studies

A 100-replication pilot of the robust MLR generator produced valid pooled draws in
all 20 design cells (mean `Valid_Reps` = 0.934; the lowest cells are the severely
unbalanced `J = 50, n_j = 50` conditions). At `J = 10, n_j = 20, balanced` the
rejection rates at `alpha = .05` are:

| Arm | normal config | wishart config | normal metric | wishart metric |
| --- | --- | --- | --- | --- |
| raw | 0.310 | 0.360 | 0.380 | 0.470 |
| Swain | 0.190 | 0.230 | 0.200 | 0.310 |
| Yuan | 0.320 | 0.350 | 0.170 | 0.250 |
| Bartlett | 0.320 | 0.350 | 0.170 | 0.250 |

The `k = 1` rows confirm Yuan equals Bartlett. In the `k = 2` two-factor model the
same cell gives raw 1.000, Swain 0.727, Yuan 0.586, and Bartlett 0.525 under the
normal likelihood, so the ordering `raw > Swain > Yuan > Bartlett` matches the
algebra and the H&B pattern. The cell is badly misfit, so all arms still reject
often; the correction reduces but does not rescue the statistic there.

The ordinal generator pools the Swain arm through `use_swain = TRUE` (the corrected
column is not a legal `chisq_col`), and the ordinal `k = 1` model makes Yuan and
Bartlett identical. Ordinal corrected arms remain labelled heuristics.

A 100-replication pilot of the ordinary-ML generator produced all 20 design cells
with `Valid_Reps = 1`. Averaged over the cells, the Wishart configural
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
