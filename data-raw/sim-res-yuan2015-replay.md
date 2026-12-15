# Yuan 2015 comparison alongside `sim_res`

Yuan 2015 and the package's current Herzog–Boomsma (H&B) Yuan 2005 correction
disagreed on only **2 of 19,999 available matched pools** at the nominal 5%
level, both in the direction of fewer Yuan 2015 rejections. This is a
four-indicator extrapolation for Yuan 2015, not evidence that the corrections
are interchangeable for larger models.

## Configural Wishart ML: rejection at nominal 5%

The historical columns are the bundled `sim_res` rates. The four replay
columns use the **same contributors** within every pool, drawn from the
[Gaussian companion archive](sim_res_robust_gaussian.md) that reproduces the
`sim_res` design and seed mapping. Historical and replay rates need not use
the same contributors. Each row had 2,500 attempted replications.

| Clusters | Base N | Sizes | Matched pools | Full matched pools | `sim_res` raw | `sim_res` Swain | Matched raw | Matched Swain | Matched H&B Yuan 2005 | Matched Yuan 2015 |
|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 20 | Balanced | 0 | 0 | 10.36% | 3.88% | — | — | — | — |
| 50 | 20 | Balanced | 0 | 0 | 18.08% | 4.00% | — | — | — | — |
| 10 | 50 | Balanced | 2,500 | 2,495 | 5.72% | 4.16% | 5.72% | 4.16% | 3.40% | 3.36% |
| 50 | 50 | Balanced | 2,500 | 2,480 | 8.28% | 4.00% | 8.28% | 4.00% | 3.12% | 3.12% |
| 10 | 500 | Balanced | 2,500 | 2,500 | 4.96% | 4.76% | 4.96% | 4.76% | 4.76% | 4.76% |
| 50 | 500 | Balanced | 2,500 | 2,500 | 5.84% | 5.44% | 5.84% | 5.44% | 5.24% | 5.24% |
| 10 | 20 | Unbalanced | 0 | 0 | 7.80% | 5.64% | — | — | — | — |
| 50 | 20 | Unbalanced | 0 | 0 | 8.64% | 4.72% | — | — | — | — |
| 10 | 50 | Unbalanced | 2,499 | 0 | 11.96% | 3.92% | 5.76% | 4.72% | 4.48% | 4.44% |
| 50 | 50 | Unbalanced | 2,500 | 0 | 26.52% | 3.64% | 5.96% | 4.72% | 4.32% | 4.32% |
| 10 | 500 | Unbalanced | 2,500 | 2,500 | 5.40% | 5.00% | 5.40% | 5.00% | 4.88% | 4.88% |
| 50 | 500 | Unbalanced | 2,500 | 2,500 | 6.72% | 5.80% | 6.72% | 5.80% | 5.60% | 5.60% |

An em dash means no matched pool was available. At base N = 20, neither the
balanced nor the unbalanced sizes pass the retained-N cutoff of 50. At
unbalanced base N = 50, the replay uses exactly the 90-observation half in
each available pool (5 or 25 clusters); the other half has 10 observations.
The large drop from 26.52% historical raw to 5.96% matched raw in the
50-cluster row therefore reflects a change in the contributing clusters,
independent of the correction.

## Replay and scope

The [replay script](replay-sim-res-yuan2015.R) applies Yuan 2015 to unrounded
cluster-level Wishart chi-square statistics from the companion production
batches (source `23d8b799aa52788cc9ba96c502fe1e241903a946`). It uses converged,
admissible fits with valid archived statistics for all comparators and
retained N of at least 50. No models are refitted. The original covariance
inputs are absent from the saved records, so this arithmetic replay does not
repeat the current public API's provenance checks. The comparison covers
independent configural Wishart ML only; it does not extend to the normal or
reference-constrained metric arms in `sim_res`.

From the repository root, with the local companion archive available:

```sh
Rscript --vanilla data-raw/replay-sim-res-yuan2015.R \
  data-local/sim-res-robust-gaussian-production > sim-res-yuan2015-replay.csv
```

The CSV gives counts, rates, and Monte Carlo standard errors for available,
full requested, partial requested, and full size-eligible pools. It also
records the two directional Yuan 2005 vs. Yuan 2015 disagreement counts and the paired
Monte Carlo standard error. At a rate near 5%, 2,500 pools give a Monte Carlo
standard error of about 0.44 percentage points. The bundled `sim_res` and its
generator are unchanged.
