# Two-factor Gaussian tetrad pilot

This is an exploratory experiment, not validation of a two-factor cohort test.
The existing `cluster_tetrad_screen()` decision and original validation are
unchanged. Neither pilot constrains loadings or residual variances to be equal
across clusters.

`two-factor-tetrad-pilot.R` generates four independent Gaussian Helmert-contrast
rows, as obtained from five independent Gaussian observations within each
cluster. The simple-structure population has three pure indicators per factor
and diagonal residual covariance, with loadings and uniquenesses varying
deterministically across clusters. It compares four anchored cross-block minors
(`cross`) and six tetrads using three items on one factor and one on the other
(`three-plus-one`). The latter set checks consistency of within-block and
cross-block covariances rather than just the rank of the cross block.

Each constraint set uses a separate fixed seed and 1,900 independent cohorts
per cell, with 26, 50, or 100 clusters. Cohorts have a common factor correlation
of 0, .1, or .4. The coherent alternative adds .30 to the residual covariance
between indicators 2 and 5 in every cluster. The balanced alternative adds
and subtracts .30 in matched parameter pairs; the sparse alternative affects
only one cluster. Additional cells vary the overall standard deviation across
clusters by a factor of two. The signed score uses an approximate Hotelling
reference; the squared-discrepancy score uses a one-sided t reference on
products formed from disjoint contrasts. Neither reference is claimed exact.

## Diagnostic results

Observed rejection rates (%) for 100 clusters, without scale heterogeneity:

| Factor correlation | Cross-block null | Cross-block coherent | 3+1 null | 3+1 coherent |
|---:|---:|---:|---:|---:|
| .0 | 4.5 | 3.9 | 3.7 | 99.8 |
| .1 | 4.2 | 6.1 | 3.5 | 99.9 |
| .4 | 4.1 | 42.0 | 4.1 | 99.9 |

Both statistics were available in every simulated cohort. Across the three
cohort sizes and factor correlations, signed null rejection was 2.5–4.5%
for cross-block and 2.6–4.1% for 3+1. In the 100-cluster scale stress at
factor correlation .4, signed coherent rejection dropped from 42.0% to
28.5% for cross-block and from 99.9% to 95.2% for 3+1. Under exact
cancellation, the squared score for 3+1 rejected 4.6–8.7% across cells and
the cross-block counterpart rejected 2.7–5.5%. Neither showed useful
detection of a single affected cluster.

At zero factor correlation the perturbation populates just one entry of the
cross block, which remains rank one. Every cross-block minor stays zero,
but some 3+1 tetrads are nonzero. This is a difference in the constraints
tested, not evidence that 3+1 is uniformly better. The next study should
prespecify a set of 3+1 constraints and test departures other than the
single coherent residual association here (including cross-loadings, weak
within-factor loadings, and stronger scale variation). These pilot outputs
do not support shipping a two-factor cohort p-value yet.

Reproduce from the repository root:

```sh
Rscript --vanilla data-raw/two-factor-tetrad-pilot.R cross
Rscript --vanilla data-raw/two-factor-tetrad-pilot.R three-plus-one
```

## Conventional CTA comparator

`two-factor-cta-benchmark.R` instead generates one independent Gaussian
sample per trial and calls `tetrad_cta()` on the same types of constraints.
The null-reference covariance is supplied from the simulation design,
not fitted to the sample. The simulation uses 1,000 independent samples
per cell. It deliberately includes five-row samples, for which the
six-variable sample covariance is singular. A missing p-value indicates
unavailable inference, not evidence in favor of the null.

At the .05 cutoff the benchmark gave the following rejection rates, conditional
on a p-value being available. Selected sample sizes are shown:

| Constraint set | Null correlation or alternative | n = 5 | n = 25 | n = 400 | n = 10,000 |
|---|---|---:|---:|---:|---:|
| Cross-block | Null, .4 | unavailable | 0.0% | 0.2% | 4.0% |
| Cross-block | Null, .1 | unavailable | 0.0% | 0.0% | 1.9% |
| Cross-block | Null, .0 | unavailable | unavailable | unavailable | unavailable |
| Cross-block | Alternative, .4 | unavailable | 0.0% | 96.3% | 100% |
| 3+1 | Null, .4 | unavailable | 0.0% | 2.7% | 5.7% |
| 3+1 | Null, .1 | unavailable | 0.0% | 2.0% | 5.3% |
| 3+1 | Null, .0 | unavailable | 0.0% | 2.7% | 4.7% |
| 3+1 | Alternative, .4 | unavailable | 0.0% | 100% | 100% |

Each displayed available cell returned all 1,000 p-values. At a null
correlation of zero the cross-block Jacobian vanishes at the supplied reference,
so that test remains unavailable even with a large sample. The 3+1 Jacobian
still uses nonzero within-factor covariances. These results illustrate slow
convergence of the reference in this model; they are not general sample-size
recommendations.

```sh
Rscript --vanilla data-raw/two-factor-cta-benchmark.R cross
Rscript --vanilla data-raw/two-factor-cta-benchmark.R three-plus-one
```
