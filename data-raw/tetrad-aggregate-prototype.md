# Phase 3 prototype: cohort-level tetrad aggregate for pure configural fit

**Status:** research prototype, reviewed by the methodologist and independently
re-derived by the tester. Not promoted to `R/`.

**Scope.** The null is pure configural fit for a prespecified cohort of independent
clusters,

\[
H_0:\quad \Sigma_j=\lambda_j\lambda_j^\top+\operatorname{diag}(\psi_j),
\qquad \psi_j\ge 0,\quad\text{for every }j,
\]

with loadings, residual variances, means, and scales free across clusters. A
loading rotation that stays one-factor is a null case. The statistic is a **cohort
screen for a nonzero mean tetrad**, not a comprehensive configural
goodness-of-fit test. Its blind spots are stated in Sections 5, 6, and 8.

## 1. Statistic

For a cluster with \(n=5\) observations on \(p=4\) indicators, take four
orthonormal Helmert contrasts \(C\) (\(4\times5\)) and form
\(Y=CX\) (\(4\times4\)). The rows of \(Y\) are independent
\(N_p(0,\Sigma)\). For a tetrad \((a,b,c,d)\) and two disjoint rows \((u,v)\)
and \((w,x)\),

\[
T_{uv}=Y_{u1}Y_{u2}Y_{v3}Y_{v4}-Y_{u1}Y_{u3}Y_{v2}Y_{v4}
\]

is unbiased for
\(\tau_{1234}=\sigma_{12}\sigma_{34}-\sigma_{13}\sigma_{24}\), and \(T_{uv}\) and
\(T_{wx}\) are independent because they use disjoint rows. Averaging the three
disjoint pairings gives a per-cluster 3-vector \(t_j\).

**Exact linear dependency.** For any \(4\times4\) covariance,

\[
\tau_{1234}+\tau_{1342}=\tau_{1243},
\]

and the sample estimates satisfy the same identity exactly. Only **two** tetrads
are linearly independent; the prototype keeps \((t_{j1},t_{j2})\).

**Primary statistic (signed).** With \(J\) clusters,

\[
\bar t=\frac1J\sum_j t_j,\qquad
S=\frac1{J-1}\sum_j (t_j-\bar t)(t_j-\bar t)^\top,
\]

\[
T^2=J\,\bar t^\top S^{-1}\bar t,
\qquad
p=1-F_{2,J-2}\!\left(\frac{J-2}{2(J-1)}T^2\right).
\]

Under the Gaussian design with independent clusters and a full-rank aggregate
covariance, \(T^2\Rightarrow\chi^2_2\). The \(F_{2,J-2}\) reference is a
finite-sample approximation that is exact for i.i.d. bivariate Gaussian vectors,
**not** for these quartic contributions under arbitrary heterogeneity. The test is
therefore an **asymptotic cohort screen for a nonzero mean tetrad**, not a test with a
finite-sample level guarantee over the stated null. It cancels when the population
tetrads cancel across clusters (Sections 5 and 8).

**Secondary statistic (product).** The per-cluster inner product of two independent
tetrad-vector estimates, averaged over the three pairings,

\[
c_j=\frac13\sum_{\text{pairings }m}\sum_{k=1}^{3} A_{mk}B_{mk},
\qquad E(c_j)=\tau_j^\top\tau_j\ge 0.
\]

It is sign-invariant, degree eight, and tested **one-sided** with a \(t_{J-1}\)
reference. It is unbiased but much noisier than the signed statistic at \(n=5\).

Negative observed contributions are retained; clipping would destroy the null
centering.

## 2. Derivation and numerical checks

The Helmert contrasts are orthonormal to machine precision
(`max |C C' − I| = 2.2e-16`, `max |C 1| = 1.1e-16`). The estimator checks use
\(B=200{,}000\) single-cluster draws; `mcse` is the Monte Carlo standard error of
the mean.

| case | population signed | population \(\tau^\top\tau\) | MC signed | MC product | mcse signed | mcse product |
|---|---|---|---|---|---|---|
| null | 0 | 0 | 0.0001 | −0.0034 | 0.0010 | 0.0031 |
| W | 0.0360 | 0.002592 | 0.0354 | −0.0010 | 0.0010 | 0.0037 |
| O30 | 0.5085 | 0.517145 | 0.5111 | 0.5328 | 0.0024 | 0.0159 |
| F50 | 0.14746 | 0.043487 | 0.1472 | 0.0486 | 0.0017 | 0.0083 |
| H | 0 | 0 | 0.0005 | 0.0093 | 0.0018 | 0.0110 |

Both estimators are unbiased. The null is centered. The product estimator's
variance is much larger than the signed estimator's at \(n=5\). Scale
equivariance is exact: doubling one cluster multiplies the signed tetrad by \(16\)
and the product by \(256\), because both are degree-four and degree-eight
polynomials respectively.

## 3. Size under the null

\(B=2000\) for \(J\le100\), \(B=1000\) for \(J=500\); Monte Carlo SE of a
\(5\%\) rate is about \(0.005\) and \(0.007\) respectively. No replicate failed
(`failed_signed = failed_product = 0` in every cell).

| scenario | J | signed | product | signed max-share | product max-share |
|---|---|---|---|---|---|
| homogeneous | 10 | 0.0245 | 0.0185 | 0.242 | 0.563 |
| homogeneous | 25 | 0.0325 | 0.0320 | 0.139 | 0.408 |
| homogeneous | 50 | 0.0370 | 0.0345 | 0.087 | 0.327 |
| homogeneous | 100 | 0.0490 | 0.0285 | 0.054 | 0.252 |
| homogeneous | 500 | 0.0470 | 0.0470 | 0.017 | 0.116 |
| heterogeneous loadings | 10 | 0.0195 | 0.0220 | 0.244 | 0.562 |
| heterogeneous loadings | 25 | 0.0320 | 0.0295 | 0.141 | 0.421 |
| heterogeneous loadings | 50 | 0.0380 | 0.0280 | 0.091 | 0.334 |
| heterogeneous loadings | 100 | 0.0380 | 0.0345 | 0.056 | 0.256 |
| heterogeneous loadings | 500 | 0.0550 | 0.0410 | 0.018 | 0.121 |
| heterogeneous scales | 10 | 0.0030 | 0.0055 | 0.383 | 0.749 |
| heterogeneous scales | 25 | 0.0140 | 0.0170 | 0.245 | 0.602 |
| heterogeneous scales | 50 | 0.0160 | 0.0170 | 0.172 | 0.512 |
| heterogeneous scales | 100 | 0.0280 | 0.0265 | 0.114 | 0.414 |
| heterogeneous scales | 500 | 0.0320 | 0.0280 | 0.040 | 0.240 |
| mixed signs | 10 | 0.0135 | 0.0245 | 0.240 | 0.559 |
| mixed signs | 25 | 0.0330 | 0.0320 | 0.139 | 0.419 |
| mixed signs | 50 | 0.0325 | 0.0310 | 0.089 | 0.331 |
| mixed signs | 100 | 0.0475 | 0.0355 | 0.054 | 0.247 |
| mixed signs | 500 | 0.0550 | 0.0460 | 0.017 | 0.118 |

The signed test is calibrated within Monte Carlo error across the null
scenarios, with a mild conservative bias at small \(J\) and under scale
heterogeneity. The one-sided product test is also calibrated within Monte Carlo
error. The **signed** max-share is the relevant domination diagnostic; the product
max-share is larger and refers only to the product statistic.

## 4. Power on the Phase 2 grid

All \(J\) clusters affected. \(B=2000\) for \(J\le100\), \(B=1000\) for \(J=500\).

| case | 2KL (oracle) | \(\tau^\top\tau\) | J=10 | J=25 | J=50 | J=100 | J=500 |
|---|---|---|---|---|---|---|---|
| W | 0.0133 | 0.002592 | 0.022 | 0.048 | 0.067 | 0.097 | 0.423 |
| F50 | 0.1010 | 0.043487 | 0.037 | 0.102 | 0.243 | 0.466 | 0.997 |
| D20 | 0.1619 | 0.06808 | 0.045 | 0.156 | 0.359 | 0.660 | 0.999 |
| O20 | 0.4069 | 0.20995 | 0.083 | 0.362 | 0.771 | 0.981 | 1.000 |
| O30 | 0.8226 | 0.517145 | 0.153 | 0.706 | 0.973 | 1.000 | 1.000 |
| H | 0 | 0 | 0.022 | 0.034 | 0.048 | 0.045 | 0.050 |

The signed test has useful power for tetrad-visible departures at feasible
cohort sizes: O30 at \(J=25\) (0.71), O20 at \(J=50\) (0.77), F50 at
\(J=100\) (0.47), D20 at \(J=50\) (0.36). The frozen \(+.12\) alternative W is
tetrad-weak, so it needs about \(J=500\) to reach 0.42. H has every tetrad
exactly zero and its power stays at the nominal level for every \(J\): the tetrad
test cannot detect it.

The one-sided product statistic is weaker but not powerless: O30 reaches 0.76 at
\(J=500\) and 0.27 at \(J=100\); F50 reaches 0.07 at \(J=500\). At small \(J\)
its fourth-moment noise dominates.

## 5. Cancellation blind spot

Two constructions are reported.

**Approximate cancellation (odd-\(J\) flip).** Flip variable 1 in odd clusters.
Every cluster stays one-factor, and \(\tau^\top\tau\) is unchanged, but the mean
signed tetrad nearly cancels because one more cluster is flipped than not.

| case | J | signed | product |
|---|---|---|---|
| W | 25 | 0.027 | 0.033 |
| W | 100 | 0.041 | 0.035 |
| F50 | 25 | 0.030 | 0.028 |
| F50 | 100 | 0.041 | 0.052 |
| D20 | 25 | 0.027 | 0.033 |
| D20 | 100 | 0.046 | 0.053 |
| O20 | 25 | 0.019 | 0.036 |
| O20 | 100 | 0.033 | 0.103 |
| O30 | 25 | 0.021 | 0.080 |
| O30 | 100 | 0.023 | 0.278 |
| H | 25 | 0.025 | 0.023 |
| H | 100 | 0.039 | 0.044 |

**Exact cancellation (balanced \(+.12\)/\(-.12\)).** Half the clusters get
\(+.12\) on \(\sigma_{12}\), half get \(-.12\). Every cluster is a configural
violation, but the cohort-average tetrad is approximately zero (a 13/12
split at \(J=25\), exactly zero at even \(J\)).

| case | J | signed | product |
|---|---|---|---|
| balanced cancellation | 25 | 0.032 | 0.034 |
| balanced cancellation | 100 | 0.047 | 0.042 |

The signed test returns to the null level (not to nominal power) in both
constructions. The product test still detects the departure, but weakly at small
\(J\); it is not powerless, only noisier.

## 6. Sparse coherent departure

One affected cluster among \(J-1\) null clusters. The mean tetrad is \(\tau/J\), so
the signed test is nearly at the null level.

| case | J | affected | signed | product |
|---|---|---|---|---|
| W | 10 | 1 | 0.025 | 0.020 |
| W | 25 | 1 | 0.028 | 0.030 |
| W | 50 | 1 | 0.038 | 0.030 |
| W | 100 | 1 | 0.052 | 0.039 |
| O30 | 10 | 1 | 0.018 | 0.015 |
| O30 | 25 | 1 | 0.025 | 0.026 |
| O30 | 50 | 1 | 0.035 | 0.036 |
| O30 | 100 | 1 | 0.045 | 0.042 |

A single affected cluster is essentially undetectable at these cohort sizes. The
aggregate is a cohort screen, not a cluster screen.

## 7. Scale heterogeneity and domination

The `heterogeneous scales` null multiplies cluster \(j\)'s covariance by \(s_j^2\)
with \(s_j\) log-uniform on \(0.5\) to \(2\). The signed tetrad is degree four,
so its variance scales by \(s_j^8\); a few large-scale clusters dominate. The
signed max-share rises from \(0.04\) at \(J=500\) to \(0.38\) at \(J=10\), and the
signed test becomes conservative (size \(0.003\) to \(0.032\)) because the effective
cohort size is much smaller than \(J\). Report the signed max-share with the test;
do not interpret it as an effective cohort size without a separate validation.

## 8. Zero-tetrad configural violation

\(H=hh^\top+\operatorname{diag}(-0.5,0.75,0.75,0.75)\) with
\(h=(\sqrt{1.5},0.5,0.5,0.5)\). All three tetrads are exactly zero; the
minimum eigenvalue is \(0.1603>0\); and the implied one-factor loading is
\(\lambda_1^2=1.5>H_{11}=1\), so no admissible one-factor representation exists.
The signed and product tests are both at the null level for every \(J\). This is the
zero-tetrad blind spot: a tetrad-only statistic cannot test it, and a separate
distance-to-admissible-model statistic is required before combining.

## 9. Oracle comparison

The simple-pair Neyman–Pearson ceiling uses the **full** covariance information
from \(m=5J\) observations and the KL projection of the alternative onto the
one-factor family as a **specified admissible null**. It is an oracle bound, not a
proven least-favorable bound, and it uses known-mean \(5J\) observations rather
than the \(4J\) Helmert contrasts the prototype uses.

| case | J | signed power | oracle ceiling | 2KL | \(\tau^\top\tau\) |
|---|---|---|---|---|---|
| W | 10 | 0.022 | 0.208 | 0.0133 | 0.002592 |
| W | 50 | 0.067 | 0.567 | 0.0133 | 0.002592 |
| W | 100 | 0.097 | 0.822 | 0.0133 | 0.002592 |
| W | 500 | 0.423 | 1.000 | 0.0133 | 0.002592 |
| F50 | 10 | 0.037 | 0.717 | 0.1010 | 0.043487 |
| F50 | 100 | 0.466 | 1.000 | 0.1010 | 0.043487 |
| O30 | 10 | 0.153 | 1.000 | 0.8226 | 0.517145 |
| O30 | 50 | 0.973 | 1.000 | 0.8226 | 0.517145 |

The tetrad test is below the oracle ceiling at small \(J\), especially for W.
The gap is the price of using only two tetrads and losing one degree of freedom
per cluster to the Helmert contrasts. It shrinks as \(J\) grows and as the departure
becomes more tetrad-visible.

## 10. Failure handling

- \(J<3\): the Hotelling statistic is undefined; the prototype requires at least
  three clusters.
- Singular or ill-conditioned signed covariance: the replicate returns `NA` and is
  counted in `failed_signed`.
- Zero product variance: the replicate returns `NA` and is counted in
  `failed_product`.
- In all reported cells, `failed_signed = failed_product = 0`.

If both statistics are used, a joint decision rule needs its own calibration; the
prototype reports them separately and does not combine them.

## 11. Verdict

**GO for promotion as an asymptotic Gaussian-design cohort screen for a nonzero
mean tetrad**, with the following contract and limitations:

1. Primary: signed Hotelling \(T^2\) on the two independent tetrads, \(F_{2,J-2}\)
   reference as a finite-sample approximation, asymptotic \(\chi^2_2\) justification.
2. Secondary: one-sided sign-invariant product statistic, \(t_{J-1}\) reference.
3. Blind to exact cancellation (Section 5), sparse single-cluster departures
   (Section 6), and zero-tetrad violations (Section 8); a separate
   distance-to-admissible-model statistic is required for comprehensive configural
   goodness-of-fit.
4. Report the signed max-share; do not report it as an effective cohort size.
5. The oracle ceiling in Section 9 is not an attainable target.

**Recommended next step:** freeze this contract and validate it on whole cohorts
in Phase 4, with prespecified size tolerances, MC precision, near-degenerate nulls,
and sparse and scale-heterogeneous power cells. Do not tune further on the Phase 3
grid.

## 12. Reproduction

```sh
cd /home/marklai/scratch/clustinvar-pure-configural
Rscript data-raw/tetrad-aggregate-prototype.R
```

Runtime is about 17 s, base R only, seed `20261123L`. Outputs are written to
`data-raw/tetrad-aggregate-output/`.
