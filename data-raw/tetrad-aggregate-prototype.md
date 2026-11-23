# Phase 3 prototype: cohort-level tetrad aggregate for pure configural fit

**Status:** research prototype. Nothing here is package code.

**Scope.** The null is pure configural fit for a prespecified cohort of
independent clusters,

\[
H_0:\quad \Sigma_j=\lambda_j\lambda_j^\top+\operatorname{diag}(\psi_j),
\qquad \psi_j\ge 0,\quad\text{for every }j,
\]

with loadings, residual variances, means, and scales free across clusters. A
loading rotation that stays one-factor is a null case. The statistic below is a
**test of configural implications**, not a comprehensive configural
goodness-of-fit test. Its blind spots are stated explicitly.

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
\(T_{wx}\) are independent because they use disjoint rows. The three disjoint
pairings of the four rows give two independent estimates of each tetrad. Their
average is the per-cluster tetrad vector \(t_j\in\mathbb R^3\).

**Exact linear dependency.** For any \(4\times4\) covariance matrix the three
tetrads satisfy

\[
\tau_{1234}+\tau_{1342}=\tau_{1243},
\]

and the sample estimates satisfy the same identity exactly. Hence only **two**
tetrads are linearly independent, and the prototype keeps \((t_{j1},t_{j2})\).

**Primary statistic (signed).** With \(J\) clusters,

\[
\bar t=\frac1J\sum_j t_j,\qquad
S=\frac1{J-1}\sum_j (t_j-\bar t)(t_j-\bar t)^\top,
\]

\[
T^2=J\,\bar t^\top S^{-1}\bar t
\;\sim\;\frac{2(J-1)}{J-2}F_{2,J-2}
\quad\text{under }H_0,
\]

with the \(F\) reference giving the p-value. This is a cluster-robust Hotelling
test of the mean tetrad vector. It is calibrated for arbitrary cluster
heterogeneity, but it is a test of the **mean** tetrad and therefore cancels when
population tetrads have opposite signs across clusters.

**Secondary statistic (product).** The per-cluster inner product of two independent
tetrad-vector estimates, averaged over the three pairings,

\[
c_j=\frac13\sum_{\text{pairings }m}\sum_{k=1}^{3} A_{mk}B_{mk},
\qquad E(c_j)=\tau_j^\top\tau_j,
\]

is unbiased for the squared population tetrad departure and invariant to sign
flips. It is studentized by its cluster-robust variance with a \(t_{J-1}\)
reference. At \(n=5\) it is unbiased but far noisier than the signed statistic.

**Negative contributions are retained.** Clipping the observed contributions would
destroy the null centering.

## 2. Derivation and numerical checks

The Helmert contrasts are orthonormal to machine precision
(`max |C C' - I| = 2.2e-16`, `max |C 1| = 1.1e-16`). The estimator checks
below use \(B=200{,}000\) single-cluster draws. `mcse` is the Monte Carlo
standard error of the mean.

| case | population signed mean | population product | MC signed mean | MC product | mcse signed | mcse product |
|---|---|---|---|---|---|---|
| null | 0 | 0 | 0.0005 | 0.0015 | 0.0010 | 0.0032 |
| W | 0.0360 | 0.002592 | 0.0359 | 0.0026 | 0.0010 | 0.0039 |
| O30 | 0.5085 | 0.51714 | 0.5087 | 0.5121 | 0.0024 | 0.0156 |
| F50 | 0.1475 | 0.04349 | 0.1478 | 0.0447 | 0.0017 | 0.0081 |
| H | 0 | 0 | 0.0005 | 0.0015 | 0.0010 | 0.0032 |

The signed estimator is unbiased for the mean population tetrad; the product
estimator is unbiased for the squared population tetrad. The null is centered. The
product estimator's variance is much larger (about \(0.4\) to \(7\) across cases) than
the signed estimator's variance (about \(0.05\) to \(0.1\)).

Scale equivariance is exact: doubling one cluster multiplies the signed tetrad by
\(16\) and the product by \(256\), because both are degree-four polynomials.

## 3. Size under the null

\(B=2000\) for \(J\le100\), \(B=1000\) for \(J=500\). Monte Carlo SE of a
\(5\%\) rate is about \(0.005\) at \(B=2000\) and \(0.007\) at \(B=1000\).

| scenario | J | signed | product | mean max-share |
|---|---|---|---|---|
| homogeneous | 10 | 0.0245 | 0.0060 | 0.563 |
| homogeneous | 25 | 0.0325 | 0.0150 | 0.408 |
| homogeneous | 50 | 0.0370 | 0.0265 | 0.327 |
| homogeneous | 100 | 0.0490 | 0.0280 | 0.252 |
| homogeneous | 500 | 0.0470 | 0.0370 | 0.116 |
| heterogeneous loadings | 10 | 0.0195 | 0.0095 | 0.562 |
| heterogeneous loadings | 25 | 0.0320 | 0.0195 | 0.421 |
| heterogeneous loadings | 50 | 0.0380 | 0.0215 | 0.334 |
| heterogeneous loadings | 100 | 0.0380 | 0.0235 | 0.256 |
| heterogeneous loadings | 500 | 0.0550 | 0.0370 | 0.121 |
| heterogeneous scales | 10 | 0.0030 | 0.0005 | 0.749 |
| heterogeneous scales | 25 | 0.0140 | 0.0035 | 0.602 |
| heterogeneous scales | 50 | 0.0160 | 0.0095 | 0.512 |
| heterogeneous scales | 100 | 0.0280 | 0.0140 | 0.414 |
| heterogeneous scales | 500 | 0.0320 | 0.0280 | 0.240 |
| mixed signs | 10 | 0.0135 | 0.0125 | 0.559 |
| mixed signs | 25 | 0.0330 | 0.0160 | 0.419 |
| mixed signs | 50 | 0.0325 | 0.0295 | 0.331 |
| mixed signs | 100 | 0.0475 | 0.0310 | 0.247 |
| mixed signs | 500 | 0.0550 | 0.0340 | 0.117 |

The signed test is calibrated across the null scenarios, with a mild
conservative bias at small \(J\) and under scale heterogeneity, and a mild liberal
bias at \(J=500\) under heterogeneous loadings (0.055, about 0.7 MCSE above
0.05). The product test is badly conservative at small \(J\) and converges to
nominal only at large \(J\); it is not a practical primary test at \(n=5\).

## 4. Power on the Phase 2 grid

All \(J\) clusters affected. \(B=2000\) for \(J\le100\), \(B=1000\) for \(J=500\).

| case | 2KL (signed) | J=10 | J=25 | J=50 | J=100 | J=500 |
|---|---|---|---|---|---|---|
| W | 0.0133 | 0.022 | 0.048 | 0.067 | 0.097 | 0.423 |
| F50 | 0.1010 | 0.037 | 0.102 | 0.243 | 0.466 | 0.997 |
| D20 | 0.0681 | 0.045 | 0.156 | 0.359 | 0.660 | 0.999 |
| O20 | 0.2100 | 0.083 | 0.362 | 0.771 | 0.981 | 1.000 |
| O30 | 0.5171 | 0.153 | 0.706 | 0.973 | 1.000 | 1.000 |
| H | 0 (all tetrads) | 0.022 | 0.034 | 0.048 | 0.045 | 0.050 |

The signed aggregate has useful power for tetrad-visible alternatives at feasible
cohort sizes: O20 at \(J=50\) (0.77), O30 at \(J=25\) (0.71), F50 at \(J=100\)
(0.47), D20 at \(J=50\) (0.36). The frozen \(+.12\) alternative W is tetrad-weak
(2KL = 0.0133, population tetrads \(0.036,0.036,0\)), so it needs about
\(J=500\) to reach 0.42. H has every tetrad exactly zero, and its power is at the
nominal level for every \(J\): the tetrad test cannot detect it.

The product statistic has essentially no power at any feasible \(J\) for these
alternatives, even though it is unbiased. At \(n=5\) the fourth-moment noise of the
product swamps the squared signal.

## 5. Sign heterogeneity: the blind spot

Conjugate both the null and the alternative by \(\operatorname{diag}(-1,1,1,1)\) in odd
clusters. Every cluster remains valid under the null, and the product target
\(\tau^\top\tau\) is unchanged, but the mean signed tetrad cancels.

| case | J | signed | product |
|---|---|---|---|
| W | 25 | 0.027 | 0.018 |
| W | 100 | 0.041 | 0.026 |
| F50 | 25 | 0.030 | 0.017 |
| F50 | 100 | 0.041 | 0.028 |
| D20 | 25 | 0.027 | 0.009 |
| D20 | 100 | 0.046 | 0.029 |
| O20 | 25 | 0.019 | 0.012 |
| O20 | 100 | 0.033 | 0.041 |
| O30 | 25 | 0.021 | 0.028 |
| O30 | 100 | 0.023 | 0.131 |
| H | 25 | 0.025 | 0.018 |
| H | 100 | 0.039 | 0.027 |

The signed test returns to its nominal level. The product test still detects the
departure, but weakly: its power is roughly the same as in the same-sign case
(0.13 for O30 at \(J=100\)) and far below the signed test's same-sign power
(1.00). A cohort whose tetrad directions cancel is invisible to the signed test.

## 6. Scale heterogeneity and domination

The `heterogeneous scales` null multiplies cluster \(j\)'s covariance by
\(s_j^2\) with \(s_j\) spread log-uniformly from \(0.5\) to \(2\). Because the
signed tetrad is degree four, its variance scales by \(s_j^8\), so a few
large-scale clusters dominate. The mean max-share rises from \(0.24\) at \(J=500\)
to \(0.75\) at \(J=10\). The signed test stays conservative (size 0.003–0.032)
because the effective number of clusters is much smaller than \(J\). This is a
genuine limitation: under strong scale heterogeneity the aggregate loses power,
and the domination diagnostic must be reported with the test.

## 7. Comparison with the simple-pair Neyman–Pearson ceiling

The simple-pair NP ceiling uses the **full** covariance information from
\(m=5J\) observations, with the alternative's KL projection as the least favorable
null. It is an oracle benchmark, not an attainable target for a fitting-free tetrad
test, but it quantifies the cost of using only tetrads.

| case | J | signed power | NP ceiling |
|---|---|---|---|
| W | 10 | 0.022 | 0.205 |
| W | 50 | 0.067 | 0.570 |
| W | 100 | 0.097 | 0.826 |
| W | 500 | 0.423 | 1.000 |
| F50 | 10 | 0.037 | 0.713 |
| F50 | 100 | 0.466 | 1.000 |
| O30 | 10 | 0.153 | 1.000 |
| O30 | 50 | 0.973 | 1.000 |

The tetrad test is well below the full-covariance ceiling at small \(J\). The gap
is the price of using only the two independent tetrads and of losing one degree of
freedom per cluster to the Helmert contrasts. It shrinks as \(J\) grows and as the
departure becomes more tetrad-visible.

## 8. Verdict and scope claim

**GO for promotion as a calibrated, assumption-light cohort screen**, with these
limitations stated in the documentation:

1. It tests the **mean tetrad vector**, hence configural implications. A rejection
   is evidence against the joint null; it does not identify the offending cluster.
2. It is **blind to sign-heterogeneous cohorts** (Section 5) and to
   **zero-tetrad configural violations** such as H (Section 4). Those require a
   separate distance-to-admissible-model statistic.
3. It is **conservative under strong scale heterogeneity** (Section 6); report the
   domination diagnostic and the effective cohort size.
4. The **product statistic is a secondary sign-robust check only**; it is unbiased
   but powerless at \(n=5\).
5. The full-covariance NP ceiling is not attainable without fitting the
   one-factor model; the tetrad test trades that power for a fitting-free
   calculation.

**Recommended primary statistic:** the signed Hotelling \(T^2\) on the two
independent tetrads, with \(F_{2,J-2}\) reference and the product statistic as a
prespecified secondary. The next step is a frozen Phase 4 size-and-power validation
on whole cohorts, not further exploratory tuning.

## 9. Reproduction

```sh
cd /home/marklai/scratch/clustinvar-pure-configural
Rscript data-raw/tetrad-aggregate-prototype.R
```

Runtime is about 15 s, base R only, seed `20261123L`. Outputs are written to
`data-raw/tetrad-aggregate-output/`.
