# Phase 2: prespecified alternatives and Neyman–Pearson power ceilings

**Status:** Phase 2 gate. No size or power simulation was run, and no candidate
test was fitted. Everything below is an analytic or Monte Carlo ceiling for the
*most powerful* level-.05 test, so it bounds every candidate before any code is
written.

**Reproduce:** `Rscript data-raw/power-bounds-pure-configural.R` (about 20 s,
base R only, fixed seed `20261123L`). It writes
`data-raw/power-bounds-output/`. Two consecutive runs produce byte-identical
outputs.

---

## 1. Null and estimand

For a prespecified cohort of \(J\) independent clusters with complete iid Gaussian
observations, the structural null is

\[
H_0:\quad \Sigma_j=\lambda_j\lambda_j^\top+\operatorname{diag}(\psi_j),
\qquad \psi_j\ge 0,\quad j=1,\dots,J .
\]

Loadings, residual variances, means, and scales are free across clusters; the factor
variance is absorbed into \(\lambda_j\). A cluster whose loading direction changes but
stays one-factor is a **null case**, not a violation. Clusters are included by
prespecified design criteria, never by observed fit or convergence.

The inferential target is the **composite** null. Rejecting it is evidence that at
least one cluster departs; it does not identify the cluster.

## 2. Ceiling method

For an alternative \(A\), any level-.05 test of the composite null is also level .05
at every admissible one-factor \(Q\), so its power cannot exceed the Neyman–Pearson
power of the simple pair \((Q,A)\). I search for a small-KL \(Q\) by minimizing

\[
2D_{\mathrm{KL}}(A\|Q)=\operatorname{tr}(Q^{-1}A)-4+\log|Q|-\log|A|
\]

with deterministic multi-start L-BFGS-B over loadings in \([-2,2]\) and residual
variances in \([10^{-6},5]\), keeping only positive-definite solutions with
\(\psi>0\). Every verified admissible \(Q\) supplies a valid (possibly loose)
ceiling. The KL minimizer is a **search strategy**, not a proof of the tightest
bound: an independent audit found that \(1.01Q\) is admissible, raises
\(2D_{\mathrm{KL}}\) from .01327080 to .01346817, and **lowers** the ceiling from
8.552% to 8.403%, so \(Q\) is reported as an admissible candidate, not a proven
least favorable null.

For the simple pair with known mean, let \(W=mS\sim W_p(\Sigma,m)\) and
\(D=Q^{-1}-A^{-1}\). The exact statistic is

\[
T=m\log\frac{|Q|}{|A|}+\operatorname{tr}(DW)
  =m\log\frac{|Q|}{|A|}+\sum_i c_i\chi^2_{m,i},
\]

where the \(c_i\) are the (real, possibly signed) eigenvalues of \(D\Sigma\)
(similar to \(\Sigma^{1/2}D\Sigma^{1/2}\), so real even when \(D\) is
indefinite) and the chi-square terms are independent. The 95th
percentile under \(Q\) gives the level-.05 cutoff; the same representation under
\(A\) gives the power. Two oracle versions are reported:

- **full data**: \(m=n\) (known common mean);
- **centered contrasts**: \(m=n-1\), the natural reference for an aggregate built
  from within-cluster contrasts.

The frozen control uses 1,000,000 draws per hypothesis (Monte Carlo SE at most
0.03 percentage points at 10% power); each grid cell uses 50,000 draws (SE at
most 0.13 percentage points). The script fixes the seed, and two consecutive
runs produce byte-identical outputs.

**Cohorts.** With all \(J\) clusters affected by the same \(A\), the \(J\)
independent statistics sum, so \(m=Jn\) (full data) or \(m=J(n-1)\)
(centered). With one **known** affected cluster the
other clusters cancel from the likelihood ratio, and the ceiling equals the
individual ceiling at every \(J\). The latter is optimistic about knowing which
cluster is affected; it is not the location-unknown optimum.

**What these are not.** The archived frozen study reported df = 2 values of
5.50/6.01/6.53/7.05% at \(n=5/10/15/20\) for the same alternative. Those are
the **composite** likelihood-ratio approximation (\(10-8=2\)), not the
Neyman–Pearson ceiling, and they are not exact fixed-alternative power. They are
reproduced below only as a cross-check. All ceilings here are exact finite-sample
values for the simple pair; no exact finite-sample ceiling for the composite null is
claimed.

## 3. Frozen weak-signal control

The archived +.12 alternative: four indicators, \(\lambda_a=(.80,.70,.60,.50)\),
\(\psi=.36\), with \(\Sigma_{12}\) and \(\Sigma_{21}\) increased by .12.

| n | m (full) | NP ceiling, full | m (centered) | NP ceiling, centered |
|---:|---:|---:|---:|---:|
| 5 | 5 | 8.5% | 4 | 8.2% |
| 10 | 10 | 10.3% | 9 | 9.9% |
| 15 | 15 | 11.8% | 14 | 11.5% |
| 20 | 20 | 13.1% | 19 | 12.8% |

\(2D_{\mathrm{KL}}(A\|Q)=.013271\). The archived df = 2 composite approximation
(5.50/6.01/6.53/7.05%) reproduces exactly and is printed as a PASS line by the
script. The exact NP ceiling is 3.0–6.0 percentage points **higher** than that
approximation and still far below any useful level. An independent audit that
inverted the exact characteristic function (1,000,000 draws per hypothesis) obtained
8.55/10.27/11.77/13.15%, which agrees within Monte Carlo error.

**Decisive cross-check.** The archived formal EB validation rejected this same
alternative at 22.91% (`direct_eb_ml`) and 23.32% (`original_Q_fit`) with
\(n_f=5\) at nominal 5%. Any valid level-.05 test can reject that alternative
at most 8.5% of the time. The EB rejection rate is therefore 2.7 times the
maximum attainable power, which by itself proves the EB statistic was not a
level-.05 test and that its reported alternative rate was not power. This follows
from the alternative cells alone and is independent of the archived null-cell result.

## 4. Prespecified alternatives

Four indicators throughout. With \(B=0.49\,\mathbf1\mathbf1^\top+0.51 I_4\),
two item blocks \(\{1,2\}\) and \(\{3,4\}\):

- **W**: the archived +.12 control above.
- **F(c)**: two orthogonal unit-variance factors. First two loading rows
  \(0.8(1,c)/\sqrt{1+c^2}\), last two \(0.8(c,1)/\sqrt{1+c^2}\),
  uniqueness .36, for \(c=.75,.50,.25,0\). Diagonal is 1, within-block
  covariance .64, cross-block covariance \(1.28c/(1+c^2)\).
- **S/D/O**: \(B+rM\) with zero-diagonal \(M\) and \(r=.10,.20,.30\).
  **S** has \(M_{12}=M_{21}=1\), others zero. **D** has weights \(+1\)
  within blocks and \(+.25\) across blocks. **O** has \(+1\) within and \(-.50\)
  across. An opposing-sign cohort conjugates both \(A\) and \(Q\) by
  \(\operatorname{diag}(-1,1,1,1)\) in alternating clusters; this reverses
  tetrad signs without changing the ceiling.
- **H**: \(hh^\top+\operatorname{diag}(-.50,.75,.75,.75)\) with
  \(h=(\sqrt{1.5},.5,.5,.5)\). Positive definite (minimum eigenvalue
  .1603), **all tetrads zero**, but no admissible one-factor representation:
  the nonzero off-diagonals force \(\lambda_1^2=H_{12}H_{13}/H_{23}=1.5\) while
  \(H_{11}=1\).
- **N**: rotate the first two coordinates of \(.7\,\mathbf1\) by \(30^\circ\), leave
  the others and uniqueness .51 unchanged. This is a **null calibration case**.

All alternatives are positive definite. All selected nulls pass positive-definiteness
and \(\psi>0\).

| Case | \(2D_{\mathrm{KL}}\) | min \(\psi\) | min eigenvalue | tetrad \(1234\) | admissible null | zero tetrads |
|---|---:|---:|---:|---:|---|---|
| W | .013271 | .2345 | .2405 | .0360 | yes | no |
| F75 | .005978 | .3771 | .3600 | .0321 | yes | no |
| F50 | .101014 | .4453 | .3600 | .1475 | yes | no |
| F25 | .382044 | .4022 | .3600 | .3189 | yes | no |
| F00 | .526955 | .1587 | .3600 | .4096 | yes | no |
| S10 | .011487 | .4303 | .4100 | .0490 | yes | no |
| S20 | .038085 | .3268 | .3100 | .0980 | yes | no |
| S30 | .066959 | .2171 | .2100 | .1470 | yes | no |
| D10 | .033428 | .4600 | .4100 | .0829 | yes | no |
| D20 | .161868 | .4100 | .3100 | .1845 | yes | no |
| D30 | .470069 | .2857 | .2100 | .3049 | yes | no |
| O10 | .105653 | .5100 | .4100 | .1545 | yes | no |
| O20 | .406905 | .3680 | .3100 | .3240 | yes | no |
| O30 | .822579 | .2205 | .2100 | .5085 | yes | no |
| H | .146183 | \(10^{-6}\) | .1603 | 0 | yes | **yes** |
| N | 0 | .5100 | .5100 | 0 | yes | **yes** |

## 5. Individual-cluster ceilings

Percent power at nominal .05 for a single cluster.

| Case | 2KL | min psi | min eigen | full n=5 | n=10 | n=15 | n=20 | centered n=5 | n=10 | n=15 | n=20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| W | 0.01327 | 0.2345 | 0.2405 | 8.5 | 10.3 | 11.8 | 13.1 | 8.2 | 9.9 | 11.5 | 12.8 |
| F75 | 0.00598 | 0.3771 | 0.3600 | 7.4 | 8.5 | 9.4 | 9.9 | 7.6 | 8.3 | 9.2 | 10.2 |
| F50 | 0.10101 | 0.4453 | 0.3600 | 17.9 | 26.4 | 33.8 | 41.2 | 16.7 | 25.9 | 32.8 | 40.1 |
| F25 | 0.38204 | 0.4022 | 0.3600 | 37.4 | 60.8 | 78.0 | 88.1 | 31.2 | 56.5 | 75.0 | 86.9 |
| F00 | 0.52696 | 0.1587 | 0.3600 | 45.3 | 75.4 | 91.2 | 97.1 | 38.4 | 71.3 | 89.2 | 96.4 |
| S10 | 0.01149 | 0.4303 | 0.4100 | 8.3 | 10.2 | 11.5 | 12.9 | 7.9 | 9.7 | 11.1 | 12.4 |
| S20 | 0.03809 | 0.3268 | 0.3100 | 11.5 | 15.7 | 19.1 | 22.3 | 10.7 | 15.0 | 17.8 | 21.3 |
| S30 | 0.06696 | 0.2171 | 0.2100 | 14.4 | 20.1 | 25.7 | 30.7 | 12.9 | 19.2 | 25.1 | 30.4 |
| D10 | 0.03343 | 0.4600 | 0.4100 | 11.6 | 15.1 | 17.6 | 21.5 | 10.6 | 14.3 | 16.9 | 20.0 |
| D20 | 0.16187 | 0.4100 | 0.3100 | 23.4 | 35.6 | 46.1 | 55.2 | 20.7 | 34.1 | 44.1 | 53.1 |
| D30 | 0.47007 | 0.2857 | 0.2100 | 43.2 | 68.2 | 83.7 | 92.4 | 36.9 | 64.5 | 81.3 | 91.4 |
| O10 | 0.10565 | 0.5100 | 0.4100 | 19.0 | 26.7 | 35.1 | 42.5 | 17.1 | 25.1 | 32.7 | 41.4 |
| O20 | 0.40690 | 0.3680 | 0.3100 | 39.3 | 62.8 | 79.5 | 89.2 | 33.4 | 58.9 | 76.9 | 87.6 |
| O30 | 0.82258 | 0.2205 | 0.2100 | 63.6 | 93.5 | 99.1 | 99.9 | 53.0 | 90.0 | 98.7 | 99.8 |
| H | 0.14618 | 0.0000 | 0.1603 | 18.7 | 31.4 | 42.1 | 51.6 | 16.2 | 28.6 | 40.4 | 50.4 |
| N | 0.00000 | 0.5100 | 0.5100 | — | — | — | — | — | — | — | — |

The H row is the full-covariance oracle only. A tetrad-only aggregate has zero
population mean shift at H, so its power is its size, at most 5% (Section 7).

## 6. Cohort ceilings

Smallest cohort size \(J\in\{10,25,50,100\}\) that reaches 80% power, for
\(n=5/10/15/20\). A dash means every \(J\) fails at that \(n\). One known
affected cluster equals the individual row above at every \(J\) and is omitted.

| Case | smallest J, full n=5/10/15/20 | smallest J, centered n=5/10/15/20 |
|---|---|---|
| W | 100/50/50/25 | —/100/50/25 |
| F75 | —/—/100/100 | —/—/100/100 |
| F50 | 25/10/10/10 | 25/10/10/10 |
| F25 | 10/10/10/10 | 10/10/10/10 |
| F00 | 10/10/10/10 | 10/10/10/10 |
| S10 | —/100/50/50 | —/100/50/50 |
| S20 | 50/25/25/10 | 50/25/25/10 |
| S30 | 25/10/10/10 | 25/25/10/10 |
| D10 | 50/25/25/10 | 50/25/25/10 |
| D20 | 10/10/10/10 | 10/10/10/10 |
| D30 | 10/10/10/10 | 10/10/10/10 |
| O10 | 25/10/10/10 | 25/10/10/10 |
| O20 | 10/10/10/10 | 10/10/10/10 |
| O30 | 10/10/10/10 | 10/10/10/10 |
| H | 10/10/10/10 | 10/10/10/10 |
| N | —/—/—/— | —/—/—/— |

These are oracle ceilings with the affected clusters known. Cohort power
depends on **how many** clusters depart. It must never be extrapolated from
per-cluster rejection rates, and the all-affected column is the optimistic end of
the range.

## 7. H and N

- **H** is positive definite, has zero tetrads, and has no admissible one-factor
  representation. A tetrad-only aggregate therefore has zero population mean shift
  and power at most its size, about 5%. Detecting H requires a separate
  admissibility (distance-to-the-model) statistic with its own null calibration.
  The full-covariance ceiling at H is 18.7/31.4/42.1/51.6% for one cluster and
  reaches 80% at \(J=10\) for every \(n\); the failure is specific to the tetrad
  target, not a lack of information in the data.
- **N** is a loading rotation within the one-factor family, so it is a null case:
  \(2D_{\mathrm{KL}}=0\) and power equals size, at most 5%.

## 8. Go/no-go

Criterion: at least 80% oracle power at level .05 is *necessary* to proceed; it is
not evidence that a feasible test attains 80%. F50 and the .20 residual departures
are provisional minimum relevant effects and must be confirmed against the intended
application.

| Case | individual full (passing n) | one known affected | cohort all affected (smallest J) | tetrad-relevant |
|---|---|---|---|---|
| W | — | — | 100/50/50/25 | yes |
| F75 | — | — | —/—/100/100 | yes |
| F50 | — | — | 25/10/10/10 | yes |
| F25 | 20 | 20 | 10/10/10/10 | yes |
| F00 | 15, 20 | 15, 20 | 10/10/10/10 | yes |
| S10 | — | — | —/100/50/50 | yes |
| S20 | — | — | 50/25/25/10 | yes |
| S30 | — | — | 25/25/10/10 | yes |
| D10 | — | — | 50/25/25/10 | yes |
| D20 | — | — | 10/10/10/10 | yes |
| D30 | 15, 20 | 15, 20 | 10/10/10/10 | yes |
| O10 | — | — | 25/10/10/10 | yes |
| O20 | 20 | 20 | 10/10/10/10 | yes |
| O30 | 10, 15, 20 | 10, 15, 20 | 10/10/10/10 | yes |
| H | 15, 20 (full covariance only) | — | 10/10/10/10 (full covariance only) | **no** |
| N | null | null | null | **no** |

**Verdicts.**

- **Individual-cluster testing at \(n\le20\): NO-GO.** No single-cluster ceiling
  reaches 80% except at \(n=15\) or \(20\) for F25, F00, D30, O20, and O30,
  and those are only the most extreme departures in the grid. The frozen +.12 control reaches 8.5–13.1%.
- **One known affected cluster in a cohort: NO-GO as a design.** Its ceiling
  equals the individual ceiling at every \(J\), so it inherits the same narrow
  exceptions (F25, F00, D30, O20, O30 at \(n=15\) or \(20\)) and still
  requires knowing which cluster is affected.
- **Cohort of all-affected clusters: GO for at least one cell** (e.g. F50 at
  \(J=25,n=5\); F25, D20, O20, and O30 at \(J=10\) for every \(n\)). This is
  the only aggregate regime where 80% is attainable.
- **H: NO-GO for a tetrad-only aggregate.** GO only for a separate
  admissibility statistic, whose own null must be calibrated first.
- **N: NO-GO (null case).**

## 9. What a tetrad-only aggregate can and cannot detect

A sum of unbiased within-cluster squared tetrad departures accumulates signal
without cancellation when tetrad signs differ across clusters, and it is defined at
\(n=5\) without fitting a factor model. But it tests the implication "all
vanishing tetrads", not full configural fit:

- it cannot identify which cluster departs;
- it cannot detect H, whose tetrads vanish but whose uniquenesses are inadmissible
  under a one-factor model;
- its population mean shift is zero whenever the population tetrads are zero, so its
  ceiling is the size, not the full-covariance ceiling.

The full-covariance ceilings in Sections 5–6 are upper bounds for **any** test,
including a tetrad test; the tetrad test's attainable power is lower and must be
measured in Phases 3–4. Passing this gate means only that the aggregate regime is
worth prototyping.

## 10. Decision

**Phase 3 GO:** prototype a small aggregate of within-cluster squared tetrad
departures for departures shared by many clusters, with independent tests,
studentization and cluster-domination diagnostics, and a separate admissibility
statistic for the H-type blind spot.

**Phase 4 condition:** do not claim comprehensive configural fit, do not test
individual clusters at \(n=5\), and do not claim detection of a single moderately
departing cluster. Any cohort claim must be validated on independent cohorts with
matched true-null oracle references, \(B\ge399\), and roughly 1,900 independent
cohorts per primary null cell.
