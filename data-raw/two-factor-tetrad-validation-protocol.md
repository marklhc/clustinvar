# Two-factor signed cohort validation protocol

Freeze before executing the driver. Primary candidate: the six fixed 3+1
tetrads from the pilot, equally weighted by cluster, first four orthonormal
Gaussian contrasts from five prespecified rows, two-sided joint Hotelling
statistic with approximate F(q, J−q) reference, strict p < .05. The comparator
uses the four anchored cross-block minors on the **same** observations.
No subset selection, tuning, or fallback if the covariance is singular.

Each cell uses 1,900 independent cohorts and a separate cell seed derived
from 20261124. For diagnostic size-matched power, generate another 5,000
independent null cohorts per matching design; use the empirical 95th
percentile (order statistic, strict exceedance). This is a simulation
oracle cutoff for the specified null design, not an implementable
reference in practice. No bootstrap is used.

Grid: J = 25, 50, 100; factor correlation 0, .1, .4; three null designs
(heterogeneous loadings and uniquenesses on common scales; weak heterogeneous
loadings on common scales; heterogeneous loadings and uniquenesses with
fourfold range in cluster standard deviations). Benchmark coherent residual
associations +.30 and +.15 and a +.20 cross-loading on all clusters. Also
include +.30 in the first floor(J/2) or just the first cluster; balance
+/−.30 in matched pairs for exact cancellation (leave one cluster unchanged
if J is odd). Keep balanced cancellation on common scales, since changing
scales can destroy the population cancellation. The signed score is not
expected to detect sparse or cancelling departures.

## Gates for the 3+1 candidate

- In each of the 18 common-scale null cells, one-sided 95% exact binomial
  upper bound on operational rejection (rejects / attempts) at most .07.
  No lower size floor. Scale-stress nulls are diagnostic, with the same
  upper bound reported but not a release claim.
- Availability at least 99% in every cell; report availability and both
  per-attempt and conditional rejection. No treating unavailable as
  acceptance.
- In the ordinary common-scale design, operational power at J=100 at
  least .85 for +.30 and .50 for +.15, for **each** factor correlation.
  For the cross-loading at J=100, power at least .50 for each factor
  correlation. This requires breadth beyond the pilot's strong residual
  association. The comparator and matched results do not determine passage.
- For a gate failure, report the result as-is. Any redesigned procedure or
  narrower follow-up requires fresh cohorts. A pass would support only
  the tested Gaussian common-scale cohort screen, not arbitrary CFA,
  non-Gaussian data, five-percent size, or comprehensive configural fit.
