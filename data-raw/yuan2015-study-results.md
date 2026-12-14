# Yuan 2015 calibration study: production results

[Production archive](https://github.com/marklhc/clustinvar/releases/tag/yuan2015-production-v1) ·
[Prespecified design](yuan2015-study.md) ·
[Exploratory pilots](https://github.com/marklhc/clustinvar/releases/tag/yuan2015-pilots-v1)

Yuan 2015 was closer to the nominal 5% rejection rate than Swain in all six
designs and closer than Herzog–Boomsma (H&B) Yuan 2005 in five. It still rejected
14.41% of full pools in the six-factor model with 50 observations per
cluster. The results support Yuan 2015 as a design-specific sensitivity
analysis; they do not support changing the package default or replacing H&B
Yuan 2005 across its existing uses.

## Exact-fit calibration

Each design had 2,500 attempts. The primary comparison uses **matched
full pools of 50 clusters**: all four methods used the same clusters, and
each cluster was fit once. The models have 24 continuous indicators and
use ordinary configural Wishart ML under Gaussian sampling.

| Factors | Observations per cluster | Full pools | Raw | Swain | H&B Yuan 2005 | Yuan 2015 (95% MC interval) |
|---:|:---|---:|---:|---:|---:|:---|
| 1 | 50 | 2,500 | 100.00% | 79.12% | 50.60% | 7.48% (6.51–8.58%) |
| 1 | Alternating 50/100 | 2,500 | 100.00% | 47.68% | 26.56% | 4.56% (3.81–5.45%) |
| 1 | 75 | 2,500 | 100.00% | 29.76% | 14.48% | 2.88% (2.29–3.61%) |
| 6 | 50 | 1,763 | 100.00% | 76.40% | 0.17% | 14.41% (12.85–16.12%) |
| 6 | Alternating 50/100 | 2,100 | 100.00% | 44.19% | 0.24% | 7.62% (6.56–8.83%) |
| 6 | 75 | 2,489 | 100.00% | 27.04% | 0.32% | 4.98% (4.19–5.91%) |

Intervals are pointwise Wilson intervals for Monte Carlo uncertainty. The
full-pool rate was 70.5% for six factors at N = 50, 84.0% for alternating
sizes, and 99.6% at N = 75. Rejection in the table is conditional on having
a full pool. Partial and method-specific pools are summarized separately.
For six factors at N = 50, 862 of the 125,000 unique null fits were
inadmissible.

At N = 50, switching from H&B Yuan 2005 to Yuan 2015 changed rejection by
**−43.1 percentage points** for one factor (paired 95% MC interval
−45.4 to −40.7) and **+14.2 points** for six factors (12.2 to 16.2). Mean
Yuan 2015 chi-square per df ranged from 0.997 to 1.008, but tail rejection
still ranged from 2.88% to 14.41%. Alternating 50/100 and equal N = 75 have
the same total sample size; the higher rejection under alternating sizes
occurred alongside lower full-pool availability for six factors, so their
conditional rates need not describe the same subset of replications.

## Misspecification

For Yuan 2015, nominal rejection in matched full pools ranged from
4.52% to 18.12% when 10 of 50 clusters were misspecified, and from 24.20%
to 42.06% when all clusters were misspecified. Full-pool availability can
also change under the alternative. These are rejection rates at the same
nominal cutoff, **not power compared at equal false-positive rates**. The
archive reports the denominators and paired changes for each design.

## Reproduce the tables

The production archive contains all 500 checkpoints (1.25 million unique
local fit records), the run manifest, checksums, population and public-API
parity checks, the frozen source tree, and the analysis outputs. It is
separate from the bundled `sim_res` datasets. `summary/primary.csv` provides
the primary rates, `summary/primary-paired.csv` the paired comparisons, and
`summary/pool-summary.csv` the alternative and partial-pool results.
In the archive, the method key `hb` identifies Yuan 2005. The frozen source
retains its historical package names; use it as shown below to reproduce the
archived results.

After extracting the archive, set `RUN` to the absolute path of the
extracted `yuan2015-study-production-v1` directory and run:

```sh
cd "$RUN/source"
Rscript --vanilla data-raw/yuan2015-study-summarize.R "$RUN" "$RUN/reproduced-summary"
```

Omit the last argument to verify checkpoints without writing a summary.
The summary can be regenerated without refitting. Refitting requires the
runtime recorded in `session.txt` and the manifest. In the original run,
resuming from the snapshot directory loaded a different set of development
namespaces, so continuation used the original checkout after verifying its
source and runtime against the manifest.
