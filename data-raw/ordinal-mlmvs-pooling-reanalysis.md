# Saved-checkpoint reanalysis: global MLMVS pooling

## Procedure

`reprocess-ordinal-mlmvs-pooling.R` reanalyses the 400 existing checkpoints
under `data-local/ordinal-information-100/`; it launches no model fits. It uses
only `mean.var.adjusted` local records, retains matched available-statistic
cluster cohorts, and compares legacy package pooling, the sum of local MLMVS
statistics, and the global trace-moment adjustment. Direct trace moments are
compared with local scale/effective-df reconstructions. Source checkpoint MD5s
are recorded in the derived RDS and checked again after processing.

Run from the repository root:

```sh
INFO_DEFINE_ONLY=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript data-raw/reprocess-ordinal-mlmvs-pooling.R
```

Derived outputs are in `data-local/ordinal-mlmvs-pooling-reanalysis/`:
`reanalysis.rds`, `records.csv`, `summary.csv`, and `contrasts.csv`. Each
summary stratum retains generation cell, information setting, response, and J;
each cell has 100 replications before empty cohorts are omitted. Wilson
intervals are reported for rejection rates and paired replication-level
rejection differences are summarized with MCSEs.

## Numerical integrity

The reanalysis produced 14,339 matched-cohort records across the expected four
generation cells, six information settings, two paired response types, and
J = 1/10/50. No refits occurred. The maximum absolute disagreement between
the stored local scaling factor and `trace2 / trace1` was `1.82e-12`; the
maximum disagreement for fractional local df and `trace1^2 / trace2` was zero;
the stored adjusted statistic matched `raw_T / scaling` exactly at saved
precision. Checkpoint checksums were unchanged.

At J=1 the global procedure and the two comparators are algebraically identical
to the local test (aside from the cohort being empty when that sole cluster is
unusable). Under these archive settings the four J=1 and J=10 rejection
procedures also frequently coincide because local test scales are similar;
they diverge more at J=50 in some information settings.

For illustration, with ordinal scores and J=50, global rejection rates across
the four design cells ranged from .01 to .25 depending on cell and information
setting. In the skewed n_j=50 cell, examples include .15 for structured expected
information, .24 for unstructured expected information, .12 for structured
Hessian, and .01 for unstructured Hessian. These values are highly uncertain
with 100 replications (Wilson intervals are in `summary.csv`) and show that
the global procedure is not automatically calibrated or uniformly superior.
The sum-adjusted comparator varied substantially too (including strong
conservatism for some Hessian settings). The study is exploratory, not a
recommendation of an information option or pooling method.

## Scope and limitations

These are available-statistic cohorts, not strict full-cohort estimates: failed
or inadmissible local records are not treated as nonrejections. Each setting's
information choices can produce different valid cohorts. The dataset uses
numeric category scores, not ordinal likelihood estimation. Paired continuous
and ordinal responses share generated datasets, and J values are nested
prefixes, so neither responses nor J levels are independent replications.
One hundred replications cannot establish size near .05. Validate any intended
procedure with substantially more independent replications and prespecified
conditions before recommending it.
