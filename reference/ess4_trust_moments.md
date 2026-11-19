# Political trust sample moments from 28 countries

Country-level means, unbiased sample covariance matrices, and sample
sizes for five political trust items from the European Social Survey
Round 4, edition 4.5. The unweighted complete-case sample excludes
invalid responses and requires complete responses on the five included
items and two further trust items (`trstep` and `trstun`). These are
aggregate summaries, not individual responses. They reproduce the sample
used in the accompanying metric and scalar invariance vignette.

## Usage

``` r
ess4_trust_moments
```

## Format

A named list of 28 countries. Each element contains `covariance`,
`mean`, and `n`.

## Source

European Social Survey Round 4 Data (2008), edition 4.5,
<https://www.europeansocialsurvey.org/data>. The measurement model
follows Ruelens, Meuleman, and Nicaise (2018).
