# Restoring the archived regularized cluster-fit study

All commands assume the archive root is `$ARC`:

```sh
ARC=/home/marklai/scratch/clustinvar-research-archive/regularized-cluster-fit
```

## 1. Restore the Git history

```sh
mkdir -p /tmp/opencode/regularized-cluster-fit-restore
cd /tmp/opencode/regularized-cluster-fit-restore
git clone "$ARC/git/regularized-cluster-fit.bundle" study
cd study
git checkout research/regularized-cluster-fit
git rev-parse HEAD    # must print 2e303508e2e506d91207737faacccfe934477f80
```

The bundle contains every ref reachable from the study worktree, including the
`master` and sibling research branches as of the archive date.

## 2. Restore the untracked outputs

The study's results, scripts, logs, and frozen design all live in `data-raw/`,
which was untracked in the source worktree. Restore it from the tarball:

```sh
mkdir -p /tmp/opencode/regularized-cluster-fit-restore/data
cd /tmp/opencode/regularized-cluster-fit-restore/data
tar -I 'zstd -d -T0' -xf "$ARC/data-raw.tar.zst"
# produces ./data-raw/
```

## 3. Verify the restore

```sh
cd /tmp/opencode/regularized-cluster-fit-restore/data
awk -F, 'NR>1{print $3"  "$1}' "$ARC/MANIFEST.csv" > /tmp/opencode/verify.sha256
sha256sum -c --quiet /tmp/opencode/verify.sha256 && echo "ALL HASHES OK"
```

Expected: 2,528 files, 5.4 GB, `ALL HASHES OK`.

## 4. Regenerate the headline tables

No fitting is required and no random number generator is used.

```sh
cd /tmp/opencode/regularized-cluster-fit-restore/data
Rscript "$ARC/reproduction/reproduce-archive-tables.R" .
```

The script writes `reproduction-output/` next to the archived `data-raw/` and prints a
PASS/FAIL line per archived headline table. It recomputes:

- the main-panel size/power table (10 donor-design x focal-profile cells,
  `direct_eb_ml` and `original_Q_fit`, 2,000 targets per cell);
- the main-panel target-block confidence intervals;
- the fixed-panel per-target alternative-minus-null contrast;
- the matched-interior-null ROC calibration and AUC;
- the Neyman-Pearson power ceiling for the frozen residual-covariance
  alternative.

## What is intentionally not reproducible here

The 71-hour formal run itself is not rerun. The archived outputs are the record of
that run; the reproduction script only re-derives the reported summaries from them.
The formal run took ~3.23e8 optimizer fits and cannot be reconstructed from
summaries alone.
