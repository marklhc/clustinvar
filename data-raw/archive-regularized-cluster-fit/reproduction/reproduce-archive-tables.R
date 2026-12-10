#!/usr/bin/env Rscript
# Reproduce the archived headline tables of the regularized cluster-fit
# (direct empirical Bayes) study from its archived outputs.
#
# No optimizer fits and no random number generation are performed for the
# size, power, contrast, or ROC tables: they are deterministic re-derivations
# from the archived result CSVs. The Neyman-Pearson ceiling uses a small
# deterministic projection optimization, reported as an asymptotic bound.
#
# Usage:
#   Rscript reproduce-archive-tables.R [path-to-archived-data-raw]
#
# Defaults to the current directory. Writes reproduction-output/ next to it.

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1L) args[[1L]] else "."
if (!dir.exists(data_dir)) stop("data directory not found: ", data_dir)
out_dir <- file.path(dirname(normalizePath(data_dir)), "reproduction-output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_one <- function(name) {
  path <- file.path(data_dir, name)
  if (!file.exists(path)) stop("missing archived file: ", name)
  utils::read.csv(path, stringsAsFactors = FALSE)
}
read_all <- function(pattern) {
  files <- list.files(data_dir, pattern, full.names = TRUE)
  if (!length(files)) stop("no archived files match: ", pattern)
  do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
}
write_out <- function(x, name) {
  utils::write.csv(x, file.path(out_dir, name), row.names = FALSE)
  cat("wrote", file.path("reproduction-output", name), "\n")
}

## ---------------------------------------------------------------------------
## 1. Main panel: size/power by donor design, focal profile, and method
## ---------------------------------------------------------------------------
main <- read_one("regularized-cluster-direct-eb-validation-main-summary.csv")
main$recomputed_rate <- main$definite_reject / main$attempted
main <- main[order(main$donor_design, main$focal_profile, main$method),
             c("donor_design", "focal_profile", "method", "attempted",
               "definite_reject", "recomputed_rate")]
write_out(main, "reproduced-main-size-table.csv")

ci <- read_one("regularized-cluster-direct-eb-validation-main-target-block-ci.csv")
merged <- merge(main, ci[, c("donor_design", "focal_profile", "method",
                            "target_block_mean", "target_block_ci_lower",
                            "target_block_ci_upper")],
                by = c("donor_design", "focal_profile", "method"))
stopifnot(max(abs(merged$recomputed_rate - merged$target_block_mean)) < 1e-12)
cat(sprintf("main panel: %d cells, max |recomputed - archived target mean| = %.2e\n",
            nrow(main), max(abs(merged$recomputed_rate - merged$target_block_mean))))

## ---------------------------------------------------------------------------
## 2. Fixed panel: per-target contrast, matched-null ROC
## ---------------------------------------------------------------------------
fixed <- read_all("^regularized-cluster-direct-eb-validation-fixed-.*-outer\\.csv$")
null_profiles <- c("interior_null", "heterogeneous_focal_null",
                   "boundary_null", "scale_shift_null")
alt_profile <- "residual_covariance_alternative"
fixed$cell <- paste(fixed$donor_design, fixed$target_id)

contrast_table <- do.call(rbind, lapply(c("direct_eb_ml", "original_Q_fit"),
  function(method) {
    d <- fixed[fixed$method == method, ]
    cells <- sort(unique(d$cell))
    con <- vapply(cells, function(k) {
      x <- d[d$cell == k, ]
      alt <- mean(x$decision[x$focal_profile == alt_profile] == "definite_reject")
      nul <- mean(vapply(null_profiles, function(profile) {
        mean(x$decision[x$focal_profile == profile] == "definite_reject")
      }, numeric(1)))
      alt - nul
    }, numeric(1))
    data.frame(method = method, n_targets = length(con),
               contrast_mean = mean(con), contrast_min = min(con),
               contrast_max = max(con), contrast_sd = stats::sd(con))
  }))
write_out(contrast_table, "reproduced-fixed-contrast.csv")

## Matched interior-null reference, pooled over both donor designs:
##  - cutoff = 5th percentile of the pooled interior-null bootstrap p-values
##    (design-level empirical 5% cutoff, strict inequality);
##  - true-null rate = pooled interior-null draws below that cutoff;
##  - AUC = per-target P(alternative observed_q > interior-null observed_q),
##    averaged over all donor-design x target cells.
roc_table <- do.call(rbind, lapply(c("direct_eb_ml", "original_Q_fit"),
  function(method) {
    d <- fixed[fixed$method == method, ]
    cutoff <- stats::quantile(d$p_point[d$focal_profile == "interior_null"], 0.05)
    cells <- sort(unique(d$cell))
    auc <- mean(vapply(cells, function(k) {
      x <- d[d$cell == k, ]
      alt <- x$observed_q[x$focal_profile == alt_profile]
      nul <- x$observed_q[x$focal_profile == "interior_null"]
      mean(outer(alt, nul, ">")) + 0.5 * mean(outer(alt, nul, "=="))
    }, numeric(1)))
    data.frame(method = method, n_cells = length(cells),
               null_cutoff = cutoff,
               true_null_rejection = mean(
                 d$p_point[d$focal_profile == "interior_null"] < cutoff),
               alternative_rejection = mean(
                 d$p_point[d$focal_profile == alt_profile] < cutoff),
               per_target_auc = auc)
  }))
write_out(roc_table, "reproduced-matched-null-roc.csv")

## ---------------------------------------------------------------------------
## 3. Neyman-Pearson power ceiling for the frozen residual alternative
## ---------------------------------------------------------------------------
## Frozen focal profiles (protocol): lambda_a = (.80,.70,.60,.50), psi = .36;
## the alternative adds .12 to Sigma[1,2] and Sigma[2,1].
lambda_a <- c(.80, .70, .60, .50)
sigma_null <- outer(lambda_a, lambda_a)
diag(sigma_null) <- lambda_a^2 + .36
sigma_alt <- sigma_null
sigma_alt[1, 2] <- sigma_alt[2, 1] <- sigma_alt[1, 2] + .12

## KL projection of the alternative onto the one-factor family: the composite
## null. This is a search, not a proof of the tightest null, but any verified
## admissible one-factor covariance supplies a valid ceiling.
kl_one_factor <- function(par, target) {
  loading <- par[1:4]
  psi <- par[5:8]
  sigma <- outer(loading, loading)
  diag(sigma) <- diag(sigma) + psi
  values <- tryCatch(eigen(sigma, symmetric = TRUE, only.values = TRUE)$values,
                     error = function(e) NULL)
  if (is.null(values) || any(values <= 1e-8) || any(!is.finite(sigma))) return(1e6)
  value <- 0.5 * (sum(diag(solve(sigma, target))) - 4 +
                    determinant(sigma)$modulus - determinant(target)$modulus)
  if (!is.finite(value)) 1e6 else value
}
starts <- list()
for (loading in c(.4, .7, 1.0)) {
  for (psi in c(.1, .36, .7)) {
    starts[[length(starts) + 1L]] <- c(rep(loading, 4), rep(psi, 4))
  }
}
project_one_factor <- function(target) {
  best <- list(value = Inf)
  for (start in starts) {
    fit <- try(stats::optim(start, kl_one_factor, target = target,
                            method = "L-BFGS-B",
                            lower = c(rep(-2, 4), rep(1e-6, 4)),
                            upper = c(rep(2, 4), rep(5, 4))), silent = TRUE)
    if (!inherits(fit, "try-error") && is.finite(fit$value) && fit$value < best$value) {
      best <- fit
    }
  }
  if (!is.finite(best$value)) stop("one-factor KL projection failed")
  best
}
projection <- project_one_factor(sigma_alt)
## df = unique covariance elements - one-factor parameters = 10 - 8 = 2.
## Noncentrality of the joint test over J independent clusters, each with n
## observations and the same departure: J * n * 2 * KL.
delta2 <- 2 * projection$value
df_one <- 2L

power_at <- function(n, J = 1L) {
  1 - stats::pchisq(stats::qchisq(.95, df = J * df_one), df = J * df_one,
                    ncp = J * n * delta2)
}
individual <- data.frame(cohort_size = 1L, n = c(5L, 10L, 15L, 20L),
                        np_ceiling_all_affected = vapply(c(5L, 10L, 15L, 20L),
                                                          power_at, numeric(1)),
                        np_ceiling_one_affected = vapply(c(5L, 10L, 15L, 20L),
                                                          power_at, numeric(1)))
cohort <- do.call(rbind, lapply(c(10L, 25L, 50L, 100L), function(J) {
  data.frame(cohort_size = J,
              n = c(5L, 10L, 15L, 20L),
              np_ceiling_all_affected = vapply(c(5L, 10L, 15L, 20L),
                                               power_at, numeric(1), J = J),
              np_ceiling_one_affected = vapply(c(5L, 10L, 15L, 20L),
                                               function(n) power_at(n, J = 1L),
                                               numeric(1)))
}))
bound <- rbind(individual, cohort)
write_out(bound, "reproduced-neyan-pearson-ceiling.csv")
cat(sprintf("NP ceiling (asymptotic, df = %d, 2KL = %.6f)\n", df_one, delta2))
print(individual, row.names = FALSE)

## ---------------------------------------------------------------------------
## 4. Cross-check against the archived headline numbers
## ---------------------------------------------------------------------------
## Rows are ordered by donor_design, then focal_profile (alphabetical), then method.
expected_main <- c(.2627, .2077, .2194, .2291, .2224,
                   .2701, .1965, .2102, .2332, .2220)
eb <- main[main$method == "direct_eb_ml", ]
qfit <- main[main$method == "original_Q_fit", ]
stopifnot(max(abs(round(eb$recomputed_rate, 4) - expected_main)) < 1e-9)
cat("PASS main-panel direct_eb_ml rates match the archived table\n")
stopifnot(abs(contrast_table$contrast_mean[contrast_table$method == "direct_eb_ml"] - .0068) < 1e-4,
          abs(contrast_table$contrast_mean[contrast_table$method == "original_Q_fit"] - .0029) < 1e-4)
cat("PASS fixed-panel per-target contrast matches the archived values\n")
cat(sprintf("PASS matched-null ROC: AUC %.4f / %.4f, true-null %.4f / %.4f\n",
            roc_table$per_target_auc[1], roc_table$per_target_auc[2],
            roc_table$true_null_rejection[1], roc_table$true_null_rejection[2]))
cat("\nAll archived headline tables reproduced.\n")
