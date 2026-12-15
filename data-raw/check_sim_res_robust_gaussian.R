## Audit a completed companion run; does not fit models or start production.
source("data-raw/sim_res_robust_gaussian.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L)
  stop("Usage: Rscript data-raw/check_sim_res_robust_gaussian.R RUN_DIRECTORY")
out <- args[[1L]]
m <- readRDS(file.path(out, "manifest.rds"))
s <- readRDS(file.path(out, "summary.rds"))
a <- s$availability
r <- s$rates
p <- s$paired
stopifnot(identical(m$design, rg_design), m$reps == rg_reps[[m$mode]],
          identical(tools::md5sum(names(m$source_md5)), m$source_md5),
          nrow(unique(a[c("J", "n_j_base", "balance")])) == nrow(rg_design),
          nrow(s$timings) == nrow(rg_design) * ceiling(m$reps / 50),
          sum(s$timings$reps) == nrow(rg_design) * m$reps,
          all(a$n_attempted == a$J * m$reps))

e <- new.env()
load("data/sim_res.rda", envir = e)
load("data/sim_res_mlr.rda", envir = e)
if (nrow(s$errors)) {
  # The production replay may reproduce the historical MLR archive's
  # incomplete task. Reject unknown failures, and prove the known task
  # contributes no pooled p-values rather than being a non-rejection.
  recorded <- attr(e$sim_res_mlr, "simulation_provenance")$failure_diagnostics$incomplete_tasks
  stopifnot(identical(m$mode, "production"), nrow(recorded) == 1L)
  i <- recorded$design_row
  rep <- recorded$rep
  z <- s$errors
  stopifnot(nrow(z) == 8L,
    all(z$J == rg_design$J[i] & z$n_j_base == rg_design$n_j_base[i] &
      z$balance == rg_design$balance[i] & z$rep == rep & z$task_seed == rg_seed(i, rep)),
    all(grepl("The EM iterations failed", z$reference_error, fixed = TRUE)),
    all(!nzchar(z$fit_error)),
    nrow(unique(z[c("likelihood", "constraint", "estimator")])) == 8L)
  path <- file.path(out, sprintf("cell-%02d-batch-%02d.rds", i, (rep - 1L) %/% 50L + 1L))
  pools <- readRDS(path)$pools
  missing <- pools[pools$rep == rep, ]
  stopifnot(nrow(missing) > 0L, all(is.na(missing$p)), all(missing$n_used == 0L))
  cat("Historical incomplete task reproduced: cell", i, "replication", rep,
      "(ML and MLR reference EM failures). It contributes no p-values.\n")
}

has_n4 <- with(a, balance == "unbalanced" & n_j_base == 20L)
stopifnot(all(a$n_size_excluded[has_n4] == a$n_attempted[has_n4] / 2),
          all(a$n_size_excluded[!has_n4] == 0),
          all(a$n_attempted - a$n_size_excluded >= a$n_fit_returned),
          all(a$n_fit_returned >= a$n_stat_valid),
          all(a$n_fit_returned >= a$n_admissible),
          all(a$n_fallback[a$estimator != "MLR"] == 0L))
modern <- with(r, estimator %in% c("MLMV", "MLMVS"))
stopifnot(all(r$constraint[modern] == "none"), all(r$treatment[modern] == "base"),
          all(r$method[r$estimator == "MLMV"] == "local_sum"),
          all(r$estimator[r$method == "global"] == "MLMVS"),
          all(r$n_pool[with(r, balance == "unbalanced" & n_j_base == 20L &
                            availability == "full_requested")] == 0L),
          all(p$increased == 0L))
available <- subset(r, availability == "available" & cohort == "admissible_paired")
stopifnot(all(available$n_pool > 0L))
healthy <- with(a, n_stat_valid / (n_attempted - n_size_excluded))
cat("Valid statistic fractions among size-eligible slots:", range(healthy), "\n")
cat("Retest error slots:", sum(a$n_retest_errors), "; MLR fallback slots:", sum(a$n_fallback), "\n")
if (min(healthy) < .90) stop("Investigate low test validity before production")

base <- subset(r, availability == "available" & cohort == "legacy_paired" &
                 estimator %in% c("ML", "MLR") & treatment %in% c("base", "swain"))
base$archive_rate <- vapply(seq_len(nrow(base)), function(i) {
  k <- base[i, ]
  z <- if (k$estimator == "ML") e$sim_res else e$sim_res_mlr
  field <- paste0("Rej_", if (k$treatment == "swain") "swain_", k$likelihood,
                  if (k$constraint == "none") "_config" else "_metric")
  z[z$J == k$J & z$n_j_base == k$n_j_base & z$balance == k$balance, field]
}, numeric(1))
base$diff <- base$rate - base$archive_rate
# Pilot is a subset of the replay stream, and a historical result uses an
# older implementation. This score is an investigation aid, not a test.
base$diagnostic_z <- base$diff /
  sqrt(pmax(base$archive_rate * (1 - base$archive_rate), .01) / base$n_pool)
cat("Legacy rate comparison: mean/max absolute difference:",
    mean(abs(base$diff)), max(abs(base$diff)), "\n")
print(head(base[order(abs(base$diagnostic_z), decreasing = TRUE),
                c("J", "n_j_base", "balance", "estimator", "likelihood", "constraint",
                  "treatment", "n_pool", "rate", "archive_rate", "diff", "diagnostic_z")], 8L),
      row.names = FALSE)

batch <- list.files(out, "^cell-.*\\.rds$", full.names = TRUE)
cat("Saved batches:", length(batch), "; batch time (minutes):",
    sum(s$timings$elapsed) / 60, "; batch storage (MiB):", sum(file.size(batch)) / 2^20, "\n")
if (m$mode == "pilot") cat("Production projection at same worker count: hours",
  sum(s$timings$elapsed) * 25 / 3600, "; batch GiB", sum(file.size(batch)) * 25 / 2^30, "\n")

cat("\nMLM, J = 50, balanced (available admissible pools, and local rates):\n")
tab <- subset(available, estimator == "MLM" & J == 50L & balance == "balanced",
              select = c(n_j_base, likelihood, constraint, treatment, n_pool, rate, mcse,
                         mean_stat_over_df))
loc <- subset(s$local_rates, estimator == "MLM" & J == 50L & balance == "balanced",
              select = c(n_j_base, likelihood, constraint, treatment, n_local, rate))
names(loc)[names(loc) == "rate"] <- "local_rate"
print(merge(tab, loc, sort = TRUE), row.names = FALSE)

cat("\nConfigural, J = 50, balanced, normal likelihood (uncorrected):\n")
print(subset(available, constraint == "none" & J == 50L & balance == "balanced" &
      likelihood == "normal" & treatment == "base",
      select = c(n_j_base, estimator, method, n_pool, rate, mcse, mean_stat_over_df)),
      row.names = FALSE)
