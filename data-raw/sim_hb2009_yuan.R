## Worked example and Monte Carlo adaptation of Herzog and Boomsma (2009).
##
## This script has two parts.
##
## 1. Deterministic validation of the reported worked example. With p = 25,
##    d = 265, N = 54, and T_ML = 398.291, H&B report Swain's factor 0.819,
##    T_MLs = 326.240, RMSEA_s = 0.066, and a 90% CI [0.037, 0.089]. The
##    helper `validate_hb_example()` checks these values against the package's
##    Swain factor and noncentral-chi-square interval.
##
## 2. Monte Carlo adaptation of the H&B design: a four-factor, 24-indicator
##    population model M0 with loadings 0.70, cross-loadings 0.35, factor
##    correlations 0.30, factor variances 1, and error variances 0.2405 for
##    x6/x7/x12/x13/x18/x19 and 0.5100 otherwise. Models M0-M4 introduce
##    the misspecifications in H&B Table 1. Sample sizes are N in
##    {50, 75, 100, 150, 200}. For each fit the script compares T_ML,
##    T_MLb (Bartlett), T_MLy (Yuan), and T_MLs (Swain) on relative mean
##    bias, relative SD bias, RMSEA, and 90% CI coverage. Fits use lavaan's
##    default starts and omit failed or improper fits; H&B used population
##    starts and replacement draws for improper fits.
##
## Yuan and Bartlett are derived for ordinary ML covariance structure models, so
## their performance here is a direct check of H&B's single-level claims, not a
## clustered extension.
##
## Run from the package root.
##   Deterministic example only:
##     Rscript -e 'Sys.setenv(SIM_DEFINE_ONLY="true"); source("data-raw/sim_hb2009_yuan.R"); validate_hb_example()'
##   One-dataset smoke check:
##     Rscript -e 'Sys.setenv(SIM_DEFINE_ONLY="true"); source("data-raw/sim_hb2009_yuan.R"); sanity_check_hb2009_yuan()'
##   Pilot:
##     SIM_REPS=100 Rscript data-raw/sim_hb2009_yuan.R
##   Production (writes data-local/ only; 10,000 replications):
##     SIM_PRODUCTION=true SIM_REPS=10000 SIM_SEED=12345 Rscript data-raw/sim_hb2009_yuan.R
##
## Controls: SIM_REPS, SIM_SEED, SIM_CORES, SIM_PRODUCTION, SIM_DEFINE_ONLY.

if (!file.exists("DESCRIPTION") || !dir.exists("R")) {
  stop("Run this script from the clustinvar package root.")
}
for (pkg in c("devtools", "lavaan")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing package: ", pkg)
}
devtools::load_all(".", quiet = TRUE)

hb_flag <- function(name, default = FALSE) {
  x <- tolower(Sys.getenv(name, if (default) "true" else "false"))
  if (!x %in% c("true", "false", "1", "0")) stop(name, " must be true/false.")
  x %in% c("true", "1")
}
hb_integer <- function(name, default, lower = 1L) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(x) != 1L || !is.finite(x) || x != floor(x) ||
      x < lower || x > .Machine$integer.max) stop("Invalid value for ", name)
  as.integer(x)
}

hb_production <- hb_flag("SIM_PRODUCTION")
hb_define_only <- hb_flag("SIM_DEFINE_ONLY")
hb_reps <- hb_integer("SIM_REPS", if (hb_production) 10000L else 100L)
hb_seed <- hb_integer("SIM_SEED", 12345L, lower = 0L)
hb_cores <- hb_integer("SIM_CORES", max(1L, min(50L, parallel::detectCores() - 1L)))
if (hb_production && (hb_reps != 10000L || hb_seed != 12345L)) {
  stop("Production run requires SIM_REPS=10000 and SIM_SEED=12345.")
}

# -------------------------------------------------------------------
# 1. Population model M0 and misspecifications M1-M4 (H&B Table 1)
# -------------------------------------------------------------------
hb_indicators <- paste0("x", 1:24)

# Main-loading blocks: six indicators per factor.
hb_main <- list(
  f1 = 1:6,
  f2 = 7:12,
  f3 = 13:18,
  f4 = 19:24
)

# Cross-loadings in M0: one per special indicator (H&B Figure 1).
hb_cross_m0 <- list(
  c(factor = 2L, item = 6L),
  c(factor = 1L, item = 7L),
  c(factor = 3L, item = 12L),
  c(factor = 2L, item = 13L),
  c(factor = 4L, item = 18L),
  c(factor = 3L, item = 19L)
)

hb_cross_m1 <- hb_cross_m0[!vapply(hb_cross_m0, function(p) {
  p[["factor"]] == 4L && p[["item"]] == 18L
}, logical(1))]

hb_cross_m2 <- hb_cross_m1[!vapply(hb_cross_m1, function(p) {
  p[["factor"]] == 3L && p[["item"]] == 19L
}, logical(1))]

hb_cross_m3 <- list()

# M4 keeps the reallocated cross-loadings f1 -> x7, f2 -> x13, f3 -> x19
# and drops the main loadings of x7, x13, x19 on their original factors.
hb_cross_m4 <- list(
  c(factor = 1L, item = 7L),
  c(factor = 2L, item = 13L),
  c(factor = 3L, item = 19L)
)

hb_models <- list(
  M0 = list(main = hb_main, cross = hb_cross_m0, drop_main = integer()),
  M1 = list(main = hb_main, cross = hb_cross_m1, drop_main = integer()),
  M2 = list(main = hb_main, cross = hb_cross_m2, drop_main = integer()),
  M3 = list(main = hb_main, cross = hb_cross_m3, drop_main = integer()),
  M4 = list(main = hb_main, cross = hb_cross_m4, drop_main = c(7L, 13L, 19L))
)

# Population F0 from H&B Table 1 (reported values), kept for comparison.
hb_population_f0 <- c(M0 = 0.000, M1 = 0.241, M2 = 0.480, M3 = 1.349, M4 = 2.264)
hb_population_df <- c(M0 = 240L, M1 = 241L, M2 = 242L, M3 = 246L, M4 = 246L)

# Loading matrix (24 x 4) and error variances for the population model.
hb_loadings <- function(model) {
  lambda <- matrix(0, nrow = 24L, ncol = 4L)
  for (factor in seq_along(model$main)) {
    lambda[model$main[[factor]], factor] <- 0.70
  }
  for (pair in model$cross) {
    lambda[pair[["item"]], pair[["factor"]]] <- 0.35
  }
  for (item in model$drop_main) {
    factor <- which(vapply(model$main, function(x) item %in% x, logical(1)))
    lambda[item, factor] <- 0
  }
  lambda
}

hb_phi <- matrix(0.30, nrow = 4L, ncol = 4L)
diag(hb_phi) <- 1

hb_theta <- rep(0.5100, 24L)
hb_theta[c(6L, 7L, 12L, 13L, 18L, 19L)] <- 0.2405

hb_sigma0 <- hb_loadings(hb_models$M0) %*% hb_phi %*%
  t(hb_loadings(hb_models$M0)) + diag(hb_theta)

# lavaan syntax for a fitted model. All loadings are free and factor
# variances are fixed to one (`std.lv = TRUE`), matching H&B's parameter count.
hb_model_syntax <- function(model) {
  main <- vapply(seq_along(model$main), function(factor) {
    items <- setdiff(model$main[[factor]], model$drop_main)
    sprintf("f%d =~ %s", factor, paste(hb_indicators[items], collapse = " + "))
  }, character(1))
  cross <- vapply(model$cross, function(pair) {
    sprintf("f%d =~ %s", pair[["factor"]], hb_indicators[pair[["item"]]])
  }, character(1))
  paste(c(main, cross), collapse = "\n")
}

# The implemented population models are fitted to their own population
# covariance matrix. Their minimum discrepancies are close to, but not identical
# to, the rounded Table 1 values, so bias and coverage use the fitted target.
hb_population_f0_fitted <- local({
  S <- hb_sigma0
  dimnames(S) <- list(hb_indicators, hb_indicators)
  vapply(names(hb_models), function(model) {
    fit <- lavaan::cfa(
      hb_model_syntax(hb_models[[model]]), sample.cov = S,
      sample.nobs = 1e6, std.lv = TRUE, estimator = "ML",
      likelihood = "wishart", se = "none"
    )
    unname(lavaan::fitMeasures(fit, "chisq")[["chisq"]]) / (1e6 - 1)
  }, numeric(1))
})

# Fit one model to one data set with ordinary ML.
hb_fit <- function(model, dat) {
  fit <- try(suppressWarnings(lavaan::cfa(
    hb_model_syntax(model), data = dat, std.lv = TRUE,
    estimator = "ML", likelihood = "wishart", se = "none", baseline = FALSE
  )), silent = TRUE)
  if (inherits(fit, "try-error") || !isTRUE(lavaan::lavInspect(fit, "converged"))) {
    return(NULL)
  }
  # H&B replaced improper solutions with fresh draws. Filtering them here
  # makes the replication conservative and keeps the failure rate visible as
  # `1 - Valid_Reps`.
  if (!isTRUE(tryCatch(lavaan::lavInspect(fit, "post.check"),
                        error = function(e) FALSE))) {
    return(NULL)
  }
  fm <- lavaan::fitMeasures(fit, c("chisq", "df"))
  if (!is.finite(fm[["chisq"]]) || !is.finite(fm[["df"]]) || fm[["df"]] <= 0) {
    return(NULL)
  }
  list(T = unname(fm[["chisq"]]), df = unname(fm[["df"]]))
}

# -------------------------------------------------------------------
# 2. Corrections and noncentral-chi-square RMSEA interval
# -------------------------------------------------------------------
hb_corrected <- function(T, df, N, p) {
  n <- N - 1
  k <- 4L
  b <- 1 - (4 * k + 2 * p + 5) / (6 * n)
  y <- 1 - (2 * k + 2 * p + 7) / (6 * n)
  s <- clustinvar:::.swain_correction_factor(df, n, p)
  list(
    ML = T,
    MLb = b * T,
    MLy = y * T,
    MLs = s * T
  )
}

hb_rmsea <- function(T, df, N) {
  n <- N - 1
  sqrt(max(0, (T - df) / (df * n)))
}

hb_ci <- function(T, df, N) {
  ci <- clustinvar:::.pooled_rmsea_ci(T, df, n = N - 1, n_clusters = 1, conf_level = 0.90)
  c(lower = ci$lower, upper = ci$upper)
}

# -------------------------------------------------------------------
# 3. Deterministic validation of the reported worked example
# -------------------------------------------------------------------
validate_hb_example <- function() {
  p <- 25L
  d <- 265L
  N <- 54L
  T_ml <- 398.291
  s <- clustinvar:::.swain_correction_factor(d, N - 1, p)
  T_mls <- s * T_ml
  rmsea <- hb_rmsea(T_mls, d, N)
  ci <- hb_ci(T_mls, d, N)

  stopifnot(isTRUE(all.equal(s, 0.819, tolerance = 1e-3, scale = 1)))
  stopifnot(isTRUE(all.equal(T_mls, 326.240, tolerance = 1e-3, scale = 1)))
  stopifnot(isTRUE(all.equal(rmsea, 0.066, tolerance = 1e-3, scale = 1)))
  stopifnot(isTRUE(all.equal(unname(ci["lower"]), 0.037, tolerance = 1e-3, scale = 1)))
  stopifnot(isTRUE(all.equal(unname(ci["upper"]), 0.089, tolerance = 1e-3, scale = 1)))

  cat(sprintf(
    paste0("H&B example validated: s = %.3f, T_MLs = %.3f, ",
           "RMSEA = %.3f, 90%% CI [%.3f, %.3f]\n"),
    s, T_mls, rmsea, ci[["lower"]], ci[["upper"]]
  ))
  invisible(TRUE)
}

# -------------------------------------------------------------------
# 4. Monte Carlo design and analysis
# -------------------------------------------------------------------
hb_design <- expand.grid(
  N = c(50L, 75L, 100L, 150L, 200L),
  model = names(hb_models),
  stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE
)

hb_arm_names <- c("ML", "MLb", "MLy", "MLs")

hb_empty <- function() {
  stats::setNames(rep(NA_real_, length(hb_arm_names) * 4L + 1L),
                  c(paste0(rep(hb_arm_names, each = 4L),
                           rep(c("_T", "_rmsea", "_lower", "_upper"), times = 4L)),
                    "df"))
}

hb_analyze <- function(condition, dat) {
  model <- hb_models[[condition$model]]
  fit <- hb_fit(model, dat)
  if (is.null(fit)) return(hb_empty())

  out <- hb_empty()
  corrected <- hb_corrected(fit$T, fit$df, condition$N, 24L)
  for (arm in hb_arm_names) {
    T_arm <- corrected[[arm]]
    ci <- hb_ci(T_arm, fit$df, condition$N)
    out[paste0(arm, "_T")] <- T_arm
    out[paste0(arm, "_rmsea")] <- hb_rmsea(T_arm, fit$df, condition$N)
    out[paste0(arm, "_lower")] <- ci[["lower"]]
    out[paste0(arm, "_upper")] <- ci[["upper"]]
  }
  out[["df"]] <- fit$df
  out
}

hb_summarize <- function(condition, results) {
  out <- numeric()
  true_f0 <- hb_population_f0_fitted[[condition$model]]
  true_rmsea <- sqrt(true_f0 / hb_population_df[[condition$model]])
  for (arm in hb_arm_names) {
    T <- results[[paste0(arm, "_T")]]
    rmsea <- results[[paste0(arm, "_rmsea")]]
    lower <- results[[paste0(arm, "_lower")]]
    upper <- results[[paste0(arm, "_upper")]]
    ok <- is.finite(T)
    lambda <- true_f0 * condition$N
    expected_mean <- hb_population_df[[condition$model]] + lambda
    expected_sd <- sqrt(2 * (hb_population_df[[condition$model]] + 2 * lambda))
    out[paste0("RelMeanBias_", arm)] <- mean(T[ok]) / expected_mean
    out[paste0("RelSDBias_", arm)] <- stats::sd(T[ok]) / expected_sd
    out[paste0("MeanRMSEA_", arm)] <- mean(rmsea[ok])
    out[paste0("Coverage_", arm)] <- mean(lower[ok] <= true_rmsea & upper[ok] >= true_rmsea)
  }
  out[["Valid_Reps"]] <- mean(is.finite(results[["ML_T"]]))
  out
}

# -------------------------------------------------------------------
# 5. Forking runner
# -------------------------------------------------------------------
hb_run <- function(design, replications, seed, ncores) {
  tasks <- expand.grid(rep = seq_len(replications), row = seq_len(nrow(design)),
                      KEEP.OUT.ATTRS = FALSE)
  tasks$task_seed <- seed + tasks$rep + 10000L * (tasks$row - 1L)
  run_one <- function(k) {
    set.seed(tasks$task_seed[k])
    cond <- design[tasks$row[k], , drop = FALSE]
    dat <- matrix(rnorm(cond$N * 24L), nrow = cond$N, ncol = 24L)
    dat <- dat %*% chol(hb_sigma0)
    colnames(dat) <- hb_indicators
    hb_analyze(cond, as.data.frame(dat))
  }
  cat("Running", nrow(tasks), "datasets on", ncores, "cores\n")
  raw <- parallel::mclapply(seq_len(nrow(tasks)), run_one,
                            mc.cores = ncores, mc.set.seed = FALSE,
                            mc.silent = TRUE)
  results_list <- lapply(seq_len(nrow(design)), function(d) {
    idx <- which(tasks$row == d)
    as.data.frame(do.call(rbind, lapply(raw[idx], function(x) as.data.frame(t(x)))))
  })
  summary_df <- do.call(rbind, lapply(seq_len(nrow(design)), function(d) {
    as.data.frame(t(hb_summarize(design[d, , drop = FALSE], results_list[[d]])))
  }))
  cbind(as.data.frame(design), summary_df,
        repetitions = replications, seed = seed,
        completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

# -------------------------------------------------------------------
# 6. Smoke check
# -------------------------------------------------------------------
sanity_check_hb2009_yuan <- function() {
  validate_hb_example()
  set.seed(2026)
  dat <- matrix(rnorm(100L * 24L), nrow = 100L, ncol = 24L) %*% chol(hb_sigma0)
  colnames(dat) <- hb_indicators
  dat <- as.data.frame(dat)
  for (model in names(hb_models)) {
    fit <- hb_fit(hb_models[[model]], dat)
    stopifnot(!is.null(fit))
    cat(model, "T =", round(fit$T, 3), "df =", fit$df, "\n")
  }
  cat("sanity_check_hb2009_yuan: all assertions passed\n")
  invisible(TRUE)
}

# -------------------------------------------------------------------
# 7. Execute
# -------------------------------------------------------------------
if (hb_define_only) {
  cat("Definitions loaded. Call validate_hb_example() or sanity_check_hb2009_yuan().\n")
} else {
  # Fail fast if the reported worked example no longer reproduces.
  validate_hb_example()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  hb_results <- hb_run(hb_design, hb_reps, hb_seed, hb_cores)
  dir.create("data-local", showWarnings = FALSE)
  tag <- paste0(if (hb_production) "prod" else "pilot",
                "-r", hb_reps, "-s", hb_seed, "-",
                format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid())
  path <- file.path("data-local", paste0("hb2009-yuan-", tag, ".rds"))
  saveRDS(list(summary = hb_results,
               metadata = list(seed_rule = "seed + rep + 10000*(design_row-1)",
                               rng_kind = RNGkind(),
                               reps = hb_reps, seed = hb_seed,
                               production = hb_production,
                               session_info = utils::sessionInfo())),
          path, compress = "gzip")
  message("Saved: ", path)
  print(hb_results[, c(
    "N", "model",
    "RelMeanBias_MLb", "RelMeanBias_MLy", "RelMeanBias_MLs", "RelMeanBias_ML",
    "Coverage_MLb", "Coverage_MLy", "Coverage_MLs", "Coverage_ML",
    "Valid_Reps"
  )])
}
