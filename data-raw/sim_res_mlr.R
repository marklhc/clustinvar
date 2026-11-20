## Research generator: Gaussian-null calibration of the MLR / scaled omnibus
##
## Empirical finite-sample evaluation of the robust (MLR, Yuan-Bentler Mplus
## variant) omnibus measurement-invariance procedure implemented by
## cluster_fit() + pool_cluster_chisq(chisq_col = "chisq.scaled"). This is the
## scaled/robust analogue of the unscaled ML generator (data-raw/sim_res.R) and
## produces a SEPARATE bundled object, sim_res_mlr; the ML archive sim_res is
## left untouched.
##
## Design: same Gaussian two-level CFA DGP and 12 conditions as sim_res
## (J in {10,50}, n_j_base in {20,50,500}, balanced/unbalanced). Each condition
## crosses likelihood {normal, wishart} x invariance {config, metric} x
## Swain {off, on}, always pooled on the scaled column. Metric invariance holds
## in the DGP, so Rej at alpha = .05 is a null size indicator for the
## implemented (approximate) scaled omnibus.
##
## The data-generating model has zero loading heterogeneity and nonzero
## intercept heterogeneity, so both the configural and metric covariance nulls
## hold. Results characterize this Gaussian DGP only; they do not establish
## robustness to nonnormality or exact joint multigroup inference.
##
## Two robust RMSEA columns are reported for the configural arms (uncorrected
## only, because pooled robust-plus-Swain is unsupported). For a configural fit
## the implemented indices satisfy, per replication,
##     rmsea.robust = sqrt(scaling.factor) * rmsea(scaled),
## so the pair distinguishes the scaled (selected-statistic) index from the
## raw-statistic robust index.
##
## Run from the package root.
##   One-dataset smoke check (definitions + a single fit; not the grid):
##     Rscript -e 'Sys.setenv(SIM_DEFINE_ONLY="true"); source("data-raw/sim_res_mlr.R"); sanity_check_mlr()'
##   Small pilot grid (writes provenance to data-local/; no bundled data):
##     SIM_REPS=25 Rscript data-raw/sim_res_mlr.R
##   Production (only after review + pilot; writes data/sim_res_mlr.rda):
##     SIM_PRODUCTION=true SIM_REPS=2500 SIM_SEED=12345 Rscript data-raw/sim_res_mlr.R
##
## Controls: SIM_REPS, SIM_SEED, SIM_CORES, SIM_PRODUCTION, SIM_DEFINE_ONLY.
## SIM_DEFINE_ONLY=true only loads the definitions (it does not fit anything by
## itself; call sanity_check_mlr() explicitly). No package data are written
## unless SIM_PRODUCTION=true. Replicate-level provenance is written to the
## gitignored data-local/ directory in any non-define-only mode.

if (!file.exists("DESCRIPTION") || !dir.exists("R")) {
  stop("Run this script from the clustinvar package root.")
}
for (pkg in c("SimDesign", "devtools", "lavaan")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing package: ", pkg)
}
devtools::load_all(".", quiet = TRUE)

env_flag <- function(name, default = FALSE) {
  x <- tolower(Sys.getenv(name, if (default) "true" else "false"))
  if (!x %in% c("true", "false", "1", "0")) stop(name, " must be true/false.")
  x %in% c("true", "1")
}
env_integer <- function(name, default, lower, upper) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(x) != 1L || !is.finite(x) || x != floor(x) ||
      x < lower || x > upper) stop("Invalid value for ", name, ".")
  as.integer(x)
}

production  <- env_flag("SIM_PRODUCTION")
define_only <- env_flag("SIM_DEFINE_ONLY")
n_reps <- env_integer("SIM_REPS", if (production) 2500L else 25L,
                      lower = 1L, upper = 2500L)
sim_seed <- env_integer("SIM_SEED", 12345L, lower = 0L,
                        upper = .Machine$integer.max - 30000L)
available_cores <- parallel::detectCores()
if (!is.finite(available_cores)) available_cores <- 1L
n_cores <- env_integer("SIM_CORES", max(1L, min(50L, available_cores - 1L)),
                       lower = 1L, upper = 1000L)

if (production && (n_reps != 2500L || sim_seed != 12345L)) {
  stop("Bundled production run requires SIM_REPS=2500 and SIM_SEED=12345.")
}

# -------------------------------------------------------------------
# 1. Design and fixed model / estimator identity
# -------------------------------------------------------------------
Design <- SimDesign::createDesign(
  J = c(10, 50),
  n_j_base = c(20, 50, 500),
  balance = c("balanced", "unbalanced")
)

likelihoods <- c("normal", "wishart")
constraints <- c(config = "none", metric = "loadings")
robust_test <- "yuan.bentler.mplus"   # MLR default in lavaan 0.7.3 (mimic = "lavaan")

combos <- expand.grid(
  likelihood = likelihoods,
  label = names(constraints),
  stringsAsFactors = FALSE,
  KEEP.OUT.ATTRS = FALSE
)
combo_suffixes  <- paste(combos$likelihood, combos$label, sep = "_")
config_suffixes <- combo_suffixes[combos$label == "config"]

# Per-replicate statistics recorded per likelihood x constraint combination.
stat_names <- c("df", "T", "T_swain", "rej", "rej_swain", "rmsea", "rmsea_swain")
analyze_names <- c(
  unlist(lapply(combo_suffixes, function(s) paste0(stat_names, "_", s)),
         use.names = FALSE),
  paste0("rmsea_robust_", config_suffixes)
)
na_stats <- function() stats::setNames(rep(NA_real_, length(analyze_names)), analyze_names)

# Target fit measures: enough to pool the scaled statistic and its robust index.
fit_measures_mlr <- c(
  "chisq", "df",
  "chisq.scaled", "df.scaled", "pvalue.scaled",
  "rmsea.scaled", "chisq.scaling.factor"
)

mcfa_model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'

# -------------------------------------------------------------------
# 2. Generate: retained verbatim from the ML generator (same DGP / draw order)
# -------------------------------------------------------------------
Generate <- function(condition, fixed_objects = NULL) {
  J <- condition$J
  n_j_base <- condition$n_j_base

  if (condition$balance == "balanced") {
    clus_size <- rep(n_j_base, J)
  } else {
    clus_size <- rep(c(n_j_base / 5, 9 * n_j_base / 5), each = J / 2)
  }

  icc_eta <- .20
  lambda <- c(1, 1, 1, 1)
  nu <- c(0, 0, 0, 0)
  theta_lambda <- c(0, 0, 0, 0)
  theta_nu <- c(0.1, 0.1, 0.1, 0.1)
  theta <- c(0.5, 0.5, 0.5, 0.5)
  num_items <- length(lambda)

  clus_id <- rep(1:J, times = clus_size)
  etab <- rnorm(J, sd = sqrt(icc_eta / (1 - icc_eta)))
  etaw <- rnorm(sum(clus_size))

  y_list <- lapply(1:J, FUN = function(j) {
    nj_current <- clus_size[j]
    nu_j <- nu + rnorm(length(nu), sd = sqrt(theta_nu))
    lambda_j <- lambda + rnorm(length(lambda), sd = sqrt(theta_lambda))
    eta_j <- etab[j] + etaw[clus_id == j]
    err <- rnorm(num_items * nj_current, sd = sqrt(theta))
    t(nu_j + tcrossprod(lambda_j, eta_j) + err)
  })

  dat <- do.call(rbind, y_list) |>
    as.data.frame() |>
    setNames(paste0("y", 1:num_items)) |>
    cbind(cluster = clus_id)
  dat
}

# -------------------------------------------------------------------
# 3. Helpers
# -------------------------------------------------------------------
# Fit an expression, capturing a try-error (never aborting the caller).
attempt <- function(expr) {
  try(suppressWarnings(expr), silent = TRUE)
}

attempt_diagnostic <- function(expr) {
  warnings <- character()
  value <- try(
    withCallingHandlers(
      force(expr),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    silent = TRUE
  )
  list(
    value = value,
    warnings = unique(warnings),
    error = if (inherits(value, "try-error")) as.character(value) else ""
  )
}

empty_status <- function() {
  data.frame(
    arm = character(), stage = character(), status = character(),
    error = character(), warnings = character(),
    stringsAsFactors = FALSE
  )
}

status_row <- function(arm, stage, status, error = "", warnings = character()) {
  data.frame(
    arm = arm, stage = stage, status = status, error = error,
    warnings = paste(unique(warnings), collapse = " | "),
    stringsAsFactors = FALSE
  )
}

# Verify a lavaan fit is genuinely MLR with the requested single robust test.
assert_mlr_options <- function(fit, likelihood) {
  opts <- lavaan::lavInspect(fit, "options")
  nonstandard <- setdiff(opts$test, "standard")
  stopifnot(
    identical(opts$estimator.orig, "MLR"),
    identical(opts$estimator, "ML"),
    identical(nonstandard, robust_test),
    identical(opts$likelihood, likelihood)
  )
  opts
}

# Use the same row eligibility as the scaled omnibus, including saturated rows.
mlr_pool_cohort <- function(res, chisq_col) {
  if (!all(c(chisq_col, "df.scaled", "chisq.scaling.factor") %in% names(res))) {
    return(integer())
  }
  which(clustinvar:::.pool_chisq_cohort(
    res[[chisq_col]], res$df.scaled, res$chisq.scaling.factor
  )$valid)
}

mlr_provenance_ok <- function(pv, n, cohort, likelihood) {
  is.list(pv) && length(pv) == n && all(vapply(pv[cohort], function(e) {
    is.list(e) && identical(e$estimator, "MLR") &&
      identical(e$estimator.effective, "ML") &&
      identical(e$test, paste0("standard,", robust_test)) &&
      identical(e$likelihood, likelihood)
  }, logical(1)))
}

# Pull the pooled statistic plus the cohort/provenance needed to recompute the
# pooled RMSEA offline (T, df, N*, J* are a pure input to the RMSEA formula).
extract_pool <- function(res, use_swain, include_robust = FALSE) {
  col <- if (use_swain) "chisq.scaled.swain" else "chisq.scaled"
  p <- clustinvar::pool_cluster_chisq(
    res,
    use_swain = use_swain,
    chisq_col = "chisq.scaled",
    fit_indices = if (include_robust) "rmsea.robust" else NULL
  )
  stopifnot(identical(attr(p, "chisq_col"), col))
  list(
    T = p[[col]],
    df = p$df,
    p = p$p.value,
    rmsea = p$rmsea,
    N = p$n_total,
    J = p$n_clusters,
    scaling = p$scaling.factor,
    robust = if (include_robust) p$rmsea.robust else NA_real_
  )
}

# A pooled draw is usable when all key quantities are finite and well-formed.
pool_is_valid <- function(x) {
  if (is.null(x)) return(FALSE)
  v <- x
  is.finite(v[["T"]]) && v[["T"]] >= 0 &&
    is.finite(v[["df"]]) && v[["df"]] > 0 &&
    is.finite(v[["p"]]) && v[["p"]] >= 0 && v[["p"]] <= 1 &&
    is.finite(v[["rmsea"]]) && v[["rmsea"]] >= 0 &&
    is.finite(v[["N"]]) && v[["N"]] > 0 &&
    is.finite(v[["J"]]) && v[["J"]] > 0 &&
    is.finite(v[["scaling"]]) && v[["scaling"]] > 0
}

empty_analysis <- function(message = "") {
  list(
    stats = na_stats(),
    valid = stats::setNames(rep(FALSE, length(combo_suffixes)), combo_suffixes),
    prov = NULL,
    reference_error = message,
    status = empty_status()
  )
}

Analyze <- function(condition, dat, fixed_objects = NULL) {
  out <- empty_analysis()

  # One normal-likelihood MLR reference supplies the marker-scaled loadings;
  # the per-cluster likelihood is crossed below. Metric constraints reuse the
  # loadings (scale-invariant ratios), not the likelihood-specific variance
  # parameters, so this reference is valid for both local-likelihood arms.
  ref_attempt <- attempt_diagnostic(lavaan::cfa(
    mcfa_model, data = dat, cluster = "cluster",
    estimator = "MLR", test = robust_test, mimic = "lavaan",
    likelihood = "normal", missing = "listwise",
    se = "none", information = "observed", observed.information = "hessian",
    baseline = FALSE
  ))
  ref <- ref_attempt$value
  if (inherits(ref, "try-error") || !isTRUE(lavaan::lavInspect(ref, "converged"))) {
    out$reference_error <- if (inherits(ref, "try-error")) as.character(ref)
    else "Reference did not converge."
    out$status <- do.call(rbind, lapply(combo_suffixes, function(arm) {
      status_row(arm, "reference", "failed", out$reference_error,
                 ref_attempt$warnings)
    }))
    return(out)
  }
  chk <- attempt(assert_mlr_options(ref, "normal"))
  if (inherits(chk, "try-error")) {
    out$reference_error <- as.character(chk)
    out$status <- do.call(rbind, lapply(combo_suffixes, function(arm) {
      status_row(arm, "reference_validation", "failed", out$reference_error,
                 ref_attempt$warnings)
    }))
    return(out)
  }

  prov_rows <- vector("list", nrow(combos))
  status_rows <- vector("list", nrow(combos))
  for (i in seq_len(nrow(combos))) {
    suffix <- combo_suffixes[i]
    label <- combos$label[i]
    likelihood <- combos$likelihood[i]

    fit_attempt <- attempt_diagnostic(clustinvar::cluster_fit(
      ref,
      constraint = constraints[[label]],
      likelihood = likelihood,
      fit_measures = fit_measures_mlr,
      swain_correction = TRUE,
      adjust = NULL,
      check.gradient = FALSE,
      warn = FALSE
    ))
    res <- fit_attempt$value
    if (inherits(res, "try-error")) {
      status_rows[[i]] <- status_row(suffix, "cluster_fit", "failed",
                                     fit_attempt$error, fit_attempt$warnings)
      next
    }
    res_df <- as.data.frame(res)
    uncorrected_rows <- mlr_pool_cohort(res_df, "chisq.scaled")
    swain_rows <- mlr_pool_cohort(res_df, "chisq.scaled.swain")
    contributors <- union(uncorrected_rows, swain_rows)
    if (length(contributors) && !mlr_provenance_ok(
        attr(res, "provenance"), nrow(res_df), contributors, likelihood)) {
      status_rows[[i]] <- status_row(
        suffix, "pool_provenance", "failed",
        paste0("A contributing cluster lacks the requested MLR estimator, test, ",
               "or ", likelihood, " likelihood provenance."),
        c(ref_attempt$warnings, fit_attempt$warnings)
      )
      next
    }

    u_attempt <- attempt_diagnostic(
      extract_pool(res, FALSE, include_robust = (label == "config"))
    )
    s_attempt <- attempt_diagnostic(extract_pool(res, TRUE))
    u <- u_attempt$value
    s <- s_attempt$value
    if (inherits(u, "try-error") || inherits(s, "try-error")) {
      errors <- c(u_attempt$error, s_attempt$error)
      errors <- errors[nzchar(errors)]
      status_rows[[i]] <- status_row(
        suffix, "pool", "failed", paste(errors, collapse = " | "),
        c(fit_attempt$warnings, u_attempt$warnings, s_attempt$warnings)
      )
      next
    }

    # Paired validity: both Swain selections valid on the identical cohort.
    paired_ok <- pool_is_valid(u) && pool_is_valid(s) &&
      identical(uncorrected_rows, swain_rows) &&
      u$J == length(uncorrected_rows) && s$J == length(swain_rows) &&
      identical(u$J, s$J) && identical(u$df, s$df) && identical(u$N, s$N)
    if (!paired_ok) {
      status_rows[[i]] <- status_row(
        suffix, "paired_pool_validation", "invalid",
        "Uncorrected and Swain pools were not both valid on the same clusters with matching J, df, and N.",
        c(fit_attempt$warnings, u_attempt$warnings, s_attempt$warnings)
      )
      next
    }

    out$valid[suffix] <- TRUE
    out$stats[paste0("df_", suffix)]          <- u$df
    out$stats[paste0("T_", suffix)]           <- u$T
    out$stats[paste0("T_swain_", suffix)]     <- s$T
    out$stats[paste0("rej_", suffix)]         <- as.numeric(u$p < .05)
    out$stats[paste0("rej_swain_", suffix)]   <- as.numeric(s$p < .05)
    out$stats[paste0("rmsea_", suffix)]       <- u$rmsea
    out$stats[paste0("rmsea_swain_", suffix)] <- s$rmsea
    if (label == "config" && is.finite(u$robust)) {
      out$stats[paste0("rmsea_robust_", suffix)] <- u$robust
    }

    n_fallback <- sum(res_df$note == "Fallback to expected information",
                      na.rm = TRUE)
    n_inadmissible <- sum(!res_df$admissible, na.rm = TRUE)

    prov_rows[[i]] <- data.frame(
      arm = suffix,
      likelihood = likelihood,
      constraint = label,
      T = u$T,
      T_swain = s$T,
      df = u$df,
      n_total = u$N,
      n_clusters = u$J,
      scaling_factor = u$scaling,
      n_fallback = n_fallback,
      n_inadmissible = n_inadmissible,
      provenance_ok = TRUE,
      stringsAsFactors = FALSE
    )
    status_rows[[i]] <- status_row(
      suffix, "complete", "valid", warnings = c(
        ref_attempt$warnings, fit_attempt$warnings,
        u_attempt$warnings, s_attempt$warnings
      )
    )
  }

  out$prov <- if (any(vapply(prov_rows, function(x) !is.null(x), logical(1)))) {
    do.call(rbind, prov_rows[!vapply(prov_rows, is.null, logical(1))])
  } else NULL
  out$status <- do.call(rbind, status_rows[!vapply(status_rows, is.null, logical(1))])
  if (is.null(out$status) || !nrow(out$status)) out$status <- empty_status()
  out
}

# -------------------------------------------------------------------
# 4. Summarize
# -------------------------------------------------------------------
finite_mean <- function(x) { x <- x[is.finite(x)]; if (length(x)) mean(x) else NA_real_ }
finite_var  <- function(x) { x <- x[is.finite(x)]; if (length(x) > 1L) stats::var(x) else NA_real_ }

Summarize <- function(condition, results, fixed_objects = NULL) {
  out <- numeric()
  for (suffix in combo_suffixes) {
    get <- function(stat) results[[paste0(stat, "_", suffix)]]
    z <- c(
      Mean_df = finite_mean(get("df")),
      Mean_T = finite_mean(get("T")),
      Var_T = finite_var(get("T")),
      Mean_T_swain = finite_mean(get("T_swain")),
      Var_T_swain = finite_var(get("T_swain")),
      Rej = finite_mean(get("rej")),
      Rej_swain = finite_mean(get("rej_swain")),
      Mean_RMSEA = finite_mean(get("rmsea")),
      Mean_RMSEA_swain = finite_mean(get("rmsea_swain"))
    )
    out <- c(out, stats::setNames(z, paste0(names(z), "_", suffix)))
  }
  for (suffix in config_suffixes) {
    out[paste0("Mean_RMSEA_robust_", suffix)] <-
      finite_mean(results[[paste0("rmsea_robust_", suffix)]])
  }
  finite_col <- matrix(
    vapply(combo_suffixes, function(s) is.finite(results[[paste0("T_", s)]]),
           logical(nrow(results))),
    nrow = nrow(results), ncol = length(combo_suffixes)
  )
  for (i in seq_along(combo_suffixes)) {
    out[paste0("Valid_Reps_", combo_suffixes[i])] <- mean(finite_col[, i])
  }
  out["Valid_Reps"] <- mean(rowSums(finite_col) == length(combo_suffixes))
  out
}

# -------------------------------------------------------------------
# 5. Forking runner + lean provenance
# -------------------------------------------------------------------
run_sim_forking <- function(design, replications, generate, analyse, summarise,
                            ncores, seed) {
  if (.Platform$OS.type == "windows" && ncores > 1L) {
    stop("Fork-parallel execution requires Unix; use SIM_CORES=1 on Windows.")
  }
  tasks <- expand.grid(rep = seq_len(replications), row = seq_len(nrow(design)),
                       KEEP.OUT.ATTRS = FALSE)
  # Fixed stride: pilot rep r in condition d reuses production's seed, so pilots
  # are nested in the production run and no two tasks share a seed.
  tasks$task_seed <- seed + tasks$rep + 2500L * (tasks$row - 1L)

  run_one <- function(k) {
    set.seed(tasks$task_seed[k])
    cond <- design[tasks$row[k], , drop = FALSE]
    x <- try(analyse(cond, generate(cond)), silent = TRUE)
    if (inherits(x, "try-error")) {
      x <- empty_analysis(as.character(x))
      x$status <- do.call(rbind, lapply(combo_suffixes, function(arm) {
        status_row(arm, "task", "failed", as.character(x$reference_error))
      }))
    }
    x
  }

  cat("Running", nrow(tasks), "datasets on", ncores, "cores\n")
  started <- Sys.time()
  raw <- parallel::mclapply(seq_len(nrow(tasks)), run_one,
                            mc.cores = ncores, mc.silent = TRUE, mc.set.seed = FALSE)
  if (any(!vapply(raw, is.list, logical(1)))) {
    stop("Worker failure: results incomplete; do not publish summaries.")
  }

  n_design <- nrow(design)
  results_list <- lapply(seq_len(n_design), function(d) {
    idx <- which(tasks$row == d)
    as.data.frame(do.call(rbind, lapply(raw[idx], `[[`, "stats")))
  })
  prov_list <- lapply(seq_len(n_design), function(d) {
    idx <- which(tasks$row == d)
    # Tag each per-replicate provenance frame with its design row and the task's
    # replicate BEFORE filtering/rbind so the arm rows keep the correct IDs even
    # when some replicates are only partially valid.
    pr <- lapply(idx, function(k) {
      p <- raw[[k]]$prov
      if (is.null(p)) return(NULL)
      p$design_row <- d
      p$rep <- tasks$rep[k]
      p
    })
    pr <- pr[!vapply(pr, is.null, logical(1))]
    if (length(pr)) do.call(rbind, pr) else NULL
  })
  status_list <- lapply(seq_len(n_design), function(d) {
    idx <- which(tasks$row == d)
    st <- lapply(idx, function(k) {
      x <- raw[[k]]$status
      if (is.null(x) || !nrow(x)) return(NULL)
      x$design_row <- d
      x$rep <- tasks$rep[k]
      x$task_seed <- tasks$task_seed[k]
      x
    })
    st <- st[!vapply(st, is.null, logical(1))]
    if (length(st)) do.call(rbind, st) else NULL
  })

  summary_df <- do.call(rbind, lapply(seq_len(n_design), function(d) {
    as.data.frame(t(summarise(design[d, , drop = FALSE], results_list[[d]])))
  }))
  rownames(summary_df) <- NULL

  summary <- cbind(
    as.data.frame(design),
    summary_df,
    repetitions = replications,
    seed = seed,
    completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  )

  prov_out <- if (any(vapply(prov_list, function(p) !is.null(p), logical(1)))) {
    do.call(rbind, prov_list[vapply(prov_list, function(p) !is.null(p), logical(1))])
  } else NULL
  status_out <- if (any(vapply(status_list, function(x) !is.null(x), logical(1)))) {
    do.call(rbind, status_list[vapply(status_list, function(x) !is.null(x), logical(1))])
  } else NULL

  list(summary = summary, prov = prov_out, status = status_out,
       elapsed = as.numeric(difftime(Sys.time(), started, units = "secs")))
}

capture_source_identity <- function() {
  files <- c("data-raw/sim_res_mlr.R",
             sort(list.files("R", pattern = "\\.R$", full.names = TRUE)))
  files <- files[file.exists(files)]
  git_commit <- tryCatch(
    system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
    error = function(e) character()
  )
  git_status <- tryCatch(
    system2("git", c("status", "--porcelain"), stdout = TRUE, stderr = FALSE),
    error = function(e) character()
  )
  list(
    captured_at_run = TRUE,
    captured = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
    git_commit = if (length(git_commit)) git_commit[[1L]] else NA_character_,
    git_dirty = length(git_status) > 0L,
    git_status_porcelain = git_status,
    source_md5 = tools::md5sum(files)
  )
}

validate_production <- function(run) {
  if (any(run$status$stage %in% c("reference_validation", "pool_provenance"))) {
    stop("MLR provenance validation failed; diagnostics saved, data not bundled.")
  }
  vmat <- as.matrix(run$summary[paste0("Valid_Reps_", combo_suffixes)])
  if (any(!is.finite(vmat)) || any(vmat == 0)) {
    stop("At least one arm has no valid replications; provenance saved, data not bundled.")
  }
}

# -------------------------------------------------------------------
# 6. Deterministic one-dataset smoke check (definitions-only; fits one dataset)
# -------------------------------------------------------------------
sanity_check_mlr <- function() {
  set.seed(12346L)
  dat <- Generate(data.frame(J = 10, n_j_base = 20, balance = "balanced"))

  ref <- attempt(lavaan::cfa(
    mcfa_model, data = dat, cluster = "cluster",
    estimator = "MLR", test = robust_test, mimic = "lavaan",
    likelihood = "normal", missing = "listwise",
    se = "none", information = "observed", observed.information = "hessian",
    baseline = FALSE
  ))
  stopifnot(!inherits(ref, "try-error"),
            isTRUE(lavaan::lavInspect(ref, "converged")))
  assert_mlr_options(ref, "normal")

  for (likelihood in likelihoods) {
    for (label in names(constraints)) {
      res <- attempt(clustinvar::cluster_fit(
        ref, constraint = constraints[[label]], likelihood = likelihood,
        fit_measures = fit_measures_mlr, return_lavaan = TRUE,
        swain_correction = TRUE, adjust = NULL,
        check.gradient = FALSE, warn = FALSE
      ))
      stopifnot(!inherits(res, "try-error"),
                identical(attr(res, "likelihood"), likelihood))
      fits <- clustinvar::cluster_lavaan_fits(res)
      stopifnot(length(fits) > 0,
                all(vapply(fits, function(f) {
                   assert_mlr_options(f, likelihood)
                   TRUE
                }, logical(1))))
      # raw == scaled * scaling factor per cluster
      r <- as.data.frame(res)
      stopifnot(isTRUE(all.equal(
        r$chisq, r$chisq.scaled * r$chisq.scaling.factor, tolerance = 1e-7
      )))

      u <- attempt(extract_pool(res, FALSE, include_robust = (label == "config")))
      s <- attempt(extract_pool(res, TRUE))
      stopifnot(pool_is_valid(u), pool_is_valid(s))
      expected_df <- if (label == "config") 2 * u$J else 5 * u$J - 3
      stopifnot(u$df == expected_df)

      # independent pooled-RMSEA arithmetic (c_hat = 1, n_groups = J)
      E <- u$N - if (likelihood == "wishart") u$J else 0
      expected_rmsea <- sqrt(u$J * max(u$T - u$df, 0) / (u$df * E))
      stopifnot(isTRUE(all.equal(u$rmsea, expected_rmsea, tolerance = 1e-8)))
      stopifnot(s$T <= u$T + 1e-8)

      if (label == "config") {
        # scaled vs robust RMSEA identity for configural fits
        stopifnot(is.finite(u$robust),
                  isTRUE(all.equal(u$robust, sqrt(u$scaling) * u$rmsea,
                                   tolerance = 1e-7)))
      }
    }
  }
  cat("sanity_check_mlr: all assertions passed\n")
  invisible(TRUE)
}

# -------------------------------------------------------------------
# 7. Execute
# -------------------------------------------------------------------
if (define_only) {
  if (!interactive()) {
    cat("SIM_DEFINE_ONLY=true: definitions loaded. Call sanity_check_mlr() to fit one dataset.\n")
  }
} else {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  source_identity <- capture_source_identity()
  run <- run_sim_forking(Design, n_reps, Generate, Analyze, Summarize,
                         ncores = n_cores, seed = sim_seed)
  sim_res_mlr <- run$summary
  stopifnot(identical(dim(sim_res_mlr), c(12L, 49L)))

  metadata <- list(
    estimator = "MLR", test = robust_test, mimic = "lavaan",
    reference_likelihood = "normal",
    reference_information = "observed/hessian",
    primary_cohort = "package pooling cohort; Swain contrast uses the identical paired cohort",
    validity = "MLR provenance verified and both pools valid on identical clusters with matching J, df, and N",
    seed_rule = "seed + rep + 2500*(design_row-1)",
    rng_kind = RNGkind(),
    production = production, cores = n_cores, reps = n_reps,
    elapsed_seconds = run$elapsed,
    source_identity = source_identity,
    failure_diagnostics = "Task/arm status, errors, and captured warnings are stored in the companion RDS.",
    session_info = utils::sessionInfo()
  )
  attr(sim_res_mlr, "simulation_provenance") <- metadata

  dir.create("data-local", showWarnings = FALSE)
  tag <- paste0(if (production) "prod" else "pilot",
               "-r", n_reps, "-s", sim_seed,
               "-", format(Sys.time(), "%Y%m%d-%H%M%S"),
               "-", Sys.getpid())
  rds_path <- file.path("data-local", paste0("sim-res-mlr-", tag, ".rds"))
  saveRDS(list(metadata = metadata,
               provenance = run$prov,
               task_status = run$status,
               sim_res_mlr = sim_res_mlr), rds_path, compress = "gzip")
  message("Saved provenance archive: ", rds_path,
          if (!is.null(run$prov)) paste0(" (", nrow(run$prov), " arm rows)") else "")

  if (production) {
    validate_production(run)
    save(sim_res_mlr, file = "data/sim_res_mlr.rda", compress = "xz", version = 2)
    message("Saved data/sim_res_mlr.rda; inspect validity and MCSE before release.")
  }

  cat("\nSummary (J, n_j_base, balance, rejection rates, scaled/robust RMSEA):\n")
  print(sim_res_mlr[, c("J", "n_j_base", "balance",
                        "Rej_normal_config", "Rej_swain_normal_config",
                        "Rej_wishart_metric", "Rej_swain_wishart_metric",
                        "Mean_RMSEA_normal_config", "Mean_RMSEA_robust_normal_config",
                        "Mean_RMSEA_swain_normal_config", "Valid_Reps")])
}
