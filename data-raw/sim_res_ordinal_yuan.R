## Ordinal-score robustness companion to sim_res.R and sim_res_mlr.R,
## comparing Yuan (2005), Swain (1975), and Bartlett (1950) small-sample
## corrections.
##
## Run from the package root. ML and MLR both treat category codes as NUMERIC;
## neither is an ordinal likelihood estimator. Latent-response metric invariance
## holds, but thresholding can violate observed-score configural/metric models.
## The observed-score covariance null is the calibration design. Rejection in
## the latent-response-null sensitivity design is not automatically Type I error.
## Wishart is an N-1 scaling convention here. Swain (especially with MLR) and the
## Yuan/Bartlett factors are empirical extrapolations for categorical data, not
## established categorical corrections; the Yuan/Bartlett arms are HEURISTIC and
## descriptive only.
##
## Yuan, Yang & Jiang (2017) is not available here: it requires continuous
## listwise Wishart MLM data, while this study fits numeric category codes with
## ML or MLR.
##
## Both designs cross 12 sampling cells x K={4,5} x symmetric/skewed.
## The observed-score null removes item-specific cluster shifts.
## Both estimators cross normal/Wishart x configural/metric x
## {raw, swain, yuan, bartlett} x {available, admissible} cohorts, with
## full-cluster replication summaries and same-cohort paired method contrasts.
## No sparse clusters/datasets are redrawn or categories collapsed.
##
## Examples (definitions can be sourced without launching the grid):
##   SIM_DEFINE_ONLY=true Rscript -e 'source("data-raw/sim_res_ordinal_yuan.R"); sanity_check_ordinal_yuan()'
##   SIM_REPS=20 SIM_CORES=4 Rscript data-raw/sim_res_ordinal_yuan.R
##   SIM_REPS=100 SIM_OUTPUT=data-local/ordinal-yuan-pilot Rscript data-raw/sim_res_ordinal_yuan.R
##   SIM_PRODUCTION=true SIM_CORES=8 Rscript data-raw/sim_res_ordinal_yuan.R
##
## Controls: SIM_DEFINE_ONLY, SIM_PRODUCTION, SIM_REPS (default 100; production
## 2500), SIM_SEED (12345), SIM_CORES (up to 50 by default), SIM_BATCH (25),
## SIM_CELLS (comma-separated immutable cell IDs; default all), SIM_OUTPUT,
## SIM_CONTROLS (true), SIM_CONTINUOUS (false; paired latent-response bridge).
## Restart with the same configuration/output directory to reuse checkpoints.
## Production requires 2500 replications, seed 12345, controls enabled, and
## ordinal-only responses; it writes data/sim_res_ordinal_yuan.rda only after the
## entire grid finishes. Use non-production mode for other configurations.
## Raw replication/cluster diagnostics stay in gitignored data-local/ by default.

if (!file.exists("DESCRIPTION") || !dir.exists("R")) {
  stop("Run this script from the clustinvar package root.")
}
for (pkg in c("devtools", "lavaan")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing package: ", pkg)
}
devtools::load_all(".", quiet = TRUE)

ordinal_flag <- function(name, default = FALSE) {
  x <- tolower(Sys.getenv(name, if (default) "true" else "false"))
  if (!x %in% c("true", "false", "1", "0")) stop(name, " must be true/false.")
  x %in% c("true", "1")
}

ordinal_integer <- function(name, default, lower = 1L) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(x) != 1L || !is.finite(x) || x != floor(x) ||
      x < lower || x > .Machine$integer.max) stop("Invalid value for ", name)
  as.integer(x)
}

ordinal_design <- function(include_controls = TRUE) {
  sensitivity <- expand.grid(
    J = c(10L, 50L), n_j_base = c(20L, 50L, 500L),
    balance = c("balanced", "unbalanced"), K = c(4L, 5L),
    shape = c("symmetric", "skewed"),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  sensitivity$dgp <- "latent_response_null"
  sensitivity$item_shift_var <- .10
  calibration <- sensitivity
  # Exchangeable item scores have compound-symmetric covariances in each
  # cluster, hence satisfy both observed-score covariance models.
  calibration$dgp <- "observed_covariance_null"
  calibration$item_shift_var <- 0
  # Preserve IDs for the original 48 sensitivity and eight null cells.
  original_controls <- with(calibration, J == 50L & n_j_base >= 50L & balance == "balanced")
  design <- if (include_controls) {
    rbind(sensitivity, calibration[original_controls, ], calibration[!original_controls, ])
  } else sensitivity
  design$cell_id <- seq_len(nrow(design))
  design
}

ordinal_probabilities <- function(K, shape) {
  if (!K %in% c(4L, 5L) || !shape %in% c("symmetric", "skewed")) {
    stop("Unsupported category count or shape.")
  }
  if (shape == "symmetric") return(rep(1 / K, K))
  if (K == 4L) c(.60, .25, .10, .05) else c(.60, .20, .10, .07, .03)
}

ordinal_thresholds <- function(condition) {
  p <- ordinal_probabilities(condition$K, condition$shape)
  # Population-marginal variance, NOT cluster-conditional variance (1.50).
  sqrt(1.75 + condition$item_shift_var) * qnorm(cumsum(p)[-length(p)])
}

ordinal_generate <- function(condition) {
  J <- condition$J
  sizes <- if (condition$balance == "balanced") rep(condition$n_j_base, J) else {
    rep(c(condition$n_j_base / 5, 9 * condition$n_j_base / 5), each = J / 2)
  }
  ids <- rep(seq_len(J), sizes)
  b <- rnorm(J, sd = sqrt(.25))
  f <- rnorm(sum(sizes))
  offsets <- c(0, cumsum(sizes))
  latent <- do.call(rbind, lapply(seq_len(J), function(j) {
    u <- rnorm(4L, sd = sqrt(condition$item_shift_var))
    eta <- b[j] + f[seq.int(offsets[j] + 1L, offsets[j + 1L])]
    t(u + tcrossprod(rep(1, 4L), eta) +
        matrix(rnorm(4L * sizes[j], sd = sqrt(.50)), nrow = 4L))
  }))
  colnames(latent) <- paste0("y", 1:4)
  cuts <- ordinal_thresholds(condition)
  scores <- apply(latent, 2L, function(y) findInterval(y, cuts) + 1L)
  list(
    ordinal = data.frame(scores, cluster = ids),
    continuous = data.frame(latent, cluster = ids), thresholds = cuts
  )
}

ordinal_diagnostics <- function(dat, K) {
  clusters <- split(dat[paste0("y", 1:4)], dat$cluster)
  do.call(rbind, lapply(names(clusters), function(id) {
    y <- as.matrix(clusters[[id]])
    counts <- vapply(seq_len(4L), function(k) tabulate(y[, k], nbins = K),
                     integer(K))
    eig <- eigen(cov(y), symmetric = TRUE, only.values = TRUE)$values
    row <- data.frame(
      cluster = id, n_j = nrow(y), structural_small = nrow(y) <= 4L,
      empty_categories = sum(counts == 0L),
      constant_items = sum(colSums(counts > 0L) == 1L),
      covariance_rank = sum(eig > max(1, max(abs(eig))) * 1e-10),
      min_eigenvalue = min(eig)
    )
    for (k in 1:4) for (c in seq_len(K)) {
      row[[paste0("y", k, "_category", c)]] <- counts[c, k]
    }
    row
  }))
}

ordinal_model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'
ordinal_robust_test <- "yuan.bentler.mplus"
ordinal_constraints <- c(config = "none", metric = "loadings")
ordinal_methods <- expand.grid(
  estimator = c("ML", "MLR"), likelihood = c("normal", "wishart"),
  constraint = names(ordinal_constraints),
  correction = c("raw", "swain", "yuan", "bartlett"),
  cohort_policy = c("available", "admissible"),
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
ordinal_methods$method <- with(ordinal_methods, paste(
  estimator, likelihood, constraint, correction,
  cohort_policy, sep = "_"
))

ordinal_attempt <- function(expr) {
  warnings <- character()
  start <- proc.time()[["elapsed"]]
  # lavaan sometimes prints item tables before throwing a constant-item error.
  # Preserve that output in diagnostics rather than flooding parallel-run logs.
  output <- utils::capture.output(value <- tryCatch(withCallingHandlers(
      force(expr), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ), error = function(e) e))
  list(value = value, error = if (inherits(value, "error")) conditionMessage(value) else "",
       warnings = paste(unique(warnings), collapse = " | "),
       output = output,
       elapsed = proc.time()[["elapsed"]] - start)
}

ordinal_reference <- function(dat, estimator) {
  args <- list(
    model = ordinal_model, data = dat, cluster = "cluster", estimator = estimator,
    test = if (estimator == "MLR") ordinal_robust_test else "standard",
    mimic = "lavaan", likelihood = "normal", missing = "listwise",
    se = "none", baseline = FALSE
  )
  if (estimator == "MLR") {
    args$information <- "observed"
    args$observed.information <- "hessian"
  }
  fit <- do.call(lavaan::cfa, args)
  opts <- lavaan::lavInspect(fit, "options")
  stopifnot(identical(opts$estimator.orig, estimator),
            identical(opts$estimator, "ML"), !isTRUE(opts$categorical))
  if (estimator == "MLR") {
    stopifnot(identical(setdiff(opts$test, "standard"), ordinal_robust_test))
  }
  if (!isTRUE(lavaan::lavInspect(fit, "converged"))) stop("Reference did not converge.")
  fit
}

ordinal_empty_rows <- function(response) {
  x <- ordinal_methods
  x$response <- response
  x$status <- "unavailable"
  x$error <- x$warnings <- x$cluster_ids <- ""
  x$provenance_ok <- x$full_cluster <- FALSE
  for (nm in c("T", "df", "p", "reject", "rmsea", "scaling_factor", "n_total",
               "n_clusters", "n_attempted_clusters", "n_inadmissible",
               "n_converged", "n_converged_contributing", "n_fallback")) {
    x[[nm]] <- NA_real_
  }
  x
}

# Match the pooler's finite-statistic, nonnegative-df and valid-scaling cohort.
# Require the exact requested column: never silently substitute raw for a
# corrected arm. Yuan 2005/Bartlett columns must already have been added by the caller.
ordinal_chisq_col <- function(estimator, correction) {
  base <- if (estimator == "MLR") "chisq.scaled" else "chisq"
  # Preserve the archive's arm labels while addressing versioned package columns.
  if (correction == "yuan") correction <- "yuan2005"
  if (correction == "raw") base else paste0(base, ".", correction)
}

ordinal_pool_rows <- function(res, estimator, correction) {
  col <- ordinal_chisq_col(estimator, correction)
  df <- if (estimator == "MLR") "df.scaled" else "df"
  if (!all(c(col, df) %in% names(res))) stop("Requested statistics absent: ", col)
  keep <- is.finite(res[[col]]) & res[[col]] >= 0 &
    is.finite(res[[df]]) & res[[df]] >= 0
  if (estimator == "MLR") {
    scale <- res$chisq.scaling.factor
    scale[keep & res[[df]] == 0 & res[[col]] == 0] <- 1
    keep <- keep & is.finite(scale) & scale > 0
  }
  which(keep)
}

# Rebuild tabular records rather than trusting as.data.frame() to remove custom
# attributes (it retains lavaan_fits, including the data and every fitted model).
ordinal_plain_frame <- function(x) {
  stopifnot(is.data.frame(x))
  out <- lapply(x, function(col) {
    if (!is.atomic(col)) stop("Non-atomic checkpoint column.")
    as.vector(col)
  })
  as.data.frame(out, row.names = rownames(x), check.names = FALSE,
                stringsAsFactors = FALSE)
}

ordinal_fit_diagnostics <- function(res) {
  fits <- attr(res, "lavaan_fits")
  ids <- as.character(res$cluster)
  if (!is.null(fits) && (!is.list(fits) || !setequal(names(fits), ids))) {
    stop("Local fit IDs do not match diagnostic rows.")
  }
  rows <- lapply(seq_along(ids), function(i) {
    fit <- if (is.null(fits)) NULL else fits[[ids[i]]]
    opts <- if (is.null(fit)) list() else lavaan::lavInspect(fit, "options")
    note <- res$note[i]
    if (is.na(note)) note <- ""
    status <- if (is.null(fits)) "not_recorded" else if (!is.null(fit)) "retained" else {
      if (res$n_j[i] <= 4L) "structural_skip" else if (note == "fitMeasures failed") {
        "fit_measures_failed"
      } else "unretained_cause_unresolved"
    }
    field <- function(name) if (is.null(opts[[name]])) NA_character_ else paste(opts[[name]], collapse = ",")
    data.frame(
      cluster = ids[i], fit_retained = if (is.null(fits)) NA else !is.null(fit),
      # NULL does not establish optimizer nonconvergence: errors, invalid scaling
      # and failed fit measures can also cause the package to discard the fit.
      retained_converged = if (is.null(fit)) NA else isTRUE(lavaan::lavInspect(fit, "converged")),
      fit_status = status, note = note,
      information = field("information"), observed_information = field("observed.information"),
      estimator = field("estimator.orig"), test = field("test"), likelihood = field("likelihood")
    )
  })
  do.call(rbind, rows)
}

ordinal_extract <- function(res, method, planned_ids, diagnostics) {
  convergence <- stats::setNames(diagnostics$retained_converged, diagnostics$cluster)
  # Yuan/Bartlett are derived for continuous ML, so their use here is a
  # labelled heuristic for the ordinal DGP. Apply them to the full structurally
  # eligible set before any admissible-only subsetting.
  if (method$correction %in% c("yuan", "bartlett")) {
    # The ordinal DGP violates the continuous-ML derivation, so this is an
    # explicit research opt-in over all rows rather than a verified
    # covariance-only application.
    res <- if (method$correction == "yuan") {
      clustinvar:::.with_yuan2005_correction(
        res, k = 1L, eligible = rep(TRUE, nrow(res))
      )
    } else {
      clustinvar:::.with_bartlett_correction(
        res, k = 1L, eligible = rep(TRUE, nrow(res))
      )
    }
  }
  provenance <- attr(res, "provenance")
  if (method$cohort_policy == "admissible") {
    res <- res[!is.na(res$admissible) & res$admissible, , drop = FALSE]
  }
  rows <- ordinal_pool_rows(res, method$estimator, method$correction)
  if (!length(rows)) stop("No contributing clusters.")
  ids <- as.character(res$cluster[rows])
  provenance <- provenance[ids]
  provenance_ok <- length(provenance) == length(ids) && all(vapply(provenance, function(p) {
    !is.null(p) && identical(p$estimator, method$estimator) &&
      identical(p$estimator.effective, "ML") &&
      identical(p$likelihood, method$likelihood) &&
      identical(p$categorical, "FALSE") &&
      setequal(strsplit(p$test, ",", fixed = TRUE)[[1L]],
               if (method$estimator == "MLR") c("standard", ordinal_robust_test) else "standard")
  }, logical(1)))
  if (!provenance_ok) stop("Estimator/test/likelihood provenance mismatch.")
  base <- if (method$estimator == "MLR") "chisq.scaled" else "chisq"
  col <- ordinal_chisq_col(method$estimator, method$correction)
  # Swain is pooled through the use_swain flag (chisq.swain is not a legal
  # chisq_col); Yuan and Bartlett select their pre-corrected columns directly.
  p <- if (method$correction == "swain") {
    clustinvar::pool_cluster_chisq(res, use_swain = TRUE, chisq_col = base)
  } else {
    clustinvar::pool_cluster_chisq(res, use_swain = FALSE, chisq_col = col)
  }
  stopifnot(identical(attr(p, "chisq_col"), col),
            identical(attr(p, "chisq_source"), col),
            setequal(attr(p, "included_clusters"), ids),
            p$n_clusters == length(ids))
  if (method$estimator == "MLR") {
    stopifnot(is.finite(p$scaling.factor), p$scaling.factor > 0)
  }
  valid <- is.finite(p[[col]]) && p[[col]] >= 0 && is.finite(p$df) && p$df > 0 &&
    is.finite(p$p.value) && p$p.value >= 0 && p$p.value <= 1 &&
    is.finite(p$n_total) && p$n_total > 0
  if (!valid) stop("Invalid pooled statistic, df, probability or sample size.")
  list(
    T = p[[col]], df = p$df, p = p$p.value, reject = as.numeric(p$p.value < .05),
    rmsea = p$rmsea, scaling_factor = p$scaling.factor,
    n_total = p$n_total, n_clusters = p$n_clusters,
    cluster_ids = paste(sort(ids), collapse = ","),
    full_cluster = setequal(ids, planned_ids), provenance_ok = provenance_ok,
    n_attempted_clusters = length(convergence),
    n_converged = sum(convergence %in% TRUE),
    n_converged_contributing = sum(convergence[ids], na.rm = TRUE),
    n_inadmissible = sum(is.na(res$admissible[rows]) | !res$admissible[rows]),
    n_fallback = sum(grepl("Fallback", res$note[rows]), na.rm = TRUE)
  )
}

ordinal_analyze <- function(dat, response = "ordinal") {
  out <- ordinal_empty_rows(response)
  references <- locals <- list()
  planned_ids <- as.character(unique(dat$cluster))
  for (estimator in c("ML", "MLR")) {
    at <- ordinal_attempt(ordinal_reference(dat, estimator))
    ref <- at$value
    ref_ok <- !nzchar(at$error)
    references[[estimator]] <- list(
      error = at$error, warnings = at$warnings, output = at$output, elapsed = at$elapsed,
      converged = ref_ok,
      admissible = if (ref_ok) isTRUE(suppressWarnings(lavaan::lavInspect(ref, "post.check"))) else NA,
      options = if (ref_ok) lavaan::lavInspect(ref, "options") else NULL
    )
    if (!ref_ok) {
      out$error[out$estimator == estimator] <- at$error
      out$warnings[out$estimator == estimator] <- at$warnings
      next
    }
    for (likelihood in c("normal", "wishart")) for (constraint in names(ordinal_constraints)) {
      idx <- which(out$estimator == estimator & out$likelihood == likelihood &
                     out$constraint == constraint)
      measures <- c("chisq", "df", "pvalue", "rmsea")
      if (estimator == "MLR") measures <- c(measures, "chisq.scaled", "df.scaled",
        "pvalue.scaled", "rmsea.scaled", "chisq.scaling.factor")
      fit_at <- ordinal_attempt(clustinvar::cluster_fit(
        ref, constraint = ordinal_constraints[[constraint]], likelihood = likelihood,
        fit_measures = measures, swain_correction = TRUE, adjust = NULL,
        check.gradient = FALSE, warn = FALSE, return_lavaan = TRUE
      ))
      arm <- paste(estimator, likelihood, constraint, sep = "_")
      res <- fit_at$value
      locals[[arm]] <- list(
        error = fit_at$error, warnings = fit_at$warnings, output = fit_at$output,
        elapsed = fit_at$elapsed,
        results = if (!nzchar(fit_at$error)) ordinal_plain_frame(res) else NULL,
        diagnostics = if (!nzchar(fit_at$error)) ordinal_fit_diagnostics(res) else NULL,
        provenance = if (!nzchar(fit_at$error)) attr(res, "provenance") else NULL,
        n_constrained = if (!nzchar(fit_at$error)) attr(res, "n_constrained") else NA
      )
      if (nzchar(fit_at$error)) {
        out$error[idx] <- fit_at$error
        out$warnings[idx] <- paste(at$warnings, fit_at$warnings)
        next
      }
      for (i in idx) {
        pooled <- ordinal_attempt(ordinal_extract(res, out[i, ], planned_ids, locals[[arm]]$diagnostics))
        out$warnings[i] <- paste(at$warnings, fit_at$warnings, pooled$warnings)
        if (nzchar(pooled$error)) {
          out$error[i] <- pooled$error
        } else {
          for (nm in names(pooled$value)) out[[nm]][i] <- pooled$value[[nm]]
          out$status[i] <- if (out$full_cluster[i]) "full" else "partial"
        }
      }
    }
  }
  list(results = out, references = references, local_fits = locals)
}

ordinal_replication <- function(condition, replication, rng, continuous = FALSE) {
  assign(".Random.seed", rng, envir = .GlobalEnv)
  generated <- ordinal_generate(condition)
  analysis <- list(ordinal = ordinal_analyze(generated$ordinal))
  if (continuous) analysis$continuous <- ordinal_analyze(generated$continuous, "continuous")
  results <- do.call(rbind, lapply(analysis, `[[`, "results"))
  results$cell_id <- condition$cell_id
  results$replication <- replication
  list(
    checkpoint_schema = 2L,
    cell_id = condition$cell_id, replication = replication, rng = rng,
    thresholds = generated$thresholds,
    diagnostics = ordinal_diagnostics(generated$ordinal, condition$K),
    results = results,
    analysis = lapply(analysis, function(x) x[c("references", "local_fits")])
  )
}

ordinal_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
ordinal_var <- function(x) if (sum(is.finite(x)) > 1L) var(x[is.finite(x)]) else NA_real_

ordinal_rate <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (!n) return(c(rate = NA, mcse = NA, lower = NA, upper = NA))
  p <- mean(x)
  z <- qnorm(.975)
  center <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(rate = p, mcse = sqrt(p * (1 - p) / n), lower = center - half, upper = center + half)
}

ordinal_summarize <- function(results, design) {
  # Older feasibility checkpoints did not measure convergence correctly.
  for (nm in c("n_converged", "n_converged_contributing")) {
    if (!nm %in% names(results)) results[[nm]] <- NA_real_
  }
  groups <- split(results, interaction(results$cell_id, results$response,
                                      results$method, drop = TRUE))
  rows <- lapply(groups, function(x) {
    do.call(rbind, lapply(c("available", "full_cluster"), function(scope) {
      ok <- x$status != "unavailable"
      if (scope == "full_cluster") ok <- ok & x$full_cluster
      y <- x[ok, , drop = FALSE]
      rate <- ordinal_rate(y$reject)
      data.frame(
        x[1L, c("cell_id", "response", names(ordinal_methods)), drop = FALSE],
        scope = scope, attempted = nrow(x), usable = nrow(y), availability = mean(ok),
        full_reps = sum(x$full_cluster),
        rejection = rate["rate"], rejection_mcse = rate["mcse"],
        rejection_lower = rate["lower"], rejection_upper = rate["upper"],
        result_and_reject = sum(y$reject) / nrow(x),
        mean_df = ordinal_mean(y$df), var_df = ordinal_var(y$df),
        mean_T = ordinal_mean(y$T), var_T = ordinal_var(y$T),
        mean_T_minus_df = ordinal_mean(y$T - y$df), mean_T_over_df = ordinal_mean(y$T / y$df),
        # A varying-df chi-square mixture has Var(T)=2 E(df)+Var(df).
        reference_var_T = 2 * ordinal_mean(y$df) + ordinal_var(y$df),
        mean_rmsea = ordinal_mean(y$rmsea), mean_clusters = ordinal_mean(y$n_clusters),
        mean_n_total = ordinal_mean(y$n_total),
        mean_converged_clusters = ordinal_mean(y$n_converged),
        mean_converged_contributing = ordinal_mean(y$n_converged_contributing),
        mean_inadmissible = ordinal_mean(y$n_inadmissible), row.names = NULL
      )
    }))
  })
  merge(design, do.call(rbind, rows), by = "cell_id", sort = FALSE)
}

# Scope-specific paired rates; a and b must be joined on replication first.
# Wald intervals are exploratory and unadjusted, with explicit boundary caveats.
ordinal_pair_statistics <- function(a, b) {
  stopifnot(identical(a$replication, b$replication), !anyDuplicated(a$replication))
  joint <- a$status != "unavailable" & b$status != "unavailable"
  matched <- joint & a$cluster_ids == b$cluster_ids
  full <- matched & a$full_cluster & b$full_cluster
  do.call(rbind, lapply(c("matched_cohort", "full_cluster"), function(scope) {
    ok <- if (scope == "full_cluster") full else matched
    delta <- a$reject[ok] - b$reject[ok]
    n <- length(delta)
    rate_a <- ordinal_rate(a$reject[ok])
    rate_b <- ordinal_rate(b$reject[ok])
    difference <- ordinal_mean(delta)
    se <- if (n > 1L) sqrt(var(delta) / n) else NA_real_
    data.frame(
      scope = scope, attempted = nrow(a), joint_available = sum(joint),
      cohort_mismatches = sum(joint & !matched),
      paired_usable = n, paired_full = sum(full), paired_fraction = n / nrow(a),
      rejection_a = rate_a["rate"], rejection_b = rate_b["rate"],
      rejection_a_lower = rate_a["lower"], rejection_a_upper = rate_a["upper"],
      rejection_b_lower = rate_b["lower"], rejection_b_upper = rate_b["upper"],
      both_reject = sum(a$reject[ok] == 1 & b$reject[ok] == 1),
      neither_reject = sum(a$reject[ok] == 0 & b$reject[ok] == 0),
      a_only_reject = sum(delta == 1), b_only_reject = sum(delta == -1),
      rejection_difference_a_minus_b = difference, difference_mcse = se,
      difference_lower = max(-1, difference - qnorm(.975) * se),
      difference_upper = min(1, difference + qnorm(.975) * se),
      difference_interval_method = "paired Wald (normal), unadjusted 95%",
      rate_interval_method = "Wilson 95%",
      boundary_mcse = n > 1L && is.finite(se) && se == 0,
      conditioning = if (scope == "full_cluster") {
        "both methods usable with every planned cluster"
      } else "both methods usable with identical contributing cluster IDs",
      row.names = NULL
    )
  }))
}

# Compare each one-dimension method contrast: estimator, likelihood, or Swain.
ordinal_paired_summary <- function(results) {
  dimensions <- c("estimator", "likelihood", "constraint", "correction", "cohort_policy")
  pairs <- combn(seq_len(nrow(ordinal_methods)), 2L, simplify = FALSE)
  pairs <- Filter(function(pair) {
    changed <- dimensions[vapply(dimensions, function(d) {
      ordinal_methods[[d]][pair[1L]] != ordinal_methods[[d]][pair[2L]]
    }, logical(1))]
    length(changed) == 1L && changed %in% c("estimator", "likelihood", "correction")
  }, pairs)
  groups <- split(results, interaction(results$cell_id, results$response, drop = TRUE))
  do.call(rbind, lapply(groups, function(x) do.call(rbind, lapply(pairs, function(pair) {
    a <- x[x$method == ordinal_methods$method[pair[1L]], ]
    b <- x[x$method == ordinal_methods$method[pair[2L]], ]
    b <- b[match(a$replication, b$replication), ]
    cbind(data.frame(
      cell_id = x$cell_id[1L], response = x$response[1L],
      method_a = ordinal_methods$method[pair[1L]], method_b = ordinal_methods$method[pair[2L]]
    ), ordinal_pair_statistics(a, b))
  }))))
}

ordinal_response_summary <- function(results) {
  if (!all(c("ordinal", "continuous") %in% results$response)) return(NULL)
  groups <- split(results, interaction(results$cell_id, results$method, drop = TRUE))
  do.call(rbind, lapply(groups, function(x) {
    a <- x[x$response == "ordinal", ]
    b <- x[x$response == "continuous", ]
    b <- b[match(a$replication, b$replication), ]
    metadata <- x[rep(1L, 2L), c("cell_id", names(ordinal_methods)), drop = FALSE]
    rownames(metadata) <- NULL
    cbind(data.frame(
      metadata,
      response_a = "ordinal", response_b = "continuous"
    ), ordinal_pair_statistics(a, b))
  }))
}

# Atomic files plus a configuration/code manifest prevent mixing incompatible
# runs. RNG: one L'Ecuyer stream per immutable cell, one substream per replicate.
# Scheduling, worker count, selected cells and restart position do not change draws.
ordinal_save <- function(object, path) {
  tmp <- tempfile(pattern = ".ordinal-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("Cannot save checkpoint: ", path)
}

ordinal_checkpoint_plan <- function(manifest, output) {
  starts <- seq.int(1L, manifest$reps, by = manifest$batch)
  plan <- expand.grid(batch_id = seq_along(starts), cell_id = manifest$design$cell_id)
  plan$first <- starts[plan$batch_id]
  plan$last <- pmin(plan$first + manifest$batch - 1L, manifest$reps)
  plan$path <- file.path(output, sprintf("cell-%03d-reps-%05d-%05d.rds",
                                       plan$cell_id, plan$first, plan$last))
  plan
}

# Construct expected states without changing the caller's RNG.
ordinal_rng_plan <- function(manifest) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv) else {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  do.call(RNGkind, as.list(manifest$rng_kind))
  set.seed(manifest$seed)
  cell_rng <- .Random.seed
  lapply(manifest$design$cell_id, function(cell) {
    rng <- cell_rng
    states <- vector("list", manifest$reps)
    for (r in seq_len(manifest$reps)) {
      states[[r]] <- rng
      rng <- parallel::nextRNGSubStream(rng)
    }
    cell_rng <<- parallel::nextRNGStream(cell_rng)
    states
  })
}

ordinal_contains_model <- function(x) {
  if (isS4(x) || is.environment(x) || is.function(x) || typeof(x) == "externalptr") return(TRUE)
  if (is.list(x) && any(vapply(x, ordinal_contains_model, logical(1)))) return(TRUE)
  attrs <- attributes(x)
  !is.null(attrs) && any(vapply(attrs, ordinal_contains_model, logical(1)))
}

# The generator verifies estimator/test/likelihood provenance before pooling.
# For schema 2, a usable row must retain that verification and report no error.
ordinal_checkpoint_evidence_issue <- function(r, usable) {
  if (!any(usable)) return(NULL)
  provenance <- r[["provenance_ok"]]
  error <- r[["error"]]
  if (!is.vector(provenance, mode = "logical") || !all(provenance[usable] %in% TRUE)) {
    return("usable rows require verified provenance (provenance_ok = TRUE)")
  }
  if (!is.vector(error, mode = "character") || !all(error[usable] %in% "")) {
    return("usable rows require a blank error")
  }
  NULL
}

ordinal_validate_checkpoint <- function(raw, manifest, cell, ids, states, label = "checkpoint") {
  fail <- function(message) stop(label, ": ", message, call. = FALSE)
  if (!is.list(raw) || length(raw) != length(ids)) fail("wrong replication count")
  condition <- manifest$design[manifest$design$cell_id == cell, , drop = FALSE]
  responses <- if (manifest$continuous) c("ordinal", "continuous") else "ordinal"
  expected <- expand.grid(method = manifest$methods$method, response = responses,
                          stringsAsFactors = FALSE)
  keys <- paste(expected$response, expected$method, sep = "/")
  for (i in seq_along(ids)) {
    entry <- raw[[i]]
    schema2 <- identical(entry$checkpoint_schema, 2L)
    if (identical(manifest$checkpoint_schema, 2L) && !schema2) fail("checkpoint schema mismatch")
    if (!identical(as.integer(entry$cell_id), as.integer(cell)) ||
        !identical(as.integer(entry$replication), as.integer(ids[i]))) fail("cell/replication key mismatch")
    if (!identical(entry$rng, states[[i]])) fail("RNG state mismatch")
    if (!isTRUE(all.equal(entry$thresholds, ordinal_thresholds(condition)))) fail("threshold mismatch")
    r <- entry$results
    required <- c("cell_id", "replication", "response", names(manifest$methods),
                  "status", "cluster_ids", "full_cluster", "reject", "p", "T", "df", "n_clusters")
    if (!is.data.frame(r) || !all(required %in% names(r))) fail("missing result fields")
    found <- paste(r$response, r$method, sep = "/")
    if (anyDuplicated(found) || !setequal(found, keys)) fail("missing/duplicate response-method keys")
    if (anyNA(r$cell_id) || any(r$cell_id != cell) || anyNA(r$replication) || any(r$replication != ids[i])) fail("result replication keys differ")
    for (nm in names(manifest$methods)) {
      if (!identical(r[[nm]], manifest$methods[[nm]][match(r$method, manifest$methods$method)])) fail(paste("method metadata mismatch:", nm))
    }
    if (anyNA(r$status) || !all(r$status %in% c("full", "partial", "unavailable"))) fail("invalid result status")
    if (anyNA(r$full_cluster) || anyNA(r$cluster_ids)) fail("unknown cohort")
    usable <- r$status != "unavailable"
    if (schema2) {
      issue <- ordinal_checkpoint_evidence_issue(r, usable)
      if (!is.null(issue)) fail(issue)
    }
    if (any(!is.finite(r$T[usable]) | r$T[usable] < 0 | !is.finite(r$df[usable]) | r$df[usable] <= 0 |
            !is.finite(r$p[usable]) | r$p[usable] < 0 | r$p[usable] > 1 |
            !is.finite(r$reject[usable]) | r$reject[usable] != as.numeric(r$p[usable] < .05))) fail("invalid usable statistic")
    if (!isTRUE(all.equal(r$p[usable], pchisq(r$T[usable], r$df[usable], lower.tail = FALSE),
                         tolerance = 1e-12))) fail("pooled probability does not match statistic/df")
    for (j in which(usable)) {
      cohort <- strsplit(r$cluster_ids[j], ",", fixed = TRUE)[[1L]]
      full <- setequal(cohort, as.character(seq_len(condition$J)))
      if (anyDuplicated(cohort) || !all(cohort %in% as.character(seq_len(condition$J))) ||
          !isTRUE(r$n_clusters[j] == length(cohort)) || r$full_cluster[j] != full ||
          (r$status[j] == "full") != full) fail("invalid contributing-cluster cohort")
    }
    if (!setequal(names(entry$analysis), responses)) fail("analysis response keys differ")
    d <- entry$diagnostics
    if (!is.data.frame(d) || anyDuplicated(d$cluster) ||
        !setequal(as.character(d$cluster), as.character(seq_len(condition$J)))) fail("diagnostic cluster IDs differ")
    if (schema2 && ordinal_contains_model(entry)) fail("heavyweight model in lightweight checkpoint")
  }
  invisible(TRUE)
}

# No fitting: validate and summarize saved batches, including old archives.
# Generation provenance remains immutable; processing provenance is separate.
ordinal_summarize_archive <- function(output, cells = NULL) {
  manifest <- readRDS(file.path(output, "manifest.rds"))
  if (is.null(cells)) cells <- manifest$design$cell_id
  if (!length(cells) || anyDuplicated(cells) || !all(cells %in% manifest$design$cell_id)) stop("Invalid selected cells.")
  plan <- ordinal_checkpoint_plan(manifest, output)
  rng <- ordinal_rng_plan(manifest)
  summaries <- paired <- bridge <- list()
  coverage <- list()
  for (cell in manifest$design$cell_id) {
    p <- plan[plan$cell_id == cell, ]
    frames <- list()
    completed <- integer()
    for (b in seq_len(nrow(p))) {
      if (!file.exists(p$path[b])) next
      ids <- seq.int(p$first[b], p$last[b])
      raw <- readRDS(p$path[b])
      ordinal_validate_checkpoint(raw, manifest, cell, ids, rng[[cell]][ids], p$path[b])
      frames[[length(frames) + 1L]] <- do.call(rbind, lapply(raw, `[[`, "results"))
      completed <- c(completed, ids)
    }
    coverage[[cell]] <- data.frame(
      cell_id = cell, completed_replications = length(completed), expected_replications = manifest$reps,
      complete = identical(completed, seq_len(manifest$reps)),
      replication_ranges = if (length(completed)) paste(vapply(
        split(completed, cumsum(c(TRUE, diff(completed) != 1))),
        function(z) paste0(min(z), "-", max(z)), character(1)), collapse = ",") else ""
    )
    if (!length(frames)) next
    results <- do.call(rbind, frames)
    summaries[[as.character(cell)]] <- ordinal_summarize(results, manifest$design)
    paired[[as.character(cell)]] <- ordinal_paired_summary(results)
    bridge[[as.character(cell)]] <- ordinal_response_summary(results)
  }
  coverage <- do.call(rbind, coverage)
  completion <- list(
    selected_cells = cells, selected_complete = all(coverage$complete[match(cells, coverage$cell_id)]),
    grid_complete = all(coverage$complete), completed_cells = coverage$cell_id[coverage$complete],
    coverage = coverage
  )
  processing <- list(
    processed = format(Sys.time(), tz = "UTC", usetz = TRUE),
    code_md5 = tools::md5sum("data-raw/sim_res_ordinal_yuan.R"),
    checkpoint_validation = paste("keys, methods, cohorts, RNG, thresholds, pooled statistics;",
                                  "schema-2 usable rows also require verified provenance and blank errors"),
    interpretation = "Contrasts are conditional on the stated cohort policy; intervals are exploratory and unadjusted."
  )
  summary <- do.call(rbind, summaries)
  paired <- do.call(rbind, paired)
  bridge <- do.call(rbind, bridge)
  for (name in c("summary", "paired", "bridge")) {
    value <- get(name)
    if (!is.null(value)) {
      attr(value, "simulation_provenance") <- manifest
      attr(value, "processing_provenance") <- processing
      assign(name, value)
    }
  }
  ordinal_save(summary, file.path(output, "summary.rds"))
  ordinal_save(paired, file.path(output, "paired-comparisons.rds"))
  ordinal_save(bridge, file.path(output, "response-comparisons.rds"))
  ordinal_save(completion, file.path(output, "completion.rds"))
  message("Saved summaries to ", output, "; selected complete: ", completion$selected_complete,
          "; grid complete: ", completion$grid_complete)
  invisible(list(summary = summary, paired = paired, response_comparisons = bridge,
                 completion = completion, selected_complete = completion$selected_complete,
                 grid_complete = completion$grid_complete, complete = completion$grid_complete))
}

run_ordinal_simulation <- function() {
  production <- ordinal_flag("SIM_PRODUCTION")
  controls <- ordinal_flag("SIM_CONTROLS", TRUE)
  continuous <- ordinal_flag("SIM_CONTINUOUS")
  reps <- ordinal_integer("SIM_REPS", if (production) 2500L else 100L)
  if (production && reps != 2500L) stop("Bundled production results require SIM_REPS=2500.")
  seed <- ordinal_integer("SIM_SEED", 12345L, lower = 0L)
  if (production && (!controls || continuous || seed != 12345L)) {
    stop("Bundled production results require SIM_CONTROLS=true, ",
         "SIM_CONTINUOUS=false, and SIM_SEED=12345.")
  }
  batch <- ordinal_integer("SIM_BATCH", 25L)
  available <- parallel::detectCores()
  if (!is.finite(available)) available <- 1L
  cores <- ordinal_integer("SIM_CORES", max(1L, min(50L, available - 1L)))
  if (.Platform$OS.type == "windows" && cores > 1L) stop("Use SIM_CORES=1 on Windows.")
  design <- ordinal_design(controls)
  selected <- Sys.getenv("SIM_CELLS", "")
  cells <- if (!nzchar(selected)) {
    c(design$cell_id[design$dgp == "observed_covariance_null"],
      design$cell_id[design$dgp == "latent_response_null"])
  } else {
    suppressWarnings(as.integer(strsplit(selected, ",", fixed = TRUE)[[1L]]))
  }
  if (!length(cells) || anyNA(cells) || anyDuplicated(cells) ||
      !all(cells %in% design$cell_id)) stop("Invalid SIM_CELLS.")
  output <- Sys.getenv("SIM_OUTPUT", if (production) "data-local/ordinal-production" else "data-local/ordinal-pilot")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output)) stop("Cannot create output directory.")
  code_files <- c("data-raw/sim_res_ordinal_yuan.R", "DESCRIPTION", sort(list.files("R", full.names = TRUE)))
  manifest <- list(
    checkpoint_schema = 2L,
    design = design, methods = ordinal_methods, reps = reps, seed = seed,
    batch = batch, continuous = continuous,
    probabilities = lapply(c(4L, 5L), function(k) lapply(c("symmetric", "skewed"), function(s) ordinal_probabilities(k, s))),
    code_md5 = tools::md5sum(code_files), R = R.version.string,
    lavaan = as.character(utils::packageVersion("lavaan")),
    commit = system2("git", c("rev-parse", "HEAD"), stdout = TRUE),
    rng_kind = c("L'Ecuyer-CMRG", "Inversion", "Rejection")
  )
  path <- file.path(output, "manifest.rds")
  if (file.exists(path)) {
    if (!identical(readRDS(path), manifest)) stop("Checkpoint configuration/code differs; use a new SIM_OUTPUT.")
  } else ordinal_save(manifest, path)
  # Execution selection is a request log, not part of generation compatibility:
  # separate invocations may accumulate different selected cells in one archive.
  requests_path <- file.path(output, "execution-requests.rds")
  requests <- if (file.exists(requests_path)) readRDS(requests_path) else list()
  requests[[length(requests) + 1L]] <- list(
    started = format(Sys.time(), tz = "UTC", usetz = TRUE), cells = cells, cores = cores
  )
  ordinal_save(requests, requests_path)
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv) else {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  rng <- ordinal_rng_plan(manifest)
  plan <- ordinal_checkpoint_plan(manifest, output)
  for (cell in cells) {
    condition <- design[design$cell_id == cell, , drop = FALSE]
    p <- plan[plan$cell_id == cell, ]
    for (b in seq_len(nrow(p))) {
      ids <- seq.int(p$first[b], p$last[b])
      streams <- rng[[cell]][ids]
      if (file.exists(p$path[b])) {
        ordinal_validate_checkpoint(readRDS(p$path[b]), manifest, cell, ids, streams, p$path[b])
        next
      }
      message("Cell ", cell, "/", nrow(design), ": replications ", min(ids), "-", max(ids))
      run_one <- function(i) ordinal_replication(condition, ids[i], streams[[i]], continuous)
      raw <- if (cores == 1L) lapply(seq_along(ids), run_one) else {
        parallel::mclapply(seq_along(ids), run_one, mc.cores = cores,
                          mc.set.seed = FALSE, mc.silent = TRUE)
      }
      if (any(vapply(raw, function(x) !is.list(x) || is.null(x$results), logical(1)))) {
        stop("Worker failed; batch not saved. Diagnose and restart without changing the data seeds.")
      }
      ordinal_validate_checkpoint(raw, manifest, cell, ids, streams, p$path[b])
      ordinal_save(raw, p$path[b])
    }
  }
  result <- ordinal_summarize_archive(output, cells)
  if (production && result$grid_complete) {
    sim_res_ordinal_yuan <- result$summary
    save(sim_res_ordinal_yuan, file = "data/sim_res_ordinal_yuan.rda", compress = "xz", version = 3)
  }
  invisible(result)
}

# Explicit, small fitting check; does not write archives or execute the grid.
sanity_check_ordinal_yuan <- function() {
  condition <- ordinal_design()[1L, , drop = FALSE]
  condition$J <- 10L
  condition$n_j_base <- 100L
  condition$K <- 5L
  condition$shape <- "skewed"
  RNGkind("L'Ecuyer-CMRG")
  set.seed(20261111L)
  x <- ordinal_replication(condition, 1L, .Random.seed)
  r <- x$results
  primary <- r$cohort_policy == "available" & r$correction == "raw"
  stopifnot(nrow(r) == 64L, all(r$status[primary] != "unavailable"),
            all(r$provenance_ok[primary]), all(r$df[primary] > 0),
            all(r$n_clusters[primary] <= condition$J),
            all(x$diagnostics$n_j == 100L))
  for (constraint in names(ordinal_constraints)) {
    z <- r[primary & r$estimator == "ML" & r$constraint == constraint, ]
    normal <- z[z$likelihood == "normal", ]
    wishart <- z[z$likelihood == "wishart", ]
    stopifnot(identical(normal$cluster_ids, wishart$cluster_ids),
              isTRUE(all.equal(wishart$T / normal$T, 99 / 100, tolerance = 1e-6)))
  }
  print(r[primary, c("method", "status", "T", "df", "p", "n_clusters")], row.names = FALSE)
  invisible(x)
}

if (!ordinal_flag("SIM_DEFINE_ONLY")) run_ordinal_simulation()
