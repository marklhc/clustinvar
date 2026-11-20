## Focused calibration follow-up for robust ML test statistics and cluster pooling.
## Run from the package root. This is a research runner separate from the
## production ordinal simulation and never writes the bundled package dataset.

if (!file.exists("DESCRIPTION") || !dir.exists("R")) {
  stop("Run this script from the clustinvar package root.")
}
if (!requireNamespace("devtools", quietly = TRUE) ||
    !requireNamespace("lavaan", quietly = TRUE)) {
  stop("The follow-up requires devtools and lavaan.")
}
devtools::load_all(".", quiet = TRUE)

followup_integer <- function(name, default, lower = 1L) {
  value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) ||
      value < lower || value > .Machine$integer.max) {
    stop("Invalid value for ", name, call. = FALSE)
  }
  as.integer(value)
}

followup_design <- function() {
  expand.grid(
    K = c(4L, 5L), shape = c("symmetric", "skewed"),
    n_j = c(50L, 500L), J = c(1L, 10L, 50L),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
}

followup_methods <- data.frame(
  method = c("ML", "MLR", "MLM", "MLMV", "MLMVS"),
  estimator = c("ML", "MLR", "MLM", "MLMV", "MLMVS"),
  test = c("standard", "yuan.bentler.mplus", "satorra.bentler",
           "scaled.shifted", "mean.var.adjusted"),
  scaled = c(FALSE, TRUE, TRUE, TRUE, TRUE),
  stringsAsFactors = FALSE
)

followup_probabilities <- function(K, shape) {
  if (shape == "symmetric") return(rep(1 / K, K))
  if (K == 4L) return(c(.60, .25, .10, .05))
  c(.60, .20, .10, .07, .03)
}

followup_generate <- function(condition) {
  N <- condition$J * condition$n_j
  factor <- stats::rnorm(N)
  continuous <- as.data.frame(vapply(seq_len(4L), function(k) {
    .7 * factor + sqrt(.51) * stats::rnorm(N)
  }, numeric(N)))
  names(continuous) <- paste0("y", seq_len(4L))

  probabilities <- followup_probabilities(condition$K, condition$shape)
  thresholds <- stats::qnorm(cumsum(probabilities)[-condition$K])
  ordinal <- as.data.frame(lapply(continuous, function(y) {
    findInterval(y, thresholds) + 1L
  }))
  names(ordinal) <- names(continuous)

  cluster <- rep(seq_len(condition$J), each = condition$n_j)
  continuous$cluster <- cluster
  ordinal$cluster <- cluster
  list(continuous = continuous, ordinal = ordinal, thresholds = thresholds)
}

followup_fit <- function(data, method) {
  model <- "f =~ y1 + y2 + y3 + y4"
  fit_args <- list(estimator = method$estimator, test = method$test,
                   likelihood = "normal", meanstructure = TRUE,
                   missing = "listwise", mimic = "lavaan")
  requested <- if (method$scaled) {
    c("chisq", "df", "pvalue", "chisq.scaled", "df.scaled",
      "pvalue.scaled", "chisq.scaling.factor")
  } else {
    c("chisq", "df", "pvalue")
  }
  local <- tryCatch(clustinvar::cluster_fit(
    data, cluster = "cluster", model = model,
    fit_function_args = fit_args, fit_measures = requested,
    constraint = "none", swain_correction = TRUE, adjust = NULL,
    return_lavaan = TRUE, warn = FALSE
  ), error = identity)
  base_statistic <- if (method$scaled) "chisq.scaled" else "chisq"
  df_col <- if (method$scaled) "df.scaled" else "df"
  use_swain_values <- if (method$method %in% c("ML", "MLR", "MLM")) c(FALSE, TRUE) else FALSE
  pooling_interpretation <- if (method$method %in% c("MLMV", "MLMVS")) {
    "current package aggregation; not a validated shifted-test omnibus"
  } else {
    "current package cluster aggregation; empirical calibration target"
  }
  if (inherits(local, "error")) {
    return(do.call(rbind, lapply(use_swain_values, function(use_swain) data.frame(
      estimator = method$estimator, test = method$test,
      statistic = paste0(base_statistic, if (use_swain) ".swain" else ""),
      use_swain = use_swain, status = "fit_error", n_clusters = 0L,
      swain_interpretation = if (use_swain) "exploratory combination" else "unadjusted",
      pooling_interpretation = pooling_interpretation,
      T = NA_real_, df = NA_real_, p = NA_real_, local_n = 0L,
      local_rejection = NA_real_, local_mean_T = NA_real_,
      local_var_T = NA_real_, local_max_T = NA_real_, local_p95_T = NA_real_,
      local_mean_df = NA_real_, local_var_df = NA_real_,
      scaling_min = NA_real_, scaling_median = NA_real_, scaling_p95 = NA_real_,
      stringsAsFactors = FALSE
    ))))
  }

  fit_names <- attr(local, "lavaan_fits")
  first_fit <- if (length(fit_names)) fit_names[[1L]] else NULL
  if (is.null(first_fit)) {
    single_stat <- single_df <- single_p <- NA_real_
  } else {
    single_measures <- lavaan::fitMeasures(first_fit)
    test_record <- lavaan::lavInspect(first_fit, "test")
    selected_test <- test_record[[method$test]]
    single_stat <- as.numeric(selected_test$stat)
    single_df <- as.numeric(selected_test$df)
    single_p <- as.numeric(selected_test$pvalue)
    if (!is.finite(single_stat) || !is.finite(single_df) || !is.finite(single_p)) {
      stop("Could not extract requested lavaan test record: ", method$test)
    }
    # Verify lavaan's generic fit-measure columns agree with the selected test.
    measure_stat <- as.numeric(if (method$scaled) single_measures[["chisq.scaled"]] else
      single_measures[["chisq"]])
    measure_df <- as.numeric(if (method$scaled) single_measures[["df.scaled"]] else
      single_measures[["df"]])
    if (!isTRUE(all.equal(measure_stat, single_stat, tolerance = 1e-6)) ||
        !isTRUE(all.equal(measure_df, single_df, tolerance = 1e-6))) {
      stop("Selected lavaan test record disagrees with fitMeasures() for ",
           method$method, ": test stat/df = ", single_stat, "/", single_df,
           "; fitMeasures stat/df = ", measure_stat, "/", measure_df)
    }
  }
  do.call(rbind, lapply(use_swain_values, function(use_swain) {
    statistic <- paste0(base_statistic, if (use_swain) ".swain" else "")
    p_col <- if (method$scaled) "pvalue.scaled" else "pvalue"
    if (use_swain) p_col <- paste0(p_col, ".swain")
    local_T <- local[[statistic]]
    local_df <- local[[df_col]]
    local_p <- local[[p_col]]
    local_ok <- is.finite(local_T) & is.finite(local_df) & local_df >= 0 &
      is.finite(local_p) & local_p >= 0 & local_p <= 1
    local_diagnostics <- list(
      local_n = sum(local_ok),
      local_rejection = if (any(local_ok)) mean(local_p[local_ok] < .05) else NA_real_,
      local_mean_T = if (any(local_ok)) mean(local_T[local_ok]) else NA_real_,
      local_var_T = if (sum(local_ok) > 1L) stats::var(local_T[local_ok]) else NA_real_,
      local_max_T = if (any(local_ok)) max(local_T[local_ok]) else NA_real_,
      local_p95_T = if (any(local_ok)) unname(stats::quantile(local_T[local_ok], .95)) else NA_real_,
      local_mean_df = if (any(local_ok)) mean(local_df[local_ok]) else NA_real_,
      local_var_df = if (sum(local_ok) > 1L) stats::var(local_df[local_ok]) else NA_real_,
      scaling_min = if (method$scaled && "chisq.scaling.factor" %in% names(local)) {
        z <- local$chisq.scaling.factor
        if (any(is.finite(z))) min(z[is.finite(z)]) else NA_real_
      } else NA_real_,
      scaling_median = if (method$scaled && "chisq.scaling.factor" %in% names(local)) {
        stats::median(local$chisq.scaling.factor, na.rm = TRUE)
      } else NA_real_,
      scaling_p95 = if (method$scaled && "chisq.scaling.factor" %in% names(local)) {
        unname(stats::quantile(local$chisq.scaling.factor, .95, na.rm = TRUE))
      } else NA_real_
    )
    pooled <- tryCatch(clustinvar::pool_cluster_chisq(
      local, use_swain = use_swain, chisq_col = base_statistic
    ), error = identity)
    if (inherits(pooled, "error")) {
      return(data.frame(
        estimator = method$estimator, test = method$test, statistic = statistic,
        use_swain = use_swain, status = "pool_error", n_clusters = nrow(local),
        swain_interpretation = if (use_swain) "exploratory combination" else "unadjusted",
        pooling_interpretation = pooling_interpretation,
        T = NA_real_, df = NA_real_, p = NA_real_, local_diagnostics,
        stringsAsFactors = FALSE
      ))
    }
    data.frame(
      estimator = method$estimator, test = method$test, statistic = statistic,
      use_swain = use_swain,
      swain_interpretation = if (use_swain) "exploratory combination" else "unadjusted",
      pooling_interpretation = if (method$method == "ML" && nrow(local) == 1L) {
        "single-sample test"
      } else {
        pooling_interpretation
      },
      status = "ok", n_clusters = pooled$n_clusters,
      T = pooled[[attr(pooled, "chisq_col")]], df = pooled$df,
      p = pooled$p.value, local_diagnostics, stringsAsFactors = FALSE
    )
  }))
}

run_ordinal_robust_followup <- function() {
  reps <- followup_integer("FOLLOWUP_REPS", 10L)
  seed <- followup_integer("FOLLOWUP_SEED", 20261117L, lower = 0L)
  output <- Sys.getenv("FOLLOWUP_OUTPUT", "data-local/ordinal-robust-followup-pilot")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)

  design <- followup_design()
  design$cell_id <- seq_len(nrow(design))
  methods <- followup_methods
  # The pilot is intentionally narrow: five-category symmetric/skewed cells,
  # local n=50/500, and J=1/10/50. Set FOLLOWUP_ALL=true for all 24 cells.
  if (!identical(tolower(Sys.getenv("FOLLOWUP_ALL", "false")), "true")) {
    design <- subset(design, K == 5L)
  }
  selected <- trimws(Sys.getenv("FOLLOWUP_CELLS", ""))
  if (nzchar(selected)) {
    ids <- suppressWarnings(as.integer(strsplit(selected, ",", fixed = TRUE)[[1L]]))
    if (!length(ids) || anyNA(ids) || anyDuplicated(ids) ||
        any(!ids %in% design$cell_id)) {
      stop("FOLLOWUP_CELLS must select unique cell IDs in the active design.")
    }
    design <- design[match(ids, design$cell_id), , drop = FALSE]
  }

  rows <- vector("list", nrow(design) * reps * length(methods) * 2L)
  at <- 0L
  for (cell in seq_len(nrow(design))) {
    condition <- design[cell, , drop = FALSE]
    for (replication in seq_len(reps)) {
      generated <- followup_generate(condition)
      for (response in c("continuous", "ordinal")) {
        dat <- generated[[response]]
        for (m in seq_len(nrow(methods))) {
          method <- methods[m, , drop = FALSE]
          result <- followup_fit(dat, method)
          for (variant in seq_len(nrow(result))) {
            at <- at + 1L
            rows[[at]] <- cbind(
              data.frame(
                cell_id = condition$cell_id, replication = replication,
                response = response, K = condition$K,
                shape = condition$shape, n_j = condition$n_j,
                J = condition$J, total_N = condition$J * condition$n_j,
                stringsAsFactors = FALSE
              ), result[variant, , drop = FALSE]
            )
          }
        }
      }
      if (replication %% 10L == 0L) {
        message("cell ", cell, "/", nrow(design), ", replication ",
                replication, "/", reps)
      }
    }
  }
  results <- do.call(rbind, rows[seq_len(at)])
  results$reject <- ifelse(results$status == "ok", results$p < .05, NA)
  group_vars <- c("response", "n_j", "J", "shape", "estimator", "test",
                  "use_swain", "status")
  mean_vars <- c("reject", "p", "T", "df", "local_rejection", "local_mean_T",
                 "local_var_T", "local_max_T", "local_p95_T", "local_mean_df",
                 "local_var_df", "scaling_min", "scaling_median", "scaling_p95")
  groups <- split(results, interaction(results[group_vars], drop = TRUE))
  summary <- do.call(rbind, lapply(groups, function(x) {
    row <- x[1L, group_vars, drop = FALSE]
    for (nm in mean_vars) {
      z <- x[[nm]]
      row[[nm]] <- if (any(is.finite(z))) mean(z[is.finite(z)]) else NA_real_
    }
    valid_reject <- x$reject[is.finite(x$reject)]
    row$reps_usable <- length(valid_reject)
    row$pooled_rejection_mcse <- if (length(valid_reject)) {
      sqrt(mean(valid_reject) * (1 - mean(valid_reject)) / length(valid_reject))
    } else NA_real_
    valid_local <- x$local_rejection[is.finite(x$local_rejection)]
    row$local_rejection_mcse <- if (length(valid_local) > 1L) {
      stats::sd(valid_local) / sqrt(length(valid_local))
    } else NA_real_
    row
  }))
  rownames(summary) <- NULL
  provenance <- list(
    seed = seed, reps = reps, R = R.version.string,
    lavaan = as.character(utils::packageVersion("lavaan")),
    clustinvar = as.character(utils::packageVersion("clustinvar")),
    script_md5 = unname(tools::md5sum("data-raw/sim_res_ordinal_robust_followup.R")),
    likelihood = "normal", design = design, methods = methods,
    swain_methods = c("ML", "MLR", "MLM"),
    interpretation = paste(
      "MLMV/MLMVS package-pooled results are algorithm diagnostics, not",
      "validated global mean-and-variance-adjusted tests. Swain on robust",
      "statistics is exploratory. Continuous and ordinal scores are paired."
    )
  )
  saveRDS(list(provenance = provenance, results = results, summary = summary),
          file.path(output, "followup.rds"), version = 3)
  utils::write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
  invisible(list(provenance = provenance, results = results, summary = summary))
}

if (!identical(tolower(Sys.getenv("FOLLOWUP_DEFINE_ONLY", "false")), "true")) {
  run_ordinal_robust_followup()
}
