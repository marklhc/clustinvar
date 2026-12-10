## Research generator: Yuan vs Swain vs Bartlett small-sample corrections
##
## Adapts the ordinary-ML clustered generator (data-raw/sim_res.R) to compare
## Yuan's (2005) ad hoc correction, as reported by Herzog and Boomsma (2009,
## Equation 10), with Swain's (1975) correction and Bartlett's (1950) reference
## factor. The design keeps the existing 4-indicator, one-factor within model
## (k = 1) and adds an 8-indicator, two-factor within model (k = 2), because
## Yuan and Bartlett coincide exactly when k = 1.
##
## For each cluster and each requested statistic family, the generator pools the
## raw, Swain-, Yuan-, and Bartlett-corrected chi-squares. The DGP is correctly
## specified (configural and metric nulls hold), so the comparison targets null
## calibration: rejection rate at alpha = .05, relative mean and SD bias against
## the central chi-square moments, and 90% CI coverage for a zero
## noncentrality parameter.
##
## Run from the package root.
##   Definitions and a single fit only:
##     Rscript -e 'Sys.setenv(SIM_DEFINE_ONLY="true"); source("data-raw/sim_res_yuan.R"); sanity_check_yuan()'
##   Pilot (writes provenance to data-local/; no bundled data):
##     SIM_REPS=100 Rscript data-raw/sim_res_yuan.R
##   Production (only after reviewing the pilot):
##     SIM_PRODUCTION=true SIM_REPS=2500 SIM_SEED=12345 Rscript data-raw/sim_res_yuan.R
##
## Controls: SIM_REPS, SIM_SEED, SIM_CORES, SIM_PRODUCTION, SIM_DEFINE_ONLY.

if (!file.exists("DESCRIPTION") || !dir.exists("R")) {
  stop("Run this script from the clustinvar package root.")
}
for (pkg in c("devtools", "lavaan")) {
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

production <- env_flag("SIM_PRODUCTION")
define_only <- env_flag("SIM_DEFINE_ONLY")
n_reps <- env_integer("SIM_REPS", if (production) 2500L else 100L,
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
# 1. Design and model
# -------------------------------------------------------------------
Design <- SimDesign::createDesign(
  k = c(1L, 2L),
  J = c(10L, 50L),
  n_j_base = c(20L, 50L, 500L),
  balance = c("balanced", "unbalanced")
)
# The k = 2 model is larger; drop the n_j = 500 cells to keep the grid
# comparable in cost to the one-factor study.
Design <- Design[!(Design$k == 2L & Design$n_j_base == 500L), ]
rownames(Design) <- NULL

likelihoods <- c("normal", "wishart")
constraints <- c(config = "none", metric = "loadings")

combos <- expand.grid(
  likelihood = likelihoods,
  label = names(constraints),
  stringsAsFactors = FALSE,
  KEEP.OUT.ATTRS = FALSE
)
combo_suffixes <- paste(combos$likelihood, combos$label, sep = "_")

arms <- c("raw", "swain", "yuan", "bartlett")
arm_stats <- c("T", "df", "p", "rmsea", "ci_lower", "ci_upper", "n")
analyze_names <- unlist(lapply(combo_suffixes, function(s) {
  paste0(rep(arms, each = length(arm_stats)), "_", arm_stats, "_", s)
}), use.names = FALSE)

na_stats <- function() {
  stats::setNames(rep(NA_real_, length(analyze_names)), analyze_names)
}

mcfa_model <- function(k) {
  if (k == 1L) {
    return(paste(
      "level: 1",
      "  fw =~ y1 + y2 + y3 + y4",
      "level: 2",
      "  y1 ~~ y2 + y3 + y4",
      "  y2 ~~ y3 + y4",
      "  y3 ~~ y4",
      sep = "\n"
    ))
  }
  between <- c(
    "  y1 ~~ y2 + y3 + y4 + y5 + y6 + y7 + y8",
    "  y2 ~~ y3 + y4 + y5 + y6 + y7 + y8",
    "  y3 ~~ y4 + y5 + y6 + y7 + y8",
    "  y4 ~~ y5 + y6 + y7 + y8",
    "  y5 ~~ y6 + y7 + y8",
    "  y6 ~~ y7 + y8",
    "  y7 ~~ y8"
  )
  paste(
    c(
      "level: 1",
      "  fw1 =~ y1 + y2 + y3 + y4",
      "  fw2 =~ y5 + y6 + y7 + y8",
      "level: 2",
      between
    ),
    collapse = "\n"
  )
}

# -------------------------------------------------------------------
# 2. Generate: correlated within and between factors
# -------------------------------------------------------------------
correlated_normals <- function(n, rho, sd) {
  z1 <- rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n)
  cbind(sd * z1, sd * z2)
}

Generate <- function(condition, fixed_objects = NULL) {
  k <- condition$k
  J <- condition$J
  n_j_base <- condition$n_j_base

  if (condition$balance == "balanced") {
    clus_size <- rep(n_j_base, J)
  } else {
    clus_size <- rep(c(n_j_base / 5, 9 * n_j_base / 5), each = J / 2)
  }

  icc_eta <- .20
  rho <- .30
  num_items <- 4L * k
  nu <- rep(0, num_items)
  theta_lambda <- rep(0, num_items)
  theta_nu <- rep(0.1, num_items)
  theta <- rep(0.5, num_items)

  clus_id <- rep(seq_len(J), times = clus_size)
  eta_b <- correlated_normals(J, rho, sqrt(icc_eta / (1 - icc_eta)))
  eta_w <- correlated_normals(sum(clus_size), rho, 1)

  y_list <- lapply(seq_len(J), function(j) {
    rows <- which(clus_id == j)
    nj_current <- length(rows)
    nu_j <- nu + rnorm(num_items, sd = sqrt(theta_nu))
    lambda_j <- rep(1, num_items) + rnorm(num_items, sd = sqrt(theta_lambda))
    eta1 <- eta_b[j, 1] + eta_w[rows, 1]
    eta2 <- eta_b[j, 2] + eta_w[rows, 2]
    err <- matrix(rnorm(num_items * nj_current, sd = sqrt(theta)),
                   nrow = nj_current, ncol = num_items)
    y <- err
    y[, 1:4] <- y[, 1:4] + nu_j[1:4] + eta1 * lambda_j[1:4]
    if (k == 2L) {
      y[, 5:8] <- y[, 5:8] + nu_j[5:8] + eta2 * lambda_j[5:8]
    }
    y
  })

  dat <- do.call(rbind, y_list) |>
    as.data.frame() |>
    setNames(paste0("y", seq_len(num_items))) |>
    cbind(cluster = clus_id)
  dat
}

# -------------------------------------------------------------------
# 3. Helpers
# -------------------------------------------------------------------
attempt <- function(expr) {
  try(suppressWarnings(expr), silent = TRUE)
}

empty_analysis <- function() na_stats()

pool_arm <- function(results, arm, suffix, k) {
  if (arm == "raw") {
    return(pool_cluster_chisq(results, use_swain = FALSE))
  }
  if (arm == "swain") {
    return(pool_cluster_chisq(results, use_swain = TRUE))
  }
  if (arm == "yuan") {
    results <- clustinvar:::.with_yuan_correction(results, k = k)
    return(pool_cluster_chisq(results, chisq_col = "chisq.yuan",
                              use_swain = FALSE))
  }
  results <- clustinvar:::.with_bartlett_correction(results, k = k)
  pool_cluster_chisq(results, chisq_col = "chisq.bartlett", use_swain = FALSE)
}

Analyze <- function(condition, dat, fixed_objects = NULL) {
  k <- condition$k

  model <- mcfa_model(k)
  fit <- attempt(lavaan::cfa(
    model, data = dat, cluster = "cluster",
    estimator = "ML", se = "none"
  ))
  if (inherits(fit, "try-error") || !isTRUE(lavaan::lavInspect(fit, "converged"))) {
    return(empty_analysis())
  }

  out <- empty_analysis()
  for (i in seq_len(nrow(combos))) {
    likelihood <- combos$likelihood[i]
    label <- combos$label[i]
    suffix <- combo_suffixes[i]

    res <- attempt(cluster_fit(
      fit, constraint = constraints[[label]], likelihood = likelihood,
      swain_correction = TRUE, adjust = NULL,
      check.gradient = FALSE, warn = FALSE
    ))
    if (inherits(res, "try-error")) next

    for (arm in arms) {
      pooled <- attempt(pool_arm(res, arm, suffix, k))
      if (inherits(pooled, "try-error")) next
      chisq_col <- attr(pooled, "chisq_col")
      if (is.null(chisq_col) || !chisq_col %in% names(pooled)) next
      if (!is.finite(pooled[[chisq_col]]) || !is.finite(pooled$df) ||
          pooled$df <= 0) next

      # Never compare arms that pooled different statistics. Explicit
      # Yuan/Bartlett requests cannot fall back, but the Swain request can.
      source <- attr(pooled, "chisq_source")
      base_col <- attr(res, "chisq_family")$chisq
      expected <- switch(arm,
        raw = base_col,
        swain = paste0(base_col, ".swain"),
        yuan = "chisq.yuan",
        bartlett = "chisq.bartlett"
      )
      if (!identical(source, expected)) next

      n_eff <- if (identical(likelihood, "normal")) pooled$n_total else
        pooled$n_total - pooled$n_clusters

      prefix <- paste0(arm, "_")
      out[paste0(prefix, "T_", suffix)] <- pooled[[chisq_col]]
      out[paste0(prefix, "df_", suffix)] <- pooled$df
      out[paste0(prefix, "p_", suffix)] <- pooled$p.value
      out[paste0(prefix, "rmsea_", suffix)] <- pooled$rmsea
      out[paste0(prefix, "n_", suffix)] <- length(attr(pooled, "included_clusters"))

      ci <- clustinvar:::.pooled_rmsea_ci(
        pooled[[chisq_col]], pooled$df, n_eff, pooled$n_clusters, 0.90
      )
      out[paste0(prefix, "ci_lower_", suffix)] <- ci$lower
      out[paste0(prefix, "ci_upper_", suffix)] <- ci$upper
    }
  }

  out
}

# -------------------------------------------------------------------
# 4. Summarize: rejection, relative bias, and CI coverage
# -------------------------------------------------------------------
Summarize <- function(condition, results, fixed_objects = NULL) {
  summarize_combo <- function(suffix) {
    out <- numeric()
    for (arm in arms) {
      prefix <- paste0(arm, "_")
      T <- results[[paste0(prefix, "T_", suffix)]]
      df <- results[[paste0(prefix, "df_", suffix)]]
      p <- results[[paste0(prefix, "p_", suffix)]]
      rmsea <- results[[paste0(prefix, "rmsea_", suffix)]]
      lower <- results[[paste0(prefix, "ci_lower_", suffix)]]
      upper <- results[[paste0(prefix, "ci_upper_", suffix)]]

      mean_T <- mean(T, na.rm = TRUE)
      mean_df <- mean(df, na.rm = TRUE)
      var_T <- var(T, na.rm = TRUE)
      out[paste0("Rej_", arm)] <- mean(p < 0.05, na.rm = TRUE)
      out[paste0("Mean_T_", arm)] <- mean_T
      out[paste0("Var_T_", arm)] <- var_T
      out[paste0("Mean_RMSEA_", arm)] <- mean(rmsea, na.rm = TRUE)
      out[paste0("Rel_Mean_Bias_", arm)] <- mean_T / mean_df
      out[paste0("Rel_SD_Bias_", arm)] <- sqrt(var_T) / sqrt(2 * mean_df)
      out[paste0("Coverage_", arm)] <- mean(lower <= 0 & upper >= 0, na.rm = TRUE)
    }
    names(out) <- paste0(names(out), "_", suffix)
    out
  }

  out_vec <- NULL
  for (suffix in combo_suffixes) {
    out_vec <- c(out_vec, summarize_combo(suffix))
  }
  # Availability per arm, not just the normal-configural raw reference.
  valid <- vapply(arms, function(arm) {
    cols <- paste0(arm, "_T_", combo_suffixes)
    mean(vapply(seq_len(nrow(results)), function(i) {
      all(vapply(cols, function(cl) is.finite(results[[cl]][i]), logical(1)))
    }, logical(1)))
  }, numeric(1))
  names(valid) <- paste0("Valid_", arms)
  all_cols <- unlist(lapply(arms, function(arm) {
    paste0(arm, "_T_", combo_suffixes)
  }))
  valid_reps <- mean(vapply(seq_len(nrow(results)), function(i) {
    all(vapply(all_cols, function(cl) is.finite(results[[cl]][i]), logical(1)))
  }, logical(1)))
  c(out_vec, valid, Valid_Reps = valid_reps)
}

# -------------------------------------------------------------------
# 5. Execute
# -------------------------------------------------------------------
run_sim_forking <- function(design, replications, generate, analyse, summarise,
                            ncores, seed = 12345L) {
  n_design <- nrow(design)
  tasks <- expand.grid(rep = seq_len(replications), row = seq_len(n_design),
                       KEEP.OUT.ATTRS = FALSE)
  ntasks <- nrow(tasks)
  cat("Running", ntasks, "tasks on", ncores, "cores\n")

  run_one <- function(k) {
    set.seed(seed + k)
    cond <- design[tasks$row[k], , drop = FALSE]
    analyse(cond, generate(cond))
  }

  raw <- parallel::mclapply(seq_len(ntasks), run_one,
                            mc.cores = ncores, mc.silent = TRUE)

  results_list <- vector("list", n_design)
  for (r in seq_len(n_design)) {
    idx <- which(tasks$row == r)
    results_list[[r]] <- do.call(
      rbind, lapply(raw[idx], function(x) as.data.frame(t(x)))
    )
    rownames(results_list[[r]]) <- NULL
  }

  sum_df <- do.call(rbind, lapply(seq_len(n_design), function(r) {
    as.data.frame(t(summarise(design[r, , drop = FALSE], results_list[[r]])))
  }))

  cbind(
    as.data.frame(design),
    sum_df,
    repetitions = replications,
    seed = seed,
    completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  )
}

sanity_check_yuan <- function() {
  set.seed(2026)
  for (k in c(1L, 2L)) {
    dat <- Generate(data.frame(k = k, J = 10L, n_j_base = 20L,
                              balance = "balanced"))
    fit <- lavaan::cfa(mcfa_model(k), data = dat, cluster = "cluster",
                       estimator = "ML", se = "none")
    stopifnot(isTRUE(lavaan::lavInspect(fit, "converged")))
    res <- cluster_fit(fit, likelihood = "wishart", check.gradient = FALSE,
                       warn = FALSE)
    for (arm in arms) {
      pooled <- pool_arm(res, arm, "wishart_config", k)
      cat(k, arm, attr(pooled, "chisq_col"), pooled[[attr(pooled, "chisq_col")]],
          pooled$df, pooled$p.value, pooled$rmsea, "\n")
    }
  }
  invisible(TRUE)
}

if (define_only) {
  cat("Definitions loaded. Call sanity_check_yuan() to fit one data set.\n")
} else {
  sim_res_yuan <- run_sim_forking(
    design = Design,
    replications = n_reps,
    generate = Generate,
    analyse = Analyze,
    summarise = Summarize,
    ncores = n_cores,
    seed = sim_seed
  )
  dir.create("data-local", showWarnings = FALSE)
  saveRDS(sim_res_yuan, file.path("data-local", "sim_res_yuan.rds"))
  cat("Wrote data-local/sim_res_yuan.rds\n")
}
