## Code to prepare the `sim_res` dataset.
##
## Simulates two-level CFA data and evaluates omnibus measurement-invariance
## tests built by pooling cluster-level chi-square statistics with the
## clustinvar package (`cluster_fit()` + `pool_cluster_chisq()`). For each
## design condition the pooled test is computed under both the normal
## (N-based) and the Wishart (N-1-based) likelihood, at the configural and
## metric invariance levels, with and without Swain's small-sample correction.
##
## The ML (unscaled) estimator is used throughout: under the Wishart
## likelihood the (n_j - 1) chi-square and all Swain-corrected columns are
## exact, whereas the robust (MLR) per-cluster chi-square is only an
## approximation there (see `?cluster_fit`).
##
## Rejection rates at alpha = 0.05 are size indicators: metric invariance
## holds in the data-generating process (theta_lambda = 0 keeps the loading
## matrices identical across clusters; only the intercepts vary through
## theta_nu), so a correctly calibrated omnibus test rejects at ~0.05.

library(SimDesign)
devtools::load_all(".")
library(lavaan)

# Number of Monte Carlo replications per design condition.
n_reps <- 2500

# -------------------------------------------------------------------
# 1. Simulation design
# -------------------------------------------------------------------
Design <- createDesign(
  J = c(10, 50),
  n_j_base = c(20, 50, 500),
  balance = c("balanced", "unbalanced")
)

# -------------------------------------------------------------------
# 2. Generate step: simulate two-level CFA data
# -------------------------------------------------------------------
Generate <- function(condition, fixed_objects = NULL) {
  J <- condition$J
  n_j_base <- condition$n_j_base

  if (condition$balance == "balanced") {
    clus_size <- rep(n_j_base, J)
  } else {
    small_n <- n_j_base / 5
    large_n <- 9 * n_j_base / 5
    clus_size <- rep(c(small_n, large_n), each = J / 2)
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

    yj <- nu_j + tcrossprod(lambda_j, eta_j) + err
    t(yj)
  })

  dat <- do.call(rbind, y_list) |>
    as.data.frame() |>
    setNames(paste0("y", 1:num_items)) |>
    cbind(cluster = clus_id)

  dat
}

# -------------------------------------------------------------------
# 3. Analyze step: pool cluster-level chi-square statistics with clustinvar
# -------------------------------------------------------------------
mcfa_model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'

# Likelihoods to compare, and the invariance levels (constraint -> label).
likelihoods <- c("normal", "wishart")
constraints <- c(config = "none", metric = "loadings")

# Per-combination statistics recorded by Analyze (7 per combination).
stat_names <- c("df", "T", "T_swain", "rej", "rej_swain", "rmsea", "rmsea_swain")

# All likelihood x invariance combinations, in a fixed order.
combos <- expand.grid(
  likelihood = likelihoods,
  label = names(constraints),
  stringsAsFactors = FALSE
)
combo_suffixes <- paste0(combos$likelihood, "_", combos$label)

# Canonical output names: for each combination, stat_names in order.
analyze_names <- unlist(
  lapply(combo_suffixes, function(s) paste0(stat_names, "_", s)),
  use.names = FALSE
)

# Full-length NA result with the canonical names (returned on failure).
na_analyze_result <- function() {
  setNames(rep(NA_real_, length(analyze_names)), analyze_names)
}

# Pool one cluster_fit object and pull out the recorded statistics.
extract_pool <- function(res, use_swain) {
  pooled <- pool_cluster_chisq(res, use_swain = use_swain)
  chisq_col <- attr(pooled, "chisq_col")
  c(
    T = pooled[[chisq_col]],
    df = pooled$df,
    p = pooled$p.value,
    rmsea = pooled$rmsea
  )
}

Analyze <- function(condition, dat, fixed_objects = NULL) {
  # Fit the pooled MCFA once as the within-level reference. The likelihood
  # option does not change the within-level MLE, so a single fit serves both
  # the normal and the Wishart comparison.
  fit <- try(
    suppressWarnings(
      lavaan::cfa(mcfa_model, data = dat, cluster = "cluster",
                  estimator = "ML", se = "none")
    ),
    silent = TRUE
  )
  if (inherits(fit, "try-error") || !isTRUE(lavaan::lavInspect(fit, "converged"))) {
    return(na_analyze_result())
  }

  out <- na_analyze_result()
  for (i in seq_len(nrow(combos))) {
    likelihood <- combos$likelihood[i]
    label <- combos$label[i]
    suffix <- combo_suffixes[i]

    res <- try(
      suppressWarnings(
        cluster_fit(fit, constraint = constraints[[label]],
                    likelihood = likelihood,
                    check.gradient = FALSE, warn = FALSE)
      ),
      silent = TRUE
    )
    if (inherits(res, "try-error")) next

    unadj <- extract_pool(res, use_swain = FALSE)
    swain <- extract_pool(res, use_swain = TRUE)
    if (is.na(unadj[["T"]]) || is.na(swain[["T"]])) next

    out[paste0("df_", suffix)]          <- unadj[["df"]]
    out[paste0("T_", suffix)]           <- unadj[["T"]]
    out[paste0("T_swain_", suffix)]     <- swain[["T"]]
    out[paste0("rej_", suffix)]         <- as.numeric(unadj[["p"]] < 0.05)
    out[paste0("rej_swain_", suffix)]   <- as.numeric(swain[["p"]] < 0.05)
    out[paste0("rmsea_", suffix)]       <- unadj[["rmsea"]]
    out[paste0("rmsea_swain_", suffix)] <- swain[["rmsea"]]
  }
  out
}

# -------------------------------------------------------------------
# 4. Summarize step: means, variances, and rejection rates per combination
# -------------------------------------------------------------------
Summarize <- function(condition, results, fixed_objects = NULL) {
  summarize_combo <- function(suffix) {
    c(
      Mean_df          = mean(results[[paste0("df_", suffix)]], na.rm = TRUE),
      Mean_T           = mean(results[[paste0("T_", suffix)]], na.rm = TRUE),
      Var_T            = var(results[[paste0("T_", suffix)]], na.rm = TRUE),
      Mean_T_swain     = mean(results[[paste0("T_swain_", suffix)]], na.rm = TRUE),
      Var_T_swain      = var(results[[paste0("T_swain_", suffix)]], na.rm = TRUE),
      Rej              = mean(results[[paste0("rej_", suffix)]], na.rm = TRUE),
      Rej_swain        = mean(results[[paste0("rej_swain_", suffix)]], na.rm = TRUE),
      Mean_RMSEA       = mean(results[[paste0("rmsea_", suffix)]], na.rm = TRUE),
      Mean_RMSEA_swain = mean(results[[paste0("rmsea_swain_", suffix)]], na.rm = TRUE)
    )
  }

  out_vec <- NULL
  for (suffix in combo_suffixes) {
    x <- summarize_combo(suffix)
    names(x) <- paste0(names(x), "_", suffix)
    out_vec <- c(out_vec, x)
  }

  valid <- sum(!is.na(results[["T_normal_config"]])) / nrow(results)
  c(out_vec, Valid_Reps = valid)
}

# -------------------------------------------------------------------
# 5. Execute the simulation
# -------------------------------------------------------------------
# SimDesign's runSimulation(parallel = TRUE) uses PSOCK (socket) clusters,
# whose workers do not inherit the `devtools::load_all()` namespace or the
# top-level objects referenced by Analyze/Summarize, so it fails here. We
# instead parallelise over (design x replication) tasks with a forking
# mclapply, which copies the loaded clustinvar namespace and globals into each
# worker. Each task seeds its own RNG stream so the Monte Carlo draws are
# independent and reproducible.
run_sim_forking <- function(design, replications, generate, analyse, summarise,
                            ncores, seed = 12345L) {
  n_design <- nrow(design)
  tasks <- expand.grid(rep = seq_len(replications), row = seq_len(n_design),
                       KEEP.OUT.ATTRS = FALSE)
  ntasks <- nrow(tasks)
  cat("Running", ntasks, "tasks on", ncores, "cores\n")

  run_one <- function(k) {
    set.seed(seed + k) # independent, reproducible stream per task
    cond <- design[tasks$row[k], , drop = FALSE]
    analyse(cond, generate(cond))
  }

  raw <- parallel::mclapply(seq_len(ntasks), run_one,
                            mc.cores = ncores, mc.silent = TRUE)

  # Stack per-task results back into one data frame per design condition.
  results_list <- vector("list", n_design)
  for (r in seq_len(n_design)) {
    idx <- which(tasks$row == r)
    results_list[[r]] <- do.call(
      rbind, lapply(raw[idx], function(x) as.data.frame(t(x)))
    )
    rownames(results_list[[r]]) <- NULL
  }

  # Summarise each condition and combine with the design columns.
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

sim_res <- run_sim_forking(
  design = Design,
  replications = n_reps,
  generate = Generate,
  analyse = Analyze,
  summarise = Summarize,
  ncores = min(parallel::detectCores() - 1, 50)
)

usethis::use_data(sim_res, overwrite = TRUE)
