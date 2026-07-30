## code to prepare `sim_res` dataset goes here
library(SimDesign)
devtools::load_all(".")
library(lavaan)

# -------------------------------------------------------------------
# 1. Provide the custom function to the simulation environment
# -------------------------------------------------------------------
# (Ensure your optimized fit_cluster_mcfa() is loaded in the environment)

# -------------------------------------------------------------------
# 2. Define the Simulation Design
# -------------------------------------------------------------------
Design <- createDesign(
  J = c(10),
  n_j_base = c(20, 50, 500),
  balance = c("balanced", "unbalanced")
)

# -------------------------------------------------------------------
# 3. Generate Step: Simulate Two-Level CFA Data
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
  
  return(dat)
}

# -------------------------------------------------------------------
# 4. Analyze Step: Fit, Extract, and Pool the Omnibus Test
# -------------------------------------------------------------------
Analyze <- function(condition, dat, fixed_objects = NULL) {
  
  mcfa_model <- '
    level: 1
      fw =~ y1 + y2 + y3 + y4
    level: 2
      y1 ~~ y2 + y3 + y4
      y2 ~~ y3 + y4
      y3 ~~ y4
  '
  
  fit <- try(
    lavaan::cfa(mcfa_model, data = dat, cluster = "cluster", 
                estimator = "MLR", se = "none"), 
    silent = TRUE
  )
  
  if (inherits(fit, "try-error") || !lavInspect(fit, "converged")) {
    return(rep(NA, 28)) # 14 stats per constraint x 2 constraints
  }
  
  # Helper function to pool statistics and compute corrections/p-values
  pool_stats <- function(res) {
    valid_res <- res[!is.na(res$chisq.scaled), ]
    if (nrow(valid_res) == 0) return(rep(NA, 14)) 
    
    # --- 1. Base MLR pooling ---
    df_global <- sum(valid_res$df.scaled)
    c_global <- sum(valid_res$chisq.scaling.factor * valid_res$df.scaled) / df_global
    
    T_unadj_j <- valid_res$chisq.scaled * valid_res$chisq.scaling.factor
    T_unadj_global <- sum(T_unadj_j)
    T_scaled_global <- T_unadj_global / c_global
    
    # --- 2. Swain Correction (Per Cluster) ---
    P_vars <- 4
    cov_moments <- P_vars * (P_vars + 1) / 2 # 10 covariance moments
    
    df_j <- valid_res$df.scaled
    q_cov_j <- cov_moments - df_j 
    h_q <- (sqrt(1 + 8 * q_cov_j) - 1) / 2
    
    num_term_P <- P_vars * (2 * P_vars^2 + 3 * P_vars - 1)
    num_term_q <- h_q * (2 * h_q^2 + 3 * h_q - 1)
    
    c_swain_j <- 1 - (num_term_P - num_term_q) / (12 * df_j * valid_res$n_j)
    
    T_swain_unadj_j <- T_unadj_j * c_swain_j
    T_swain_unadj_global <- sum(T_swain_unadj_j)
    T_swain_scaled_global <- T_swain_unadj_global / c_global
    
    # --- 3. F-Test Conversions ---
    # Numerator statistics
    F_unadj        <- T_unadj_global / df_global
    F_scaled       <- T_scaled_global / df_global
    F_swain_unadj  <- T_swain_unadj_global / df_global
    F_swain_scaled <- T_swain_scaled_global / df_global
    
    # Degrees of Freedom
    df1 <- df_global
    
    # Denominator df for UNADJUSTED (ML) - Penalty is just the J mean vectors
    df2_unadj <- sum(valid_res$n_j) - nrow(valid_res)
    
    # Denominator df for SCALED (MLR) - Penalty includes the J kurtosis matrices
    P_obs <- cov_moments + P_vars # 14 total moments
    df2_scaled <- sum(valid_res$n_j) - (nrow(valid_res) * P_obs)
    
    # --- 4. Compute Rejection Rates (alpha = 0.05) ---
    rej_unadj        <- as.numeric(pchisq(T_unadj_global, df_global, lower.tail = FALSE) < 0.05)
    rej_scaled       <- as.numeric(pchisq(T_scaled_global, df_global, lower.tail = FALSE) < 0.05)
    rej_swain_unadj  <- as.numeric(pchisq(T_swain_unadj_global, df_global, lower.tail = FALSE) < 0.05)
    rej_swain_scaled <- as.numeric(pchisq(T_swain_scaled_global, df_global, lower.tail = FALSE) < 0.05)
    
    # F-test rejections (Unadjusted)
    if (df2_unadj > 0) {
      rej_F_unadj       <- as.numeric(pf(F_unadj, df1, df2_unadj, lower.tail = FALSE) < 0.05)
      rej_F_swain_unadj <- as.numeric(pf(F_swain_unadj, df1, df2_unadj, lower.tail = FALSE) < 0.05)
    } else {
      rej_F_unadj       <- NA
      rej_F_swain_unadj <- NA
    }
    
    # F-test rejections (Scaled)
    if (df2_scaled > 0) {
      rej_F_scaled       <- as.numeric(pf(F_scaled, df1, df2_scaled, lower.tail = FALSE) < 0.05)
      rej_F_swain_scaled <- as.numeric(pf(F_swain_scaled, df1, df2_scaled, lower.tail = FALSE) < 0.05)
    } else {
      rej_F_scaled       <- NA
      rej_F_swain_scaled <- NA
    }
    
    return(c(
      T_unadj = T_unadj_global, 
      T_scaled = T_scaled_global,
      T_swain_unadj = T_swain_unadj_global,
      T_swain_scaled = T_swain_scaled_global,
      df = df_global, 
      c_factor = c_global,
      rej_unadj = rej_unadj,
      rej_scaled = rej_scaled,
      rej_swain_unadj = rej_swain_unadj,
      rej_swain_scaled = rej_swain_scaled,
      rej_F_unadj = rej_F_unadj,
      rej_F_swain_unadj = rej_F_swain_unadj,
      rej_F_scaled = rej_F_scaled,
      rej_F_swain_scaled = rej_F_swain_scaled
    ))
  }
  
  res_config <- fit_cluster_mcfa(fit, constraint = "none")
  res_metric <- fit_cluster_mcfa(fit, constraint = "loadings")
  
  out_config <- pool_stats(res_config)
  out_metric <- pool_stats(res_metric)
  
  names(out_config) <- paste0(names(out_config), "_config")
  names(out_metric) <- paste0(names(out_metric), "_metric")
  
  return(c(out_config, out_metric))
}

# -------------------------------------------------------------------
# 5. Summarize Step: Calculate Mean, Variance, and Rejection Rates
# -------------------------------------------------------------------
Summarize <- function(condition, results, fixed_objects = NULL) {
  
  # Helper to summarize metrics cleanly per constraint
  sum_stats <- function(prefix) {
    c(
      # Means
      Mean_T_unadj        = mean(results[, paste0("T_unadj_", prefix)], na.rm = TRUE),
      Mean_T_scaled       = mean(results[, paste0("T_scaled_", prefix)], na.rm = TRUE),
      Mean_T_swain_unadj  = mean(results[, paste0("T_swain_unadj_", prefix)], na.rm = TRUE),
      Mean_T_swain_scaled = mean(results[, paste0("T_swain_scaled_", prefix)], na.rm = TRUE),
      
      # Variances
      Var_T_unadj         = var(results[, paste0("T_unadj_", prefix)], na.rm = TRUE),
      Var_T_scaled        = var(results[, paste0("T_scaled_", prefix)], na.rm = TRUE),
      Var_T_swain_unadj   = var(results[, paste0("T_swain_unadj_", prefix)], na.rm = TRUE),
      Var_T_swain_scaled  = var(results[, paste0("T_swain_scaled_", prefix)], na.rm = TRUE),
      
      df                  = mean(results[, paste0("df_", prefix)], na.rm = TRUE),
      
      # Rejection Rates (Type I Error)
      Rej_unadj           = mean(results[, paste0("rej_unadj_", prefix)], na.rm = TRUE),
      Rej_scaled          = mean(results[, paste0("rej_scaled_", prefix)], na.rm = TRUE),
      Rej_swain_unadj     = mean(results[, paste0("rej_swain_unadj_", prefix)], na.rm = TRUE),
      Rej_swain_scaled    = mean(results[, paste0("rej_swain_scaled_", prefix)], na.rm = TRUE),
      
      Rej_F_unadj         = mean(results[, paste0("rej_F_unadj_", prefix)], na.rm = TRUE),
      Rej_F_swain_unadj   = mean(results[, paste0("rej_F_swain_unadj_", prefix)], na.rm = TRUE),
      Rej_F_scaled        = mean(results[, paste0("rej_F_scaled_", prefix)], na.rm = TRUE),
      Rej_F_swain_scaled  = mean(results[, paste0("rej_F_swain_scaled_", prefix)], na.rm = TRUE)
    )
  }
  
  conf <- sum_stats("config")
  names(conf) <- paste0(names(conf), "_config")
  
  metr <- sum_stats("metric")
  names(metr) <- paste0(names(metr), "_metric")
  
  Valid_Reps <- sum(!is.na(results[, "T_scaled_config"])) / nrow(results)
  
  return(c(conf, metr, Valid_Reps = Valid_Reps))
}

# -------------------------------------------------------------------
# 5. Summarize Step: Calculate Mean, Variance, and Rejection Rates
# -------------------------------------------------------------------
Summarize <- function(condition, results, fixed_objects = NULL) {
  
  # Helper to summarize metrics cleanly per constraint
  sum_stats <- function(prefix) {
    c(
      # Means
      Mean_T_unadj        = mean(results[, paste0("T_unadj_", prefix)], na.rm = TRUE),
      Mean_T_scaled       = mean(results[, paste0("T_scaled_", prefix)], na.rm = TRUE),
      Mean_T_swain_unadj  = mean(results[, paste0("T_swain_unadj_", prefix)], na.rm = TRUE),
      Mean_T_swain_scaled = mean(results[, paste0("T_swain_scaled_", prefix)], na.rm = TRUE),
      
      # Variances
      Var_T_unadj         = var(results[, paste0("T_unadj_", prefix)], na.rm = TRUE),
      Var_T_scaled        = var(results[, paste0("T_scaled_", prefix)], na.rm = TRUE),
      Var_T_swain_unadj   = var(results[, paste0("T_swain_unadj_", prefix)], na.rm = TRUE),
      Var_T_swain_scaled  = var(results[, paste0("T_swain_scaled_", prefix)], na.rm = TRUE),
      
      df                  = mean(results[, paste0("df_", prefix)], na.rm = TRUE),
      
      # Rejection Rates (Type I Error)
      Rej_unadj           = mean(results[, paste0("rej_unadj_", prefix)], na.rm = TRUE),
      Rej_scaled          = mean(results[, paste0("rej_scaled_", prefix)], na.rm = TRUE),
      Rej_swain_unadj     = mean(results[, paste0("rej_swain_unadj_", prefix)], na.rm = TRUE),
      Rej_swain_scaled    = mean(results[, paste0("rej_swain_scaled_", prefix)], na.rm = TRUE),
      Rej_F_scaled        = mean(results[, paste0("rej_F_scaled_", prefix)], na.rm = TRUE),
      Rej_F_swain_scaled  = mean(results[, paste0("rej_F_swain_scaled_", prefix)], na.rm = TRUE)
    )
  }
  
  conf <- sum_stats("config")
  names(conf) <- paste0(names(conf), "_config")
  
  metr <- sum_stats("metric")
  names(metr) <- paste0(names(metr), "_metric")
  
  Valid_Reps <- sum(!is.na(results[, "T_scaled_config"])) / nrow(results)
  
  return(c(conf, metr, Valid_Reps = Valid_Reps))
}

# -------------------------------------------------------------------
# 6. Execute the Simulation
# -------------------------------------------------------------------
sim_res <- runSimulation(
  design = Design, 
  replications = 2500, 
  generate = Generate, 
  analyse = Analyze, 
  summarise = Summarize,
  parallel = TRUE,
  ncores = min(parallel::detectCores() - 1, 50)
)

# print(res)

usethis::use_data(sim_res, overwrite = TRUE)
