# Shared Gaussian null for the ordinary-ML and scaled-MLR Yuan studies.
yuan_gaussian_loadings <- function(k) {
  diag(k)[rep(seq_len(k), each = 4L), , drop = FALSE]
}

yuan_gaussian_factor_cov <- function(k) {
  covariance <- matrix(.30, k, k)
  diag(covariance) <- 1
  covariance
}

yuan_gaussian_generate <- function(condition, fixed_objects = NULL) {
  J <- condition$J
  n <- condition$n_j_base
  k <- condition$k
  sizes <- if (condition$balance == "balanced") rep(n, J) else {
    rep(c(n / 5, 9 * n / 5), each = J / 2)
  }
  loadings <- yuan_gaussian_loadings(k)
  p <- nrow(loadings)
  root <- chol(yuan_gaussian_factor_cov(k))
  between <- matrix(rnorm(J * k), J, k) %*% root * sqrt(.25)
  within <- matrix(rnorm(sum(sizes) * k), sum(sizes), k) %*% root
  cluster <- rep(seq_len(J), sizes)
  intercepts <- matrix(rnorm(J * p, sd = sqrt(.10)), J, p)
  residuals <- matrix(rnorm(sum(sizes) * p, sd = sqrt(.50)), sum(sizes), p)
  scores <- intercepts[cluster, , drop = FALSE] +
    tcrossprod(within + between[cluster, , drop = FALSE], loadings) + residuals
  colnames(scores) <- paste0("y", seq_len(p))
  data.frame(scores, cluster = cluster)
}

# Check the actual within syntax at the population covariance, with free or
# population-fixed loadings. No fitted sample or random reference is involved.
validate_yuan_gaussian_null <- function(mcfa_model) {
  for (k in 1:2) {
    loadings <- yuan_gaussian_loadings(k)
    p <- nrow(loadings)
    population <- loadings %*% yuan_gaussian_factor_cov(k) %*% t(loadings) +
      diag(.50, p)
    dimnames(population) <- list(paste0("y", seq_len(p)), paste0("y", seq_len(p)))
    model <- sub("^\\s*level: 1\\s*", "", mcfa_model(k), perl = TRUE)
    model <- sub("(?s)\\s*level: 2.*$", "", model, perl = TRUE)
    for (constraint in c("configural", "metric")) {
      syntax <- if (constraint == "metric") gsub("\\b(y[0-9]+)", "1*\\1", model,
                                                perl = TRUE) else model
      fit <- lavaan::cfa(syntax, sample.cov = population,
                         sample.nobs = 1000L, likelihood = "wishart",
                         se = "none", baseline = FALSE)
      if (!isTRUE(lavaan::lavInspect(fit, "converged")) ||
          max(abs(lavaan::fitted(fit)$cov - population)) > 1e-6) {
        stop("Population covariance is not reproduced for k = ", k,
             ", ", constraint, ".")
      }
    }
  }
  invisible(TRUE)
}
