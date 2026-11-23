#!/usr/bin/env Rscript
# Phase 3 prototype: cohort-level aggregate test of pure configural fit.
#
# Null: for J independent clusters,
#   H0: Sigma_j = lambda_j lambda_j' + diag(psi_j), psi_j >= 0,
# with loadings, residual variances, means and scales free across clusters.
# A loading rotation that stays one-factor is a null case.
#
# Within a cluster with n = 5 observations and p = 4 indicators, take four
# orthonormal Helmert contrasts C (4 x 5) and form Y = C X (4 x 4). The rows of Y
# are independent N_p(0, Sigma). For a tetrad (a, b, c, d) and two disjoint rows
# (u, v) and (w, x),
#   T(u, v) = Y[u,a]Y[u,b]Y[v,c]Y[v,d] - Y[u,a]Y[u,c]Y[v,b]Y[v,d]
# is unbiased for tau_abcd = sigma_ab sigma_cd - sigma_ac sigma_bd, and T(u,v) and
# T(w,x) are independent because they use disjoint rows. The six estimates (three
# tetrads x two disjoint pairings) are averaged into a 3-vector per cluster.
#
# Primary statistic (signed): the mean tetrad vector across clusters, tested with a
# cluster-robust Hotelling T^2 on the two independent tetrads. Under the Gaussian
# design with independent clusters and a full-rank aggregate covariance, this is an
# asymptotic chi-square_2 test; the F(2, J - 2) reference used below is a finite-
# sample approximation, not an exact guarantee over the stated null. The test is a
# cohort screen for a nonzero mean tetrad and cancels when the population tetrads
# cancel across clusters.
#
# Secondary statistic (product): the per-cluster inner product of two independent
# tetrad-vector estimates, averaged over the three pairings and across clusters,
# studentized by its cluster-robust variance. It is unbiased for tau'tau, invariant
# to sign flips, and one-sided (tau'tau >= 0). It is far noisier than the signed
# statistic at n = 5.
#
# A plug-in mean of squared tetrads is also reported only to show that it is not
# null-centered and must not be used.
#
# This is a research prototype, not package code.

out_dir <- file.path("data-raw", "tetrad-aggregate-output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_out <- function(x, name) {
  utils::write.csv(x, file.path(out_dir, name), row.names = FALSE)
}

## ---------------------------------------------------------------------------
## Population covariance and KL machinery (shared with the Phase 2 script)
## ---------------------------------------------------------------------------
one_factor <- function(loading, psi = .36) {
  sigma <- outer(loading, loading)
  diag(sigma) <- loading^2 + psi
  sigma
}
zero_diag <- function(w12, w13, w14, w23, w24, w34) {
  m <- matrix(0, 4, 4)
  m[1, 2] <- m[2, 1] <- w12
  m[1, 3] <- m[3, 1] <- w13
  m[1, 4] <- m[4, 1] <- w14
  m[2, 3] <- m[3, 2] <- w23
  m[2, 4] <- m[4, 2] <- w24
  m[3, 4] <- m[4, 3] <- w34
  m
}
sdo <- function(r, type) {
  base <- .49 * matrix(1, 4, 4) + .51 * diag(4)
  base + r * switch(type,
                    S = zero_diag(1, 0, 0, 0, 0, 0),
                    D = zero_diag(1, .25, .25, .25, .25, 1),
                    O = zero_diag(1, -.5, -.5, -.5, -.5, 1))
}
two_factor <- function(c) {
  loading <- rbind(c(.8, .8 * c), c(.8, .8 * c),
                   c(.8 * c, .8), c(.8 * c, .8)) / sqrt(1 + c^2)
  sigma <- loading %*% t(loading)
  diag(sigma) <- diag(sigma) + .36
  sigma
}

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
starts <- c(starts, list(c(1, .5, .5, .5, rep(.05, 4)),
                       c(.8, .8, .25, .25, rep(.40, 4)),
                       c(.25, .25, .8, .8, rep(.40, 4))))
kl_projection <- function(target) {
  best <- list(value = Inf)
  for (start in starts) {
    fit <- try(stats::optim(start, kl_one_factor, target = target,
                           method = "L-BFGS-B",
                           lower = c(rep(-2, 4), rep(1e-6, 4)),
                           upper = c(rep(2, 4), rep(5, 4))), silent = TRUE)
    if (!inherits(fit, "try-error") && is.finite(fit$value) &&
        fit$value < best$value) best <- fit
  }
  if (!is.finite(best$value)) stop("KL projection failed")
  loading <- best$par[1:4]
  psi <- best$par[5:8]
  sigma <- outer(loading, loading)
  diag(sigma) <- diag(sigma) + psi
  list(value = best$value, sigma = sigma)
}
simple_pair_power <- function(null, alt, m, n_draws = 200000L) {
  shift <- m * (determinant(null)$modulus - determinant(alt)$modulus)
  dmat <- solve(null) - solve(alt)
  lambda_null <- Re(eigen(dmat %*% null, only.values = TRUE)$values)
  lambda_alt <- Re(eigen(dmat %*% alt, only.values = TRUE)$values)
  t_null <- shift + rowSums(vapply(lambda_null, function(x) x * stats::rchisq(n_draws, m), numeric(n_draws)))
  t_alt <- shift + rowSums(vapply(lambda_alt, function(x) x * stats::rchisq(n_draws, m), numeric(n_draws)))
  cutoff <- stats::quantile(t_null, .95)
  power <- mean(t_alt > cutoff)
  c(power = power, mcse = sqrt(power * (1 - power) / n_draws))
}

## ---------------------------------------------------------------------------
## Tetrad machinery
## ---------------------------------------------------------------------------
helmert_contrasts <- function(n) {
  if (n < 5) stop("need at least 5 observations for four contrasts")
  contrasts <- t(stats::contr.helmert(n))[seq_len(4), , drop = FALSE]
  contrasts / sqrt(rowSums(contrasts^2))
}

## Y: list of four B x p matrices of independent N_p(0, Sigma) rows.
## Returns B x 3 signed tetrad vectors and B product contributions.
cluster_tetrads <- function(Y) {
  pair <- function(u, v) {
    cbind(
      Y[[u]][, 1] * Y[[u]][, 2] * Y[[v]][, 3] * Y[[v]][, 4] -
        Y[[u]][, 1] * Y[[u]][, 3] * Y[[v]][, 2] * Y[[v]][, 4],
      Y[[u]][, 1] * Y[[u]][, 2] * Y[[v]][, 4] * Y[[v]][, 3] -
        Y[[u]][, 1] * Y[[u]][, 4] * Y[[v]][, 2] * Y[[v]][, 3],
      Y[[u]][, 1] * Y[[u]][, 3] * Y[[v]][, 4] * Y[[v]][, 2] -
        Y[[u]][, 1] * Y[[u]][, 4] * Y[[v]][, 3] * Y[[v]][, 2])
  }
  A <- list(pair(1, 2), pair(1, 3), pair(1, 4))
  B <- list(pair(3, 4), pair(2, 4), pair(2, 3))
  ## The three tetrads satisfy the exact identity T1 + T3 = T2 for any data,
  ## so only two are linearly independent. Keep the first two.
  signed <- ((A[[1]] + A[[2]] + A[[3]] + B[[1]] + B[[2]] + B[[3]]) / 6)[, 1:2,
                                                                    drop = FALSE]
  product <- (rowSums(A[[1]] * B[[1]]) + rowSums(A[[2]] * B[[2]]) +
                rowSums(A[[3]] * B[[3]])) / 3
  list(signed = signed, product = product)
}

simulate_cohort <- function(sigmas, B) {
  J <- length(sigmas)
  signed <- array(0, c(B, J, 2))
  product <- matrix(0, B, J)
  for (j in seq_len(J)) {
    L <- chol(sigmas[[j]])
    Z <- matrix(stats::rnorm(B * 16), B * 4, 4)
    Y <- lapply(1:4, function(r) Z[((r - 1) * B + 1):(r * B), , drop = FALSE] %*% L)
    tj <- cluster_tetrads(Y)
    signed[, j, ] <- tj$signed
    product[, j] <- tj$product
  }
  list(signed = signed, product = product)
}

hotelling_p <- function(signed) {
  B <- dim(signed)[1]
  J <- dim(signed)[2]
  d <- dim(signed)[3]
  tbar <- apply(signed, c(1, 3), mean)
  S <- array(0, c(B, d, d))
  for (k in seq_len(d)) {
    for (l in seq_len(d)) {
      S[, k, l] <- (rowSums(signed[, , k] * signed[, , l]) -
                      J * tbar[, k] * tbar[, l]) / (J - 1)
    }
  }
  t2 <- vapply(seq_len(B), function(b) {
    out <- tryCatch(as.numeric(J * t(tbar[b, ]) %*%
                                 solve(S[b, , ], tbar[b, ])),
                    error = function(e) NA_real_)
    out
  }, numeric(1))
  p <- stats::pf((J - d) / (d * (J - 1)) * t2, d, J - d, lower.tail = FALSE)
  p
}

product_p <- function(product) {
  J <- ncol(product)
  if (J < 2) return(rep(NA_real_, nrow(product)))
  sdv <- apply(product, 1, stats::sd)
  z <- rowMeans(product) / (sdv / sqrt(J))
  ## One-sided: the scientific alternative is tau'tau > 0.
  p <- stats::pt(-z, df = J - 1)
  p[!is.finite(z) | !is.finite(sdv) | sdv == 0] <- NA_real_
  p
}

run_cell <- function(sigmas, B, alpha = .05) {
  sim <- simulate_cohort(sigmas, B)
  ps <- hotelling_p(sim$signed)
  pp <- product_p(sim$product)
  signed_share <- apply(abs(sim$signed), 1, function(x) {
    if (sum(x) == 0) NA_real_ else max(x) / sum(x)
  })
  product_share <- apply(abs(sim$product), 1, function(x) {
    if (sum(x) == 0) NA_real_ else max(x) / sum(x)
  })
  c(signed = mean(ps < alpha, na.rm = TRUE),
    product = mean(pp < alpha, na.rm = TRUE),
    failed_signed = mean(is.na(ps)),
    failed_product = mean(is.na(pp)),
    domination_signed = mean(signed_share, na.rm = TRUE),
    domination_product = mean(product_share, na.rm = TRUE))
}

## ---------------------------------------------------------------------------
## Cases
## ---------------------------------------------------------------------------
S0 <- one_factor(c(.8, .7, .6, .5))
S0_alt <- one_factor(c(.64, .82, .51, .75), .5)
W <- S0
W[1, 2] <- W[2, 1] <- W[1, 2] + .12
## H: a positive-definite configural violation with every tetrad exactly zero.
## h = (sqrt(1.5), .5, .5, .5); H = hh' + diag(-.5, .75, .75, .75).
## The implied one-factor loading is lambda_1^2 = 1.5 > H[1, 1] = 1, so no
## admissible one-factor representation exists, yet all tetrads vanish.
h_vec <- c(sqrt(1.5), .5, .5, .5)
H <- outer(h_vec, h_vec) + diag(c(-.5, .75, .75, .75))
alternatives <- list(
  W = W,
  F50 = two_factor(.5),
  D20 = sdo(.2, "D"),
  O20 = sdo(.2, "O"),
  O30 = sdo(.3, "O"),
  H = H
)
## Mixed-sign cohort: flip variable 1 in odd clusters. Both the null and every
## alternative stay one-factor / valid, but the signed tetrad vector flips sign.
flip <- diag(c(-1, 1, 1, 1))
flip_sigma <- function(sigma) flip %*% sigma %*% flip

cohort_sizes <- c(10L, 25L, 50L, 100L, 500L)
B_by_J <- function(J) if (J >= 200L) 1000L else 2000L

set.seed(20261123L)

## ---------------------------------------------------------------------------
## Study 1: size under the null
## ---------------------------------------------------------------------------
null_scenarios <- list(
  homogeneous = function(J) rep(list(S0), J),
  heterogeneous_loadings = function(J) lapply(seq_len(J),
    function(j) if (j %% 2) S0 else S0_alt),
  heterogeneous_scales = function(J) {
    scales <- exp(seq(log(.5), log(2), length.out = J))
    lapply(seq_len(J), function(j) scales[j]^2 * S0)
  },
  mixed_signs = function(J) lapply(seq_len(J),
    function(j) if (j %% 2) flip_sigma(S0) else S0)
)
size_table <- do.call(rbind, lapply(names(null_scenarios), function(name) {
  do.call(rbind, lapply(cohort_sizes, function(J) {
    B <- B_by_J(J)
    fit <- run_cell(null_scenarios[[name]](J), B)
    data.frame(scenario = name, J = J, B = B,
                 signed = fit[["signed"]], product = fit[["product"]],
                 failed_signed = fit[["failed_signed"]],
                 failed_product = fit[["failed_product"]],
                 domination_signed = fit[["domination_signed"]],
                 domination_product = fit[["domination_product"]])
  }))
}))
write_out(size_table, "size-table.csv")

## ---------------------------------------------------------------------------
## Study 2: power on the Phase 2 grid
## ---------------------------------------------------------------------------
power_table <- do.call(rbind, lapply(names(alternatives), function(name) {
  do.call(rbind, lapply(cohort_sizes, function(J) {
    B <- B_by_J(J)
    fit <- run_cell(rep(list(alternatives[[name]]), J), B)
    data.frame(case = name, J = J, B = B,
                 signed = fit[["signed"]], product = fit[["product"]])
  }))
}))
write_out(power_table, "power-table.csv")

## Mixed-sign cohorts: the product statistic is unchanged, the signed statistic
## cancels.
mixed_table <- do.call(rbind, lapply(names(alternatives), function(name) {
  do.call(rbind, lapply(c(25L, 100L), function(J) {
    sigmas <- lapply(seq_len(J), function(j) {
      if (j %% 2) flip_sigma(alternatives[[name]]) else alternatives[[name]]
    })
    fit <- run_cell(sigmas, 2000L)
    data.frame(case = name, J = J, signed = fit[["signed"]],
                 product = fit[["product"]])
  }))
}))
write_out(mixed_table, "mixed-sign-power.csv")

## Balanced cancellation without item recoding: half the clusters get +.12 on
## sigma_12, half get -.12. Every cluster is a configural violation, but the
## cohort-average tetrad is exactly zero, so the signed statistic cannot reject.
W_plus <- S0
W_plus[1, 2] <- W_plus[2, 1] <- W_plus[1, 2] + .12
W_minus <- S0
W_minus[1, 2] <- W_minus[2, 1] <- W_minus[1, 2] - .12
cancellation_table <- do.call(rbind, lapply(c(25L, 100L), function(J) {
  sigmas <- lapply(seq_len(J), function(j) if (j %% 2) W_plus else W_minus)
  fit <- run_cell(sigmas, 2000L)
  data.frame(case = "balanced_cancellation", J = J,
               signed = fit[["signed"]], product = fit[["product"]])
}))
write_out(cancellation_table, "balanced-cancellation-power.csv")

## Sparse coherent departure: one affected cluster among J - 1 null clusters.
one_affected_table <- do.call(rbind, lapply(c("W", "O30"), function(name) {
  do.call(rbind, lapply(c(10L, 25L, 50L, 100L), function(J) {
    sigmas <- c(list(alternatives[[name]]), rep(list(S0), J - 1L))
    fit <- run_cell(sigmas, 2000L)
    data.frame(case = name, J = J, affected = 1L,
                 signed = fit[["signed"]], product = fit[["product"]])
  }))
}))
write_out(one_affected_table, "one-affected-power.csv")

## ---------------------------------------------------------------------------
## Study 3: comparison with the simple-pair Neyman-Pearson ceiling
## ---------------------------------------------------------------------------
ceiling_table <- do.call(rbind, lapply(c("W", "O30", "F50"), function(name) {
  alt <- alternatives[[name]]
  q <- kl_projection(alt)
  tau <- c(alt[1, 2] * alt[3, 4] - alt[1, 3] * alt[2, 4],
           alt[1, 2] * alt[3, 4] - alt[1, 4] * alt[2, 3],
           alt[1, 3] * alt[2, 4] - alt[1, 4] * alt[2, 3])
  do.call(rbind, lapply(cohort_sizes, function(J) {
    m <- J * 5L
    full <- simple_pair_power(q$sigma, alt, m)
    data.frame(case = name, J = J, m = m,
                 kl2_oracle = 2 * q$value,
                 tau_sq = sum(tau^2),
                 np_ceiling = full[["power"]],
                 mcse = full[["mcse"]])
  }))
}))
write_out(ceiling_table, "np-ceiling-comparison.csv")

## ---------------------------------------------------------------------------
## Checks
## ---------------------------------------------------------------------------
## Unbiasedness of the per-cluster contributions.
check_table <- do.call(rbind, lapply(c("null", "W", "O30", "F50", "H"),
                                    function(name) {
  sigma <- switch(name, null = S0, W = W, O30 = alternatives$O30,
                  F50 = alternatives$F50, H = H)
  L <- chol(sigma)
  B <- 200000L
  Z <- matrix(stats::rnorm(B * 16), B * 4, 4)
  Y <- lapply(1:4, function(r) Z[((r - 1) * B + 1):(r * B), , drop = FALSE] %*% L)
  tj <- cluster_tetrads(Y)
  tau <- c(sigma[1, 2] * sigma[3, 4] - sigma[1, 3] * sigma[2, 4],
            sigma[1, 2] * sigma[3, 4] - sigma[1, 4] * sigma[2, 3],
            sigma[1, 3] * sigma[2, 4] - sigma[1, 4] * sigma[2, 3])
  data.frame(case = name,
               tau_signed = mean(tau[1:2]), tau_product = sum(tau^2),
               mean_signed = mean(tj$signed), mean_product = mean(tj$product),
               mcse_signed = stats::sd(tj$signed[, 1]) / sqrt(B),
               mcse_product = stats::sd(tj$product) / sqrt(B))
}))
write_out(check_table, "estimator-checks.csv")

## Helmert contrast orthonormality.
helmert <- helmert_contrasts(5)
helmert_check <- data.frame(
  max_abs_crossprod = max(abs(helmert %*% t(helmert) - diag(4))),
  max_abs_sum = max(abs(helmert %*% rep(1, 5)))
)
write_out(helmert_check, "helmert-check.csv")

## Scale equivariance: doubling a cluster multiplies the signed tetrad by 16
## and the product by 256.
scale_check <- local({
  sigma <- S0
  L <- chol(sigma)
  Z <- matrix(stats::rnorm(16), 4, 4)
  Y <- lapply(1:4, function(r) Z[r, , drop = FALSE] %*% L)
  base <- cluster_tetrads(Y)
  scaled <- cluster_tetrads(lapply(Y, function(y) 2 * y))
  data.frame(signed_ratio = mean(scaled$signed / base$signed),
              product_ratio = scaled$product / base$product)
})
write_out(scale_check, "scale-check.csv")

## ---------------------------------------------------------------------------
## Report
## ---------------------------------------------------------------------------
cat("Helmert check:\n"); print(helmert_check, row.names = FALSE)
cat("\nEstimator checks (population value vs Monte Carlo mean):\n")
print(check_table, row.names = FALSE, digits = 5)
cat("\nSize:\n"); print(size_table, row.names = FALSE, digits = 4)
cat("\nPower:\n"); print(power_table, row.names = FALSE, digits = 4)
cat("\nMixed-sign power:\n"); print(mixed_table, row.names = FALSE, digits = 4)
cat("\nBalanced cancellation:\n")
print(cancellation_table, row.names = FALSE, digits = 4)
cat("\nOne affected cluster:\n")
print(one_affected_table, row.names = FALSE, digits = 4)
cat("\nNP oracle ceiling comparison:\n")
print(ceiling_table, row.names = FALSE, digits = 4)
cat("\nScale check:\n"); print(scale_check, row.names = FALSE, digits = 5)
cat("\nOutputs written to", out_dir, "\n")
