#!/usr/bin/env Rscript
# Phase 2: prespecified alternatives and Neyman-Pearson power ceilings for a
# pure configural (one-factor) null in small clusters.
#
# Null: for J independent clusters,
#   H0: Sigma_j = lambda_j lambda_j' + diag(psi_j), psi_j >= 0, for every j,
# with loadings, residual variances, means and scales free across clusters.
# A loading rotation that stays one-factor is a NULL case.
#
# Nothing here simulates size or power of a proposed test. These are ceilings:
# the most power any level-.05 test of the composite null can have against a
# simple alternative A, using the least favorable admissible null Q found by
# minimizing KL(A || Q). Any verified admissible Q supplies a valid (possibly
# loose) ceiling; the KL projection is a search strategy, not proof of the
# tightest attainable bound.
#
# Exact simple-pair reference: for known Q and A and m iid observations with
# known mean, the log-likelihood ratio statistic is
#   T = m log(|Q|/|A|) + tr(D W),   D = Q^{-1} - A^{-1},
# with W ~ Wishart_p(Sigma, m). Writing the eigenvalues of D^{1/2} Sigma D^{1/2}
# as c_i, T = m log(|Q|/|A|) + sum_i c_i chi^2_{m,i}, with independent
# chi-square terms. The 95th percentile under Q gives the level-.05 cutoff; the
# same representation under A gives the NP power. This is exact for the simple
# pair; the composite null cannot exceed it.
#
# m = n is the full-data oracle (known common mean); m = n - 1 is the centered
# oracle restricted to contrasts, the natural reference for an aggregate statistic
# built from within-cluster contrasts. With all J clusters affected and identical
# spectra, m = J n. With one known affected cluster the other clusters cancel
# from the likelihood ratio, so the ceiling is the individual one, independent
# of J; that is optimistic when the location is unknown.

out_dir <- file.path("data-raw", "power-bounds-output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_out <- function(x, name) {
  utils::write.csv(x, file.path(out_dir, name), row.names = FALSE)
}

## ---------------------------------------------------------------------------
## One-factor KL projection
## ---------------------------------------------------------------------------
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
starts <- c(starts, list(
  c(1, .5, .5, .5, rep(.05, 4)),
  c(.8, .8, .25, .25, rep(.40, 4)),
  c(.25, .25, .8, .8, rep(.40, 4))
))

kl_projection <- function(target) {
  best <- list(value = Inf)
  for (start in starts) {
    fit <- try(stats::optim(start, kl_one_factor, target = target,
                            method = "L-BFGS-B",
                            lower = c(rep(-2, 4), rep(1e-6, 4)),
                            upper = c(rep(2, 4), rep(5, 4))), silent = TRUE)
    if (!inherits(fit, "try-error") && is.finite(fit$value) &&
        fit$value < best$value) {
      best <- fit
    }
  }
  if (!is.finite(best$value)) stop("KL projection failed")
  loading <- best$par[1:4]
  psi <- best$par[5:8]
  sigma <- outer(loading, loading)
  diag(sigma) <- diag(sigma) + psi
  list(value = best$value, sigma = sigma, loading = loading, psi = psi)
}

## ---------------------------------------------------------------------------
## Exact simple-pair Neyman-Pearson power
## ---------------------------------------------------------------------------
draws <- 1000000L
draws_grid <- 50000L
simple_pair_power <- function(null, alt, m, n_draws = draws) {
  shift <- m * (determinant(null)$modulus - determinant(alt)$modulus)
  dmat <- solve(null) - solve(alt)
  lambda_null <- Re(eigen(dmat %*% null, only.values = TRUE)$values)
  lambda_alt <- Re(eigen(dmat %*% alt, only.values = TRUE)$values)
  t_null <- shift + rowSums(vapply(lambda_null, function(x) x * stats::rchisq(n_draws, m), numeric(n_draws)))
  t_alt <- shift + rowSums(vapply(lambda_alt, function(x) x * stats::rchisq(n_draws, m), numeric(n_draws)))
  cutoff <- stats::quantile(t_null, .95)
  power <- mean(t_alt > cutoff)
  list(cutoff = cutoff, power = power,
       mcse = sqrt(power * (1 - power) / n_draws))
}

## ---------------------------------------------------------------------------
## Frozen alternative (archived weak-signal control)
## ---------------------------------------------------------------------------
frozen_null <- local({
  loading <- c(.80, .70, .60, .50)
  sigma <- outer(loading, loading)
  diag(sigma) <- loading^2 + .36
  sigma
})
frozen_alt <- frozen_null
frozen_alt[1, 2] <- frozen_alt[2, 1] <- frozen_alt[1, 2] + .12
frozen_q <- kl_projection(frozen_alt)

## Fixed seed for every Monte Carlo ceiling below.
set.seed(20261123L)

frozen <- do.call(rbind, lapply(c(5L, 10L, 15L, 20L), function(n) {
  full <- simple_pair_power(frozen_q$sigma, frozen_alt, n)
  centered <- simple_pair_power(frozen_q$sigma, frozen_alt, n - 1L)
  data.frame(n = n, m_full = n, m_centered = n - 1L,
             np_ceiling_full = full$power, mcse_full = full$mcse,
             np_ceiling_centered = centered$power,
             mcse_centered = centered$mcse)
}))
write_out(frozen, "frozen-alternative-ceiling.csv")
cat(sprintf("frozen alternative: 2KL = %.6f (projection)\n", 2 * frozen_q$value))
cat(sprintf("full-data NP ceiling: %s\n",
            paste(sprintf("%.2f%%", 100 * frozen$np_ceiling_full), collapse = " / ")))
cat(sprintf("centered NP ceiling: %s\n",
            paste(sprintf("%.2f%%", 100 * frozen$np_ceiling_centered), collapse = " / ")))

## Archived composite-LR asymptotic approximation with df = 2 (10 - 8).
archived_df2 <- vapply(c(5L, 10L, 15L, 20L), function(n) {
  1 - stats::pchisq(stats::qchisq(.95, df = 2), df = 2,
                    ncp = n * 2 * frozen_q$value)
}, numeric(1))
stopifnot(max(abs(100 * archived_df2 - c(5.50, 6.01, 6.53, 7.05))) < .01)
cat("PASS archived df=2 composite approximation: 5.50/6.01/6.53/7.05%\n")

## ---------------------------------------------------------------------------
## Prespecified alternative grid (four indicators)
## ---------------------------------------------------------------------------
base <- .49 * matrix(1, 4, 4) + .51 * diag(4)
m_cov <- function(w12, w13, w14, w23, w24, w34) {
  m <- matrix(0, 4, 4)
  m[1, 2] <- m[2, 1] <- w12
  m[1, 3] <- m[3, 1] <- w13
  m[1, 4] <- m[4, 1] <- w14
  m[2, 3] <- m[3, 2] <- w23
  m[2, 4] <- m[4, 2] <- w24
  m[3, 4] <- m[4, 3] <- w34
  m
}
two_factor <- function(c) {
  loading <- rbind(c(.8, .8 * c), c(.8, .8 * c),
                   c(.8 * c, .8), c(.8 * c, .8)) / sqrt(1 + c^2)
  sigma <- loading %*% t(loading)
  diag(sigma) <- diag(sigma) + .36
  sigma
}
sdo <- function(r, type) {
  m <- switch(type,
              S = m_cov(1, 0, 0, 0, 0, 0),
              D = m_cov(1, .25, .25, .25, .25, 1),
              O = m_cov(1, -.5, -.5, -.5, -.5, 1))
  base + r * m
}
h_zero_tetrad <- local({
  h <- c(sqrt(1.5), .5, .5, .5)
  sigma <- outer(h, h)
  diag(sigma) <- diag(sigma) + c(-.5, .75, .75, .75)
  sigma
})
rotation_null <- local({
  h <- .7 * c(cos(pi / 6) - sin(pi / 6), sin(pi / 6) + cos(pi / 6), 1, 1)
  sigma <- outer(h, h)
  diag(sigma) <- diag(sigma) + .51
  sigma
})

alternatives <- list(
  W = frozen_alt,
  F75 = two_factor(.75), F50 = two_factor(.50),
  F25 = two_factor(.25), F00 = two_factor(0),
  S10 = sdo(.10, "S"), S20 = sdo(.20, "S"), S30 = sdo(.30, "S"),
  D10 = sdo(.10, "D"), D20 = sdo(.20, "D"), D30 = sdo(.30, "D"),
  O10 = sdo(.10, "O"), O20 = sdo(.20, "O"), O30 = sdo(.30, "O"),
  H = h_zero_tetrad,
  N = rotation_null
)
null_cases <- c("N")
## H has zero tetrads but no admissible one-factor representation; it is a
## blind spot for a tetrad-only aggregate, not a null case for the full model.
non_null <- setdiff(names(alternatives), null_cases)

tetrad_1234 <- function(sigma) sigma[1, 2] * sigma[3, 4] - sigma[1, 3] * sigma[2, 4]

grid <- do.call(rbind, lapply(names(alternatives), function(name) {
  alt <- alternatives[[name]]
  q <- kl_projection(alt)
  ev <- eigen(alt, symmetric = TRUE, only.values = TRUE)$values
  data.frame(case = name,
             two_kl = 2 * q$value,
             min_psi = min(q$psi),
             min_eigen_alt = min(ev),
             tetrad_1234 = tetrad_1234(alt),
             admissible_null = min(q$psi) > 0 && min(eigen(q$sigma, symmetric = TRUE,
                                                       only.values = TRUE)$values) > 0,
             h_zero_tetrad = abs(tetrad_1234(alt)) < 1e-12)
}))
write_out(grid, "alternative-grid.csv")

## ---------------------------------------------------------------------------
## Individual and cohort ceilings
## ---------------------------------------------------------------------------
ceiling_table <- do.call(rbind, lapply(non_null, function(name) {
  alt <- alternatives[[name]]
  q <- kl_projection(alt)
  two_kl <- 2 * q$value
  rows <- list()
  for (n in c(5L, 10L, 15L, 20L)) {
    full <- simple_pair_power(q$sigma, alt, n, draws_grid)
    centered <- simple_pair_power(q$sigma, alt, n - 1L, draws_grid)
    rows[[length(rows) + 1L]] <- data.frame(
      case = name, scope = "individual", J = 1L, n = n,
      m_full = n, np_ceiling_full = full$power,
      mcse_full = full$mcse,
      np_ceiling_centered = centered$power,
      mcse_centered = centered$mcse,
      two_kl = two_kl)
    rows[[length(rows) + 1L]] <- data.frame(
      case = name, scope = "one_known_affected", J = NA_integer_, n = n,
      m_full = n, np_ceiling_full = full$power,
      mcse_full = full$mcse,
      np_ceiling_centered = centered$power,
      mcse_centered = centered$mcse,
      two_kl = two_kl)
    for (J in c(10L, 25L, 50L, 100L)) {
      cohort_full <- simple_pair_power(q$sigma, alt, J * n, draws_grid)
      ## Each affected cluster contributes n - 1 within-cluster contrast df.
      cohort_centered <- simple_pair_power(q$sigma, alt, J * (n - 1L), draws_grid)
      rows[[length(rows) + 1L]] <- data.frame(
        case = name, scope = "all_affected", J = J, n = n,
        m_full = J * n, np_ceiling_full = cohort_full$power,
        mcse_full = cohort_full$mcse,
        np_ceiling_centered = cohort_centered$power,
        mcse_centered = cohort_centered$mcse,
        two_kl = two_kl)
    }
  }
  do.call(rbind, rows)
}))
## The frozen W case is the same alternative; reuse its draws so the two
## tables agree exactly instead of differing by independent Monte Carlo noise.
ceiling_table <- ceiling_table[!(ceiling_table$case == "W" &
  ceiling_table$scope %in% c("individual", "one_known_affected")), ]
frozen_rows <- do.call(rbind, lapply(seq_len(nrow(frozen)), function(i) {
  f <- frozen[i, ]
  data.frame(
    case = "W", scope = c("individual", "one_known_affected"),
    J = c(1L, NA_integer_), n = f$n, m_full = f$m_full,
    np_ceiling_full = f$np_ceiling_full, mcse_full = f$mcse_full,
    np_ceiling_centered = f$np_ceiling_centered,
    mcse_centered = f$mcse_centered, two_kl = 2 * frozen_q$value)
}))
ceiling_table <- rbind(frozen_rows, ceiling_table)
write_out(ceiling_table, "ceiling-table.csv")

## ---------------------------------------------------------------------------
## H: zero tetrads, no admissible one-factor representation
## ---------------------------------------------------------------------------
h_check <- alternatives$H
h_eigen <- eigen(h_check, symmetric = TRUE, only.values = TRUE)$values
h_tetrads <- c(tetrad_1234(h_check),
                h_check[1, 2] * h_check[3, 4] - h_check[1, 4] * h_check[2, 3],
                h_check[1, 3] * h_check[2, 4] - h_check[1, 4] * h_check[2, 3])
stopifnot(min(h_eigen) > 0, max(abs(h_tetrads)) < 1e-12)
## If an admissible one-factor representation existed with loadings l and
## residuals psi, then l1^2 = H12 H13 / H23 = 1.5, while H11 = l1^2 + psi1 = 1
## forces psi1 = -0.5 < 0. No admissible one-factor representation exists.
h_forbidden <- h_check[1, 2] * h_check[1, 3] / h_check[2, 3]
stopifnot(abs(h_forbidden - 1.5) < 1e-12, abs(h_check[1, 1] - 1) < 1e-12)
cat(sprintf("H: min eigenvalue %.4f, max |tetrad| %.1e, implied lambda_1^2 %.4f > H11 = 1\n",
            min(h_eigen), max(abs(h_tetrads)), h_forbidden))

## ---------------------------------------------------------------------------
## Go/no-go table: 80% oracle power at level .05
## ---------------------------------------------------------------------------
criterion <- .80
go_no_go <- do.call(rbind, lapply(non_null, function(name) {
  rows <- ceiling_table[ceiling_table$case == name, ]
  individual <- rows[rows$scope == "individual", ]
  passing_n <- individual$n[individual$np_ceiling_full >= criterion]
  passing_n_centered <- individual$n[individual$np_ceiling_centered >= criterion]
  cohort <- rows[rows$scope == "all_affected", ]
  smallest_J <- vapply(c(5L, 10L, 15L, 20L), function(n) {
    sub <- cohort[cohort$n == n, ]
    pass <- sub$J[sub$np_ceiling_full >= criterion]
    if (!length(pass)) NA_integer_ else min(pass)
  }, integer(1))
  data.frame(case = name,
             individual_pass_full = paste(passing_n, collapse = ","),
             individual_pass_centered = paste(passing_n_centered, collapse = ","),
             cohort_smallest_J_full = paste(smallest_J, collapse = ","),
             cohort_smallest_J_centered = paste(
               vapply(c(5L, 10L, 15L, 20L), function(n) {
                 sub <- cohort[cohort$n == n, ]
                 pass <- sub$J[sub$np_ceiling_centered >= criterion]
                 if (!length(pass)) NA_integer_ else min(pass)
               }, integer(1)), collapse = ","))
}))
go_no_go$tetrad_relevant <- !go_no_go$case %in% c("H", "N")
go_no_go$verdict <- ifelse(
  go_no_go$case == "N", "NO-GO (null case)",
  ifelse(go_no_go$case == "H",
         "GO only with a separate admissibility statistic",
         ifelse(go_no_go$individual_pass_full != "" |
                  !is.na(go_no_go$cohort_smallest_J_full),
                "GO for at least one cell", "NO-GO")))
write_out(go_no_go, "go-no-go.csv")
print(go_no_go, row.names = FALSE)

cat("\nPhase 2 outputs written to", out_dir, "\n")

## ---------------------------------------------------------------------------
## Markdown tables for the report
## ---------------------------------------------------------------------------
order_cases <- c("W", "F75", "F50", "F25", "F00", "S10", "S20", "S30",
                 "D10", "D20", "D30", "O10", "O20", "O30", "H", "N")
ind <- ceiling_table[ceiling_table$scope == "individual", ]
ind$case <- factor(ind$case, levels = order_cases)
ind <- ind[order(ind$case, ind$n), ]
individual_md <- c(
  "| Case | 2KL | min psi | min eigen | full n=5 | n=10 | n=15 | n=20 | centered n=5 | n=10 | n=15 | n=20 |",
  "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
)
for (cs in order_cases) {
  s <- ind[ind$case == cs, ]
  g <- grid[grid$case == cs, ]
  individual_md <- c(individual_md, sprintf(
    "| %s | %.5f | %.4f | %.4f | %s | %s |",
    cs, g$two_kl, g$min_psi, g$min_eigen_alt,
    if (nrow(s)) paste(sprintf("%.1f", 100 * s$np_ceiling_full), collapse = " | ") else
      paste(rep("—", 4), collapse = " | "),
    if (nrow(s)) paste(sprintf("%.1f", 100 * s$np_ceiling_centered), collapse = " | ") else
      paste(rep("—", 4), collapse = " | ")))
}
writeLines(individual_md, file.path(out_dir, "individual-ceiling-table.md"))

cohort <- ceiling_table[ceiling_table$scope == "all_affected", ]
cohort_md <- c(
  "| Case | smallest J, full n=5/10/15/20 | smallest J, centered n=5/10/15/20 |",
  "|---|---|---|"
)
for (cs in order_cases) {
  s <- cohort[cohort$case == cs, ]
  smallest <- function(col) {
    vapply(c(5L, 10L, 15L, 20L), function(n) {
      sub <- s[s$n == n, ]
      pass <- sub$J[sub[[col]] >= criterion]
      if (!length(pass)) "—" else as.character(min(pass))
    }, character(1))
  }
  cohort_md <- c(cohort_md, sprintf(
    "| %s | %s | %s |", cs,
    paste(smallest("np_ceiling_full"), collapse = "/"),
    paste(smallest("np_ceiling_centered"), collapse = "/")))
}
writeLines(cohort_md, file.path(out_dir, "cohort-ceiling-table.md"))
cat("markdown tables written\n")
