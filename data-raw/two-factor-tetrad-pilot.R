# Diagnostic pilot, not formal validation. Run with Rscript from the package root.
# Independent Gaussian rows imply four independent N(0, Sigma_j) Helmert
# contrasts for each n = 5 cluster; generate those contrasts directly.

mode <- commandArgs(trailingOnly = TRUE)
if (!length(mode)) mode <- "cross"
stopifnot(length(mode) == 1L, mode %in% c("cross", "three-plus-one"))
set.seed(if (mode == "cross") 20261203L else 20261205L)
B <- 1900L
alpha <- .05

# Four cross-block minors with row and column 1 of the cross block as anchors.
# At a regular rank-one reference they span the local rank restrictions.
pairs <- expand.grid(i = 2:3, k = 5:6)
tetrads <- if (mode == "cross") {
    cbind(1L, 4L, pairs$k, pairs$i)
} else {
    # One fixed contrast for each outside indicator, in both directions.
    rbind(cbind(1L, 2L, 3L, 4:6), cbind(4L, 5L, 6L, 1:3))
}
q <- nrow(tetrads)

pair_score <- function(a, b) {
    vapply(seq_len(q), function(m) {
        ijkl <- tetrads[m, ]
        i <- ijkl[1]; j <- ijkl[2]; k <- ijkl[3]; l <- ijkl[4]
        (a[, i] * a[, j] * b[, l] * b[, k] -
            a[, i] * a[, k] * b[, l] * b[, j] +
            b[, i] * b[, j] * a[, l] * a[, k] -
            b[, i] * b[, k] * a[, l] * a[, j]) / 2
    }, numeric(nrow(a)))
}

score_cluster <- function(S, B) {
    y <- lapply(1:4, function(k) matrix(rnorm(B * 6L), B) %*% chol(S))
    ab <- pair_score(y[[1]], y[[2]])
    ac <- pair_score(y[[1]], y[[3]])
    ad <- pair_score(y[[1]], y[[4]])
    bc <- pair_score(y[[2]], y[[3]])
    bd <- pair_score(y[[2]], y[[4]])
    cd <- pair_score(y[[3]], y[[4]])
    cbind((ab + ac + ad + bc + bd + cd) / 6,
          rowSums(ab * cd + ac * bd + ad * bc) / 3)
}

signed_p <- function(x) {
    J <- nrow(x)
    q <- ncol(x)
    t2 <- tryCatch(J * sum(forwardsolve(t(chol(cov(x))), colMeans(x))^2),
                   error = function(e) NA_real_)
    pf((J - q) * t2 / (q * (J - 1)), q, J - q, lower.tail = FALSE)
}

product_p <- function(x) {
    se <- sd(x) / sqrt(length(x))
    if (!is.finite(se) || se <= 0) return(NA_real_)
    pt(mean(x) / se, length(x) - 1, lower.tail = FALSE)
}

make_sigma <- function(j, rho, delta = 0, scale = 1) {
    # Balanced +/- departures use the same covariance within each k pair.
    k <- ceiling(j / 2)
    L <- matrix(0, 6, 2)
    L[1:3, 1] <- c(.8, .7, .6) + .07 * sin(k + 1:3)
    L[4:6, 2] <- c(.8, .7, .6) + .07 * cos(k + 1:3)
    S <- L %*% matrix(c(1, rho, rho, 1), 2) %*% t(L) +
        diag(.4 + .07 * cos(k + 1:6))
    S[2, 5] <- S[5, 2] <- S[2, 5] + delta
    scale^2 * S
}

population_score <- function(S) {
    ijkl <- unname(tetrads)
    S[ijkl[, c(1, 2)]] * S[ijkl[, c(3, 4)]] -
        S[ijkl[, c(1, 3)]] * S[ijkl[, c(2, 4)]]
}

for (rho in c(0, .1, .4)) {
    base <- population_score(make_sigma(1L, rho))
    plus <- population_score(make_sigma(1L, rho, .30))
    minus <- population_score(make_sigma(2L, rho, -.30))
    stopifnot(max(abs(base)) < 1e-12, max(abs(plus + minus)) < 1e-12,
              (max(abs(plus)) < 1e-12) == (rho == 0 && mode == "cross"))
}

run_cell <- function(J, rho, design) {
    scores <- array(NA_real_, c(J, q + 1L, B))
    for (j in seq_len(J)) {
        delta <- switch(design,
            null = 0, scale_null = 0, coherent = .30,
            scale_coherent = .30, cancelling = if (j %% 2L) .30 else -.30,
            sparse = if (j == 1L) .30 else 0)
        scale <- if (startsWith(design, "scale")) 2^seq(-.5, .5, length.out = J)[j] else 1
        scores[j, , ] <- t(score_cluster(make_sigma(j, rho, delta, scale), B))
    }
    p <- rbind(signed = apply(scores[, seq_len(q), ], 3, signed_p),
               product = apply(scores[, q + 1L, ], 2, product_p))
    available <- rowSums(is.finite(p))
    rejects <- rowSums(p < alpha, na.rm = TRUE)
    level <- t(vapply(rejects, function(r) {
        binom.test(r, B)$conf.int[1:2]
    }, numeric(2L)))
    data.frame(J, rho, design, constraints = mode, statistic = rownames(p),
               B, available, rejects,
               rate = rejects / B, lower = level[, 1], upper = level[, 2],
               row.names = NULL)
}

grid <- expand.grid(J = c(26L, 50L, 100L), rho = c(0, .1, .4),
                    design = c("null", "coherent", "cancelling", "sparse",
                               "scale_null", "scale_coherent"),
                    stringsAsFactors = FALSE)
ans <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    with(grid[i, ], run_cell(J, rho, design))
}))
write.csv(ans, stdout(), row.names = FALSE)
