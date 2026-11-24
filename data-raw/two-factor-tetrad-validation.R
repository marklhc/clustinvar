# Run from the package root: Rscript --vanilla data-raw/two-factor-tetrad-validation.R OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.exists(args))
B <- 1900L
B_ref <- 5000L
ij <- expand.grid(i = 2:3, k = 5:6)
constraints <- list(
    three_plus_one = rbind(cbind(1L, 2L, 3L, 4:6), cbind(4L, 5L, 6L, 1:3)),
    cross = cbind(1L, 4L, ij$k, ij$i)
)
all_tetrads <- do.call(rbind, constraints)

sigma_cluster <- function(j, J, rho, geometry, departure) {
    k <- ceiling(j / 2)
    weak <- geometry == "weak"
    L <- cbind(c(c(.8, .7, .6) + .07 * sin(k + 1:3), 0, 0, 0),
               c(0, 0, 0, c(.8, .7, .6) + .07 * cos(k + 1:3)))
    if (weak) L <- .45 * L
    if (departure == "cross_loading") L[2, 2] <- .20
    S <- L %*% matrix(c(1, rho, rho, 1), 2, 2) %*% t(L) +
        diag(.4 + .07 * cos(k + 1:6))
    step <- switch(departure, null = 0, strong = .30, weaker = .15,
        cross_loading = 0, half = .30 * (j <= J %/% 2L),
        sparse = .30 * (j == 1L),
        cancelling = if (j > 2L * (J %/% 2L)) 0 else if (j %% 2L) .30 else -.30)
    S[2, 5] <- S[5, 2] <- S[2, 5] + step
    if (geometry == "scale") S <- S * 4^(2 * ((j - 1) / (J - 1) - .5))
    S
}

cluster_scores <- function(S, B) {
    Y <- lapply(1:4, function(k) matrix(rnorm(B * 6L), B) %*% chol(S))
    # Average the six symmetrized pairs. Algebraically this is the unbiased
    # Gaussian covariance minor (the same-row products cancel identically).
    uv <- combn(4L, 2L)
    vapply(seq_len(nrow(all_tetrads)), function(m) {
        t <- all_tetrads[m, ]
        v <- lapply(Y, function(z) cbind(z[, t[1]] * z[, t[2]],
            z[, t[3]] * z[, t[4]], z[, t[1]] * z[, t[3]], z[, t[2]] * z[, t[4]]))
        Reduce(`+`, lapply(seq_len(ncol(uv)), function(r) {
            a <- v[[uv[1, r]]]; b <- v[[uv[2, r]]]
            a[, 1] * b[, 2] + b[, 1] * a[, 2] - a[, 3] * b[, 4] - b[, 3] * a[, 4]
        })) / 12
    }, numeric(B))
}

p_value <- function(x) {
    J <- nrow(x)
    q <- ncol(x)
    T2 <- tryCatch({
        S <- cov(x)
        if (rcond(S) <= .Machine$double.eps) NA_real_ else
            J * sum(forwardsolve(t(chol(S)), colMeans(x))^2)
    }, error = function(e) NA_real_)
    pf((J - q) * T2 / (q * (J - 1)), q, J - q, lower.tail = FALSE)
}

draw <- function(J, rho, geometry, departure, B, seed) {
    set.seed(seed)
    scores <- array(NA_real_, c(J, nrow(all_tetrads), B))
    for (j in seq_len(J))
        scores[j, , ] <- t(cluster_scores(sigma_cluster(j, J, rho, geometry, departure), B))
    rbind(three_plus_one = apply(scores[, 1:6, ], 3, p_value),
          cross = apply(scores[, 7:10, ], 3, p_value))
}

base <- expand.grid(J = c(25L, 50L, 100L), rho = c(0, .1, .4),
                    geometry = c("ordinary", "weak", "scale"),
                    stringsAsFactors = FALSE)
population_scores <- function(S) {
    S[all_tetrads[, c(1, 2)]] * S[all_tetrads[, c(3, 4)]] -
        S[all_tetrads[, c(1, 3)]] * S[all_tetrads[, c(2, 4)]]
}
for (i in seq_len(nrow(base))) with(base[i, ], {
    score <- function(departure) vapply(seq_len(J), function(j) {
        population_scores(sigma_cluster(j, J, rho, geometry, departure))
    }, numeric(nrow(all_tetrads)))
    stopifnot(max(abs(score("null"))) < 1e-12)
    if (geometry != "scale")
        stopifnot(max(abs(rowMeans(score("cancelling")))) < 1e-12)
})
out <- list()
for (i in seq_len(nrow(base))) {
    fit <- function(departure, n, seed) with(base[i, ], draw(J, rho, geometry, departure, n, seed))
    ref <- fit("null", B_ref, 20261124L + i)
    stopifnot(all(is.finite(ref)))
    cutoff <- apply(ref, 1, function(p) sort(p)[floor(.05 * length(p)) + 1L])
    departures <- c("null", "strong", "weaker", "cross_loading", "half", "sparse")
    if (base$geometry[i] != "scale") departures <- c(departures, "cancelling")
    for (d in seq_along(departures)) {
        seed <- 20261124L + 100L + 10L * i + d
        p <- fit(departures[d], B, seed)
        a <- rowSums(is.finite(p))
        r <- rowSums(p < .05, na.rm = TRUE)
        upper <- rep(1, length(r))
        upper[r < B] <- qbeta(.95, r[r < B] + 1, B - r[r < B])
        out[[length(out) + 1L]] <- cbind(base[rep(i, 2), ], data.frame(
            departure = departures[d], statistic = names(a), seed, B,
            available = a, rejects = r, rate = r / B,
            conditional = ifelse(a > 0, r / a, NA_real_), upper,
            matched_cutoff = cutoff, matched_rate = rowSums(p < cutoff, na.rm = TRUE) / B,
            row.names = NULL))
    }
}
results <- do.call(rbind, out)
main <- subset(results, statistic == "three_plus_one")
size <- subset(main, departure == "null" & geometry != "scale")
power <- subset(main, geometry == "ordinary" & J == 100 &
                    departure %in% c("strong", "weaker", "cross_loading"))
gates <- rbind(
    transform(size, gate = "size", threshold = .07, passed = upper <= .07),
    transform(main, gate = "availability", threshold = .99, passed = available / B >= .99),
    transform(power, gate = "power", threshold = ifelse(departure == "strong", .85, .50),
              passed = rate >= ifelse(departure == "strong", .85, .50))
)
write.csv(results, file.path(args, "rates.csv"), row.names = FALSE)
write.csv(gates, file.path(args, "gates.csv"), row.names = FALSE)
print(with(gates, table(gate, passed)))
