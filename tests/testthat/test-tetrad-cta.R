cta_named_cov <- function(S) {
    vars <- paste0("x", seq_len(ncol(S)))
    dimnames(S) <- list(vars, vars)
    S
}

cta_one_factor_cov <- function(p) {
    lambda <- seq(.45, .85, length.out = p) * rep(c(1, -1), length.out = p)
    cta_named_cov(tcrossprod(lambda) + diag(seq(.4, .8, length.out = p)))
}

# Same-basis oracle for Bauldry & Bollen (2016), eqs. (1), (3), and (4).
# Express each tetrad as a 2x2 minor. The symmetric finite difference
# differentiates a quadratic exactly up to floating-point roundoff.
cta_ref_tetrads <- function(S, tetrads) {
    apply(as.matrix(tetrads), 1L, function(v) {
        det(S[v[c(1L, 4L)], v[c(2L, 3L)], drop = FALSE])
    })
}

cta_ref_gradient <- function(S, tetrads, pairs) {
    vapply(seq_len(nrow(pairs)), function(a) {
        i <- pairs[a, 1L]
        j <- pairs[a, 2L]
        bump <- matrix(0, nrow(S), ncol(S))
        bump[i, j] <- bump[j, i] <- 1 / 1024
        (cta_ref_tetrads(S + bump, tetrads) - cta_ref_tetrads(S - bump, tetrads)) * 512
    }, numeric(nrow(tetrads)))
}

cta_ref_t0 <- function(S, n, tetrads) {
    pairs <- which(lower.tri(S), arr.ind = TRUE)
    D <- matrix(cta_ref_gradient(S, tetrads, pairs), nrow = nrow(tetrads))
    # Isserlis' identity for the Gaussian covariance of two cross-products.
    i <- pairs[, 1L]
    j <- pairs[, 2L]
    V <- S[i, i] * S[j, j] + S[i, j] * S[j, i]
    tau <- cta_ref_tetrads(S, tetrads)
    drop(n * crossprod(tau, solve(D %*% V %*% t(D), tau)))
}

cta_stata_example5 <- function() {
    # Bauldry & Bollen (2016), Example 5, doi:10.1080/10705511.2016.1202771.
    # Published Stata T0 = 14.3187, df = 8, p = .0738, on Stata's basis.
    # T0 can differ across valid bases; use a same-basis oracle below.
    null <- matrix(.098, 6L, 6L)
    null[1:3, 1:3] <- null[4:6, 4:6] <- .490
    diag(null) <- 1
    S <- null
    S[1:3, 4L] <- S[4L, 1:3] <- .448
    S[4L, 5:6] <- S[5:6, 4L] <- .560
    # For these two-factor blocks, all tetrads vanish for a 3+1 split
    # across factors. The 2+2 split implies only the cross-product minor.
    four <- combn(6L, 4L, simplify = FALSE)
    rows <- do.call(rbind, lapply(four, function(v) {
        if (sum(v <= 3L) == 2L) {
            rbind(v[c(1L, 3L, 4L, 2L)])
        } else {
            rbind(v, v[c(1L, 3L, 4L, 2L)], v[c(1L, 4L, 2L, 3L)])
        }
    }))
    list(null = cta_named_cov(null), S = cta_named_cov(S), n = 100L,
         tetrads = matrix(paste0("x", rows), ncol = 4L))
}

test_that("one explicit tetrad gives the Gaussian T0 chi-square on one df", {
    e <- cta_stata_example5()
    t <- matrix(paste0("x", c(1, 2, 4, 5)), nrow = 1L)
    out <- tetrad_cta(tetrads = t, sample.cov = e$S, sample.nobs = e$n)
    ref <- cta_ref_t0(e$S, e$n, t)

    expect_named(out, c("statistic", "df", "p.value", "n", "tetrads", "note"),
                 ignore.order = TRUE)
    expect_equal(out$df, 1)
    expect_equal(out$n, e$n)
    expect_identical(out$note, NA_character_)
    expect_equal(out$statistic, ref, tolerance = 1e-10)
    expect_equal(out$p.value, stats::pchisq(ref, 1, lower.tail = FALSE))
    expect_gt(ref, 0)
    expect_equal(tetrad_cta(tetrads = t, sample.cov = e$S,
                            sample.nobs = 2L * e$n)$statistic, 2 * ref)
})

test_that("a prespecified two-factor reference supplies eight regular constraints", {
    e <- cta_stata_example5()
    out <- tetrad_cta(tetrads = e$tetrads, sample.cov = e$S,
                      sample.nobs = e$n, null.cov = e$null)
    expect_equal(out$df, 8)
    basis <- as.matrix(out$tetrads)
    expect_equal(dim(basis), c(8L, 4L))
    expect_equal(unname(cta_ref_tetrads(e$null, basis)), rep(0, 8L),
                 tolerance = 1e-12)
    ref <- cta_ref_t0(e$S, e$n, basis)
    expect_gt(ref, 0)
    expect_equal(out$statistic, ref, tolerance = 1e-10)
    expect_equal(out$p.value, stats::pchisq(ref, 8, lower.tail = FALSE))
    expect_match(out$note, "8")
    # Without a prespecified null, redundant rows must not be reduced
    # using the sample weight or its pseudoinverse.
    unselected <- tetrad_cta(tetrads = e$tetrads, sample.cov = e$S, sample.nobs = e$n)
    expect_true(is.na(unselected$p.value))
    expect_true(is.na(unselected$df))
})

test_that("raw observations and covariance input agree for the same constraints", {
    e <- cta_stata_example5()
    # Exactly centered with covariance S, without any random fixture.
    H <- stats::contr.helmert(e$n)[, seq_len(ncol(e$S)), drop = FALSE]
    x <- sweep(H, 2L, sqrt(colSums(H^2)), "/") %*% chol(e$S) * sqrt(e$n - 1)
    x <- sweep(x[nrow(x):1L, , drop = FALSE], 2L, c(-4, 8, .5, 11, 8, -3), "+")
    moment <- tetrad_cta(tetrads = e$tetrads, sample.cov = e$S,
                         sample.nobs = e$n, null.cov = e$null)
    raw <- tetrad_cta(x = as.data.frame(x), tetrads = e$tetrads, null.cov = e$null)
    expect_equal(raw$n, e$n)
    expect_equal(raw$df, moment$df)
    expect_equal(raw$tetrads, moment$tetrads)
    expect_equal(raw$statistic, moment$statistic, tolerance = 1e-10)
    expect_equal(raw$p.value, moment$p.value, tolerance = 1e-10)
})

test_that("a fixed hypothesis is invariant to units, ordering, and tetrad signs", {
    e <- cta_stata_example5()
    rows <- rbind(c("x1", "x2", "x4", "x5"), c("x1", "x3", "x4", "x6"))
    base <- tetrad_cta(tetrads = rows, sample.cov = e$S, sample.nobs = e$n)
    scaling <- c(-3, .02, 2, 100, .2, -2)
    scaled <- e$S * tcrossprod(scaling)
    order <- c(6L, 2L, 4L, 1L, 5L, 3L)
    # Reverse row order and negate both constraints by swapping j and k.
    changed <- tetrad_cta(tetrads = rows[2:1, c(1, 3, 2, 4)],
                          sample.cov = scaled[order, order], sample.nobs = e$n)
    expect_equal(changed$df, 2)
    expect_equal(changed$statistic, base$statistic, tolerance = 1e-10)
    expect_equal(changed$p.value, base$p.value, tolerance = 1e-10)
})

test_that("structured one-factor bases have the theoretical rank, including large bases", {
    for (p in c(4L, 5L, 10L, 12L)) {
        S0 <- cta_one_factor_cov(p)
        S <- S0
        S[2L, 4L] <- S[4L, 2L] <- S[2L, 4L] + .07
        out <- tetrad_cta(sample.cov = S, sample.nobs = 200L)
        basis <- as.matrix(out$tetrads)
        pairs <- which(lower.tri(S0), arr.ind = TRUE)
        df <- choose(p, 2) - p

        expect_equal(out$df, df)
        expect_equal(dim(basis), c(as.integer(df), 4L))
        expect_equal(qr(cta_ref_gradient(S0, basis, pairs))$rank, df)
        expect_equal(unname(cta_ref_tetrads(S0, basis)), rep(0, df),
                     tolerance = 1e-12)
        expect_gt(out$statistic, 0)
        expect_equal(out$statistic, cta_ref_t0(S, 200L, basis), tolerance = 1e-9)
    }
})

test_that("a regular one-factor reference works when the first indicator has zero loading", {
    lambda <- c(0, .7, -.5, .8, .6)
    S0 <- cta_named_cov(tcrossprod(lambda) + diag(.5, length(lambda)))
    S <- S0
    S[1L, 2L] <- S[2L, 1L] <- .05
    base <- tetrad_cta(sample.cov = S, sample.nobs = 125L, null.cov = S0)
    perm <- c(5L, 3L, 1L, 2L, 4L)
    null_perm <- rev(perm)
    reordered <- tetrad_cta(sample.cov = S[perm, perm], sample.nobs = 125L,
                            null.cov = S0[null_perm, null_perm])
    expect_equal(base$df, 5)
    expect_equal(base$statistic, cta_ref_t0(S, 125L, base$tetrads))
    expect_equal(reordered$statistic, base$statistic)
    expect_equal(reordered$tetrads, base$tetrads)
})

test_that("zero requested constraints and first-order degeneracy give no test", {
    e <- cta_stata_example5()
    S <- e$S[c(1, 2, 4, 5), c(1, 2, 4, 5)]
    empty <- tetrad_cta(tetrads = matrix(character(), 0, 4), sample.cov = S,
                        sample.nobs = e$n)
    small <- tetrad_cta(sample.cov = S[1:3, 1:3], sample.nobs = e$n)
    for (out in list(empty, small)) {
        expect_equal(out$n, e$n)
        expect_equal(out$df, 0)
        expect_equal(dim(out$tetrads), c(0L, 4L))
        expect_true(is.na(out$statistic))
        expect_true(is.na(out$p.value))
        expect_match(out$note, "[Nn]o tetrad")
    }

    # Two orthogonal factors with two indicators each: the only vanishing
    # tetrad is the difference of two cross-block products. Every entry
    # used in its gradient is zero, despite a nonsingular reference matrix.
    orthogonal <- e$null[c(1, 2, 4, 5), c(1, 2, 4, 5)]
    orthogonal[1:2, 3:4] <- orthogonal[3:4, 1:2] <- 0
    expect_gt(min(eigen(orthogonal, symmetric = TRUE)$values), 0)
    cross <- matrix(c("x1", "x4", "x5", "x2"), 1L)
    out <- tetrad_cta(tetrads = cross, sample.cov = S, sample.nobs = e$n,
                      null.cov = orthogonal)
    expect_equal(out$n, e$n)
    expect_true(is.na(out$df))
    expect_true(is.na(out$statistic))
    expect_true(is.na(out$p.value))
    expect_match(out$note, "gradient")
})

test_that("a degenerate sample delta weight makes an explicit test unavailable", {
    S <- cta_named_cov(diag(4))
    t <- matrix(colnames(S), nrow = 1L)
    out <- tetrad_cta(tetrads = t, sample.cov = S, sample.nobs = 100L)
    expect_equal(out$n, 100)
    expect_true(is.na(out$statistic))
    expect_true(is.na(out$p.value))
    expect_match(out$note, "gradient")
    S[,] <- .4
    diag(S) <- 1
    S[2L, ] <- S[1L, ]
    S[, 2L] <- S[, 1L]
    singular <- tetrad_cta(tetrads = t, sample.cov = S, sample.nobs = 100L)
    expect_true(is.na(singular$p.value))
    expect_match(singular$note, "sample covariance")
})

test_that("CTA rejects malformed input, sample sizes, and constraint identifiers", {
    S <- cta_one_factor_cov(4L)
    x <- as.data.frame(S)
    cov_fit <- function(s = S, n = 20L, ...) {
        tetrad_cta(sample.cov = s, sample.nobs = n, ...)
    }
    expect_error(tetrad_cta())
    expect_error(tetrad_cta(x = x, sample.cov = S, sample.nobs = 20L))
    expect_error(tetrad_cta(sample.cov = S))
    for (n in list(0L, 1L, 2.5, NA_real_, Inf, c(20L, 30L), "20")) {
        expect_error(cov_fit(n = n))
    }
    for (bad in list(numeric(), S[, -1L])) {
        expect_error(cov_fit(s = bad))
    }
    for (bad in c(NA_real_, NaN, Inf)) {
        broken <- S
        broken[1L, 2L] <- broken[2L, 1L] <- bad
        expect_error(cov_fit(s = broken))
    }
    broken <- S
    broken[1L, 2L] <- 0
    expect_error(cov_fit(s = broken))
    expect_error(cov_fit(null.cov = cta_one_factor_cov(5L)))
    off_null <- S
    off_null[1L, 2L] <- off_null[2L, 1L] <- 0
    expect_error(cov_fit(tetrads = matrix(colnames(S), 1L), null.cov = off_null),
                 "does not satisfy")
    expect_error(cov_fit(tol = -1))
    expect_error(cov_fit(tol = NA_real_))
    expect_error(tetrad_cta(x = x[FALSE, ]))
    x[1L, 1L] <- NA_real_
    expect_error(tetrad_cta(x = x))
    x[[1L]] <- letters[seq_len(nrow(x))]
    expect_error(tetrad_cta(x = x))
    for (bad in list(
        matrix(c("x1", "x2", "x3"), 1L),
        matrix(c("x1", "x1", "x3", "x4"), 1L),
        matrix(c("x1", "x2", "x3", "unknown"), 1L),
        matrix(c("x1", "x2", "x3", NA_character_), 1L)
    )) {
        expect_error(cov_fit(tetrads = bad))
    }
})
