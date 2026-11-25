ref_helmert <- function() {
    cc <- t(stats::contr.helmert(5L))
    cc / sqrt(rowSums(cc^2))
}

ref_tetrads <- function(Y) {
    pair <- function(u, v) {
        c(
            Y[u, 1] * Y[u, 2] * Y[v, 3] * Y[v, 4] -
                Y[u, 1] * Y[u, 3] * Y[v, 2] * Y[v, 4],
            Y[u, 1] * Y[u, 2] * Y[v, 4] * Y[v, 3] -
                Y[u, 1] * Y[u, 4] * Y[v, 2] * Y[v, 3]
        )
    }
    A <- list(pair(1, 2), pair(1, 3), pair(1, 4))
    B <- list(pair(3, 4), pair(2, 4), pair(2, 3))
    colMeans(do.call(rbind, c(A, B)))
}

ref_screen <- function(clusters) {
    contrasts <- ref_helmert()
    signed <- t(vapply(clusters, function(m) {
        ref_tetrads(contrasts %*% m[seq_len(5L), , drop = FALSE])
    }, numeric(2L)))
    J <- length(clusters)
    tbar <- colMeans(signed)
    S <- stats::cov(signed)
    T2 <- as.numeric(J * crossprod(tbar, solve(S, tbar)))
    f <- (J - 2) / (2 * (J - 1)) * T2
    list(statistic = T2, f = f, signed = signed,
         p.value = stats::pf(f, 2, J - 2, lower.tail = FALSE))
}

ref_cohort <- function(J, n = 5L, seed = 1L) {
    set.seed(seed)
    loading <- c(.8, .7, .6, .5)
    sigma <- outer(loading, loading)
    diag(sigma) <- diag(sigma) + .36
    lapply(seq_len(J), function(j) {
        matrix(stats::rnorm(n * 4L), n, 4L) %*% chol(sigma)
    })
}

test_that("cluster_tetrad_screen matches a direct prototype reimplementation", {
    clusters <- ref_cohort(25L, n = 8L, seed = 42L)
    res <- cluster_tetrad_screen(clusters)
    ref <- ref_screen(clusters)

    expect_equal(res$statistic, ref$statistic, tolerance = 1e-12)
    expect_equal(res$p.value, ref$p.value, tolerance = 1e-12)
    expect_equal(unname(res$cluster_tetrads), ref$signed, tolerance = 1e-12)
    expect_equal(res$f.statistic, ref$f, tolerance = 1e-12)
    expect_identical(res$reject, res$p.value < .05)
    expect_equal(res$p.value, cluster_tetrad_screen(lapply(clusters, function(m) {
        m[1:5, , drop = FALSE]
    }))$p.value)
    expect_equal(res$J, 25L)
    expect_equal(res$df, c(2, 23L))
    expect_equal(length(res$n), 25L)
    expect_s3_class(res, "cluster_tetrad_screen")
})

test_that("cluster_tetrad_screen accepts a cluster column or a cluster vector", {
    clusters <- ref_cohort(25L, seed = 3L)
    dat <- do.call(rbind, lapply(seq_along(clusters), function(j) {
        data.frame(cluster = j, clusters[[j]])
    }))

    by_name <- cluster_tetrad_screen(dat, cluster = "cluster")
    by_vector <- cluster_tetrad_screen(dat[, -1L], cluster = dat$cluster)
    by_list <- cluster_tetrad_screen(clusters)

    expect_equal(by_name$p.value, by_list$p.value, tolerance = 1e-12)
    expect_equal(by_vector$p.value, by_list$p.value, tolerance = 1e-12)
    expect_equal(by_name$clusters, seq_len(25L))
    expect_equal(by_vector$n, by_list$n)
})

test_that("cluster_tetrad_screen preserves names and appearance order", {
    clusters <- ref_cohort(6L, seed = 4L)
    names(clusters) <- paste0("c", c(3L, 1L, 2L, 6L, 5L, 4L))
    res <- cluster_tetrad_screen(clusters)
    expect_equal(res$clusters, names(clusters))
    expect_equal(rownames(res$cluster_tetrads), names(clusters))
})

test_that("interleaved clusters retain first-appearance and within-cluster order", {
    clusters <- ref_cohort(3L, seed = 21L)
    ids <- c(1 + .Machine$double.eps, 1, 0)
    dat <- do.call(rbind, lapply(seq_along(clusters), function(j) {
        data.frame(cluster = ids[j], clusters[[j]])
    }))
    dat <- dat[as.vector(t(matrix(seq_len(nrow(dat)), nrow = 5L))), ]
    res <- cluster_tetrad_screen(dat, cluster = "cluster")

    expect_identical(res$clusters, ids)
    expect_identical(anyDuplicated(names(res$n)), 0L)
    expect_identical(rownames(res$cluster_tetrads), names(res$n))
    expect_equal(unname(res$cluster_tetrads),
                 unname(cluster_tetrad_screen(clusters)$cluster_tetrads))
})

test_that("differing named indicator orders are rejected without reordering", {
    clusters <- lapply(ref_cohort(3L, seed = 22L), function(m) {
        colnames(m) <- letters[1:4]
        m
    })
    expect_s3_class(cluster_tetrad_screen(clusters), "cluster_tetrad_screen")
    clusters[[2L]] <- clusters[[2L]][, c(2, 1, 3, 4)]
    expect_error(cluster_tetrad_screen(clusters), "name and order")
})

test_that("cluster_tetrad_screen is scale equivariant within a cluster", {
    clusters <- ref_cohort(25L, seed = 5L)
    base <- cluster_tetrad_screen(clusters)

    scaled <- clusters
    scaled[[3L]] <- 2 * scaled[[3L]]
    res <- cluster_tetrad_screen(scaled)

    expect_equal(res$cluster_tetrads[3L, ], 16 * base$cluster_tetrads[3L, ],
                 tolerance = 1e-10)
    expect_equal(res$cluster_tetrads[-3L, ], base$cluster_tetrads[-3L, ],
                 tolerance = 1e-12)
})

test_that("cluster_tetrad_screen is invariant to a constant shift", {
    clusters <- ref_cohort(25L, seed = 6L)
    base <- cluster_tetrad_screen(clusters)
    shifted <- lapply(clusters, function(m) m + 10)
    res <- cluster_tetrad_screen(shifted)

    expect_equal(res$p.value, base$p.value, tolerance = 1e-10)
    expect_equal(unname(res$cluster_tetrads), unname(base$cluster_tetrads),
                 tolerance = 1e-10)
})

test_that("cluster_tetrad_screen returns NA when the tetrad covariance is singular", {
    clusters <- ref_cohort(25L, seed = 7L)
    clusters <- rep(list(clusters[[1L]]), 25L)
    res <- cluster_tetrad_screen(clusters)

    expect_true(is.na(res$p.value))
    expect_true(is.na(res$reject))
    expect_true(is.na(res$statistic))
    expect_output(print(res), "unavailable")
})

test_that("rank-one cohorts do not get decisions from roundoff artifacts", {
    set.seed(8L)
    clusters <- lapply(seq_len(25L), function(j) {
        outer(rnorm(6L), c(.8, .7, .6, .5)) + j
    })
    res <- cluster_tetrad_screen(clusters)
    expect_true(is.na(res$p.value))
    expect_true(is.na(res$reject))
    expect_match(res$note, "rank one")
})

test_that("an exactly reversible large offset cannot make rank-one data reject", {
    set.seed(8)
    clusters <- lapply(seq_len(25L), function(j) {
        outer(sample(-10:10, 6L, replace = TRUE), 2:5) * 1
    })
    shifted <- lapply(clusters, function(m) m + 1e10)
    expect_identical(lapply(shifted, function(m) m - 1e10), clusters)
    for (cohort in list(clusters, shifted)) {
        res <- cluster_tetrad_screen(cohort)
        expect_true(is.na(res$p.value))
        expect_true(is.na(res$reject))
        expect_match(res$note, "rank one")
    }
})

test_that("centering does not overflow for integer indicators", {
    set.seed(23L)
    clusters <- lapply(seq_len(25L), function(j) {
        m <- matrix(sample.int(21L, 20L, replace = TRUE) - 11L, ncol = 4L)
        m[1:2, 1L] <- c(-2000000000L, 2000000000L)
        m
    })
    doubles <- lapply(clusters, function(m) m * 1)

    expect_no_warning(res <- cluster_tetrad_screen(clusters))
    ref <- cluster_tetrad_screen(doubles)
    expect_true(is.finite(ref$p.value))
    expect_identical(res$p.value, ref$p.value)
    expect_identical(res$cluster_tetrads, ref$cluster_tetrads)
})

test_that("cluster_tetrad_screen does not drop undersized clusters", {
    clusters <- ref_cohort(5L, seed = 11L)
    clusters[[1L]] <- clusters[[1L]][1:4, , drop = FALSE]
    expect_error(cluster_tetrad_screen(clusters), "at least 5")
})

test_that("cluster_tetrad_screen requires four complete numeric indicators", {
    clusters <- ref_cohort(5L, seed = 12L)

    expect_error(
        cluster_tetrad_screen(lapply(clusters, function(m) m[, 1:3])),
        "exactly four"
    )
    bad <- clusters
    bad[[1L]][1L, 1L] <- NA_real_
    expect_error(cluster_tetrad_screen(bad), "missing")
    nonfinite <- clusters
    nonfinite[[1L]][1L, 1L] <- Inf
    expect_error(cluster_tetrad_screen(nonfinite), "nonfinite")

    dat <- do.call(rbind, lapply(seq_along(clusters), function(j) {
        data.frame(cluster = j, clusters[[j]])
    }))
    dat$X3 <- as.character(dat$X3)
    expect_error(cluster_tetrad_screen(dat, cluster = "cluster"), "numeric")
    dat$X3 <- Inf
    expect_error(cluster_tetrad_screen(dat, cluster = "cluster"), "nonfinite")
    dat$cluster[1L] <- NA
    expect_error(cluster_tetrad_screen(dat, cluster = "cluster"), "missing")
})

test_that("cluster_tetrad_screen requires at least three clusters", {
    clusters <- ref_cohort(2L, seed = 13L)
    expect_error(cluster_tetrad_screen(clusters), "at least three")
})

test_that("cluster_tetrad_screen validates list names and inputs", {
    clusters <- ref_cohort(5L, seed = 14L)
    names(clusters) <- c("a", "a", "b", "c", "d")
    expect_error(cluster_tetrad_screen(clusters), "unique")

    expect_error(cluster_tetrad_screen(clusters, cluster = 1:5), "NULL")
    expect_error(cluster_tetrad_screen(matrix(1:20, 5, 4)), "data frame")
    expect_error(cluster_tetrad_screen(list(a = 1:5)), "numeric")
    expect_error(cluster_tetrad_screen(clusters, cluster = "cluster"), "NULL")
})

test_that("cluster_tetrad_screen prints a compact summary", {
    clusters <- ref_cohort(25L, seed = 15L)
    res <- cluster_tetrad_screen(clusters)
    expect_output(print(res), "<cluster_tetrad_screen>")
    expect_output(print(res), "J = 25 clusters")
    expect_output(print(res), "Hotelling T\\^2")
    expect_output(print(res), "approximate p")
    expect_output(print(cluster_tetrad_screen(clusters[1:10])),
                  "outside the primary validation grid")
})
