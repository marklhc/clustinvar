#' Screen a Cohort for a Nonzero Mean Tetrad
#'
#' Tests whether the average within-cluster tetrad is zero across a prespecified
#' cohort of independent clusters. The statistic is a conservative cohort screen
#' for a nonzero mean tetrad; it is **not** a comprehensive configural
#' goodness-of-fit test.
#'
#' @details
#' For each cluster with at least five complete observations on four
#' indicators, the function forms four orthonormal Helmert contrasts, giving four
#' independent contrast vectors with covariance equal to the within-cluster
#' covariance matrix \eqn{\Sigma_j} when rows are independent and identically
#' distributed Gaussian observations within each cluster. Only the first
#' five rows in input order enter these contrasts. Prespecify the cohort, row
#' order, and indicator order; do not select observations based on fit.
#' Each tetrad averages six estimates made from pairs of distinct contrast
#' vectors. The three tetrads satisfy an exact linear identity, so only two
#' are retained. The cohort statistic is the equally weighted mean
#' two-vector across clusters, tested with a cluster-robust Hotelling \eqn{T^2}
#' against an \eqn{F(2, J - 2)} reference.
#'
#' The \eqn{F(2, J - 2)} reference is an approximation, not an exact test.
#' The screen does not distinguish balanced cancellation of nonzero population
#' tetrads from a zero cohort mean, and it has weak power when only one cluster
#' is affected.
#'
#' In the validation simulations with common indicator scales and
#' \eqn{J = 25, 50, 100}, the decision rule \code{p.value < .05} met a cellwise
#' 7% upper tolerance in each primary null design. This is not a guarantee of
#' 5% size or of performance outside those designs. In particular, strong
#' between-cluster scale heterogeneity can substantially reduce power.
#' Some inadmissible covariances have zero tetrads. Non-rejection is not
#' evidence of configural fit; rejection does not identify which cluster is
#' affected.
#'
#' @param x A data frame with one column of cluster IDs and exactly four numeric
#'   indicator columns, or a list of per-cluster data frames or matrices with
#'   exactly four numeric columns each, in matching order. Where list entries
#'   have column names, their names and order must agree. Data must be finite
#'   and complete, with at least three clusters and five rows per cluster.
#'   Clusters are used in order of first appearance or list order.
#' @param cluster When `x` is a data frame, the name of the cluster ID column or
#'   a vector of cluster IDs matching the rows of `x`. Must be `NULL` when `x` is a
#'   list.
#'
#' @return A list with class `"cluster_tetrad_screen"`:
#'   * `statistic`: Hotelling \eqn{T^2} for the mean tetrad.
#'   * `f.statistic`: The rescaled statistic compared with the \eqn{F} reference.
#'   * `df`: Numerator and denominator degrees of freedom, `c(2, J - 2)`.
#'   * `p.value`: Approximate upper-tail \eqn{F} p-value; `NA` when the
#'     cohort covariance cannot be used or all clusters are numerically rank one
#'     or lower.
#'   * `reject`: `p.value < .05`; `NA` when the decision is unavailable.
#'   * `note`: Reason for an unavailable decision, otherwise `NULL`.
#'   * `J`: Number of clusters.
#'   * `n`: Observations per cluster, in cluster order.
#'   * `mean_tetrad`: The two retained cohort mean tetrads, named
#'     `tau_1234` and `tau_1243`.
#'   * `covariance`: The \eqn{2 \times 2} covariance of the per-cluster
#'     tetrads.
#'   * `cluster_tetrads`: A \eqn{J \times 2} matrix of per-cluster tetrads.
#'   * `clusters`: Original cluster IDs in the order used. Display labels in
#'     `n` and `cluster_tetrads` are made unique if the IDs print identically.
#'   * `call`: The matched call.
#'
#' @references
#' See the \href{https://github.com/marklhc/clustinvar/blob/a55f958b6617048defca5ec946e72066405cc4d5/data-raw/conservative-tetrad-validation-results.md}{independent validation report}
#' for the tested designs, gate results, and audit.
#'
#' @examples
#' set.seed(1)
#' J <- 25
#' dat <- do.call(rbind, lapply(seq_len(J), function(j) {
#'   loading <- c(.8, .7, .6, .5)
#'   sigma <- outer(loading, loading)
#'   diag(sigma) <- diag(sigma) + .36
#'   X <- matrix(rnorm(5 * 4), 5, 4) %*% chol(sigma)
#'   data.frame(cluster = j, X)
#' }))
#' cluster_tetrad_screen(dat, cluster = "cluster")
#'
#' @export
cluster_tetrad_screen <- function(x, cluster = NULL) {
    prepared <- .prepare_tetrad_clusters(x, cluster)
    clusters <- prepared$clusters
    ids <- prepared$ids

    J <- length(clusters)
    if (J < 3L) {
        stop("the cohort test requires at least three clusters.")
    }
    contrasts <- t(stats::contr.helmert(5L)) / sqrt((1:4) * (2:5))
    Y <- lapply(clusters, function(mat) {
        rows <- mat[1:5, , drop = FALSE]
        storage.mode(rows) <- "double"
        # Helmert contrasts annihilate constants. Remove the offset first
        # so a large shared level does not dominate floating-point error.
        contrasts %*% sweep(rows, 2L, rows[1L, ], "-")
    })
    signed <- t(vapply(Y, .screen_tetrads, numeric(2L)))
    labels <- make.unique(as.character(ids))
    dimnames(signed) <- list(labels, c("tau_1234", "tau_1243"))
    tbar <- colMeans(signed)
    S <- stats::cov(signed)
    T2 <- F_value <- p <- NA_real_
    note <- NULL
    if (!all(is.finite(S)) || !all(is.finite(tbar))) {
        note <- "Nonfinite tetrad moments."
    } else if (all(vapply(Y, function(y) all(is.finite(y)) &&
                         qr(y)$rank <= 1L, logical(1L)))) {
        note <- "All cluster contrasts are rank one or lower."
    } else {
        # Cholesky keeps the quadratic form nonnegative and rejects singular S.
        T2 <- tryCatch({
            if (rcond(S) <= .Machine$double.eps) NA_real_ else
                J * sum(forwardsolve(t(chol(S)), tbar)^2)
        }, error = function(e) NA_real_)
        if (!is.finite(T2)) {
            T2 <- NA_real_
            note <- "Singular tetrad covariance or nonfinite statistic."
        } else {
            F_value <- (J - 2) / (2 * (J - 1)) * T2
            p <- stats::pf(F_value, 2, J - 2, lower.tail = FALSE)
        }
    }

    out <- list(
        statistic = T2,
        f.statistic = F_value,
        df = c(2, J - 2L),
        p.value = p,
        reject = p < .05,
        note = note,
        J = J,
        n = stats::setNames(vapply(clusters, nrow, integer(1)), labels),
        mean_tetrad = tbar,
        covariance = S,
        cluster_tetrads = signed,
        clusters = ids,
        call = match.call()
    )
    structure(out, class = "cluster_tetrad_screen")
}

# Signed tetrad vector for one cluster, in frozen prototype pair order.
# Y is the 4 x 4 matrix of contrast vectors.
.screen_tetrads <- function(Y) {
    pair <- function(u, v) {
        c(
            Y[u, 1] * Y[u, 2] * Y[v, 3] * Y[v, 4] -
                Y[u, 1] * Y[u, 3] * Y[v, 2] * Y[v, 4],
            Y[u, 1] * Y[u, 2] * Y[v, 4] * Y[v, 3] -
                Y[u, 1] * Y[u, 4] * Y[v, 2] * Y[v, 3]
        )
    }
    (pair(1, 2) + pair(1, 3) + pair(1, 4) +
        pair(3, 4) + pair(2, 4) + pair(2, 3)) / 6
}

.prepare_tetrad_clusters <- function(x, cluster) {
    if (is.data.frame(x)) {
        if (is.null(cluster)) {
            stop("cluster must identify clusters when x is a data frame.")
        }
        if (is.character(cluster) && length(cluster) == 1L) {
            if (is.na(cluster) || sum(names(x) %in% cluster) != 1L) {
                stop("cluster '", cluster, "' not found as a column in x.")
            }
            ids <- x[[cluster]]
            indicators <- as.data.frame(x)[, names(x) != cluster, drop = FALSE]
        } else if (is.atomic(cluster) && is.null(dim(cluster))) {
            if (length(cluster) != nrow(x)) {
                stop(
                    "cluster vector length (", length(cluster),
                    ") does not match rows of x (", nrow(x), ")."
                )
            }
            ids <- cluster
            indicators <- as.data.frame(x)
        } else {
            stop(
                "cluster must be a column name or a vector matching the rows of x."
            )
        }
        if (!is.atomic(ids) || !is.null(dim(ids)) || length(ids) != nrow(x) ||
            anyNA(ids)) {
            stop(
                "complete data are required; missing indicator or cluster values ",
                "are not supported by this screen."
            )
        }
        mat_all <- .screen_indicator_matrix(indicators)
        uid <- unique(ids)
        rows <- split(seq_len(nrow(mat_all)), match(ids, uid))
        clusters <- lapply(rows, function(i) mat_all[i, , drop = FALSE])
    } else if (is.list(x) && !is.data.frame(x)) {
        if (!is.null(cluster)) {
            stop("cluster must be NULL when x is a list of cluster data matrices.")
        }
        clusters <- lapply(x, .screen_indicator_matrix)
        indicator_names <- Filter(Negate(is.null), lapply(clusters, colnames))
        if (length(indicator_names) > 1L &&
            !all(vapply(indicator_names, identical, logical(1L), indicator_names[[1L]]))) {
            stop("named indicator columns must match in name and order across clusters.")
        }
        if (is.null(names(x))) {
            uid <- seq_along(x)
        } else {
            uid <- names(x)
            if (anyNA(uid) || any(!nzchar(uid)) || anyDuplicated(uid)) {
                stop(
                    "cluster names must be unique, nonempty, and not missing."
                )
            }
        }
    } else {
        stop(
            "x must be a data frame with a cluster column or a list of ",
            "per-cluster data matrices."
        )
    }

    if (length(clusters) == 0L) {
        stop("x must contain at least one cluster.")
    }
    n <- vapply(clusters, nrow, integer(1))
    too_small <- which(n < 5L)
    if (length(too_small) > 0L) {
        stop(
            "cluster '", uid[too_small[1L]], "' has ", n[too_small[1L]],
            " complete observations; at least 5 are required."
        )
    }
    list(clusters = clusters, ids = uid)
}

.screen_indicator_matrix <- function(x) {
    if (!is.matrix(x) && !is.data.frame(x)) {
        stop("every cluster must be a numeric matrix or data frame.")
    }
    if (ncol(x) != 4L) {
        stop("exactly four indicator columns are required.")
    }
    if (is.data.frame(x) && !all(vapply(x, function(v) {
        is.numeric(v) && is.null(dim(v))
    }, logical(1L)))) {
        stop("all four indicator columns must be numeric vectors.")
    }
    x <- as.matrix(x)
    if (!is.numeric(x)) {
        stop("all four indicator columns must be numeric.")
    }
    if (any(!is.finite(x))) {
        stop("missing or nonfinite indicator values are not supported.")
    }
    x
}

#' Print a cluster_tetrad_screen object
#'
#' @param x A `cluster_tetrad_screen` object.
#' @param digits Number of significant digits for numeric summaries.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
#' @method print cluster_tetrad_screen
print.cluster_tetrad_screen <- function(x, digits = 3, ...) {
    cat("<cluster_tetrad_screen>\n")
    cat(sprintf(
        "  J = %d clusters; n = %d to %d observations per cluster\n",
        x$J, min(x$n), max(x$n)
    ))
    cat(sprintf(
        "  mean tetrad: %.*g, %.*g\n",
        digits, x$mean_tetrad[1L], digits, x$mean_tetrad[2L]
    ))
    if (is.na(x$p.value)) {
        cat("  Decision unavailable: ", x$note, "\n", sep = "")
    } else {
        cat(sprintf(
            "  Hotelling T^2 = %.*g; F(%d, %d) = %.*g, approximate p = %.*g\n",
            digits, x$statistic, x$df[1L], x$df[2L], digits, x$f.statistic,
            digits, x$p.value
        ))
        cat("  Decision at .05: ", if (x$reject) "reject" else "do not reject",
            "\n", sep = "")
    }
    if (!x$J %in% c(25L, 50L, 100L)) {
        cat("  Cohort size outside the primary validation grid (25, 50, 100).\n")
    }
    invisible(x)
}
