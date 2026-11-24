#' Bollen–Ting confirmatory tetrad analysis
#'
#' Test whether a prespecified set of covariance tetrads is jointly zero in
#' one population, using the normal-theory Bollen–Ting statistic.
#'
#' @param x Complete numeric matrix or data frame of independent observations
#'   on continuous variables, with unique, nonempty column names.
#' @param tetrads Character matrix or data frame with four columns of indicator
#'   names and four distinct names per row. Row `i, j, k, l` denotes
#'   \eqn{S_{ij}S_{kl}-S_{ik}S_{jl}}. If `NULL`, test a generic one-factor basis
#'   on all indicators.
#' @param sample.cov Numeric sample covariance matrix with matching unique row
#'   and column names. Supply this and `sample.nobs` instead of `x`.
#' @param sample.nobs Number of observations (an integer of at least two).
#' @param null.cov Optional prespecified model covariance matrix with the same
#'   indicator names as the sample. It must satisfy the requested tetrads and
#'   is used only to select or check a basis, not to estimate the test weight.
#' @param tol Numerical tolerance between zero and one for conditioning, rank,
#'   and checks on the reference tetrads. Checks are made in correlation units.
#'
#' @details
#' Let \eqn{t} contain the retained sample tetrads and \eqn{D} their Jacobian
#' with respect to distinct sample covariances. The test is
#' \eqn{T_0 = n t^\mathsf{T}(D\Gamma D^\mathsf{T})^{-1}t}, with
#' \eqn{\Gamma_{ij,kl}=S_{ik}S_{jl}+S_{il}S_{jk}}. Both the gradient and the
#' normal-theory covariance \eqn{\Gamma} use the sample covariance. Calculations
#' use correlation units as a fixed change of scale; the statistic is
#' unchanged. Its reference distribution is asymptotically chi-square with
#' one degree of freedom per retained tetrad, under i.i.d. multivariate
#' normal sampling and a regular null.
#'
#' The default basis has \eqn{p(p-3)/2} rows for \eqn{p\ge 4} indicators.
#' It uses three anchors from a synthetic regular one-factor reference (the
#' first three names in sorted order). If `null.cov` is supplied, the anchors
#' instead come from a nondegenerate triangle in that reference. The function
#' checks the off-diagonals against a rank-one completion to verify the full
#' one-factor tetrads without enumerating all indicator quadruples. The
#' default is a local basis
#' where the anchor covariances are nonzero, not a global characterization of
#' one-factor covariances. Different bases need not give identical statistics
#' away from the null.
#'
#' For explicit tetrads without `null.cov`, supply an already independent set;
#' the function will not select a subset based on the sample. With `null.cov`,
#' the function selects independent Jacobian rows at the supplied reference.
#' This assumes the reference is a regular point of the intended null model,
#' that omitted rows are locally redundant throughout the relevant null
#' neighborhood, and that the retained constraints are regular at the true
#' covariance. Numerical rank alone cannot certify these assumptions for
#' arbitrary tetrad sets; in particular, a nonsingular sample test weight does
#' not establish independence under the null. Do not use the observed sample
#' to choose the null constraints or their reference. A covariance or test
#' weight that is singular or poorly conditioned yields no test rather than
#' a pseudoinverse test with fewer degrees of freedom. The dense covariance,
#' reference Jacobian, and test weight are each limited to one million entries.
#'
#' A test of tetrads does not establish admissibility or overall CFA fit.
#' Missing-data, nonnormality corrections, and cluster pooling are not
#' supported. See [cluster_tetrad_screen()] for the distinct signed
#' mean-tetrad screen across a cohort of clusters.
#'
#' @return A list with `statistic`, `df`, `p.value`, `n`, `tetrads` (the
#'   selected rows in a character matrix), and `note` (a diagnostic or
#'   `NA_character_`). When a test is unavailable, `statistic` and `p.value`
#'   are `NA`; `df` is zero for no constraints and otherwise `NA`.
#' @references
#' Bollen, K. A., & Ting, K.-F. (1993). Confirmatory tetrad analysis.
#' *Sociological Methodology*, 23, 147–175. \doi{10.2307/271009}
#' @examples
#' S <- matrix(0.4, 4, 4, dimnames = list(letters[1:4], letters[1:4]))
#' diag(S) <- 1
#' tetrad_cta(sample.cov = S, sample.nobs = 200)
#'
#' # Two correlated factors, three pure indicators each.
#' items <- paste0("x", 1:6)
#' L <- cbind(c(.8, .7, .6, 0, 0, 0), c(0, 0, 0, .8, .7, .6))
#' Phi <- matrix(c(1, .4, .4, 1), 2, 2)
#' S0 <- L %*% Phi %*% t(L) + diag(.4, 6)
#' dimnames(S0) <- list(items, items)
#' set.seed(7)
#' x <- matrix(rnorm(400 * 6), 400, 6) %*% chol(S0)
#' colnames(x) <- items
#' # Prespecify cross-block minors; this is not a test of every restriction.
#' ij <- expand.grid(i = 2:3, j = 5:6)
#' tetrads <- cbind("x1", "x4", items[ij$j], items[ij$i])
#' tetrad_cta(x, tetrads = tetrads, null.cov = S0)
#' @export
tetrad_cta <- function(x = NULL, tetrads = NULL, sample.cov = NULL,
                      sample.nobs = NULL, null.cov = NULL,
                      tol = sqrt(.Machine$double.eps)) {
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) ||
        tol <= 0 || tol >= 1) {
        stop("`tol` must be a finite number between zero and one.", call. = FALSE)
    }
    tol <- max(tol, .Machine$double.eps)
    if (!is.null(x)) {
        if (!is.null(sample.cov) || !is.null(sample.nobs)) {
            stop("Supply either `x` or `sample.cov` and `sample.nobs`.", call. = FALSE)
        }
        x <- .cta_matrix(x, "x")
        if (!.cta_names(colnames(x), ncol(x))) {
            stop("`x` must have unique, nonempty column names.", call. = FALSE)
        }
        sample.nobs <- nrow(x)
        if (sample.nobs < 2L) {
            stop("`x` must have at least two observations.", call. = FALSE)
        }
        .cta_size(ncol(x))
        # Scaling before centering protects the covariance from overflow.
        scale <- apply(abs(x), 2L, max)
        scale[scale == 0] <- 1
        sample.cov <- stats::cov(sweep(x, 2L, scale, "/"))
    } else {
        if (is.null(sample.cov) || !is.numeric(sample.nobs) ||
            length(sample.nobs) != 1L || !is.finite(sample.nobs) ||
            sample.nobs < 2 || sample.nobs != floor(sample.nobs)) {
            stop("Supply `sample.cov` and an integer `sample.nobs` of at least two.",
                 call. = FALSE)
        }
    }
    S <- .cta_cor(sample.cov, "sample.cov", tol)
    vars <- sort(colnames(sample.cov), method = "radix")
    R0 <- NULL
    if (!is.null(null.cov)) {
        R0 <- .cta_cor(null.cov, "null.cov", tol)
        if (!setequal(vars, colnames(null.cov))) {
            stop("`null.cov` must name the same indicators as the sample.", call. = FALSE)
        }
        if (!is.null(R0)) R0 <- R0[vars, vars, drop = FALSE]
    }

    auto <- is.null(tetrads)
    if (!auto) tetrads <- .cta_tetrads(tetrads, vars)
    out <- list(statistic = NA_real_, df = NA_integer_, p.value = NA_real_,
                n = sample.nobs,
                tetrads = if (auto) matrix(character(), 0L, 4L) else tetrads,
                note = NA_character_)
    unavailable <- function(note, df = NA_integer_) {
        out$note <- note
        out$df <- df
        out
    }
    if ((auto && length(vars) < 4L) || (!auto && nrow(tetrads) == 0L)) {
        return(unavailable("No tetrad constraints to test.", 0L))
    }
    if (!is.null(null.cov) && (is.null(R0) || !.cta_pd(R0, tol))) {
        return(unavailable("The null covariance is singular, ill-conditioned, or not positive definite."))
    }
    if (auto) {
        p <- length(vars)
        .cta_size(p * (p - 3) / 2)
        # At a synthetic reference with all off-diagonals equal to 1/2,
        # any triple is regular. Pick the first without allocating that matrix.
        anchors <- if (is.null(R0)) 1:3 else .cta_anchors(R0, tol)
        if (is.null(anchors)) {
            return(unavailable(paste("No regular anchor triangle in `null.cov`;",
                                     "cannot verify a regular one-factor basis.")))
        }
        if (!is.null(R0) && !.cta_one_factor(R0, anchors, tol)) {
            stop("`null.cov` does not satisfy the full one-factor tetrads.", call. = FALSE)
        }
        tetrads <- .cta_basis(vars, anchors)
    }
    q <- nrow(tetrads)
    index <- matrix(match(tetrads, vars), q, 4L)
    u <- index[, c(1L, 3L, 1L, 2L), drop = FALSE]
    v <- index[, c(2L, 4L, 3L, 4L), drop = FALSE]

    if (!is.null(R0)) {
        ref <- .cta_terms(R0, u, v)
        if (any(abs(ref$value) > tol * ref$scale)) {
            stop("`null.cov` does not satisfy the requested tetrads.", call. = FALSE)
        }
        if (any(ref$scale <= tol)) {
            return(unavailable("Singular or weakly identified tetrad gradient at `null.cov`."))
        }
        if (!auto) {
            basis <- .cta_reference_basis(u, v, ref$grad / ref$scale, tol)
            if (is.null(basis)) {
                return(unavailable("The null tetrad Jacobian has numerically ambiguous rank."))
            }
            if (length(basis) < q) {
                out$note <- sprintf("Retained %d of %d tetrads at the prespecified null reference.",
                                    length(basis), q)
            }
            tetrads <- tetrads[basis, , drop = FALSE]
            u <- u[basis, , drop = FALSE]
            v <- v[basis, , drop = FALSE]
        }
    }
    .cta_size(nrow(tetrads))
    out$tetrads <- tetrads
    if (!is.null(R0)) {
        ref <- .cta_terms(R0, u, v)
        if (!.cta_pd(.cta_weight(R0, u, v, ref$grad / ref$scale), tol)) {
            return(unavailable("The retained tetrad covariance is ill-conditioned at `null.cov`."))
        }
    }
    if (is.null(S) || !.cta_pd(S, tol)) {
        return(unavailable("The sample covariance is singular, ill-conditioned, or not positive definite."))
    }
    S <- S[vars, vars, drop = FALSE]
    terms <- .cta_terms(S, u, v)
    if (any(terms$scale <= tol)) {
        return(unavailable("The sample tetrad gradient is singular or ill-conditioned."))
    }
    weight <- .cta_weight(S, u, v, terms$grad / terms$scale)
    if (!.cta_pd(weight, tol)) {
        note <- "The sample tetrad covariance is singular or ill-conditioned."
        if (!auto && is.null(R0)) {
            note <- paste(note, "Supply independent tetrads or a regular `null.cov`.")
        }
        return(unavailable(note))
    }

    L <- tryCatch(t(chol(weight)), error = function(e) NULL)
    if (is.null(L)) return(unavailable("The sample tetrad covariance could not be factored."))
    z <- forwardsolve(L, terms$value / terms$scale)
    statistic <- sample.nobs * sum(z^2)
    if (!is.finite(statistic)) return(unavailable("Nonfinite tetrad statistic."))
    out$df <- nrow(tetrads)
    out$statistic <- statistic
    out$p.value <- stats::pchisq(statistic, out$df, lower.tail = FALSE)
    out
}

.cta_names <- function(x, p) {
    p > 0L && length(x) == p && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
}

.cta_matrix <- function(x, arg) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) {
        stop(sprintf("`%s` must contain only complete, finite numeric values.", arg),
             call. = FALSE)
    }
    x
}

.cta_cor <- function(x, arg, tol) {
    x <- .cta_matrix(x, arg)
    vars <- colnames(x)
    if (nrow(x) != ncol(x) || !.cta_names(vars, ncol(x)) ||
        !.cta_names(rownames(x), nrow(x)) || !setequal(vars, rownames(x))) {
        stop(sprintf("`%s` must be a square covariance matrix with matching row and column names.",
                     arg), call. = FALSE)
    }
    .cta_size(length(vars))
    x <- x[vars, vars, drop = FALSE]
    if (any(diag(x) <= 0)) return(NULL)
    s <- sqrt(diag(x))
    # Divide first by the larger divisor to avoid overflowing intermediates.
    div <- outer(s, s, pmax)
    small <- outer(s, s, pmin)
    x <- (x / div) / small
    if (any(!is.finite(x))) return(NULL)
    if (max(abs(x - t(x))) > tol) {
        stop(sprintf("`%s` must be symmetric.", arg), call. = FALSE)
    }
    x <- x / 2 + t(x) / 2
    diag(x) <- 1
    if (any(abs(x) > 1 + tol)) return(NULL)
    x
}

.cta_tetrads <- function(x, vars) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.matrix(x) || !is.character(x) || ncol(x) != 4L || anyNA(x) ||
        any(!x %in% vars)) {
        stop("`tetrads` must be a four-column matrix or data frame of known indicator names.",
             call. = FALSE)
    }
    if (any(apply(x, 1L, anyDuplicated) > 0L)) {
        stop("Each tetrad must contain four distinct indicators.", call. = FALSE)
    }
    x
}

.cta_size <- function(q, columns = q) {
    if (as.double(q) * columns > 1e6) {
        stop("The requested tetrad calculation exceeds the dense matrix size limit.",
             call. = FALSE)
    }
}

.cta_pd <- function(x, tol) {
    if (any(!is.finite(x))) return(FALSE)
    e <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
    min(e) > max(tol, nrow(x) * .Machine$double.eps) * max(e)
}

.cta_anchors <- function(R, tol) {
    A <- abs(R)
    A[!lower.tri(A)] <- 0
    ab <- arrayInd(which.max(A), dim(A))[1L, ]
    strength <- pmin(abs(R[, ab[1L]]), abs(R[, ab[2L]]))
    strength[ab] <- 0
    k <- which.max(strength)
    if (strength[k] <= tol) return(NULL)
    sort(c(ab, k))
}

.cta_one_factor <- function(R, anchors, tol) {
    a <- anchors[1L]
    b <- anchors[2L]
    c <- anchors[3L]
    # A nonzero triangle uniquely determines a signed rank-one completion
    # of the off-diagonals. No sign or residual-variance conditions are tested.
    remainder <- R[-a, -a, drop = FALSE]
    s <- R[-a, a]
    multiplier <- R[b, c] / R[a, b] / R[a, c]
    error <- remainder - tcrossprod(s) * multiplier
    all(abs(error[lower.tri(error)]) <= tol)
}

.cta_basis <- function(vars, anchors) {
    a <- vars[anchors[1L]]
    b <- vars[anchors[2L]]
    c <- vars[anchors[3L]]
    rest <- vars[-anchors]
    # Solve for S_bk and S_ck using S_ak, then for S_ij among nonanchors.
    out <- rbind(cbind(b, c, rest, a), cbind(b, c, a, rest))
    if (length(rest) > 1L) {
        pairs <- which(upper.tri(matrix(FALSE, length(rest), length(rest))),
                       arr.ind = TRUE)
        out <- rbind(out, cbind(a, b, rest[pairs[, 1L]], rest[pairs[, 2L]]))
    }
    unname(out)
}

.cta_terms <- function(S, u, v) {
    r <- matrix(S[cbind(c(u), c(v))], nrow(u), 4L)
    g <- sweep(r[, c(2L, 1L, 4L, 3L), drop = FALSE], 2L, c(1, 1, -1, -1), "*")
    list(value = r[, 1L] * r[, 2L] - r[, 3L] * r[, 4L],
         grad = g, scale = pmax(abs(g[, 1L]), abs(g[, 2L]), abs(g[, 3L]), abs(g[, 4L])))
}

.cta_reference_basis <- function(u, v, grad, tol) {
    # Create only columns for distinct covariances used by these constraints.
    pairs <- paste(pmin(u, v), pmax(u, v), sep = ":")
    cols <- unique(pairs)
    q <- nrow(grad)
    .cta_size(q, length(cols))
    D <- matrix(0, q, length(cols))
    D[cbind(rep(seq_len(q), 4L), match(pairs, cols))] <- grad
    d <- svd(D, nu = 0L, nv = 0L)$d
    cutoff <- tol * d[1L]
    roundoff <- max(dim(D)) * .Machine$double.eps * d[1L]
    if (any(d > roundoff & d <= cutoff)) return(NULL)
    rank <- sum(d > max(cutoff, roundoff))
    if (rank == 0L) return(NULL)
    if (rank == q) return(seq_len(q))
    basis <- sort(qr(t(D), LAPACK = TRUE)$pivot[seq_len(rank)])
    # The pivoted subset can be less well conditioned than the full system.
    # Check in the same correlation units before using it.
    s <- svd(D[basis, , drop = FALSE], nu = 0L, nv = 0L)$d
    if (min(s) <= tol * max(s)) return(NULL)
    basis
}

.cta_weight <- function(S, u, v, grad) {
    q <- nrow(grad)
    out <- matrix(0, q, q)
    # Contract only the four nonzero gradient entries per tetrad. This avoids
    # forming Gamma on all distinct covariances.
    for (a in 1:4) {
        for (b in a:4) {
            g <- outer(grad[, a], grad[, b]) *
                (S[u[, a], u[, b]] * S[v[, a], v[, b]] +
                 S[u[, a], v[, b]] * S[v[, a], u[, b]])
            out <- if (a == b) out + g else out + g + t(g)
        }
    }
    (out + t(out)) / 2
}
