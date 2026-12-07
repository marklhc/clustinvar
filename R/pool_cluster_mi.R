#' Compute and Pool Cluster-Level Modification Indices
#'
#' Computes lavaan modification indices for the per-cluster fits retained by
#' [cluster_fit()] and sums indices for each candidate parameter across
#' clusters. Also reports parameter-change summaries that help identify
#' modifications recurring in a consistent direction.
#' Set `clusters` to pool only a selected subset of cluster IDs.
#'
#' @param x A `cluster_fit` object created with `return_lavaan = TRUE`.
#' @param op Optional character vector of lavaan operators to retain, such as
#'   `"~~"` or `"=~"`. Defaults to all operators returned by
#'   [lavaan::modindices()].
#' @param admissible Logical. If `TRUE` (default), use only clusters marked
#'   admissible in `x`, when that column is available. Set to `FALSE` to use all
#'   clusters with stored fits.
#' @param adjust P-value adjustment method passed to [stats::p.adjust()].
#'   Defaults to `"BH"`; set to `NULL` or `"none"` to skip adjustment.
#' @param information Information matrix used by [lavaan::modindices()]:
#'   `"expected"` (default) or `"observed"`.
#' @param clusters Optional character or numeric vector of cluster IDs to
#'   consider. IDs are matched exactly after character conversion; duplicates
#'   are ignored and input row order is retained. Unknown IDs are an error.
#' @param ... Additional arguments passed to [lavaan::modindices()]. Arguments
#'   are matched to lavaan's formal argument names. Arguments that select or
#'   truncate rows (`minimum_value`, `maximum_number`) and `free_remove` values
#'   other than `TRUE` are rejected. MI rows are retained internally, including
#'   unavailable (`NA`) indices, so they can be diagnosed before pooling.
#'   With `power = TRUE`, `delta_std` settings that remove `sepc.all`
#'   (`"std.lv"` and `"std.nox"`, including aliases) are unsupported.
#'
#' @details
#' For each candidate parameter, `mi.pooled` is the sum of its cluster-specific
#' modification indices and `df.pooled` is the number of contributing clusters.
#' Under independent clusters and the usual regularity conditions, this sum has
#' an approximate chi-square reference distribution under the joint null that
#' each candidate equals its value constrained in the corresponding cluster.
#' For parameters omitted from the model, that constrained value is zero; for
#' parameters explicitly fixed in the model, it may be a nonzero value and may
#' differ across clusters. This additionally requires a candidate specified
#' independently of the observed MI values. The returned p-values are
#' approximate diagnostics, not a generally calibrated inferential test.
#' This function pools the ordinary `mi` column, not lavaan's optional scaled
#' indices, and does not apply the Swain correction.
#' For robust estimators, constrained fits that reuse estimated reference
#' parameters, or dependent observations, p-values should be treated as
#' descriptive. FIML alone does not invalidate score tests, but validity depends
#' on the likelihood, missingness assumptions, and information matrix.
#'
#' The result includes median signed and absolute standardized expected
#' parameter changes, the proportion with positive expected change, and mean MI
#' divided by cluster sample size. The latter is descriptive only. With
#' `standardized = FALSE`, the standardized summaries are unavailable.
#' Multiple testing adjustment is applied across returned candidate parameters.
#'
#' @return A data frame with parameter identity, number of contributing
#'   clusters, pooled MI and degrees of freedom, pooled p-value (and adjusted
#'   p-value when requested), sample-size and expected-parameter-change
#'   summaries, the contributing cluster IDs, and an inference note. The
#'   `mi_failures` attribute contains cluster IDs, candidate parameter
#'   identities, and reasons for failed or unavailable MI calculations.
#'   Non-finite indices for parameters already fixed in the fitted model (such
#'   as the marker loading or latent mean used for identification) are omitted.
#'
#' @examples
#' \dontrun{
#' config <- cluster_fit(fit, constraint = "none", return_lavaan = TRUE)
#' pooled_mi <- pool_cluster_mi(config, op = "~~")
#' selected_mi <- pool_cluster_mi(config, op = "~~", clusters = c(1, 3, 5))
#' }
#'
#' @export
pool_cluster_mi <- function(x, op = NULL, admissible = TRUE, adjust = "BH",
                            information = "expected", ..., clusters = NULL) {
    if (!inherits(x, "cluster_fit")) {
        stop("'x' must be a 'cluster_fit' object produced by cluster_fit().")
    }
    if (!is.logical(admissible) || length(admissible) != 1L || is.na(admissible)) {
        stop("'admissible' must be one non-missing logical value.")
    }
    x <- .select_cluster_rows(x, clusters)
    fits <- cluster_lavaan_fits(x)
    if (!is.null(op) && (!is.character(op) || anyNA(op))) {
        stop("'op' must be NULL or a character vector without missing values.")
    }
    if (!is.null(adjust) && (!is.character(adjust) || length(adjust) != 1L ||
                             is.na(adjust))) {
        stop("'adjust' must be NULL or one p.adjust method name.")
    }
    if (!is.character(information) || length(information) != 1L ||
        is.na(information) || !information %in% c("expected", "observed")) {
        stop("'information' must be either 'expected' or 'observed'.")
    }
    dots <- list(...)
    dot_names <- names(dots)
    if (length(dots) && (is.null(dot_names) || any(!nzchar(dot_names)))) {
        stop("All additional lavaan modification-index arguments must be named.")
    }
    mi_formals <- names(formals(lavaan::modindices))
    mi_formals <- setdiff(mi_formals, c("object", "..."))
    normalize_mi_name <- function(name) gsub("\\.", "_", name)
    normalized_formals <- normalize_mi_name(mi_formals)
    normalized_dots <- normalize_mi_name(dot_names)
    # Adding delta_std in lavaan 0.7-4 made the old delta prefixes ambiguous.
    normalized_dots[normalized_dots %in% c("d", "de", "del", "delt")] <- "delta"
    matched <- pmatch(normalized_dots, normalized_formals, duplicates.ok = FALSE)
    if (anyNA(matched)) {
        stop("Unrecognized or ambiguous lavaan modindices() argument: '",
             dot_names[which(is.na(matched))[1]], "'.")
    }
    names(dots) <- mi_formals[matched]
    if (anyDuplicated(names(dots))) {
        stop("Additional arguments contain duplicate lavaan modindices() options.")
    }
    normalized_names <- normalize_mi_name(names(dots))
    forbidden <- intersect(normalized_names, c("minimum_value", "maximum_number"))
    if (length(forbidden)) {
        stop("'", forbidden[1], "' is not supported; filter candidate parameters only after pooling.")
    }
    free_remove <- match("free_remove", normalized_names)
    if (!is.na(free_remove) && !identical(dots[[free_remove]], TRUE)) {
        stop("'free_remove' must be TRUE because already-free parameters are not candidates.")
    }
    if ("na_remove" %in% normalized_names) {
        stop("'na_remove' is controlled internally to diagnose unavailable candidate MIs.")
    }
    if ("information" %in% normalized_names) {
        stop("Pass the information matrix using the 'information' argument.")
    }
    mi_option <- function(name) {
        index <- match(name, normalized_names)
        if (!is.na(index)) dots[[index]]
    }
    delta_std <- mi_option("delta_std")
    power <- mi_option("power")
    if (isTRUE(as.logical(power)) && is.character(delta_std) &&
        length(delta_std) == 1L && chartr("_", ".", tolower(delta_std)) %in%
            c("std.lv", "lv", "std.nox", "nox")) {
        stop("`delta_std` must retain `sepc.all` when `power = TRUE`.",
             call. = FALSE)
    }
    na_remove_idx <- match("na_remove", normalized_formals)
    if (is.na(na_remove_idx)) {
        stop("This lavaan version does not expose an NA-removal option in modindices().")
    }
    na_remove_formal <- mi_formals[na_remove_idx]

    selected <- rep(TRUE, nrow(x))
    if (admissible && "admissible" %in% names(x)) {
        selected <- !is.na(x$admissible) & x$admissible
    }
    selected_ids <- unique(.pool_cluster_ids(x)[selected])
    ids <- intersect(selected_ids, names(fits))
    missing_fit_ids <- setdiff(selected_ids, names(fits))
    if (!length(ids)) {
        stop("No selected clusters have stored lavaan fits.")
    }

    failures <- list()
    diagnostic_rows <- list()
    if (length(missing_fit_ids)) {
        for (id in missing_fit_ids) {
            diagnostic_rows[[length(diagnostic_rows) + 1L]] <- data.frame(
                cluster = id, lhs = NA_character_, op = NA_character_,
                rhs = NA_character_, reason = "No stored lavaan fit for selected cluster",
                stringsAsFactors = FALSE
            )
        }
    }
    rows <- lapply(ids, function(id) {
        fit <- fits[[id]]
        if (!inherits(fit, "lavaan")) {
            diagnostic_rows[[length(diagnostic_rows) + 1L]] <<- data.frame(
                cluster = id, lhs = NA_character_, op = NA_character_,
                rhs = NA_character_, reason = "Stored object is not a lavaan fit",
                stringsAsFactors = FALSE
            )
            return(NULL)
        }
        mi <- tryCatch(
            .cluster_modindices(fit, information, na_remove_formal, dots),
            error = function(e) e
        )
        if (inherits(mi, "error")) {
            diagnostic_rows[[length(diagnostic_rows) + 1L]] <<- data.frame(
                cluster = id, lhs = NA_character_, op = NA_character_,
                rhs = NA_character_, reason = conditionMessage(mi),
                stringsAsFactors = FALSE
            )
            return(NULL)
        }
        if (is.null(mi) || !nrow(mi)) {
            diagnostic_rows[[length(diagnostic_rows) + 1L]] <<- data.frame(
                cluster = id, lhs = NA_character_, op = NA_character_,
                rhs = NA_character_, reason = "No candidate modification indices returned",
                stringsAsFactors = FALSE
            )
            return(NULL)
        }
        if (!is.null(op)) mi <- mi[mi$op %in% op, , drop = FALSE]
        if (!nrow(mi)) return(NULL)
        pt <- lavaan::parameterTable(fit)
        fixed_parameters <- pt[pt$free == 0L,
                           c("lhs", "op", "rhs"), drop = FALSE]
        nonfinite <- !is.finite(mi$mi)
        if (any(nonfinite)) {
            unavailable <- .unavailable_mi_rows(mi, fixed_parameters)
            if (nrow(unavailable)) {
                diagnostic_rows[[length(diagnostic_rows) + 1L]] <<- data.frame(
                    cluster = id, lhs = unavailable$lhs, op = unavailable$op,
                    rhs = unavailable$rhs,
                    reason = "Modification index unavailable (non-finite)",
                    stringsAsFactors = FALSE
                )
            }
        }
        mi$cluster <- id
        mi$n_j <- as.numeric(lavaan::lavInspect(fit, "nobs"))
        mi
    })
    rows <- Filter(Negate(is.null), rows)
    if (!length(rows)) stop("No modification indices could be computed.")
    all_mi <- do.call(rbind, rows)
    all_mi <- all_mi[is.finite(all_mi$mi), , drop = FALSE]
    if (!nrow(all_mi)) stop("No finite modification indices were available.")
    failure_df <- if (length(diagnostic_rows)) {
        do.call(rbind, diagnostic_rows)
    } else {
        data.frame(cluster = character(), lhs = character(), op = character(),
                   rhs = character(), reason = character())
    }
    if (nrow(failure_df)) {
        warning(length(unique(failure_df$cluster)), " of ", length(selected_ids),
                " selected cluster(s) had failed or unavailable candidate modification indices; see the 'mi_failures' attribute.",
                call. = FALSE)
    }

    key <- interaction(all_mi$lhs, all_mi$op, all_mi$rhs,
                       drop = TRUE, lex.order = TRUE, sep = "\r")
    groups <- split(all_mi, key)
    result <- do.call(rbind, lapply(groups, function(d) {
        n_cl <- nrow(d)
        epc_ok <- is.finite(d$epc)
        data.frame(
            lhs = d$lhs[1], op = d$op[1], rhs = d$rhs[1],
            n_clusters = n_cl,
            mi.pooled = sum(d$mi),
            df.pooled = n_cl,
            p.value = stats::pchisq(sum(d$mi), df = n_cl, lower.tail = FALSE),
            mean_mi_per_n = if (all(is.finite(d$n_j)) && all(d$n_j > 0)) {
                mean(d$mi / d$n_j)
            } else NA_real_,
            median_sepc.all = .finite_median(d$sepc.all),
            median_abs_sepc.all = .finite_median(d$sepc.all, absolute = TRUE),
            n_sepc = sum(is.finite(d$sepc.all)),
            proportion_epc_positive = if (any(epc_ok)) mean(d$epc[epc_ok] > 0) else NA_real_,
            clusters = I(list(as.character(d$cluster))),
            stringsAsFactors = FALSE
        )
    }))
    rownames(result) <- NULL
    result$p.value.adj <- if (is.null(adjust) || identical(adjust, "none")) {
        NULL
    } else {
        stats::p.adjust(result$p.value, method = adjust)
    }
    notes <- character()
    if (!identical(attr(x, "constraint"), "none")) {
        notes <- c(notes, "Constrained fits reuse reference estimates; pooled p-values are descriptive.")
    }
    if (isTRUE(attr(x, "is_scaled"))) {
        notes <- c(notes, "Robust estimator detected; ordinary modification indices are not robustly scaled.")
    }
    note <- if (length(notes)) paste(notes, collapse = " ") else {
        "Approximate chi-square pooling; requires independent clusters and prespecified candidate parameters."
    }
    result$inference_note <- note
    attr(result, "mi_failures") <- failure_df
    result <- result[order(result$mi.pooled, decreasing = TRUE), , drop = FALSE]
    rownames(result) <- NULL
    result
}

.cluster_modindices <- function(fit, information, na_remove_formal, dots) {
    mi <- do.call(lavaan::modindices, c(
        list(object = fit, information = information),
        stats::setNames(list(FALSE), na_remove_formal), dots
    ))
    if (is.null(mi)) return(NULL)
    # Optional output columns (such as mi.scaled) can differ across fits.
    fields <- c("lhs", "op", "rhs", "mi", "epc", "sepc.all")
    if (!"sepc.all" %in% names(mi) &&
        isTRUE(!as.logical(dots[["standardized"]]))) {
        mi$sepc.all <- rep(NA_real_, nrow(mi))
    }
    mi[, fields, drop = FALSE]
}

.unavailable_mi_rows <- function(mi, fixed_parameters) {
    unavailable <- mi[!is.finite(mi$mi), , drop = FALSE]
    if (!nrow(unavailable) || !nrow(fixed_parameters)) return(unavailable)
    is_marker <- paste(unavailable$lhs, unavailable$op, unavailable$rhs) %in%
        paste(fixed_parameters$lhs, fixed_parameters$op, fixed_parameters$rhs)
    unavailable[!is_marker, , drop = FALSE]
}

.finite_median <- function(x, absolute = FALSE) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_real_)
    if (absolute) x <- abs(x)
    stats::median(x)
}
