#' Prepare cluster-level parameter table for per-cluster fitting
#'
#' Generalized wrapper that works with both
#' multilevel MCFA fits and single-level fits. For multilevel references it
#' keeps the within-level block and uses between-level reference means for
#' the scalar constraints.
#'
#' @param fit A fitted lavaan object.
#' @param constraint One of `"none"`, `"loadings"`, `"intercepts"`,
#'   `"lv.means"`, `"lv.variances"`, `"residuals"`, or `"all"`. Must already be
#'   resolved to a single string (e.g. via `match.arg()` in the caller).
#' @param vars Character vector of observed variable names.
#' @param lv_names Character vector of latent variable names, or `NULL`.
#' @param fiml_sb_test Whether the local fit requires a mean structure even
#'   if the reference was fitted without one.
#' @param cluster_partial Canonical loading exceptions for partial metric fits.
#'
#' @return A list with:
#'   * `pta`: The cleaned parameter table ready for fitting.
#'   * `run_do_fit`: Logical. If `FALSE`, use `do.fit = FALSE` (evaluating at estimates).
#'   * `int_idx`: Indices of observed intercepts eligible for the local
#'     sample-mean plug-in when not refitting.
#'   * `n_constrained`: Integer count of distinct pooled free parameters fixed to
#'     reference estimates and reused across clusters (for pooled df adjustment).
#'   * `reference_df_issue`: Reason the reference df adjustment is unavailable,
#'     or `NULL`.
#' @keywords internal
.prepare_cluster_partable <- function(fit, constraint, vars, lv_names = NULL,
                                      fiml_sb_test = FALSE,
                                      cluster_partial = character()) {
    if (constraint != "none" && !isTRUE(lavaan::lavInspect(fit, "converged"))) {
        stop("Reference model did not converge; constrained fits require converged estimates.")
    }
    pta <- lavaan::partable(fit)
    multilevel <- lavaan::lavInspect(fit, "nlevels") > 1L
    categorical <- lavaan::lavNames(fit, "ov.ord")
    constrain_means <- constraint %in% c("intercepts", "lv.means")
    reference_df_issue <- NULL
    if (constraint == "all" && length(categorical)) {
        stop('`constraint = "all"` is not supported for ordinal reference models.', call. = FALSE)
    }

    if (constrain_means) {
        mean_level <- if (multilevel) pta$level == 2L else TRUE
        ref_means <- pta[pta$op == "~1" & mean_level, , drop = FALSE]
        obs_ref <- match(vars, ref_means$lhs)
        if (!isTRUE(lavaan::lavInspect(fit, "options")$meanstructure) ||
            !length(vars) || anyNA(obs_ref) ||
            any(ref_means$free[obs_ref] == 0L | ref_means$exo[obs_ref] != 0L) ||
            any(!is.finite(ref_means$est[obs_ref])) || length(categorical)) {
            stop("`constraint = \"", constraint, "\"` requires a continuous reference ",
                 "with a mean structure and freely estimated ",
                 if (multilevel) "between-level ",
                 "observed intercepts for all modeled variables. ",
                 "Refit the reference with `meanstructure = TRUE` and free those intercepts.",
                 call. = FALSE)
        }
        if (constraint == "lv.means") {
            lv_ref <- match(lv_names, ref_means$lhs)
            lv_values <- rep(0, length(lv_names))
            if (multilevel) {
                aligned <- .align_between_latent_means(pta, lv_names, vars, ref_means)
                lv_ref <- aligned$index
                lv_values <- aligned$value
            } else {
                present <- !is.na(lv_ref)
                lv_values[present] <- ref_means$est[lv_ref[present]]
            }
            if (any(pta$op %in% c("==", "<", ">") & pta$user == 1L)) {
                reference_df_issue <- paste(
                    "Pooled inference for `constraint = \"lv.means\"` is unavailable",
                    "with explicit reference equality or inequality constraints."
                )
            }
        }
    }

    if (multilevel) {
        pta <- pta[pta$level == 1, ]
    }

    partial_rows <- integer()
    if (length(cluster_partial)) {
        partial_rows <- .reference_partial_rows(fit, pta, vars, categorical, cluster_partial)
        reference_df_issue <- paste(
            "Pooled inference for partial metric reference fits is unavailable;",
            "use `cluster_invariance()` for a distributed partial metric test."
        )
    }

    added_means <- integer(0)
    if (constrain_means) {
        missing_obs <- !vars %in% pta$lhs[pta$op == "~1"]
        pta <- rbind(pta, ref_means[obs_ref[missing_obs], , drop = FALSE])
    }
    if (fiml_sb_test || constrain_means) {
        # A parameter table bypasses lavaan's syntax defaults. Supply any
        # missing means for SB-FIML, or missing latent means for scalar fits.
        mean_names <- if (constrain_means) lv_names else c(vars, lv_names)
        missing_means <- setdiff(mean_names, pta$lhs[pta$op == "~1"])
        if (length(missing_means)) {
            j <- seq_along(missing_means)
            added_means <- nrow(pta) + j
            ints <- pta[rep(1L, length(j)), , drop = FALSE]
            ints$id <- j + max(pta$id)
            ints$plabel <- paste0(".p", ints$id, ".")
            ints$lhs <- missing_means
            ints$op <- "~1"
            ints$rhs <- ints$label <- ""
            ints$user <- ints$exo <- ints$free <- 0L
            ints$ustart <- ints$start <- ints$est <- ints$se <- 0
            if ("lower" %in% names(ints)) ints$lower <- -Inf
            if ("upper" %in% names(ints)) ints$upper <- Inf
            pta <- rbind(pta, ints[, names(pta), drop = FALSE])
        }
    }

    orig_free <- pta$free
    count_parameters <- function(indices, free = orig_free[indices],
                                 label = pta$label[indices]) {
        estimated <- !is.na(free) & free > 0L
        if (!any(estimated)) return(0L)
        keys <- paste0("free:", free[estimated])
        labeled <- nzchar(label[estimated])
        keys[labeled] <- paste0("label:", label[estimated][labeled])
        length(unique(keys))
    }

    # A multilevel reference allocates means to the between level. Free only
    # automatic continuous within-level zeros, or means just added for FIML.
    observed_means <- which(pta$op == "~1" & pta$lhs %in% setdiff(vars, categorical) &
                                pta$exo == 0L)
    if (!constrain_means) {
        auto_fixed <- observed_means[
            pta$free[observed_means] == 0L & pta$user[observed_means] == 0L &
                (multilevel | observed_means %in% added_means)
        ]
        pta$free[auto_fixed] <- max(pta$free) + seq_along(auto_fixed)
        pta$ustart[auto_fixed] <- NA_real_
    }

    run_do_fit <- TRUE
    int_idx <- integer(0)

    n_constrained <- 0L
    release_latent_covariances <- function(idx) {
        # Loadings set the scale now, so drop automatic continuous
        # identification fixes, but keep user restrictions and existing ties.
        idx <- idx[pta$free[idx] == 0L & pta$user[idx] == 0L]
        if (length(categorical)) idx <- integer(0)
        pta$free[idx] <<- max(pta$free) + seq_along(idx)
        pta$ustart[idx] <<- NA_real_
    }

    if (constraint == "none") {
        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "loadings" || constrain_means) {
        load_idx <- setdiff(which(pta$op == "=~"), partial_rows)
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        if (constrain_means) {
            mean_rows <- which(pta$op == "~1")
            obs_idx <- mean_rows[match(vars, pta$lhs[mean_rows])]
            pta$free[obs_idx] <- 0L
            pta$ustart[obs_idx] <- ref_means$est[obs_ref]
            lv_idx <- mean_rows[match(lv_names, pta$lhs[mean_rows])]
            ref_idx <- obs_ref
            if (constraint == "intercepts") {
                local <- lv_idx[pta$free[lv_idx] == 0L & pta$user[lv_idx] == 0L]
                pta$free[local] <- max(pta$free) + seq_along(local)
                pta$ustart[local] <- NA_real_
            } else {
                pta$free[lv_idx] <- 0L
                pta$ustart[lv_idx] <- lv_values
                ref_idx <- c(ref_idx, lv_ref)
            }
            n_constrained <- count_parameters(
                load_idx, c(orig_free[load_idx], ref_means$free[ref_idx]),
                c(pta$label[load_idx], ref_means$label[ref_idx])
            )
        } else {
            n_constrained <- count_parameters(load_idx)
        }

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names
            )
            release_latent_covariances(lv_cov_idx)
        }

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "lv.variances") {
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_var_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names &
                pta$lhs == pta$rhs
            )
            pta$free[lv_var_idx] <- 0
            pta$ustart[lv_var_idx] <- pta$est[lv_var_idx]

            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names &
                pta$rhs %in% lv_names & pta$lhs != pta$rhs
            )
            if (length(lv_cov_idx) > 0) {
                release_latent_covariances(lv_cov_idx)
            }
        }

        lv_var_idx <- which(pta$op == "~~" & pta$lhs %in% lv_names & pta$lhs == pta$rhs)
        n_constrained <- count_parameters(c(load_idx, lv_var_idx))

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "residuals") {
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        resid_var_idx <- which(
            pta$op == "~~" & pta$lhs %in% vars & pta$lhs == pta$rhs
        )
        pta$free[resid_var_idx] <- 0
        pta$ustart[resid_var_idx] <- pta$est[resid_var_idx]

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names
            )
            release_latent_covariances(lv_cov_idx)
        }

        n_constrained <- count_parameters(c(load_idx, resid_var_idx))

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "all") {
        int_idx <- observed_means[pta$free[observed_means] > 0L]
        fixed_idx <- setdiff(seq_len(nrow(pta)), int_idx)
        n_constrained <- count_parameters(fixed_idx)

        # Retain restrictions on the local means. Equations involving only
        # fixed parameters are redundant at the reference estimates.
        constraints <- which(pta$op %in% c("==", "<", ">"))
        keys <- function(i) setdiff(c(pta$label[i], pta$plabel[i]), "")
        local_keys <- keys(int_idx)
        fixed_keys <- keys(fixed_idx)
        symbols <- lapply(constraints, function(i) {
            all.vars(str2lang(paste(pta$lhs[i], pta$op[i], pta$rhs[i])))
        })
        local <- vapply(symbols, function(x) any(x %in% local_keys), logical(1))
        shared_ids <- intersect(pta$free[int_idx], pta$free[fixed_idx])
        if (length(shared_ids) || length(intersect(local_keys, fixed_keys)) ||
            any(vapply(symbols[local], function(x) any(x %in% fixed_keys), logical(1)))) {
            stop('`constraint = "all"` cannot separate restrictions linking local intercepts ',
                 'to parameters fixed at the reference estimates.', call. = FALSE)
        }
        # Plugging in sample means is not a conditional optimum if intercepts
        # are fixed/tied or model terms also contribute to the implied means.
        mean_offset <- any(pta$op == "~") ||
            any(pta$op[fixed_idx] == "~1" & pta$est[fixed_idx] != 0)
        bounded_means <- any(is.finite(pta$lower[int_idx])) ||
            any(is.finite(pta$upper[int_idx]))
        run_do_fit <- length(int_idx) > 0L &&
            (length(int_idx) != length(observed_means) ||
                anyDuplicated(pta$free[int_idx]) > 0L || any(local) ||
                mean_offset || bounded_means)

        pta$start <- pta$est
        pta$ustart <- pta$est
        pta$free[fixed_idx] <- 0L
        if (run_do_fit) {
            pta$est <- pta$start <- pta$se <- NULL
            int_idx <- integer(0)
        }
        if (any(!local)) {
            keep <- setdiff(seq_len(nrow(pta)), constraints[!local])
            int_idx <- match(int_idx, keep)
            pta <- pta[keep, , drop = FALSE]
        }
    }

    if (constraint %in% c("loadings", "lv.variances", "residuals") || constrain_means) {
        # Fixing one member of a simple equality also fixes its tied peers.
        fixed <- which(orig_free > 0L & pta$free == 0L)
        peers <- which(pta$free > 0L & orig_free %in% orig_free[fixed])
        pta$ustart[peers] <- pta$ustart[fixed[match(orig_free[peers], orig_free[fixed])]]
        pta$free[peers] <- 0L
    }

    # lavaan's partable completion preserves shared IDs only in integer columns.
    pta$free <- as.integer(pta$free)
    free_idx <- which(pta$free > 0L)
    pta$free[free_idx] <- match(pta$free[free_idx], unique(pta$free[free_idx]))

    if ("level" %in% names(pta)) {
        pta$level <- pta$block <- pta$group <- 1
    } else {
        pta$group <- 1
    }

    list(
        pta = pta,
        run_do_fit = run_do_fit,
        int_idx = int_idx,
        n_constrained = n_constrained,
        reference_df_issue = reference_df_issue
    )
}

.normalize_cluster_partial <- function(x) {
    if (is.null(x)) return(character())
    if (!is.character(x) || !is.null(dim(x)) || anyNA(x) ||
        any(!grepl("^[[:blank:]]*[^[:space:]+*~=]+[[:blank:]]*=~[[:blank:]]*[^[:space:]+*~=]+[[:blank:]]*$", x))) {
        stop("`cluster_partial` must contain individual loading terms such as 'f =~ y4'.",
             call. = FALSE)
    }
    x <- gsub("[[:blank:]]*=~[[:blank:]]*", " =~ ", trimws(x))
    if (anyDuplicated(x)) stop("`cluster_partial` contains duplicate loading terms.", call. = FALSE)
    unname(x)
}

.cluster_partial_rows <- function(pt, exceptions, marker = NULL) {
    rows <- which(pt$op == "=~")
    keys <- paste(pt$lhs[rows], "=~", pt$rhs[rows])
    unknown <- setdiff(exceptions, keys)
    if (length(unknown)) {
        stop("Unknown `cluster_partial` loading(s): ", paste(unknown, collapse = ", "),
             ".", call. = FALSE)
    }
    local <- rows[match(exceptions, keys)]
    if (any(pt$rhs[local] %in% marker | pt$free[local] == 0L)) {
        stop("`cluster_partial` cannot release a fixed or marker loading.", call. = FALSE)
    }
    if (!any(!pt$rhs[rows] %in% marker & !rows %in% local)) {
        stop("`cluster_partial` must leave at least one shared nonmarker loading; ",
             "use a configural model instead.", call. = FALSE)
    }
    local
}

.reference_partial_rows <- function(fit, pt, vars, categorical, exceptions) {
    loads <- which(pt$op == "=~")
    fixed <- loads[pt$free[loads] == 0L]
    lv <- unique(pt$lhs[loads])
    variance <- which(pt$op == "~~" & pt$lhs %in% lv & pt$lhs == pt$rhs)
    opts <- lavaan::lavInspect(fit, "options")
    .check_reference_partial_options(opts, pt = pt)
    source <- lavaan::parTable(fit)
    labels <- source$label[!is.na(source$label) & nzchar(source$label)]
    free <- pt$free[pt$free > 0L]
    if (length(categorical) || length(lv) != 1L ||
        anyDuplicated(pt$rhs[loads]) || !setequal(pt$rhs[loads], vars) ||
        any(!pt$op %in% c("=~", "~~", "~1")) ||
        any(source$op %in% c("==", "<", ">", ":=")) ||
        ("efa" %in% names(pt) && any(!is.na(pt$efa[loads]) & nzchar(pt$efa[loads]))) ||
        anyDuplicated(labels) || anyDuplicated(free)) {
        stop("Reference `cluster_partial` requires a continuous single-factor CFA ",
             "without structural regressions, EFA, or parameter ties/constraints.",
             call. = FALSE)
    }
    if (length(fixed) != 1L || !isTRUE(abs(pt$est[fixed]) >= sqrt(.Machine$double.eps)) ||
        length(variance) != 1L || pt$free[variance] == 0L) {
        stop("Reference `cluster_partial` requires one fixed nonzero marker loading ",
             "and a free factor variance; fixed-variance identification is unsupported.",
             call. = FALSE)
    }
    .cluster_partial_rows(pt, exceptions, marker = pt$rhs[fixed])
}

.check_reference_partial_scope <- function(cluster_partial, constraint) {
    if (!length(cluster_partial)) return(invisible(NULL))
    if (!identical(constraint, "loadings")) {
        stop('Reference `cluster_partial` requires `constraint = "loadings"`; ',
             "partial scalar and other reference constraints are unsupported.",
             call. = FALSE)
    }
}

.reference_partial_overrides <- function(explicit, inherited) {
    # Unlike an omitted likelihood (package default: Wishart), an explicit
    # lavaan "default" uses the mimic's ML default. Resolve it before the
    # dispatcher sets likelihood metadata and sample.cov.rescale.
    if (identical(tolower(explicit[["likelihood"]]), "default")) {
        mimic <- tolower(explicit[["mimic"]] %||% inherited[["mimic"]])
        if (length(mimic) == 1L && mimic %in% c("lavaan", "mplus", "eqs", "lisrel")) {
            explicit$likelihood <- if (mimic %in% c("eqs", "lisrel")) "wishart" else "normal"
        }
    }
    explicit
}

.check_reference_partial_bounds <- function(opts, pt = NULL) {
    bounds <- opts[["bounds"]]
    optim_bounds <- opts[["optim.bounds"]]
    bound_sides <- if (is.list(optim_bounds)) optim_bounds[c("lower", "upper")] else optim_bounds
    if ((!is.null(bounds) && !identical(tolower(bounds), "none")) ||
        any(lengths(bound_sides) > 0L) ||
        any(vapply(intersect(c("lower", "upper"), names(pt)), function(key) {
            any(is.finite(pt[[key]][pt$free > 0L]))
        }, logical(1)))) {
        stop("Reference `cluster_partial` does not support parameter bounds ",
             "in the reference or local fits (`bounds`, `optim.bounds`, or finite parameter bounds).",
             call. = FALSE)
    }
}

.check_reference_partial_options <- function(opts, pending = FALSE, expected_likelihood = NULL,
                                             pt = NULL) {
    .check_reference_partial_bounds(opts, pt)
    estimator <- tolower(opts$estimator.orig %||% opts$estimator)
    tests <- tolower(opts$test)
    missing <- tolower(opts$missing)
    likelihood <- tolower(opts$likelihood)
    if (pending) {
        # These exact defaults are conditional on the verified continuous CFA
        # scope. Recheck lavaan's effective options after fitting, too.
        if (identical(estimator, "default")) estimator <- "ml"
        if (identical(tests, "default")) tests <- "standard"
        mimic <- tolower(opts$mimic)
        if (identical(missing, "default") && length(mimic) == 1L &&
            mimic %in% c("lavaan", "eqs", "lisrel")) missing <- "listwise"
    }
    if (!identical(estimator, "ml") ||
        (!pending && !identical(tolower(opts$estimator), "ml")) ||
        !"standard" %in% tests || !all(tests %in% c("standard", .lavaan_browne_tests)) ||
        !identical(tolower(opts$standard.test %||% "standard"), "standard") ||
        !identical(tolower(opts$scaled.test %||% "standard"), "standard") ||
        !identical(missing, "listwise") ||
        isTRUE(opts$categorical) || isTRUE(opts$std.ov) || isTRUE(opts$correlation) ||
        any(nzchar(opts$constraints))) {
        stop("Reference `cluster_partial` requires ordinary listwise ML without ",
             "standardizing observations or adding parameter constraints.", call. = FALSE)
    }
    if (length(likelihood) != 1L || !likelihood %in% c("normal", "wishart") ||
        (!is.null(expected_likelihood) && !identical(likelihood, expected_likelihood))) {
        stop("Reference `cluster_partial` requires a verified normal or Wishart ML likelihood ",
             "matching the local fit settings.", call. = FALSE)
    }
}

.align_between_latent_means <- function(pta, lv_names, vars, ref_means) {
    within <- pta[pta$op == "=~" & pta$level == 1L, , drop = FALSE]
    between <- pta[pta$op == "=~" & pta$level == 2L, , drop = FALSE]
    indicators <- split(between$rhs, between$lhs)
    factor_names <- rep(NA_character_, length(lv_names))
    index <- rep(NA_integer_, length(lv_names))
    value <- numeric(length(lv_names))

    for (i in seq_along(lv_names)) {
        loads <- within[within$lhs == lv_names[i], , drop = FALSE]
        matches <- names(indicators)[vapply(indicators, setequal, logical(1), loads$rhs)]
        if (lv_names[i] %in% matches) matches <- lv_names[i]
        if (!length(matches) &&
            !lv_names[i] %in% names(indicators) &&
            !any(loads$rhs %in% between$rhs)) next
        if (length(matches) != 1L || matches %in% factor_names) {
            stop("Cannot match within-level factor '", lv_names[i],
                 "' to a unique between-level factor with the same indicators.",
                 call. = FALSE)
        }
        factor_names[i] <- matches
        index[i] <- match(matches, ref_means$lhs)
        if (is.na(index[i])) next
        mean <- ref_means[index[i], , drop = FALSE]
        if (mean$free == 0L && isTRUE(mean$est == 0)) next

        # A shared, fixed marker puts the between mean in the within factor's
        # units. Exclude cross-loading indicators as anchors.
        other <- between[between$lhs == matches, , drop = FALSE]
        j <- match(loads$rhs, other$rhs)
        anchor <- which(loads$rhs %in% vars & loads$free == 0L &
                            other$free[j] == 0L & is.finite(loads$est) &
                            is.finite(other$est[j]) & loads$est != 0 &
                            other$est[j] != 0 &
                            !loads$rhs %in% within$rhs[within$lhs != lv_names[i]] &
                            !loads$rhs %in% between$rhs[between$lhs != matches])
        ratios <- other$est[j[anchor]] / loads$est[anchor]
        if (!length(ratios) || any(!is.finite(ratios)) ||
            !isTRUE(all.equal(ratios, rep(ratios[1L], length(ratios)))) ||
            !is.finite(mean$est * ratios[1L])) {
            stop("Cannot align the between-level latent mean for '", lv_names[i],
                 "'. Use a shared observed indicator with a fixed nonzero loading ",
                 "at both levels.", call. = FALSE)
        }
        value[i] <- mean$est * ratios[1L]
    }
    list(index = index, value = value)
}
