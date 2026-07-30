fit_cluster_mcfa <- function(
    fit,
    fit_measures = NULL,
    constraint = c("none", "loadings", "all"),
    ...
) {
    constraint <- match.arg(constraint)

    # 1. Extract data, cluster info, and variables
    data <- lavaan::lavInspect(fit, "data")
    cluster_idx <- lavaan::lavInspect(fit, "cluster.idx")
    vars <- lavaan::lavNames(fit, type = "ov")
    lv_names <- lavaan::lavNames(fit, type = "lv")
    P <- length(vars)

    # 2. Inherit and clean lavaan options
    lav_opts <- lavaan::lavInspect(fit, "options")
    lav_opts <- lav_opts[!grepl("^\\.", names(lav_opts))] # Strip internal flags

    user_opts <- list(...)
    for (opt in names(user_opts)) {
        lav_opts[[opt]] <- user_opts[[opt]]
    }

    robust_tests <- c(
        "yuan.bentler.mplus",
        "satorra.bentler",
        "mean.var.adjusted",
        "scaled.shifted"
    )
    is_scaled <- any(robust_tests %in% lav_opts$test)

    # 3. Dynamic Fit Measures Logic
    if (is.null(fit_measures)) {
        if (is_scaled) {
            fit_measures <- c(
                "chisq.scaled",
                "df.scaled",
                "pvalue.scaled",
                "chisq.scaling.factor"
            )
        } else {
            fit_measures <- c("chisq", "df", "pvalue")
        }
    }

    needs_baseline <- any(grepl(
        "cfi|tli|nfi|rfi|ifi|rni",
        fit_measures,
        ignore.case = TRUE
    ))
    if (needs_baseline) {
        lav_opts$baseline <- TRUE
    } else if (is.null(lav_opts$baseline)) {
        lav_opts$baseline <- FALSE
    }

    clusters <- unique(cluster_idx)
    col_names <- c("cluster", "n_j", fit_measures, "note")
    results <- as.data.frame(
        matrix(
            NA,
            nrow = length(clusters),
            ncol = length(col_names),
            dimnames = list(NULL, col_names)
        )
    )

    # 4. Base Parameter Table Cleaning
    pta <- lavaan::partable(fit)
    pta_within <- pta[pta$level == 1, ]

    # Always free the item intercepts (MCFA sets them to 0 at the within level)
    int_idx <- which(pta_within$op == "~1" & pta_within$lhs %in% vars)
    if (length(int_idx) > 0) {
        pta_within$free[int_idx] <- 1
        pta_within$ustart[int_idx] <- NA
    }

    # 5. Apply Constraint Logic
    run_do_fit <- TRUE

    if (constraint == "none") {
        # Configural: Strip everything, let lavaan freely estimate the model
        pta_within$est <- NULL
        pta_within$start <- NULL
        pta_within$se <- NULL
    } else if (constraint == "loadings") {
        # Metric: Fix loadings to MCFA estimates
        load_idx <- which(pta_within$op == "=~")
        pta_within$free[load_idx] <- 0
        pta_within$ustart[load_idx] <- pta_within$est[load_idx]

        # Mathematical Necessity: Free factor variances/covariances.
        # Since the scale is completely fixed by the MCFA loadings, the local factor variances MUST be freed.
        lv_cov_idx <- which(
            pta_within$op == "~~" & pta_within$lhs %in% lv_names
        )
        pta_within$free[lv_cov_idx] <- 1
        pta_within$ustart[lv_cov_idx] <- NA

        pta_within$est <- NULL
        pta_within$start <- NULL
        pta_within$se <- NULL
    } else if (constraint == "all") {
        # Implied MCFA fit: Keep estimates, evaluate without fitting
        pta_within$start <- pta_within$est
        run_do_fit <- FALSE
    }

    # Re-index free parameters sequentially
    free_idx <- which(pta_within$free > 0)
    pta_within$free[free_idx] <- seq_along(free_idx)

    # Strip multilevel artifacts
    pta_within$level <- 1
    pta_within$block <- 1
    pta_within$group <- 1

    # 6. Loop over clusters
    for (i in seq_along(clusters)) {
        cl <- clusters[i]
        data_j <- data[which(cluster_idx == cl), vars, drop = FALSE]
        n_j <- nrow(data_j)

        if (n_j <= P) {
            results[i, c("cluster", "n_j", "note")] <- list(cl, n_j, "n_j <= P")
            next
        }

        # --- Intercept Injection (Only needed if do.fit = FALSE) ---
        if (!run_do_fit) {
            h1_args <- list(
                model = pta_within,
                data = data_j,
                h1 = TRUE,
                do.fit = FALSE,
                missing = lav_opts$missing,
                estimator = lav_opts$estimator
            )
            h1_fit <- try(do.call(lavaan::lavaan, h1_args), silent = TRUE)

            if (inherits(h1_fit, "try-error")) {
                results[i, c("cluster", "n_j", "note")] <- list(
                    cl,
                    n_j,
                    "H1 fit failed"
                )
                next
            }

            if (length(int_idx) > 0) {
                em_means <- lavaan::lavInspect(h1_fit, "sampstat")$mean
                pta_within$start[int_idx] <- em_means[pta_within$lhs[int_idx]]
            }
        }

        # --- Evaluate the Local Cluster Fit ---
        # Start with lav_opts as the base to prevent duplicated arguments
        cluster_args <- lav_opts

        # Overwrite explicitly required parameters
        cluster_args$model <- pta_within
        cluster_args$data <- data_j
        cluster_args$do.fit <- run_do_fit
        cluster_args$optim.force.converged <- TRUE
        cluster_args$se <- "none" # Speed optimization

        cluster_fit <- try(do.call(lavaan::lavaan, cluster_args), silent = TRUE)

        if (inherits(cluster_fit, "try-error")) {
            results[i, c("cluster", "n_j", "note")] <- list(
                cl,
                n_j,
                "Fit failed"
            )
            next
        }

        # --- Extract Statistics Dynamically ---
        fm <- try(lavaan::fitMeasures(cluster_fit, fit_measures), silent = TRUE)

        if (inherits(fm, "try-error")) {
            results[i, c("cluster", "n_j", "note")] <- list(
                cl,
                n_j,
                "fitMeasures failed"
            )
            next
        }

        fm_mapped <- fm[fit_measures]
        results[i, c("cluster", "n_j")] <- list(cl, n_j)
        results[i, fit_measures] <- as.list(round(fm_mapped, 4))
    }

    return(results)
}
