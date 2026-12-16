## Research only. From the package root:
##   Rscript data-raw/sim_res_mlm_yuan.R smoke
##   MLM_CORES=32 Rscript data-raw/sim_res_mlm_yuan.R pilot
##   MLM_CORES=32 Rscript data-raw/sim_res_mlm_yuan.R production
## See sim_res_mlm_yuan.md for estimands and output.
##
## Yuan 2017 is a separate local Wishart MLM arm. It does not enter the
## legacy pool, corrected RMSEA, or any of the normal-likelihood arms.
if (!file.exists("DESCRIPTION")) stop("Run from the package root.")
source("data-raw/yuan-gaussian-design.R", local = TRUE)

mlm_model <- "f1 =~ y1 + y2 + y3 + y4
              f2 =~ y5 + y6 + y7 + y8"
mlm_design <- expand.grid(n = c(20L, 50L, 500L),
                          distribution = c("gaussian", "t10"),
                          stringsAsFactors = FALSE)
mlm_prefixes <- c(1L, 10L, 50L)
mlm_methods <- c("SB", "Swain", "Yuan", "ML", "Bartlett", "MLMVS")
mlm_alpha <- .05
mlm_df <- 19
mlm_cov <- local({
  lambda <- yuan_gaussian_loadings(2L)
  S <- lambda %*% yuan_gaussian_factor_cov(2L) %*% t(lambda) + diag(.50, 8L)
  dimnames(S) <- list(paste0("y", 1:8), paste0("y", 1:8))
  S
})
mlm_root <- chol(mlm_cov)
mlm_generate <- function(n, distribution) {
  x <- matrix(stats::rnorm(n * 8L), n) %*% mlm_root
  if (distribution == "t10") x <- x * sqrt(8 / stats::rchisq(n, 10))
  as.data.frame(x)
}

mlm_fit <- function(data, estimator = "ML", ...) {
  args <- list(model = mlm_model, data = data, estimator = estimator,
               likelihood = "normal", missing = "listwise", meanstructure = FALSE,
               mimic = "lavaan", se = "none", baseline = FALSE)
  if (estimator == "ML") {
    args <- c(args, list(test = "standard", information = "expected", h1.information = "structured",
                        observed.information = c("hessian", "h1")))
  }
  do.call(lavaan::cfa, c(args, list(...)))
}

mlm_scalar <- function(x) if (is.numeric(x) && length(x) == 1L) {
  as.numeric(x)
} else NA_real_

mlm_local <- function(data) {
  warnings <- character()
  error <- ""
  attempt <- function(expr, stage) {
    tryCatch(withCallingHandlers(expr, warning = function(w) {
      warnings <<- c(warnings, paste0(stage, ": ", conditionMessage(w)))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      error <<- c(error, paste0(stage, ": ", conditionMessage(e)))
      NULL
    })
  }
  fit <- attempt(mlm_fit(data), "ML fit")
  converged <- !is.null(fit) && isTRUE(lavaan::lavInspect(fit, "converged"))
  admissible <- converged && isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))
  raw <- if (converged) lavaan::lavInspect(fit, "test")[["standard"]] else NULL
  robust <- if (converged) attempt(mlm_retest(fit), "SB/MLMVS retest") else NULL
  if (converged && is.null(robust[["satorra.bentler"]])) {
    ## If the secondary calculation errors, try just SB on the same estimates.
    robust <- attempt(mlm_retest(fit, "satorra.bentler"), "SB-only retest")
  }
  sb <- robust[["satorra.bentler"]]
  vs <- robust[["mean.var.adjusted"]]
  c <- mlm_scalar(sb$scaling.factor)
  raw_T <- mlm_scalar(raw$stat)
  sb_T <- mlm_scalar(sb$stat)
  has_ml <- isTRUE(raw$df == mlm_df && is.finite(raw_T) && raw_T >= 0)
  has_sb <- has_ml && isTRUE(sb$df == mlm_df && is.finite(sb_T) && sb_T >= 0 &&
    is.finite(c) && c > 0 && identical(sb$scaled.test, "standard") &&
    abs(sb_T * c - raw_T) <= 1e-6 * max(1, raw_T))
  m1 <- mlm_scalar(vs$trace.UGamma)
  m2 <- mlm_scalar(vs$trace.UGamma2)
  vs_c <- mlm_scalar(vs$scaling.factor)
  vs_df <- mlm_scalar(vs$df)
  vs_T <- mlm_scalar(vs$stat)
  close <- function(x, y) isTRUE(abs(x - y) <= 1e-6 * max(1, abs(y)))
  has_vs <- has_ml && isTRUE(is.finite(m1) && m1 > 0 && is.finite(m2) && m2 > 0 &&
    is.finite(vs_T) && vs_T >= 0 && is.finite(vs_df) && vs_df > 0 &&
    is.finite(vs_c) && vs_c > 0 && identical(vs$scaled.test, "standard") &&
    close(vs_c, m2 / m1) && close(vs_df, m1^2 / m2) && close(vs_T, raw_T / vs_c))
  list(converged = converged, admissible = admissible, has_ml = has_ml,
       has_sb = has_sb, has_vs = has_vs, ML = raw_T, SB = sb_T,
       scale = c, m1 = m1, m2 = m2, warnings = paste(unique(warnings), collapse = " | "),
       error = paste(error[nzchar(error)], collapse = " | "))
}

mlm_retest <- function(fit, tests = c("satorra.bentler", "mean.var.adjusted")) {
  lavaan::lavTest(fit, test = tests, drop_list_single = FALSE)
}

mlm_factors <- function(n) {
  c(Swain = clustinvar:::.swain_correction_factor(mlm_df, n, 8L),
    Yuan = clustinvar:::.yuan2005_correction_factor(mlm_df, n, 8L, 2L),
    Bartlett = clustinvar:::.bartlett_correction_factor(mlm_df, n, 8L, 2L))
}

## Yuan, Yang & Jiang (2017) e20 arm. This is a separate public
## cluster_fit() call per replication: one preliminary reference fit and one
## independent local Wishart MLM fit per cluster. It must not change the
## archived normal-likelihood SB/Swain/Yuan 2005/ML/Bartlett/MLMVS arms.
mlm_yuan2017 <- function(data) {
  combined <- do.call(rbind, lapply(seq_along(data), function(i) {
    cbind(data[[i]], cluster = i)
  }))
  fit <- tryCatch(
    clustinvar::cluster_fit(
      combined, cluster = "cluster", model = mlm_model,
      estimator = "MLM", likelihood = "wishart", missing = "listwise",
      information = "expected", h1.information = "structured",
      constraint = "none", meanstructure = FALSE, adjust = "none",
      small_sample_correction = "yuan2017", warn = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(data.frame(
      cluster = seq_along(data), Yuan2017 = NA_real_, Yuan2017_p = NA_real_,
      Yuan2017_factor = NA_real_, SB_wishart = NA_real_,
      Yuan2017_available = FALSE, Yuan2017_issue = "cluster_fit failed",
      Yuan2017_extrapolation = ""
    ))
  }
  records <- attr(fit, "yuan2017_records")
  if (is.null(records)) records <- rep(list(NULL), nrow(fit))
  records <- records[as.character(fit$cluster)]
  ## cluster_fit() returns integer cluster labels for this fixture.
  ids <- as.integer(as.character(fit$cluster))
  out <- data.frame(
    cluster = ids,
    Yuan2017 = fit$chisq.scaled.yuan2017,
    Yuan2017_p = fit$pvalue.scaled.yuan2017,
    Yuan2017_factor = fit$c.yuan2017,
    SB_wishart = fit$chisq.scaled,
    Yuan2017_available = is.finite(fit$chisq.scaled.yuan2017),
    Yuan2017_issue = vapply(records, function(r) {
      if (is.null(r) || is.null(r$issue)) "no verified cluster fit" else r$issue
    }, character(1)),
    Yuan2017_extrapolation = vapply(records, function(r) {
      if (is.null(r) || is.null(r$extrapolation)) "" else r$extrapolation
    }, character(1))
  )
  out[order(out$cluster), ]
}

mlm_attach_yuan2017 <- function(local, y17) {
  idx <- match(local$cluster, y17$cluster)
  for (nm in c("Yuan2017", "Yuan2017_p", "Yuan2017_factor", "SB_wishart",
                "Yuan2017_available", "Yuan2017_issue", "Yuan2017_extrapolation")) {
    local[[nm]] <- y17[[nm]][idx]
  }
  local$Yuan2017_available[is.na(local$Yuan2017_available)] <- FALSE
  local$Yuan2017_issue[is.na(local$Yuan2017_issue)] <- "cluster omitted from cluster_fit"
  local$usable_yuan2017 <- local$usable & local$Yuan2017_available
  local
}

## Yuan, Tian & Yanagihara (2015) arm. Same Wishart MLM fits as Yuan 2017, but
## the package's heuristic scaled extension: a closed-form factor applied to the
## mean-scaled SB statistic. Like Yuan 2017 it is local only and never pooled.
mlm_yuan2015 <- function(data) {
  combined <- do.call(rbind, lapply(seq_along(data), function(i) {
    cbind(data[[i]], cluster = i)
  }))
  fit <- tryCatch(
    suppressWarnings(clustinvar::cluster_fit(
      combined, cluster = "cluster", model = mlm_model,
      estimator = "MLM", likelihood = "wishart", missing = "listwise",
      information = "expected", h1.information = "structured",
      constraint = "none", meanstructure = FALSE, adjust = "none",
      small_sample_correction = "yuan2015", warn = FALSE
    )),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(data.frame(
      cluster = seq_along(data), Yuan2015 = NA_real_, Yuan2015_p = NA_real_,
      Yuan2015_factor = NA_real_, Yuan2015_available = FALSE,
      Yuan2015_issue = "cluster_fit failed"
    ))
  }
  records <- attr(fit, "yuan2015_records")
  if (is.null(records)) records <- rep(list(NULL), nrow(fit))
  records <- records[as.character(fit$cluster)]
  out <- data.frame(
    cluster = as.integer(as.character(fit$cluster)),
    Yuan2015 = fit$chisq.scaled.yuan2015,
    Yuan2015_p = fit$pvalue.scaled.yuan2015,
    Yuan2015_factor = fit$c.yuan2015,
    Yuan2015_available = is.finite(fit$chisq.scaled.yuan2015),
    Yuan2015_issue = vapply(records, function(r) {
      if (is.null(r) || is.null(r$issue)) "no verified cluster fit" else r$issue
    }, character(1)),
    stringsAsFactors = FALSE
  )
  unavailable <- !out$Yuan2015_available & !nzchar(out$Yuan2015_issue)
  out$Yuan2015_issue[unavailable] <- "non-finite corrected statistic"
  out[order(out$cluster), ]
}

mlm_attach_yuan2015 <- function(local, y15) {
  idx <- match(local$cluster, y15$cluster)
  for (nm in c("Yuan2015", "Yuan2015_p", "Yuan2015_factor",
               "Yuan2015_available", "Yuan2015_issue")) {
    local[[nm]] <- y15[[nm]][idx]
  }
  local$Yuan2015_available[is.na(local$Yuan2015_available)] <- FALSE
  local$Yuan2015_issue[is.na(local$Yuan2015_issue)] <- "cluster omitted from cluster_fit"
  local$usable_yuan2015 <- local$usable & local$Yuan2015_available
  local
}

mlm_pool <- function(local, ids = mlm_prefixes) {
  ## MLMVS uses the SB cohort's subset with validated moments, reported
  ## separately if its availability differs. It cannot change the SB cohort.
  do.call(rbind, lapply(ids, function(J) {
    x <- local[seq_len(J), ]
    d <- length(mlm_methods)
    z <- x[x$usable, ]
    v <- z[z$has_vs, ]
    k <- nrow(z)
    k_vs <- nrow(v)
    stat <- df <- stats::setNames(rep(NA_real_, d), mlm_methods)
    if (k) {
      df[names(df) != "MLMVS"] <- k * mlm_df
      stat[1:5] <- c(colSums(z[c("SB", "Swain", "Yuan")] * z$scale) / mean(z$scale),
                     sum(z$ML), sum(z$Bartlett * z$scale) / mean(z$scale))
    }
    if (k_vs) {
      m1 <- sum(v$m1)
      m2 <- sum(v$m2)
      df["MLMVS"] <- m1^2 / m2
      stat["MLMVS"] <- sum(v$ML) / (m2 / m1)
    }
    data.frame(J = J, n_converged = sum(x$converged),
               n_admissible = sum(x$admissible), n_valid_ml = sum(x$has_ml),
               n_valid_sb = sum(x$has_sb), n_admissible_sb = sum(x$admissible & x$has_sb),
               k = ifelse(mlm_methods == "MLMVS", k_vs, k), method = mlm_methods,
               stat = unname(stat), df = unname(df),
               p = stats::pchisq(stat, df, lower.tail = FALSE), row.names = NULL)
  }))
}

mlm_replicate <- function(n, distribution, rep, rng, yuan2017 = TRUE, yuan2015 = TRUE) {
  assign(".Random.seed", rng, envir = .GlobalEnv)
  data <- lapply(seq_len(max(mlm_prefixes)), function(i) mlm_generate(n, distribution))
  records <- lapply(data, mlm_local)
  local <- as.data.frame(lapply(records[[1L]], function(x) vector(typeof(x), length(records))))
  for (nm in names(local)) local[[nm]] <- vapply(records, `[[`, records[[1L]][[nm]], nm)
  factors <- mlm_factors(n)
  local$usable <- local$admissible & local$has_sb & all(is.finite(factors) & factors > 0)
  for (nm in names(factors)) local[[nm]] <- local$SB * factors[[nm]]
  local$rep <- rep
  local$cluster <- seq_along(records)
  if (yuan2017) local <- mlm_attach_yuan2017(local, mlm_yuan2017(data))
  if (yuan2015) local <- mlm_attach_yuan2015(local, mlm_yuan2015(data))
  pools <- mlm_pool(local)
  pools$rep <- rep
  list(local = local, pools = pools)
}

## Ratio estimate and replication-level MCSE for a conditional rate. Each
## replication contributes a numerator count and its usable denominator.
mlm_rate <- function(y, k) {
  p <- if (sum(k)) sum(y) / sum(k) else NA_real_
  c(rate = p, mcse = stats::sd(y - p * k) / (sqrt(length(k)) * mean(k)))
}

mlm_moments <- function(stat, df) {
  ok <- is.finite(stat) & is.finite(df)
  stat <- stat[ok]
  df <- df[ok]
  probs <- c(.50, .90, .95, .99)
  z <- (stat - df) / sqrt(2 * df)
  ## Compare standardized observations to the exact reference mixture for
  ## the observed df, not to a normal approximation for small prefixes.
  ref <- if (!length(df)) rep(NA_real_, length(probs)) else {
    bounds <- lapply(c(min(df), max(df)), function(d) (stats::qchisq(probs, d) - d) / sqrt(2 * d))
    vapply(seq_along(probs), function(i) {
      a <- min(bounds[[1L]][i], bounds[[2L]][i]) - 1
      b <- max(bounds[[1L]][i], bounds[[2L]][i]) + 1
      stats::uniroot(function(x) mean(stats::pchisq(x * sqrt(2 * df) + df, df)) - probs[i],
                     c(a, b), extendInt = "upX", tol = 1e-8)$root
    }, numeric(1))
  }
  q <- function(x) unname(stats::quantile(x, probs, na.rm = TRUE))
  setNames(c(mean(df), mean(stat / df), mean(z), stats::var(z), q(z), ref,
             q(stats::pchisq(stat, df))),
           c("mean_df", "mean_T_over_df", "mean_z", "var_z", paste0("z", probs * 100),
             paste0("ref_z", probs * 100), paste0("pit", probs * 100)))
}

mlm_summarize <- function(local, pools, reps) {
  bind <- function(x) do.call(rbind, x)
  ## Each data frame passed below has one row per attempted replication per
  ## method and J. No-fit and incomplete replications are not silently dropped.
  availability <- bind(lapply(split(pools[pools$method == "SB", ], pools$J[pools$method == "SB"]),
                              function(x) {
    data.frame(J = x$J[1L], reps = nrow(x), attempted_clusters = sum(x$J),
               converged_clusters = sum(x$n_converged), admissible_clusters = sum(x$n_admissible),
               valid_ml_clusters = sum(x$n_valid_ml), valid_sb_clusters = sum(x$n_valid_sb),
               admissible_sb_clusters = sum(x$n_admissible_sb), common_clusters = sum(x$k),
               any_reps = sum(x$k > 0), full_reps = sum(x$k == x$J),
               min_k = min(x$k), median_k = stats::median(x$k), max_k = max(x$k))
  }))
  groups <- split(pools, list(pools$J, pools$method), drop = TRUE)
  rates <- bind(lapply(groups, function(x) bind(lapply(c("available", "full"), function(cohort) {
    use <- is.finite(x$p) & if (cohort == "full") x$k == x$J else TRUE
    reject <- use & x$p < mlm_alpha
    data.frame(J = x$J[1L], method = x$method[1L], cohort = cohort,
               reps = reps, usable_reps = sum(use), used_clusters = sum(x$k[use]),
               rejections = sum(reject), as.list(mlm_rate(reject, use)),
               as.list(mlm_moments(x$stat[use], x$df[use])))
  }))))
  pairs <- list(c("Swain", "SB"), c("Yuan", "SB"), c("Yuan", "Swain"))
  paired <- bind(lapply(mlm_prefixes, function(J) bind(lapply(pairs, function(pair) {
    a <- pools[pools$J == J & pools$method == pair[1L], ]
    b <- pools[pools$J == J & pools$method == pair[2L], ]
    stopifnot(identical(a$rep, b$rep), identical(a$k, b$k))
    bind(lapply(c("available", "full"), function(cohort) {
      use <- is.finite(a$p) & is.finite(b$p) & if (cohort == "full") a$k == J else TRUE
      ra <- use & a$p < mlm_alpha
      rb <- use & b$p < mlm_alpha
      effect <- mlm_rate(ra - rb, use)
      data.frame(J = J, cohort = cohort, a = pair[1L], b = pair[2L],
                 usable_reps = sum(use), a_only = sum(ra & !rb), b_only = sum(rb & !ra),
                 difference = effect[["rate"]], mcse = effect[["mcse"]])
    }))
  }))))
  use <- local$usable
  group_sum <- function(x) tabulate(local$rep[x], nbins = reps)
  denom <- group_sum(use)
  rej <- lapply(setdiff(mlm_methods, "MLMVS"), function(nm) {
    use & (stats::pchisq(local[[nm]], mlm_df, lower.tail = FALSE) < mlm_alpha)
  })
  names(rej) <- setdiff(mlm_methods, "MLMVS")
  local_rates <- bind(lapply(names(rej), function(nm) {
    t <- local[[nm]][use]
    data.frame(method = nm, reps = reps, attempted_clusters = nrow(local),
               usable_clusters = sum(denom), rejections = sum(rej[[nm]]),
               as.list(mlm_rate(group_sum(rej[[nm]]), denom)),
               as.list(mlm_moments(t, rep(mlm_df, length(t)))))
  }))
  local_paired <- bind(lapply(pairs, function(pair) {
    a <- rej[[pair[1L]]]
    b <- rej[[pair[2L]]]
    effect <- mlm_rate(group_sum(a) - group_sum(b), denom)
    data.frame(a = pair[1L], b = pair[2L], usable_clusters = sum(denom),
               a_only = sum(a & !b), b_only = sum(b & !a),
               difference = effect[["rate"]], mcse = effect[["mcse"]])
  }))
  ## Yuan 2017 is local only: it never enters mlm_pool() and uses its own
  ## availability cohort. Pair it with the archived SB and Swain indicators on
  ## that same cohort, not with the legacy pool cohort. SB_wishart is the
  ## Wishart-scaled SB statistic from the same fit, so the Yuan2017-vs-SB_wishart
  ## contrast isolates e20 from the N versus N - 1 likelihood convention.
  y17_cols <- c("Yuan2017", "SB_wishart", "usable_yuan2017", "Yuan2017_available",
                "Yuan2017_issue", "Yuan2015", "usable_yuan2015",
                "Yuan2015_available", "Yuan2015_issue")
  if (!all(y17_cols %in% names(local))) {
    stop("`local` lacks the Yuan 2017 or Yuan 2015 columns; replicate with ",
         "`yuan2017 = TRUE` and `yuan2015 = TRUE`.", call. = FALSE)
  }
  use_y17 <- local$usable_yuan2017
  denom_y17 <- group_sum(use_y17)
  rej_y17 <- use_y17 & (stats::pchisq(local$Yuan2017, mlm_df, lower.tail = FALSE) < mlm_alpha)
  rej_sb_wishart <- use_y17 &
    (stats::pchisq(local$SB_wishart, mlm_df, lower.tail = FALSE) < mlm_alpha)
  rej[["Yuan2017"]] <- rej_y17
  rej[["SB_wishart"]] <- rej_sb_wishart
  local_rates <- rbind(
    local_rates,
    data.frame(
      method = "Yuan2017", reps = reps, attempted_clusters = nrow(local),
      usable_clusters = sum(denom_y17), rejections = sum(rej_y17),
      as.list(mlm_rate(group_sum(rej_y17), denom_y17)),
      as.list(mlm_moments(local$Yuan2017[use_y17], rep(mlm_df, sum(use_y17))))
    ),
    data.frame(
      method = "SB_wishart", reps = reps, attempted_clusters = nrow(local),
      usable_clusters = sum(denom_y17), rejections = sum(rej_sb_wishart),
      as.list(mlm_rate(group_sum(rej_sb_wishart), denom_y17)),
      as.list(mlm_moments(local$SB_wishart[use_y17], rep(mlm_df, sum(use_y17))))
    )
  )
  local_pairs_y17 <- list(c("Yuan2017", "SB_wishart"),
                          c("Yuan2017", "SB"), c("Yuan2017", "Swain"))
  local_paired <- rbind(local_paired, bind(lapply(local_pairs_y17, function(pair) {
    a <- rej[[pair[1L]]] & use_y17
    b <- rej[[pair[2L]]] & use_y17
    effect <- mlm_rate(group_sum(a) - group_sum(b), denom_y17)
    data.frame(a = pair[1L], b = pair[2L], usable_clusters = sum(denom_y17),
               a_only = sum(a & !b), b_only = sum(b & !a),
               difference = effect[["rate"]], mcse = effect[["mcse"]])
  })))
  prefix_availability <- function(flag, issue) bind(lapply(mlm_prefixes, function(J) {
    ## Cluster IDs are seq_along(records), so a prefix is cluster <= J.
    x <- local[local$cluster <= J, ]
    avail <- x[[flag]]
    matched <- x$usable & avail
    reasons <- table(x[[issue]][!avail])
    data.frame(J = J, attempted_clusters = nrow(x),
               available_clusters = sum(avail), matched_clusters = sum(matched),
               unavailable_clusters = sum(!avail),
               top_reason = if (length(reasons)) names(reasons)[which.max(reasons)] else "")
  }))
  yuan2017_availability <- prefix_availability("Yuan2017_available", "Yuan2017_issue")
  ## Yuan 2015 is the heuristic scaled extension on the same Wishart fits. Its
  ## rates use its own cohort. Head-to-head contrasts with Yuan 2017 use the
  ## common cohort, so the two corrections are scored on identical clusters.
  use_y15 <- local$usable_yuan2015
  denom_y15 <- group_sum(use_y15)
  rej_y15 <- use_y15 & (stats::pchisq(local$Yuan2015, mlm_df, lower.tail = FALSE) < mlm_alpha)
  rej[["Yuan2015"]] <- rej_y15
  local_rates <- rbind(
    local_rates,
    data.frame(
      method = "Yuan2015", reps = reps, attempted_clusters = nrow(local),
      usable_clusters = sum(denom_y15), rejections = sum(rej_y15),
      as.list(mlm_rate(group_sum(rej_y15), denom_y15)),
      as.list(mlm_moments(local$Yuan2015[use_y15], rep(mlm_df, sum(use_y15))))
    )
  )
  common <- use_y15 & use_y17
  denom_common <- group_sum(common)
  local_pairs_y15 <- list(c("Yuan2015", "Yuan2017"), c("Yuan2015", "SB_wishart"),
                          c("Yuan2015", "SB"), c("Yuan2015", "Swain"))
  local_paired <- rbind(local_paired, bind(lapply(local_pairs_y15, function(pair) {
    a <- rej[[pair[1L]]] & common
    b <- rej[[pair[2L]]] & common
    effect <- mlm_rate(group_sum(a) - group_sum(b), denom_common)
    data.frame(a = pair[1L], b = pair[2L], usable_clusters = sum(denom_common),
               a_only = sum(a & !b), b_only = sum(b & !a),
               difference = effect[["rate"]], mcse = effect[["mcse"]])
  })))
  yuan2015_availability <- prefix_availability("Yuan2015_available", "Yuan2015_issue")
  z <- local[use, "scale"]
  scales <- data.frame(mean = mean(z), sd = stats::sd(z),
                       as.list(stats::quantile(z, c(.05, .50, .95))), check.names = FALSE)
  list(availability = availability, rates = rates, paired = paired,
       local_rates = local_rates, local_paired = local_paired, scales = scales,
       yuan2017_availability = yuan2017_availability,
       yuan2015_availability = yuan2015_availability)
}

mlm_smoke <- function() {
  same <- function(x, y, tol = 2e-5) stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = tol)))
  stopifnot(utils::packageVersion("lavaan") >= "0.7-3")
  pop <- lavaan::cfa(mlm_model, sample.cov = mlm_cov, sample.nobs = 1000L,
                    sample.cov.rescale = FALSE, meanstructure = FALSE, se = "none")
  stopifnot(lavaan::lavInspect(pop, "converged"))
  same(as.numeric(lavaan::fitted(pop)$cov), as.numeric(mlm_cov), 1e-6)
  for (distribution in mlm_design$distribution[!duplicated(mlm_design$distribution)]) {
    set.seed(374)
    same(stats::cov(mlm_generate(200000L, distribution)), mlm_cov, .015)
    blocks <- lapply(c(20L, 50L, 500L), mlm_generate, distribution = distribution)
    for (x in blocks) {
      fit <- suppressWarnings(mlm_fit(x))
      opts <- lavaan::lavInspect(fit, "options")
      stopifnot(identical(opts$information, rep("expected", 2L)),
                identical(opts$h1.information, rep("structured", 2L)),
                !opts$meanstructure, identical(opts$likelihood, "normal"),
                identical(opts$missing, "listwise"))
      for (est in c("MLM", "MLMVS")) {
        ref <- suppressWarnings(mlm_fit(x, est))
        same(lavaan::coef(fit), lavaan::coef(ref))
        ref_opts <- lavaan::lavInspect(ref, "options")
        settings <- c("information", "observed.information", "h1.information",
                      "gamma.n.minus.one", "gamma.unbiased")
        stopifnot(identical(opts[settings], ref_opts[settings]))
        old <- lavaan::lavInspect(ref, "test")
        new <- suppressWarnings(mlm_retest(fit))
        for (test in names(old)) {
          fields <- intersect(names(old[[test]]),
                              c("stat", "df", "pvalue", "trace.UGamma", "trace.UGamma2", "scaling.factor"))
          for (nm in fields) same(new[[test]][[nm]], old[[test]][[nm]])
        }
      }
    }
    dat <- do.call(rbind, lapply(1:3, function(i) transform(blocks[[i]], cluster = i)))
    local <- do.call(rbind, lapply(blocks, function(x) {
      z <- as.data.frame(mlm_local(x))
      factors <- mlm_factors(nrow(x))
      stopifnot(z$has_sb, z$has_vs, factors["Bartlett"] < factors["Yuan"],
                factors["Yuan"] < factors["Swain"], factors["Swain"] < 1)
      z$usable <- z$admissible
      for (nm in names(factors)) z[[nm]] <- z$SB * factors[[nm]]
      z
    }))
    ## The smoke pooling fixture uses all structurally admissible blocks.
    dat <- dat[dat$cluster %in% which(local$usable), ]
    stopifnot(length(unique(dat$cluster)) >= 2L)
    p <- mlm_pool(local, ids = c(1L, 3L))
    package_fit <- suppressWarnings(clustinvar::cluster_fit(
      dat, cluster = "cluster", model = mlm_model, likelihood = "normal",
      estimator = "MLM", meanstructure = FALSE, adjust = NULL, swain_correction = TRUE))
    options <- list(SB = list(fit = package_fit, col = "chisq.scaled", swain = FALSE),
                    Swain = list(fit = package_fit, col = "chisq.scaled", swain = TRUE),
                    Yuan = list(fit = clustinvar:::.with_yuan2005_correction(package_fit, k = 2L),
                                col = "chisq.scaled.yuan2005", swain = FALSE))
    for (nm in names(options)) {
      z <- options[[nm]]
      ref <- clustinvar::pool_cluster_chisq(z$fit, chisq_col = z$col, use_swain = z$swain)
      target <- p[p$J == 3L & p$method == nm, ]
      same(ref[[attr(ref, "chisq_col")]], target$stat)
      same(ref$df, target$df)
      same(ref$p.value, target$p)
    }
    direct <- mlm_fit(dat, "MLMVS", group = "cluster")
    vs <- lavaan::lavInspect(direct, "test")[["mean.var.adjusted"]]
    target <- p[p$J == 3L & p$method == "MLMVS", ]
    same(c(vs$stat, vs$df, vs$pvalue), c(target$stat, target$df, target$p))
    same(c(vs$trace.UGamma, vs$trace.UGamma2),
         c(sum(local$m1[local$usable]), sum(local$m2[local$usable])))
    vs_fit <- clustinvar::cluster_fit(dat, cluster = "cluster", model = mlm_model,
                                     estimator = "MLMVS", likelihood = "normal",
                                     meanstructure = FALSE, swain_correction = FALSE)
    pooled <- clustinvar::pool_cluster_chisq(vs_fit, pooling = "satterthwaite", use_swain = FALSE)
    same(c(pooled$chisq.scaled, pooled$df, pooled$p.value), c(target$stat, target$df, target$p))
    ## Yuan 2017 is a separate local Wishart MLM arm. It must reproduce its
    ## own factor and nominal tail, and it must leave the legacy arms alone.
    y17 <- clustinvar::cluster_fit(
      dat, cluster = "cluster", model = mlm_model, estimator = "MLM",
      likelihood = "wishart", missing = "listwise", information = "expected",
      h1.information = "structured", constraint = "none", meanstructure = FALSE,
      adjust = "none", small_sample_correction = "yuan2017", warn = FALSE)
    stopifnot(all(is.finite(y17$chisq.scaled.yuan2017)),
              all(is.finite(y17$pvalue.scaled.yuan2017)),
              all(is.finite(y17$c.yuan2017)))
    same(y17$chisq.scaled.yuan2017, y17$c.yuan2017 * y17$chisq.scaled)
    same(y17$pvalue.scaled.yuan2017,
         stats::pchisq(y17$chisq.scaled.yuan2017, y17$df.scaled, lower.tail = FALSE))
    y17_records <- attr(y17, "yuan2017_records")
    stopifnot(all(vapply(y17_records, function(r) identical(r$issue, ""), logical(1))))
    ## The arm helper retains the Wishart SB statistic from the same fit, so
    ## on available clusters the corrected statistic equals the factor times
    ## SB_wishart, and every unavailable cluster carries a reason.
    y17_arm <- mlm_yuan2017(blocks)
    ok <- y17_arm$Yuan2017_available
    stopifnot(any(ok))
    same(y17_arm$Yuan2017[ok],
         y17_arm$Yuan2017_factor[ok] * y17_arm$SB_wishart[ok])
    stopifnot(all(is.finite(y17_arm$SB_wishart[ok])),
              all(y17_arm$Yuan2017_issue[!ok] != ""))
    ## Yuan 2015 is computed from the same Wishart fit: its SB statistic must
    ## match the Yuan 2017 fit, and its corrected statistic is factor * SB.
    y15 <- suppressWarnings(clustinvar::cluster_fit(
      dat, cluster = "cluster", model = mlm_model, estimator = "MLM",
      likelihood = "wishart", missing = "listwise", information = "expected",
      h1.information = "structured", constraint = "none", meanstructure = FALSE,
      adjust = "none", small_sample_correction = "yuan2015", warn = FALSE))
    stopifnot(any(is.finite(y15$chisq.scaled.yuan2015)))
    same(y15$chisq.scaled.yuan2015, y15$c.yuan2015 * y15$chisq.scaled)
    same(y15$chisq.scaled, y17$chisq.scaled)
    y15_arm <- mlm_yuan2015(blocks)
    ok15 <- y15_arm$Yuan2015_available
    stopifnot(any(ok15), all(y15_arm$Yuan2015_issue[!ok15] != ""))
    sb17 <- y17_arm$SB_wishart[match(y15_arm$cluster, y17_arm$cluster)]
    same(y15_arm$Yuan2015[ok15], y15_arm$Yuan2015_factor[ok15] * sb17[ok15])
    wrong <- clustinvar::cluster_fit(
      dat, cluster = "cluster", model = mlm_model, estimator = "MLM",
      likelihood = "normal", missing = "listwise", information = "expected",
      h1.information = "structured", constraint = "none", meanstructure = FALSE,
      adjust = "none", small_sample_correction = "yuan2017", warn = FALSE)
    stopifnot(all(is.na(wrong$chisq.scaled.yuan2017)),
              all(grepl("Yuan 2017 unavailable", wrong$note)))
    rng_state <- .Random.seed
    no_y17 <- mlm_replicate(nrow(blocks[[1L]]), distribution, 1L, rng_state,
                            yuan2017 = FALSE, yuan2015 = FALSE)
    with_y17 <- mlm_replicate(nrow(blocks[[1L]]), distribution, 1L, rng_state,
                              yuan2017 = TRUE, yuan2015 = TRUE)
    legacy <- c("ML", "SB", "Swain", "Yuan", "Bartlett", "MLMVS")
    stopifnot(all(vapply(legacy, function(nm) {
      identical(no_y17$local[[nm]], with_y17$local[[nm]])
    }, logical(1))),
      identical(no_y17$pools, with_y17$pools),
      all(is.finite(with_y17$local$Yuan2017) == with_y17$local$Yuan2017_available))
    ## mlm_summarize must stack availability across replications and keep
    ## every Yuan 2017 contrast on one availability cohort.
    sm <- mlm_summarize(with_y17$local, with_y17$pools, reps = 1L)
    k_y17 <- sum(with_y17$local$usable_yuan2017)
    stopifnot(k_y17 > 0L,
              identical(as.integer(sm$yuan2017_availability$attempted_clusters),
                        as.integer(mlm_prefixes)),
              nrow(sm$local_rates[
                sm$local_rates$method %in% c("Yuan2017", "SB_wishart"), ]) == 2L,
              all(sm$local_rates$usable_clusters[
                sm$local_rates$method %in% c("Yuan2017", "SB_wishart")] == k_y17))
    y17_pairs <- sm$local_paired[sm$local_paired$a == "Yuan2017", ]
    stopifnot(nrow(y17_pairs) == 3L,
              identical(sort(y17_pairs$b), sort(c("SB_wishart", "SB", "Swain"))),
              all(y17_pairs$usable_clusters == k_y17))
    k_y15 <- sum(with_y17$local$usable_yuan2015)
    y15_rows <- sm$local_rates$method == "Yuan2015"
    stopifnot(k_y15 > 0L, sum(y15_rows) == 1L,
              sm$local_rates$usable_clusters[y15_rows] == k_y15,
              identical(as.integer(sm$yuan2015_availability$attempted_clusters),
                        as.integer(mlm_prefixes)))
    y15_pairs <- sm$local_paired[sm$local_paired$a == "Yuan2015", ]
    k_common <- sum(with_y17$local$usable_yuan2015 & with_y17$local$usable_yuan2017)
    stopifnot(nrow(y15_pairs) == 4L,
              identical(sort(y15_pairs$b),
                        sort(c("Yuan2017", "SB_wishart", "SB", "Swain"))),
              all(y15_pairs$usable_clusters == k_common))
    ## Empty pools must not fabricate a zero statistic or a non-rejection.
    local$usable <- FALSE
    empty <- mlm_pool(local, ids = c(1L, 3L))
    stopifnot(all(empty$k == 0L), all(is.na(empty$p)))
  }
  cat("Smoke: covariance, local MLM/MLMVS and pooled package/multigroup checks passed.\n")
}

mlm_integer <- function(name, default) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (!is.finite(x) || x < 1 || x != floor(x) || x > .Machine$integer.max)
    stop("Invalid ", name)
  as.integer(x)
}

mlm_save <- function(x, path) {
  tmp <- tempfile(".mlm-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x, tmp, version = 3)
  if (!file.rename(tmp, path)) stop("Could not atomically write ", path)
}

mlm_run <- function(mode) {
  config <- switch(mode, pilot = c(reps = 100L, seed = 69177L),
                   production = c(reps = 2500L, seed = 69178L),
                   tiny = c(reps = 2L, seed = 69176L), stop("Unknown mode: ", mode))
  cores <- mlm_integer("MLM_CORES", 1L)
  reps <- config[["reps"]]
  out <- Sys.getenv("MLM_OUT", file.path("data-local", paste0("sim-res-mlm-yuan-", mode)))
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Could not create ", out)
  lock <- file.path(out, ".lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run directory is locked: ", lock)
  on.exit(unlink(lock, recursive = TRUE))
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  sources <- c("data-raw/sim_res_mlm_yuan.R", "data-raw/yuan-gaussian-design.R",
               list.files("R", full.names = TRUE), "DESCRIPTION", "NAMESPACE")
  manifest <- list(version = 3L, mode = mode, config = config, design = mlm_design,
                   prefixes = mlm_prefixes, alpha = mlm_alpha, source_md5 = tools::md5sum(sources),
                   R = R.version.string, lavaan = as.character(utils::packageVersion("lavaan")),
                   BLAS = extSoftVersion()[["BLAS"]], LAPACK = La_library(),
                   git = system2("git", c("rev-parse", "HEAD"), stdout = TRUE))
  meta <- file.path(out, "manifest.rds")
  if (file.exists(meta)) {
    old <- readRDS(meta)
    old$git <- manifest$git
    if (!identical(old, manifest)) stop("Manifest mismatch. Use a fresh MLM_OUT.")
  } else mlm_save(manifest, meta)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(config[["seed"]])
  stream <- .Random.seed
  states <- lapply(seq_len(nrow(mlm_design)), function(i) {
    cell <- stream
    stream <<- parallel::nextRNGStream(stream)
    lapply(seq_len(reps), function(r) {
      rng <- cell
      cell <<- parallel::nextRNGSubStream(cell)
      rng
    })
  })
  batches <- split(seq_len(reps), (seq_len(reps) - 1L) %/% 100L)
  storage <- outer(seq_along(batches), seq_len(nrow(mlm_design)),
                   function(b, c) file.path(out, sprintf("cell-%02d-batch-%02d.rds", c, b)))
  cat(sprintf("%s: %s reps/cell, %s cores, output %s\n", mode, reps, cores, normalizePath(out)))
  flush.console()
  for (b in seq_along(batches)) for (i in seq_len(nrow(mlm_design))) {
    path <- storage[b, i]
    if (file.exists(path)) next
    cell <- mlm_design[i, ]
    run <- function(r) mlm_replicate(cell$n, cell$distribution, r, states[[i]][[r]])
    results <- parallel::mclapply(batches[[b]], run, mc.cores = cores, mc.set.seed = FALSE)
    if (!all(vapply(results, function(x) is.list(x) && identical(names(x), c("local", "pools")),
                    logical(1)))) stop("Worker error in cell ", i, ", batch ", b, ".")
    data <- lapply(c("local", "pools"), function(nm) do.call(rbind, lapply(results, `[[`, nm)))
    mlm_save(stats::setNames(data, c("local", "pools")), path)
    cat(sprintf("%s saved %s\n", format(Sys.time(), "%F %T %Z"), path))
    flush.console()
  }
  summary <- lapply(seq_len(nrow(mlm_design)), function(i) {
    parts <- lapply(storage[, i], readRDS)
    lapply(do.call(mlm_summarize, c(lapply(c("local", "pools"), function(nm) {
      do.call(rbind, lapply(parts, `[[`, nm))
    }), list(reps))), function(x) data.frame(mlm_design[rep(i, nrow(x)), ], x, row.names = NULL))
  })
  tables <- names(summary[[1L]])
  summary <- stats::setNames(lapply(tables, function(nm) {
    do.call(rbind, lapply(summary, `[[`, nm))
  }), tables)
  mlm_save(summary, file.path(out, "summary.rds"))
  for (nm in names(summary)) utils::write.csv(summary[[nm]], file.path(out, paste0(nm, ".csv")),
                                             row.names = FALSE, na = "")
  cat("Complete:", normalizePath(out), "\n")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L || !args %in% c("smoke", "tiny", "pilot", "production"))
    stop("Usage: Rscript data-raw/sim_res_mlm_yuan.R {smoke|tiny|pilot|production}")
  pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
  mlm_smoke()
  if (args != "smoke") mlm_run(args)
}
