## One-factor Gaussian companion archive. See sim_res_robust_gaussian.md.
rg_script <- "data-raw/sim_res_robust_gaussian.R"
rg_design <- expand.grid(J = c(10L, 50L), n_j_base = c(20L, 50L, 500L),
                         balance = c("balanced", "unbalanced"),
                         stringsAsFactors = FALSE)
rg_model <- "level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4"
rg_tests <- c(ML = "standard", MLR = "yuan.bentler.mplus",
              MLM = "satorra.bentler", MLMV = "scaled.shifted",
              MLMVS = "mean.var.adjusted")
rg_estimators <- names(rg_tests)
rg_likelihoods <- c("normal", "wishart")
rg_constraints <- c("none", "loadings")
rg_treatments <- c("base", "swain", "yuan")
rg_reps <- c(tiny = 2L, pilot = 100L, production = 2500L)
rg_seed <- function(cell, rep) as.integer(12345L + rep + 2500L * (cell - 1L))

# Matches the original generator's draw order, including the zero-SD draws.
rg_generate <- function(condition) {
  J <- condition$J
  n <- condition$n_j_base
  sizes <- if (condition$balance == "balanced") rep(n, J) else
    rep(c(n / 5, 9 * n / 5), each = J / 2)
  clus_id <- rep(seq_len(J), times = sizes)
  etab <- rnorm(J, sd = sqrt(.20 / (1 - .20)))
  etaw <- rnorm(sum(sizes))
  y <- lapply(seq_len(J), function(j) {
    nu <- rep(0, 4L) + rnorm(4L, sd = sqrt(rep(.10, 4L)))
    lambda <- rep(1, 4L) + rnorm(4L, sd = sqrt(rep(0, 4L)))
    eta <- etab[j] + etaw[clus_id == j]
    err <- rnorm(4L * sizes[j], sd = sqrt(rep(.50, 4L)))
    t(nu + tcrossprod(lambda, eta) + err)
  })
  cbind(setNames(as.data.frame(do.call(rbind, y)), paste0("y", 1:4)),
        cluster = clus_id)
}

rg_capture <- function(expr) {
  warnings <- character()
  error <- ""
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    error <<- conditionMessage(e)
    NULL
  })
  list(value = value, warning = paste(unique(warnings), collapse = " | "), error = error)
}

rg_reference <- function(dat, estimator) {
  args <- list(model = rg_model, data = dat, cluster = "cluster",
               estimator = estimator, se = "none")
  if (estimator == "MLR") args <- c(args, list(
    test = unname(rg_tests["MLR"]), mimic = "lavaan", likelihood = "normal",
    missing = "listwise", information = "observed",
    observed.information = "hessian", baseline = FALSE))
  z <- do.call(lavaan::cfa, args)
  if (!isTRUE(lavaan::lavInspect(z, "converged"))) stop("Reference did not converge")
  z
}

rg_opts <- function(estimator) {
  list(estimator = estimator, test = unname(rg_tests[estimator]),
       mimic = "lavaan", missing = "listwise",
       information = if (estimator == "MLR") "observed" else "expected",
       observed.information = if (estimator == "MLR") "hessian" else c("hessian", "h1"),
       h1.information = "structured")
}

rg_fit <- function(ref, estimator, likelihood, constraint, historical = FALSE) {
  scaled <- estimator != "ML"
  args <- list(x = ref, constraint = constraint, likelihood = likelihood,
               fit_measures = c("chisq", "df", "pvalue", if (scaled)
                 c("chisq.scaled", "df.scaled", "pvalue.scaled",
                   "rmsea.scaled", "chisq.scaling.factor")),
               adjust = NULL, check.gradient = FALSE, warn = FALSE,
               swain_correction = TRUE, return_lavaan = TRUE)
  do.call(clustinvar::cluster_fit, c(args, if (!historical) rg_opts(estimator)))
}

rg_num <- function(x, nm) {
  z <- x[[nm]]
  if (is.numeric(z) && length(z) == 1L) unname(z) else NA_real_
}
rg_near <- function(x, y, tol = 1e-6) {
  length(x) == length(y) && all(is.finite(x) & is.finite(y) &
    abs(x - y) <= tol * pmax(1, abs(y)))
}
rg_valid <- function(x) is.finite(x) & x >= 0
rg_positive <- function(x) is.finite(x) & x > 0

rg_retest <- function(fit, methods) lavaan::lavTest(
  fit, test = unname(rg_tests[methods]), drop_list_single = FALSE)

rg_record <- function(rec, raw, estimator, df) {
  val <- c(stat = rg_num(rec, "stat"), df = rg_num(rec, "df"),
           c = rg_num(rec, "scaling.factor"), shift = rg_num(rec, "shift.parameter"),
           m1 = rg_num(rec, "trace.UGamma"), m2 = rg_num(rec, "trace.UGamma2"))
  ok <- rg_valid(val["stat"]) && rg_positive(val["df"])
  if (estimator == "ML") return(c(val, valid = ok && rg_near(val["df"], df)))
  ok <- ok && rg_positive(val["c"]) && rg_valid(raw) &&
    identical(rec$scaled.test, "standard")
  if (ok) {
    c0 <- val["c"]
    if (estimator == "MLMV") {
      ok <- rg_near(val["df"], df) && rg_near(val["stat"], raw / c0 + val["shift"])
    } else {
      ok <- rg_near(val["stat"], raw / c0)
      if (estimator == "MLMVS") {
        m1 <- val["m1"]; m2 <- val["m2"]
        ok <- ok && rg_positive(m1) && rg_positive(m2) &&
          rg_near(c0, m2 / m1) && rg_near(val["df"], m1^2 / m2)
      } else ok <- ok && rg_near(val["df"], df)
    }
  }
  c(val, valid = ok)
}

rg_info <- function(fit, estimator, likelihood) {
  o <- lavaan::lavInspect(fit, "options")
  info <- paste(o$information, collapse = ",")
  expected <- identical(info, "expected,expected")
  correct <- identical(o$estimator.orig, estimator) &&
    identical(o$estimator, "ML") && identical(o$likelihood, likelihood) &&
    identical(o$missing, "listwise") && identical(o$mimic, "lavaan") &&
    all(o$h1.information == "structured") &&
    (if (estimator == "MLR") expected ||
      (identical(info, "observed,observed") && all(o$observed.information == "hessian"))
     else expected) &&
    identical(setdiff(names(lavaan::lavInspect(fit, "test")), "standard"),
              if (estimator == "ML") character() else unname(rg_tests[estimator]))
  if (!correct) stop("Unexpected fit provenance: ", estimator, "/", likelihood,
                     "/", info, "/", paste(o$test, collapse = ","))
  list(information = info, observed = paste(o$observed.information, collapse = ","),
       h1 = paste(o$h1.information, collapse = ","))
}

rg_local <- function(result, reference_message, cluster, sizes, likelihood, constraint,
                     method, rep, task_seed) {
  candidates <- if (method == "ML") rg_estimators[rg_estimators != "MLR"] else "MLR"
  fits <- if (!is.null(result$value)) attr(result$value, "lavaan_fits") else list()
  potential <- if (constraint == "loadings") 5L else 2L
  if (!is.null(result$value)) stopifnot(
    identical(as.character(result$value$cluster), as.character(cluster)),
    attr(result$value, "n_constrained") == if (constraint == "loadings") 3L else 0L)
  rows <- lapply(seq_along(cluster), function(i) {
    fit <- if (length(fits)) fits[[i]] else NULL
    convergence <- !is.null(fit)
    excluded <- sizes[i] <= 4L
    msg <- if (length(fits)) result$value$note[i] else reference_message
    adm <- convergence && isTRUE(result$value$admissible[i])
    detail <- if (length(fits)) result$value$admissibility_note[i] else ""
    fallback <- convergence && grepl("Fallback to expected information", msg, fixed = TRUE)
    eligible <- convergence && isTRUE(!nzchar(attr(result$value, "swain_issue")[i]))
    provenance <- list(information = "", observed = "", h1 = "")
    records <- list()
    retraced <- list(warning = "", error = "")
    if (convergence) {
      provenance <- rg_info(fit, method, likelihood)
      if (method == "MLR") stopifnot(fallback ==
        identical(provenance$information, "expected,expected"))
      records <- lavaan::lavInspect(fit, "test")
      if (method == "ML") {
        retraced <- rg_capture(rg_retest(fit, candidates[-1L]))
        if (is.null(retraced$value)) {
          # A failed test must not suppress other tests on this fit.
          for (candidate in candidates[-1L]) {
            z <- rg_capture(rg_retest(fit, candidate))
            records[[rg_tests[[candidate]]]] <- z$value[[rg_tests[[candidate]]]]
            retraced$error <- paste(retraced$error, z$error)
            retraced$warning <- paste(retraced$warning, z$warning)
          }
        } else records[c(rg_tests[candidates[-1L]])] <- retraced$value[rg_tests[candidates[-1L]]]
      }
    }
    raw <- rg_num(records$standard, "stat")
    mat <- t(vapply(candidates, function(e)
      rg_record(records[[rg_tests[[e]]]], raw, e, potential), numeric(7L)))
    n <- length(candidates)
    data.frame(rep = rep, task_seed = task_seed, cluster = cluster[i], n = sizes[i],
               likelihood = likelihood, constraint = constraint, estimator = candidates,
               test = unname(rg_tests[candidates]), n_excluded = excluded,
               fit_returned = convergence, admissible = adm, valid = as.logical(mat[, "valid"]),
               swain_eligible = eligible, fallback = fallback,
               information = provenance$information, observed_information = provenance$observed,
               h1_information = provenance$h1, raw = raw,
               raw_df = rg_num(records$standard, "df"),
               stat = mat[, "stat"], df = mat[, "df"], scale = mat[, "c"],
               shift = mat[, "shift"], m1 = mat[, "m1"], m2 = mat[, "m2"],
               note = msg, admissibility_note = detail,
               warning = rep(retraced$warning, n), error = rep(retraced$error, n),
               row.names = NULL)
  })
  out <- do.call(rbind, rows)
  df <- replace(out$df, !out$swain_eligible, NA_real_)
  n_minus <- likelihood == "wishart"
  w <- clustinvar:::.swain_correction_factor(df, out$n, 4L, n_minus = n_minus)
  y <- clustinvar:::.yuan2005_correction_factor(df, out$n, 4L, 1L, n_minus = n_minus)
  b <- clustinvar:::.bartlett_correction_factor(df, out$n, 4L, 1L, n_minus = n_minus)
  stopifnot(identical(y, b))
  out$swain <- out$stat * w
  out$yuan <- out$stat * y
  out
}

rg_pool <- function(x, method, cohort, constraint, estimator) {
  z <- x[cohort, , drop = FALSE]
  df <- sum(z$df)
  stat <- scale <- NA_real_
  model_df <- sum(z$raw_df)
  if (nrow(z)) {
    if (method == "global") {
      m1 <- sum(z$m1); m2 <- sum(z$m2)
      scale <- m2 / m1
      stat <- sum(z$raw) / scale
      df <- m1^2 / m2
    } else if (method == "local_sum" || estimator == "ML") {
      stat <- sum(z$stat_selected)
    } else {
      scale <- sum(z$scale * z$df) / df
      stat <- sum(z$stat_selected * z$scale) / scale
    }
    if (constraint == "loadings") df <- max(0, df - 3)
  }
  p <- if (rg_valid(stat) && rg_positive(df)) pchisq(stat, df, lower.tail = FALSE) else NA_real_
  c(stat = stat, df = df, scale = scale, p = p, n_used = nrow(z),
    n_total = sum(z$n), model_df = model_df, local_df = sum(z$df))
}

rg_pools <- function(local) {
  out <- list()
  add <- function(z, estimator, likelihood, constraint, method, t, cohort, idx) {
    z$stat_selected <- z[[switch(t, base = "stat", t)]]
    ans <- rg_pool(z, method, idx, constraint, estimator)
    out[[length(out) + 1L]] <<- data.frame(
      rep = z$rep[1L], likelihood, constraint, estimator, method, treatment = t, cohort,
      n_requested = nrow(z), n_size_eligible = sum(!z$n_excluded),
      n_fit_returned = sum(z$fit_returned), n_admissible = sum(z$admissible),
      n_stat_valid = sum(z$valid), n_fallback = sum(z$fallback),
      as.list(ans), row.names = NULL)
  }
  eligible <- function(x) x$valid & x$admissible & !x$fallback
  for (lk in rg_likelihoods) for (co in rg_constraints) {
    a <- local[local$likelihood == lk & local$constraint == co, , drop = FALSE]
    parts <- setNames(lapply(rg_estimators, function(e)
      a[a$estimator == e, , drop = FALSE]), rg_estimators)
    included <- if (co == "none") rg_estimators else rg_estimators[1:3]
    common <- Reduce(intersect, lapply(included, function(e) {
      z <- parts[[e]]
      good <- eligible(z)
      if (e %in% rg_estimators[1:3]) good <- good & rg_valid(z$swain) & rg_valid(z$yuan)
      z$cluster[good]
    }))
    for (e in included) {
      z <- parts[[e]]
      if (e %in% rg_estimators[1:3]) {
        for (t in rg_treatments) {
          add(z, e, lk, co, "legacy", t, "admissible_paired",
              eligible(z) & rg_valid(z$swain) & rg_valid(z$yuan))
          add(z, e, lk, co, "legacy", t, "common_methods", z$cluster %in% common)
          add(z, e, lk, co, "legacy", t, "legacy_paired",
              z$valid & rg_valid(z$swain) & rg_valid(z$yuan))
        }
      } else {
        for (m in c("local_sum", if (e == "MLMVS") "global")) {
          add(z, e, lk, co, m, "base", "admissible_paired", eligible(z))
          add(z, e, lk, co, m, "base", "common_methods", z$cluster %in% common)
        }
      }
    }
  }
  do.call(rbind, out)
}

rg_one <- function(cell, rep) {
  seed <- rg_seed(cell, rep)
  set.seed(seed)
  d <- rg_generate(rg_design[cell, ])
  cluster <- unique(d$cluster)
  n <- as.integer(table(d$cluster))
  refs <- setNames(lapply(c("ML", "MLR"), function(e) rg_capture(rg_reference(d, e))),
                   c("ML", "MLR"))
  status <- local <- list()
  for (lk in rg_likelihoods) for (co in rg_constraints) for (e in names(refs)) {
    ref <- refs[[e]]
    z <- if (is.null(ref$value)) list(value = NULL, warning = "", error = "") else
      rg_capture(rg_fit(ref$value, e, lk, co))
    status[[length(status) + 1L]] <- data.frame(
      rep, task_seed = seed, likelihood = lk, constraint = co, estimator = e,
      reference_error = ref$error, reference_warning = ref$warning,
      fit_error = z$error, fit_warning = z$warning)
    local[[length(local) + 1L]] <- rg_local(
      z, ref$error, cluster, n, lk, co, e, rep, seed)
  }
  local <- do.call(rbind, local)
  list(local = local, pools = rg_pools(local), status = do.call(rbind, status))
}

rg_legacy_source <- function(file) {
  e <- new.env()
  wanted <- c("Generate", "mcfa_model")
  for (expr in parse(file)) {
    if (is.call(expr) && identical(expr[[1L]], quote(`<-`)) &&
        length(expr) == 3L && is.symbol(expr[[2L]]) &&
        as.character(expr[[2L]]) %in% wanted) eval(expr, envir = e)
  }
  stopifnot(all(wanted %in% names(e)))
  e
}

rg_smoke <- function() {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  old <- lapply(paste0("data-raw/", c("sim_res.R", "sim_res_mlr.R")), rg_legacy_source)
  for (cell in seq_len(nrow(rg_design))) for (archive in old) {
    stopifnot(identical(gsub("\\s", "", rg_model), gsub("\\s", "", archive$mcfa_model)))
    seed <- rg_seed(cell, 1L)
    set.seed(seed)
    a <- archive$Generate(rg_design[cell, ])
    set.seed(seed)
    b <- rg_generate(rg_design[cell, ])
    stopifnot(identical(a, b))
  }
  S <- matrix(1, 4L, 4L, dimnames = rep(list(paste0("y", 1:4)), 2L)) +
    diag(.50, 4L)
  model <- "fw =~ y1 + y2 + y3 + y4"
  for (co in rg_constraints) {
    pop <- lavaan::cfa(if (co == "none") model else "fw =~ 1*y1 + 1*y2 + 1*y3 + 1*y4",
      sample.cov = S, sample.nobs = 1000, likelihood = "wishart",
      se = "none", test = "standard", baseline = FALSE)
    stopifnot(rg_near(as.numeric(lavaan::fitted(pop)$cov), as.numeric(S), tol = 1e-5),
              lavaan::lavInspect(pop, "test")$standard$df == if (co == "none") 2 else 5)
  }
  archive_info <- lapply(c("sim_res", "sim_res_mlr"), function(nm) {
    e <- new.env()
    load(paste0("data/", nm, ".rda"), envir = e)
    x <- e[[nm]]
    stopifnot(identical(as.integer(x$J), rg_design$J),
              identical(as.integer(x$n_j_base), rg_design$n_j_base),
              identical(as.character(x$balance), rg_design$balance),
              all(x$seed == 12345L), all(x$repetitions == 2500L))
    data.frame(archive = nm, archive_rows = nrow(x))
  })
  fixture <- 9L # n = 10 and 90; contrasts both normalizations
  stopifnot(sum(rg_generate(rg_design[7L, ])$cluster == 1L) == 4L)
  set.seed(rg_seed(fixture, 1L))
  d <- rg_generate(rg_design[fixture, ])
  refs <- lapply(c("ML", "MLR"), function(e) suppressWarnings(rg_reference(d, e)))
  stopifnot(rg_near(lavaan::coef(refs[[1L]]), lavaan::coef(refs[[2L]])))
  cluster <- unique(d$cluster)
  sizes <- as.integer(table(d$cluster))
  log <- list()
  for (lk in rg_likelihoods) for (co in rg_constraints) {
    for (i in seq_along(refs)) {
      est <- c("ML", "MLR")[i]
      current <- rg_capture(rg_fit(refs[[i]], est, lk, co))
      hist <- suppressWarnings(rg_fit(refs[[i]], est, lk, co, historical = TRUE))
      loc <- rg_local(current, "", cluster, sizes, lk, co, est, 1L, rg_seed(fixture, 1L))
      hist_col <- if (est == "ML") "chisq" else "chisq.scaled"
      y <- clustinvar:::.with_yuan2005_correction(current$value, k = 1L)
      harvest <- function(obj, col, swain) suppressWarnings(clustinvar::pool_cluster_chisq(
        obj, chisq_col = col, use_swain = swain))
      for (t in rg_treatments) {
        hh <- if (t == "yuan") harvest(y, paste0(hist_col, ".yuan2005"), FALSE) else
          harvest(hist, hist_col, t == "swain")
        z <- loc[loc$estimator == est, , drop = FALSE]
        z$stat_selected <- z[[switch(t, base = "stat", t)]]
        idx <- z$valid & rg_valid(z$stat_selected)
        aa <- rg_pool(z, "legacy", idx, co, est)
        stopifnot(rg_near(aa["stat"], hh[[attr(hh, "chisq_col")]]),
          aa["df"] == hh$df, aa["n_used"] == hh$n_clusters, aa["n_total"] == hh$n_total,
          rg_near(aa["p"], hh$p.value))
        E <- aa["n_total"] - if (lk == "wishart") aa["n_used"] else 0
        stopifnot(rg_near(sqrt(max(0, aa["stat"] - aa["df"]) /
          (aa["df"] * E) * aa["n_used"]), hh$rmsea))
        log[[length(log) + 1L]] <- data.frame(estimator = est, likelihood = lk, constraint = co,
          treatment = t, stat = aa[["stat"]], archive_path_stat = hh[[attr(hh, "chisq_col")]],
          df = aa[["df"]], n_used = aa[["n_used"]], p = aa[["p"]], rmsea = hh$rmsea)
      }
      if (est != "ML") next
      for (e in c("MLM", "MLMV", "MLMVS")) {
        fresh <- suppressWarnings(rg_fit(refs[[i]], e, lk, co))
        fits <- attr(fresh, "lavaan_fits")
        x <- loc[loc$estimator == e, , drop = FALSE]
        stopifnot(all(vapply(fits, Negate(is.null), logical(1))))
        for (j in seq_along(fits)) {
          rg_info(fits[[j]], e, lk)
          rec <- lavaan::lavInspect(fits[[j]], "test")[[rg_tests[[e]]]]
          stopifnot(rg_near(x$stat[j], rg_num(rec, "stat")),
                    rg_near(x$df[j], rg_num(rec, "df")),
                    rg_near(x$scale[j], rg_num(rec, "scaling.factor")))
          if (e == "MLMV") stopifnot(rg_near(x$shift[j], rg_num(rec, "shift.parameter")))
          if (e == "MLMVS") stopifnot(rg_near(x$m1[j], rg_num(rec, "trace.UGamma")),
                                     rg_near(x$m2[j], rg_num(rec, "trace.UGamma2")))
        }
        stopifnot(rg_near(x$swain, fresh$chisq.scaled.swain),
                  rg_near(x$yuan, clustinvar:::.with_yuan2005_correction(fresh, 1L)$chisq.scaled.yuan2005))
        x$stat_selected <- x$stat
        if (e == "MLM") {
          h <- harvest(fresh, "chisq.scaled", FALSE)
          zz <- rg_pool(x, "legacy", x$valid, co, e)
          stopifnot(rg_near(zz["stat"], h$chisq.scaled), zz["df"] == h$df)
        } else {
          bad <- try(harvest(fresh, "chisq.scaled", FALSE), silent = TRUE)
          stopifnot(inherits(bad, "try-error"))
        }
        if (e == "MLMVS") {
          api <- function(use_swain) clustinvar::pool_cluster_chisq(fresh,
            clusters = x$cluster[x$admissible & x$valid], pooling = "satterthwaite",
            chisq_col = "chisq.scaled", use_swain = use_swain)
          stopifnot(inherits(try(api(TRUE), silent = TRUE), "try-error"))
          if (co != "none") stopifnot(inherits(try(api(FALSE), silent = TRUE), "try-error"))
          else {
            ok <- x$admissible & x$valid
            stopifnot(length(unique(x$n[ok])) == 2L)
            z <- rg_pool(x, "global", ok, co, e)
            ans <- api(FALSE)
            direct <- suppressWarnings(do.call(lavaan::cfa, c(list(
              model = model, data = d[d$cluster %in% x$cluster[ok], ], group = "cluster",
              likelihood = lk, se = "none", baseline = FALSE), rg_opts(e))))
            mg <- lavaan::lavInspect(direct, "test")[[rg_tests[[e]]]]
            stopifnot(lavaan::lavInspect(direct, "converged"),
              rg_near(z["stat"], ans$chisq.scaled), rg_near(z["df"], ans$df),
              rg_near(z["local_df"], ans$local.effective.df),
              rg_near(z["model_df"], ans$structural.df),
              rg_near(z["stat"], mg$stat, tol = 1e-5), rg_near(z["df"], mg$df, tol = 1e-5))
          }
        }
      }
    }
  }
  # Also verify deterministic exclusions actually propagate through the local fit path.
  excluded <- rg_one(7L, 1L)$local
  stopifnot(all(excluded$n_excluded == (excluded$n == 4L)),
            all(!excluded$fit_returned[excluded$n_excluded]),
            all(!excluded$valid[excluded$n_excluded]))
  cat("Smoke passed: original DGP and archive contracts, replay pools, local alias parity,",
      "heterogeneous global MLMVS, and n = 4 exclusions.\n")
  list(archives = do.call(rbind, archive_info), replay = do.call(rbind, log))
}

rg_ratio <- function(y, n) {
  value <- sum(y) / sum(n)
  se <- if (sum(n) > 0 && length(n) > 1L)
    stats::sd(y - n * value) / (sqrt(length(n)) * mean(n)) else NA_real_
  c(rate = if (sum(n)) value else NA_real_, mcse = se)
}

rg_summary <- function(a, p, s, reps) {
  grp <- function(x, by, f) {
    ans <- lapply(split(seq_len(nrow(x)), x[by], drop = TRUE), function(i) {
      z <- x[i, , drop = FALSE]
      cbind(z[1L, by, drop = FALSE], f(z), row.names = NULL)
    })
    do.call(rbind, ans)
  }
  arms <- c("likelihood", "constraint", "estimator", "method", "cohort")
  dfout <- function(z, flag) {
    out <- z[flag & is.finite(z$p), , drop = FALSE]
    n <- nrow(out)
    hit <- as.integer(out$p < .05)
    std <- (out$stat - out$df) / sqrt(2 * out$df)
    data.frame(n_pool = n, rejected = sum(hit),
      as.list(rg_ratio(hit, rep(1L, n))),
      mean_stat_over_df = if (n) mean(out$stat / out$df) else NA_real_,
      mean_standardized = if (n) mean(std) else NA_real_,
      q95_standardized = if (n) unname(stats::quantile(std, .95)) else NA_real_,
      q95_reference = if (n) {
        stats::uniroot(function(x) mean(pchisq(out$df + x * sqrt(2 * out$df),
                                               out$df)) - .95, c(-1, 10))$root
      } else NA_real_,
      mean_df = if (n) mean(out$df) else NA_real_,
      mean_model_df = if (n) mean(out$model_df) else NA_real_,
      mean_local_df = if (n) mean(out$local_df) else NA_real_,
      mean_n_used = if (n) mean(out$n_used) else NA_real_)
  }
  availability_flags <- list(available = function(z) rep(TRUE, nrow(z)),
    full_size_eligible = function(z) z$n_used == z$n_size_eligible,
    full_requested = function(z) z$n_used == z$n_requested)
  rates <- grp(p, c(arms, "treatment"), function(z) {
    stopifnot(nrow(z) == reps)
    do.call(rbind, lapply(names(availability_flags), function(nm)
      data.frame(availability = nm, dfout(z, availability_flags[[nm]](z)))))
  })
  pairs <- grp(p[p$method == "legacy", ], arms, function(z) {
    w <- z[z$treatment == "swain", ]; y <- z[z$treatment == "yuan", ]
    b <- z[z$treatment == "base", ]
    stopifnot(identical(w$rep, y$rep), identical(w$rep, b$rep),
              identical(w$n_used, y$n_used), identical(w$n_used, b$n_used))
    do.call(rbind, lapply(names(availability_flags), function(nm) {
      idx <- availability_flags[[nm]](w) & is.finite(w$p) & is.finite(y$p) & is.finite(b$p)
      rejected <- list(base = b$p[idx] < .05, swain = w$p[idx] < .05, yuan = y$p[idx] < .05)
      do.call(rbind, lapply(list(c("swain", "base"), c("yuan", "base"), c("yuan", "swain")),
                            function(z) {
        d <- rejected[[z[1L]]] - rejected[[z[2L]]]
        data.frame(availability = nm, contrast = paste(z, collapse = "-"), n_pool = length(d),
          increased = sum(d > 0), decreased = sum(d < 0),
          as.list(rg_ratio(d, rep(1L, length(d)))))
      }))
    }))
  })
  local <- grp(a, c("likelihood", "constraint", "estimator"), function(z) {
    same <- z$valid & z$admissible & !z$fallback & rg_valid(z$swain) & rg_valid(z$yuan)
    n <- tabulate(z$rep[same], reps)
    ts <- setNames(c("stat", "swain", "yuan"), rg_treatments)
    hit <- lapply(ts, function(nm) tabulate(z$rep[same & !is.na(z[[nm]]) &
      pchisq(z[[nm]], z$df, lower.tail = FALSE) < .05], reps))
    do.call(rbind, lapply(names(ts), function(t) {
      v <- z[[ts[[t]]]][same]
      data.frame(treatment = t, n_local = sum(n), rejected = sum(hit[[t]]),
        as.list(rg_ratio(hit[[t]], n)),
        yuan_minus_swain = if (t == "yuan") rg_ratio(hit$yuan - hit$swain, n)[["rate"]] else NA_real_,
        paired_mcse = if (t == "yuan") rg_ratio(hit$yuan - hit$swain, n)[["mcse"]] else NA_real_,
        mean_stat_over_df = if (length(v)) mean(v / z$df[same]) else NA_real_)
    }))
  })
  availability <- grp(a, c("likelihood", "constraint", "estimator"), function(z)
    data.frame(n_attempted = nrow(z), n_size_excluded = sum(z$n_excluded),
      n_fit_returned = sum(z$fit_returned), n_admissible = sum(z$admissible),
      n_stat_valid = sum(z$valid), n_fallback = sum(z$fallback),
      n_correction_eligible = sum(z$swain_eligible),
      n_retest_errors = sum(nzchar(trimws(z$error)))))
  failures <- s[nzchar(s$reference_error) | nzchar(s$fit_error), , drop = FALSE]
  list(rates = rates, paired = pairs, local_rates = local, availability = availability,
       errors = failures)
}

rg_save <- function(x, path) {
  tmp <- tempfile(".write-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x, tmp, version = 3)
  if (!file.rename(tmp, path)) stop("Could not save ", path)
}

rg_run <- function(mode, smoke) {
  reps <- rg_reps[[mode]]
  cores <- suppressWarnings(as.integer(Sys.getenv("RG_CORES", "1")))
  if (is.na(cores) || cores < 1L) stop("RG_CORES must be a positive integer")
  out <- Sys.getenv("RG_OUT", file.path("data-local", paste0("sim-res-robust-gaussian-", mode)))
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Could not create ", out)
  lock <- file.path(out, ".lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run directory is locked: ", lock)
  on.exit(unlink(lock, recursive = TRUE))
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  files <- c(rg_script, "data-raw/sim_res.R", "data-raw/sim_res_mlr.R",
    "data/sim_res.rda", "data/sim_res_mlr.rda", list.files("R", full.names = TRUE),
    "DESCRIPTION", "NAMESPACE")
  manifest <- list(schema = 1L, mode = mode, reps = reps, design = rg_design,
    tests = rg_tests, options = lapply(setNames(rg_estimators, rg_estimators), rg_opts),
    rng = RNGkind(), seed_rule = "12345 + rep + 2500 * (cell - 1)",
    source_md5 = tools::md5sum(files), session = utils::capture.output(utils::sessionInfo()),
    git = system2("git", c("rev-parse", "HEAD"), stdout = TRUE))
  meta <- file.path(out, "manifest.rds")
  if (file.exists(meta)) {
    if (!identical(readRDS(meta), manifest)) stop("Manifest mismatch; use a fresh RG_OUT")
  } else rg_save(manifest, meta)
  write.csv(smoke$replay, file.path(out, "replay.csv"), row.names = FALSE)
  batch <- split(seq_len(reps), (seq_len(reps) - 1L) %/% 50L)
  batch_path <- function(i, b) file.path(out, sprintf("cell-%02d-batch-%02d.rds", i, b))
  cat(sprintf("%s: %i reps per cell, %i workers, %s\n", mode, reps, cores, normalizePath(out)))
  flush.console()
  timings <- list()
  for (i in seq_len(nrow(rg_design))) for (b in seq_along(batch)) {
    path <- batch_path(i, b)
    if (file.exists(path)) next
    start <- Sys.time()
    res <- parallel::mclapply(batch[[b]], function(r) rg_one(i, r), mc.cores = cores,
                              mc.set.seed = FALSE)
    keys <- c("local", "pools", "status")
    if (!all(vapply(res, function(x) is.list(x) && identical(names(x), keys), logical(1)))) {
      bad <- vapply(res, function(x) if (inherits(x, "try-error")) as.character(x) else "", "")
      stop("Worker error in cell ", i, " batch ", b, ": ", paste(unique(bad[nzchar(bad)]), collapse = " | "))
    }
    payload <- lapply(setNames(keys, keys), function(k) do.call(rbind, lapply(res, `[[`, k)))
    payload$timing <- data.frame(cell = i, batch = b, reps = length(res), cores = cores,
                                 elapsed = as.numeric(difftime(Sys.time(), start, units = "secs")))
    rg_save(payload, path)
    cat(sprintf("%s  %s  %.1fs\n", format(Sys.time(), "%F %T"), basename(path),
                payload$timing$elapsed))
    flush.console()
  }
  summaries <- lapply(seq_len(nrow(rg_design)), function(i) {
    parts <- lapply(seq_along(batch), function(b) readRDS(batch_path(i, b)))
    timings[[i]] <<- do.call(rbind, lapply(parts, `[[`, "timing"))
    tables <- lapply(c("local", "pools", "status"),
                     function(k) do.call(rbind, lapply(parts, `[[`, k)))
    s <- do.call(rg_summary, c(tables, list(reps)))
    lapply(s, function(z) cbind(rg_design[rep(i, nrow(z)), , drop = FALSE], z,
                                row.names = NULL))
  })
  summary <- lapply(setNames(names(summaries[[1L]]), names(summaries[[1L]])),
                    function(k) do.call(rbind, lapply(summaries, `[[`, k)))
  summary$timings <- do.call(rbind, timings)
  rg_save(summary, file.path(out, "summary.rds"))
  for (k in names(summary))
    write.csv(summary[[k]], file.path(out, paste0(k, ".csv")), row.names = FALSE, na = "")
  cat("Complete:", normalizePath(out), "\n")
}

if (sys.nframe() == 0L) {
  mode <- commandArgs(trailingOnly = TRUE)
  if (length(mode) != 1L || !mode %in% c("smoke", names(rg_reps)))
    stop("Usage: Rscript data-raw/sim_res_robust_gaussian.R {smoke|tiny|pilot|production}")
  pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
  smoke <- rg_smoke()
  if (mode != "smoke") rg_run(mode, smoke)
}
