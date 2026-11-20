## Complete-data information-matrix sensitivity study. Research code only.
## INFO_DEFINE_ONLY=true sources definitions without running a simulation.
## INFO_REPS=100 INFO_CORES=8 Rscript data-raw/sim_res_ordinal_information.R
if (!file.exists("DESCRIPTION")) stop("Run from the package root.")
devtools::load_all(".", quiet = TRUE)

info_model <- "f =~ y1 + y2 + y3 + y4"
info_tests <- c("standard", "satorra.bentler", "yuan.bentler",
                "yuan.bentler.mplus", "scaled.shifted", "mean.var.adjusted")
info_settings <- data.frame(
  setting = c("expected_structured", "expected_unstructured",
              "hessian_structured", "hessian_unstructured",
              "observed_h1_structured", "observed_h1_unstructured"),
  information = rep(c("expected", "observed", "observed"), each = 2L),
  observed_information = rep(c("hessian", "hessian", "h1"), each = 2L),
  h1_information = rep(c("structured", "unstructured"), 3L)
)
info_design <- function() {
  x <- expand.grid(n_j = c(50L, 500L), shape = c("symmetric", "skewed"),
                   stringsAsFactors = FALSE)
  x$cell_id <- seq_len(nrow(x))
  x
}

info_integer <- function(name, default) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(x) != 1L || !is.finite(x) || x < 1 || x != floor(x) ||
      x > .Machine$integer.max) stop("Invalid ", name)
  as.integer(x)
}
info_attempt <- function(expr) {
  messages <- character()
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = identity)
  messages <- unique(trimws(messages))
  list(value = value, warnings = paste(messages[nzchar(messages)], collapse = " | "),
       error = if (inherits(value, "error")) conditionMessage(value) else "")
}
info_save <- function(x, path) {
  tmp <- tempfile(".information-", tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x, tmp, version = 3)
  if (!file.rename(tmp, path)) stop("Atomic save failed: ", path)
}
info_restore_rng <- function(kind, had_seed, seed) {
  do.call(RNGkind, as.list(kind))
  if (had_seed) assign(".Random.seed", seed, .GlobalEnv)
  else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
}
info_rng <- function(seed, reps) {
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old <- if (had_seed) get(".Random.seed", .GlobalEnv) else NULL
  on.exit(info_restore_rng(kind, had_seed, old))
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  stream <- .Random.seed
  lapply(seq_len(nrow(info_design())), function(i) {
    states <- vector("list", reps)
    substream <- stream
    for (r in seq_len(reps)) {
      states[[r]] <- substream
      substream <- parallel::nextRNGSubStream(substream)
    }
    stream <<- parallel::nextRNGStream(stream)
    states
  })
}
info_generate <- function(condition, J = 50L) {
  N <- condition$n_j * J
  f <- rnorm(N)
  y <- vapply(1:4, function(k) .7 * f + sqrt(.51) * rnorm(N), numeric(N))
  colnames(y) <- paste0("y", 1:4)
  probs <- if (condition$shape == "symmetric") rep(.2, 5L) else c(.6,.2,.1,.07,.03)
  cuts <- qnorm(cumsum(probs)[-5L])
  list(continuous = as.data.frame(y),
       ordinal = as.data.frame(apply(y, 2L, function(z) findInterval(z, cuts) + 1L)))
}
info_fit_args <- function(data, setting = info_settings[1L, ]) {
  list(model = info_model, data = data, estimator = "ML", se = "none",
       test = "standard", meanstructure = TRUE, likelihood = "normal",
       missing = "listwise", baseline = FALSE, mimic = "lavaan",
       information = setting$information,
       observed.information = setting$observed_information,
       h1.information = setting$h1_information,
       omega.information = setting$information,
       omega.h1.information = "unstructured")
}

## ML parameter estimates do not depend on these inference settings. Reuse the
## converged fit, clear all cached tests/inverse information, and recompute via
## lavTest(). Regression checks compare every setting to fresh cfa() fits.
info_retest <- function(fit, setting) {
  fit@Options$information <- rep(setting$information, 2L)
  fit@Options$observed.information <- rep(setting$observed_information, 2L)
  fit@Options$h1.information <- rep(setting$h1_information, 2L)
  fit@Options$h1.information.meat <- setting$h1_information
  fit@Options$omega.information <- setting$information
  fit@Options$omega.h1.information <- "unstructured"
  fit@Options$omega.h1.information.meat <- "unstructured"
  fit@vcov$vcov <- NULL
  fit@test <- fit@test["standard"]
  lavaan::lavTest(fit, test = info_tests, drop_list_single = FALSE)
}

info_local <- function(dat, cluster) {
  eig <- eigen(cov(dat), symmetric = TRUE, only.values = TRUE)$values
  constant <- sum(vapply(dat, function(x) length(unique(x)) == 1L, logical(1)))
  fit_at <- info_attempt(do.call(lavaan::cfa, info_fit_args(dat)))
  fit <- fit_at$value
  converged <- !nzchar(fit_at$error) && isTRUE(lavaan::lavInspect(fit, "converged"))
  admissible <- if (converged) isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check"))) else FALSE
  scalar <- function(x, default = NA_real_) if (length(x) == 1L) as.numeric(x) else default
  do.call(rbind, lapply(seq_len(nrow(info_settings)), function(i) {
    setting <- info_settings[i, ]
    at <- if (converged) info_attempt(info_retest(fit, setting)) else fit_at
    records <- if (converged && !nzchar(at$error)) at$value else list()
    do.call(rbind, lapply(info_tests, function(test) {
      z <- records[[test]]
      stat <- scalar(z$stat)
      df <- scalar(z$df)
      scale <- if (test == "standard") 1 else scalar(z$scaling.factor)
      valid <- converged && is.finite(stat) && stat >= 0 &&
        is.finite(df) && df > 0 && is.finite(scale) && scale > 0
      # Keep only one copy of the conventional ML test per observation group.
      if (test == "standard" && i != 1L) return(NULL)
      data.frame(cluster = cluster, n_j = nrow(dat), setting = setting$setting,
        test = test, converged = converged, admissible = admissible,
        valid = valid, T = stat, df = df,
        p = if (valid) pchisq(stat, df, lower.tail = FALSE) else NA_real_,
        scaling = scale, shift = scalar(z$shift.parameter, 0),
        trace1 = scalar(z$trace.UGamma), trace2 = scalar(z$trace.UGamma2),
        raw_T = scalar(records$standard$stat),
        raw_df = scalar(records$standard$df),
        warnings = paste(unique(c(fit_at$warnings, at$warnings)[nzchar(c(fit_at$warnings, at$warnings))]), collapse = " | "),
        error = at$error, constant_items = constant, min_eigenvalue = min(eig))
    }))
  }))
}

info_pools <- function(local) {
  keys <- unique(local[c("response", "setting", "test")])
  swain <- getFromNamespace(".swain_correction_factor", "clustinvar")
  do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
    key <- keys[k, ]
    rows <- local[local$response == key$response & local$setting == key$setting & local$test == key$test, ]
    do.call(rbind, lapply(c(1L, 10L, 50L), function(J) {
      x <- rows[rows$cluster <= J, ]
      stopifnot(nrow(x) == J)
      do.call(rbind, lapply(c("available", "admissible"), function(policy) {
        keep <- x$valid & (policy == "available" | x$admissible)
        z <- x[keep, ]
        # Swain uses covariance-model df, and is not applied to shifted or
        # Satterthwaite statistics. Robust combinations remain exploratory.
        options <- if (key$test %in% c("standard", "satorra.bentler", "yuan.bentler", "yuan.bentler.mplus")) c(FALSE, TRUE) else FALSE
        do.call(rbind, lapply(options, function(use_swain) {
          t <- z$T
          if (use_swain) t <- t * swain(z$raw_df, z$n_j, 4L)
          stopifnot(all(is.finite(t)))
          d <- sum(z$df)
          rules <- if (key$test == "standard") "package" else c("package", "sum_adjusted")
          do.call(rbind, lapply(rules, function(rule) {
            stat <- if (!nrow(z)) NA_real_ else if (rule == "package") {
              sum(t * z$scaling) / (sum(z$scaling * z$df) / d)
            } else sum(t)
            data.frame(key, J = J, cohort_policy = policy, use_swain = use_swain,
              pooling = rule, n_clusters = nrow(z), full_cluster = nrow(z) == J,
              cluster_ids = paste(z$cluster, collapse = ","), T = stat, df = d,
              p = if (nrow(z)) pchisq(stat, d, lower.tail = FALSE) else NA_real_,
              local_rejection = if (nrow(z)) mean(pchisq(t, z$df, lower.tail = FALSE) < .05) else NA_real_,
              local_mean_T = if (nrow(z)) mean(t) else NA_real_,
              local_variance_T = if (nrow(z) > 1L) var(t) else NA_real_,
              scaling_min = if (nrow(z)) min(z$scaling) else NA_real_)
          }))
        }))
      }))
    }))
  }))
}

info_replication <- function(condition, replication, rng) {
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old <- if (had_seed) get(".Random.seed", .GlobalEnv) else NULL
  on.exit(info_restore_rng(kind, had_seed, old))
  assign(".Random.seed", rng, .GlobalEnv)
  generated <- info_generate(condition)
  local <- do.call(rbind, lapply(names(generated), function(response) {
    dat <- generated[[response]]
    x <- do.call(rbind, lapply(1:50, function(j) {
      info_local(dat[seq.int((j - 1L) * condition$n_j + 1L, j * condition$n_j), ], j)
    }))
    x$response <- response
    x
  }))
  pools <- info_pools(local)
  for (nm in c("cell_id", "n_j", "shape")) pools[[nm]] <- condition[[nm]]
  pools$replication <- replication
  list(cell_id = condition$cell_id, replication = replication, rng = rng,
       local = local, pools = pools)
}

info_validate <- function(x, condition, replication, rng) {
  stopifnot(identical(x$cell_id, condition$cell_id),
            identical(x$replication, replication), identical(x$rng, rng),
            is.data.frame(x$local), is.data.frame(x$pools),
            nrow(x$local) == 3100L)
  l <- x$local
  stopifnot(!anyDuplicated(l[c("response", "cluster", "setting", "test")]),
            setequal(l$response, c("continuous", "ordinal")),
            all(l$n_j == condition$n_j), all(l$cluster %in% 1:50))
  stopifnot(all(is.finite(l$p[l$valid])),
            isTRUE(all.equal(l$p[l$valid], pchisq(l$T[l$valid], l$df[l$valid], lower.tail = FALSE))))
  stopifnot(all(l$raw_df[is.finite(l$raw_df)] == 2),
    !anyDuplicated(x$pools[c("response", "setting", "test", "J", "cohort_policy", "use_swain", "pooling")]))
  p <- x$pools
  ok <- is.finite(p$p)
  stopifnot(all(p$n_clusters >= 0 & p$n_clusters <= p$J),
            all(p$full_cluster == (p$n_clusters == p$J)),
            isTRUE(all.equal(p$p[ok], pchisq(p$T[ok], p$df[ok], lower.tail = FALSE))))
  invisible(TRUE)
}
info_rate <- function(y) {
  y <- y[is.finite(y)]
  n <- length(y)
  if (!n) return(c(n = 0, rate = NA, mcse = NA, lower = NA, upper = NA))
  p <- mean(y)
  z <- qnorm(.975)
  center <- (p + z^2 / (2*n)) / (1 + z^2/n)
  half <- z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / (1 + z^2/n)
  c(n = n, rate = p, mcse = sqrt(p*(1-p)/n), lower = center-half, upper = center+half)
}
info_summary <- function(pools) {
  dimensions <- c("cell_id", "n_j", "shape", "response", "setting", "test", "J",
                   "cohort_policy", "use_swain", "pooling")
  groups <- split(pools, interaction(pools[dimensions], drop = TRUE))
  do.call(rbind, lapply(groups, function(x) {
    do.call(rbind, lapply(c("available", "full_cluster"), function(scope) {
      y <- if (scope == "full_cluster") x[x$full_cluster, ] else x
      rate <- info_rate(ifelse(is.finite(y$p), y$p < .05, NA_real_))
      means <- function(z) if (any(is.finite(z))) mean(z[is.finite(z)]) else NA_real_
      data.frame(x[1L, dimensions], scope = scope, attempted = nrow(x),
        usable = rate["n"], rejection = rate["rate"], rejection_mcse = rate["mcse"],
        lower = rate["lower"], upper = rate["upper"],
        local_rejection = means(y$local_rejection),
        local_rejection_mcse = if (sum(is.finite(y$local_rejection)) > 1L) {
          sd(y$local_rejection, na.rm = TRUE) / sqrt(sum(is.finite(y$local_rejection)))
        } else NA_real_,
        mean_T = means(y$T), mean_df = means(y$df),
        mean_T_over_df = means(y$T/y$df),
        mean_local_variance = means(y$local_variance_T),
        mean_clusters = means(y$n_clusters), row.names = NULL)
    }))
  }))
}

info_contrasts <- function(pools) {
  # Information-matrix contrasts hold test formula, dataset and cohort fixed.
  dimensions <- c("cell_id", "n_j", "shape", "response", "test", "J",
                   "cohort_policy", "use_swain", "pooling")
  x <- pools[pools$setting %in% c("expected_structured", "hessian_structured"), ]
  groups <- split(x, interaction(x[dimensions], drop = TRUE))
  do.call(rbind, lapply(groups, function(x) {
    a <- x[x$setting == "expected_structured", ]
    b <- x[x$setting == "hessian_structured", ]
    if (!nrow(a) || !nrow(b)) return(NULL)
    b <- b[match(a$replication, b$replication), ]
    matched <- is.finite(a$p) & is.finite(b$p) & !is.na(b$replication) &
      a$cluster_ids == b$cluster_ids
    delta <- as.numeric(a$p[matched] < .05) - as.numeric(b$p[matched] < .05)
    data.frame(x[1L, dimensions], a = "expected_structured", b = "hessian_structured",
      attempted = nrow(a), paired = length(delta),
      rejection_a = if (length(delta)) mean(a$p[matched] < .05) else NA_real_,
      rejection_b = if (length(delta)) mean(b$p[matched] < .05) else NA_real_,
      difference = if (length(delta)) mean(delta) else NA_real_,
      paired_mcse = if (length(delta) > 1L) sd(delta)/sqrt(length(delta)) else NA_real_,
      a_only = sum(delta == 1), b_only = sum(delta == -1), row.names = NULL)
  }))
}

run_information_study <- function() {
  reps <- info_integer("INFO_REPS", 100L)
  seed <- info_integer("INFO_SEED", 20261118L)
  cores <- info_integer("INFO_CORES", 1L)
  output <- Sys.getenv("INFO_OUTPUT", "data-local/ordinal-information-100")
  design <- info_design()
  code <- c("data-raw/sim_res_ordinal_information.R", list.files("R", full.names = TRUE), "DESCRIPTION")
  manifest <- list(schema = 1L, design = design, reps = reps, seed = seed,
    settings = info_settings, tests = info_tests, model = info_model,
    code_md5 = tools::md5sum(code), R = R.version.string,
    lavaan = as.character(packageVersion("lavaan")),
    lavaan_path = find.package("lavaan"), J = c(1L, 10L, 50L))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(output, "manifest.rds")
  if (file.exists(path)) {
    if (!identical(readRDS(path), manifest)) stop("Manifest differs; use a new INFO_OUTPUT directory.")
  } else info_save(manifest, path)
  states <- info_rng(seed, reps)
  jobs <- expand.grid(cell_id = design$cell_id, replication = seq_len(reps))
  jobs$path <- file.path(output, sprintf("cell-%02d-rep-%04d.rds", jobs$cell_id, jobs$replication))
  work <- function(i) {
    job <- jobs[i, ]
    cond <- design[design$cell_id == job$cell_id, ]
    rng <- states[[job$cell_id]][[job$replication]]
    if (file.exists(job$path)) {
      info_validate(readRDS(job$path), cond, job$replication, rng)
    } else {
      x <- info_replication(cond, job$replication, rng)
      info_validate(x, cond, job$replication, rng)
      info_save(x, job$path)
    }
    job$path
  }
  completed <- parallel::mclapply(seq_len(nrow(jobs)), work, mc.cores = cores,
                                mc.set.seed = FALSE, mc.preschedule = FALSE)
  if (any(vapply(completed, inherits, logical(1), "try-error"))) stop("Some replications failed; inspect errors and resume.")
  pools <- do.call(rbind, lapply(jobs$path, function(path) readRDS(path)$pools))
  summary <- info_summary(pools)
  contrasts <- info_contrasts(pools)
  info_save(list(provenance = manifest, pools = pools, summary = summary,
                 contrasts = contrasts), file.path(output, "results.rds"))
  write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
  write.csv(contrasts, file.path(output, "contrasts.csv"), row.names = FALSE)
  message("Completed ", nrow(jobs), " datasets; output: ", output)
  invisible(summary)
}
if (Sys.getenv("INFO_DEFINE_ONLY", "false") != "true") run_information_study()
