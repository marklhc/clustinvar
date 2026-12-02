#!/usr/bin/env Rscript
# Refit both original Simulation 2 streams with one pinned distributed solver.
# The manuscript scripts and archived run are read-only inputs.

s2_install_revision <- function(repo, revision) {
  if (!grepl("^[[:xdigit:]]{40}$", revision)) stop("Supply a full clustinvar commit SHA as --revision.")
  git <- function(...) system2("git", c("-C", shQuote(repo), ...))
  actual <- system2("git", c("-C", shQuote(repo), "rev-parse", "--verify",
                            paste0(revision, "^{commit}")), stdout = TRUE)
  stopifnot(identical(actual, tolower(revision)))
  dir <- tempfile("s2-pinned-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  src <- file.path(dir, "src")
  dir.create(src)
  archive <- file.path(dir, "clustinvar.tar")
  stopifnot(git("archive", "--format=tar", "-o", shQuote(archive), actual) == 0L)
  utils::untar(archive, exdir = src)
  lib <- tempfile("s2-lib-")
  dir.create(lib)
  status <- system2(file.path(R.home("bin"), "R"),
                    c("CMD", "INSTALL", "--no-multiarch", "-l", shQuote(lib), shQuote(src)))
  if (status != 0L) stop("Installation failed for clustinvar commit ", actual)
  lib
}

s2_replay_preflight <- function(settings, revision, metric = clustinvar::cluster_metric) {
  fail <- function(reason) {
    stop("Pinned clustinvar revision ", revision, " failed Simulation 2 profile preflight: ",
         reason, call. = FALSE)
  }
  if (!"admissibility" %in% names(formals(metric))) fail("missing `cluster_metric(admissibility = ...)` API.")
  # Two identical, well-identified cluster covariances give an interior LR
  # of zero. Check both policies, including their distinct result slots.
  sigma <- tcrossprod(c(1, rep(.7, 5))) + diag(c(.25, rep(.51, 5)))
  dimnames(sigma) <- list(S2_ITEMS, S2_ITEMS)
  ids <- c("a", "b")
  got <- s2_capture(clustinvar::cluster_fit(
    model = S2_WITHIN, sample.cov = list(a = sigma, b = sigma),
    sample.nobs = c(a = 100L, b = 100L),
    return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL
  ))
  if (is.null(got$value)) fail(got$error)
  for (policy in c("require", "allow")) {
    fit <- s2_capture(metric(got$value, marker = settings$marker, method = "profile",
      clusters = ids, admissibility = policy, max_steps = settings$max_steps,
      control = settings$control))
    if (is.null(fit$value)) fail(paste(policy, fit$error))
    profile <- fit$value$profile
    slots <- c("likelihood_ratio", "likelihood_ratio_unrestricted")
    chosen <- if (policy == "require") 1L else 2L
    lr <- profile[[slots[chosen]]]
    if (!identical(fit$value$cluster, ids) || !identical(profile$status, "score_converged") ||
        !all(slots %in% names(profile)) || !is.null(profile[[slots[-chosen]]]) ||
        !isTRUE(lr$df == length(S2_ITEMS) - 1L) ||
        !isTRUE(is.finite(lr$statistic) && abs(lr$statistic) < 1e-6)) {
      fail(paste(policy, "did not return the expected LR on the validation fixture."))
    }
  }
  invisible(NULL)
}

s2_replay_fit <- function(cfg, ids, policy, settings, metric = clustinvar::cluster_metric) {
  got <- s2_capture(metric(
    cfg, marker = settings$marker, method = "profile", clusters = ids,
    admissibility = policy, max_steps = settings$max_steps, control = settings$control
  ))
  z <- got$value
  if (!is.null(z)) stopifnot(identical(z$cluster, as.character(ids)))
  profile <- z$profile
  lr_field <- if (policy == "require") "likelihood_ratio" else "likelihood_ratio_unrestricted"
  lr <- if (!is.null(profile)) profile[[lr_field]]
  p <- s2_num(lr, if (policy == "require") "p_value" else "nominal_p_value")
  stopifnot(is.null(lr) || lr$df == length(S2_ITEMS[-1L]) * (length(ids) - 1L))
  list(row = data.frame(
    policy, n_cohort = length(ids), ids = paste(ids, collapse = ","),
    status = if (is.null(z)) "profile_error" else profile$status,
    error = s2_line(c(got$error, profile$likelihood_ratio_note)), warnings = got$warnings,
    md_q = s2_num(z$md, "Q"), cfg_chisq = s2_num(profile, "configural_chisq"),
    metric_chisq = s2_num(profile, "final_chisq"), lr = s2_num(lr, "statistic"),
    lr_df = s2_num(lr, "df"), regular_p = if (policy == "require") p else NA_real_,
    sensitivity_nominal_p = if (policy == "allow") p else NA_real_,
    selected_attempt = s2_num(profile, "selected_attempt"),
    seconds = s2_num(profile, "total_elapsed_seconds")),
    attempts = profile$attempts, affected_clusters = lr$affected_clusters,
    variance_issues = lr$variance_issues)
}

s2_replay_one <- function(key, original_ids, settings) {
  stopifnot(key$seed == s2_seed(key$stream, key$rep, key$phase))
  draw <- s2_generate(key$J, key$T, key$design, key$seed)
  cfg <- s2_configural(draw$data, draw$truth, key$T)
  ids <- cfg$person$cluster
  subset <- ids[cfg$person$configural_eligible]
  archived <- original_ids[[as.character(key$seed)]]
  if (is.null(archived)) archived <- integer()
  stopifnot(length(subset) == key$n_cohort,
            identical(sort(subset), archived))
  cohorts <- list(full = ids, admissible_subset = subset, unscreened = ids)
  # Only reuse a result computed in this replay with identical IDs and policy.
  cache <- list()
  results <- list()
  for (cohort in names(cohorts)) {
    for (policy in switch(cohort, full = "require", unscreened = "allow", c("require", "allow"))) {
      selected <- cohorts[[cohort]]
      k <- paste(policy, paste(selected, collapse = ","), sep = "/")
      if (is.null(cache[[k]])) cache[[k]] <- s2_replay_fit(cfg$cfg, selected, policy, settings)
      fit <- cache[[k]]
      fit$row <- cbind(key[c("condition", "design", "J", "T", "metric_null", "phase", "rep", "seed")],
                       cohort, fit$row)
      results[[paste(cohort, policy, sep = "/")]] <- fit
    }
  }
  results
}

s2_replay_rows <- function(parts) {
  # Checkpoints nest block -> replication -> cohort/policy fit. Bind only
  # the one-row summaries, leaving attempt and variance details in the RDS.
  bind <- function(rows) do.call(rbind, unname(rows))
  bind(lapply(parts, function(block) {
    bind(lapply(block, function(replication) {
      bind(lapply(replication, `[[`, "row"))
    }))
  }))
}

s2_replay_summary <- function(x) {
  out <- lapply(split(x, x[c("condition", "cohort", "policy")], drop = TRUE), function(g) {
    ev <- g[g$phase == "eval", ]
    if (!nrow(ev)) return(NULL)
    ref_design <- if (ev$metric_null[1L]) ev$design[1L] else "hom"
    ref <- x[x$phase == "calibrate" & x$design == ref_design &
               x$J == ev$J[1L] & x$T == ev$T[1L] &
               x$cohort == ev$cohort[1L] & x$policy == ev$policy[1L], ]
    stopifnot(!any(ev$seed %in% ref$seed))
    a <- ev$lr[is.finite(ev$lr)]
    b <- ref$lr[is.finite(ref$lr)]
    nominal <- if (ev$policy[1L] == "require") ev$regular_p else ev$sensitivity_nominal_p
    nominal <- nominal[is.finite(nominal)] < .05
    calibrated <- if (length(b) < 19L) logical() else
      vapply(a, function(v) (1 + sum(b >= v)) / (1 + length(b)) <= .05, logical(1))
    rate <- function(z) if (length(z)) mean(z) else NA_real_
    n <- nrow(ev)
    data.frame(ev[1L, c("condition", "J", "T", "cohort", "policy")],
               reference_design = ref_design, n_total = n, n_available = length(a),
               n_ref_total = nrow(ref), n_ref_available = length(b),
               nominal_reference = if (ev$policy[1L] == "allow") "sensitivity only" else "regular",
               nominal_rate = rate(nominal), calibrated_rate = rate(calibrated),
               n_calibrated = length(calibrated),
               calibrated_all_lower = sum(calibrated) / n,
               calibrated_all_upper = (sum(calibrated) + n - length(calibrated)) / n)
  })
  do.call(rbind, out)
}

s2_replay_main <- function(args = commandArgs(TRUE)) {
  if ("--help" %in% args) {
    cat("Usage: Rscript data-raw/sim_metric_ild_replay.R --analysis=MANUSCRIPT_ANALYSIS\n",
        "  --from=COMPLETE_RUN --out=OUTPUT_DIR --revision=CLUSTINVAR_SHA\n",
        "  [--repo=.] [--cores=1] [--conditions=all] [--pilot-reps=0] [--resume]\n", sep = "")
    return(invisible(NULL))
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  analysis <- sub("^--analysis=", "", grep("^--analysis=", args, value = TRUE))
  stopifnot(length(analysis) == 1L)
  scripts <- file.path(normalizePath(analysis, mustWork = TRUE),
                       c("sim_metric_ild_dgp.R", "sim_metric_ild.R"))
  for (f in scripts) sys.source(f, envir = .GlobalEnv)
  opt <- s2_args(list(analysis = "", from = "", out = "", repo = ".", revision = "",
                      cores = 1L, conditions = "all", `pilot-reps` = 0L, resume = FALSE), args)
  stopifnot(opt$cores > 0L, nzchar(opt$from), nzchar(opt$out), !isNamespaceLoaded("clustinvar"))
  lib <- s2_install_revision(normalizePath(opt$repo, mustWork = TRUE), opt$revision)
  on.exit(unlink(lib, recursive = TRUE))
  loadNamespace("clustinvar", lib.loc = lib)
  settings <- list(marker = "y1", max_steps = 20L, control = list(retry_markers = S2_ITEMS[-1L]))
  s2_replay_preflight(settings, opt$revision)
  src <- normalizePath(opt$from, mustWork = TRUE)
  stopifnot(file.exists(file.path(src, "COMPLETE")))
  inputs <- file.path(src, c("rep_results.csv", "local_results.csv"))
  x <- utils::read.csv(inputs[1L])
  x <- subset(x, cohort == "admissible_subset")
  stopifnot(!anyDuplicated(x$seed), all(c("eval", "calibrate") %in% x$phase))
  if (opt$conditions != "all") {
    wanted <- s2_split(opt$conditions)
    stopifnot(all(wanted %in% x$condition[x$phase == "eval"]))
    eval <- x$phase == "eval" & x$condition %in% wanted
    reference <- with(x[eval, ], unique(paste(J, T, ifelse(metric_null, design, "hom"))))
    x <- x[eval | (x$phase == "calibrate" & paste(x$J, x$T, x$design) %in% reference), ]
  }
  blocks <- split(x, x[c("phase", "condition")], drop = TRUE)
  if (opt[["pilot-reps"]] > 0L) {
    blocks <- lapply(blocks, function(b) utils::head(b[order(b$rep), ], opt[["pilot-reps"]]))
  }
  fields <- c("seed", "cohort", "cluster", "in_cohort")
  header <- names(utils::read.csv(inputs[2L], nrows = 0L))
  stopifnot(all(fields %in% header))
  loc <- utils::read.csv(inputs[2L], colClasses = ifelse(header %in% fields, NA, "NULL"))
  retained <- loc$cohort == "admissible_subset" & loc$in_cohort &
    loc$seed %in% unlist(lapply(blocks, `[[`, "seed"))
  original_ids <- lapply(split(loc$cluster[retained], loc$seed[retained]), sort)
  rm(loc, retained)
  out <- if (opt$resume) normalizePath(opt$out, mustWork = TRUE) else s2_new_dir(opt$out)
  meta <- file.path(out, "replay_metadata.R")
  signature <- list(revision = tolower(opt$revision), settings = settings,
    conditions = opt$conditions, pilot_reps = opt[["pilot-reps"]],
    inputs = tools::md5sum(c(inputs, scripts, normalizePath(script, mustWork = TRUE))),
    R = R.version.string, clustinvar = as.character(utils::packageVersion("clustinvar", lib.loc = lib)),
    lavaan = as.character(utils::packageVersion("lavaan")))
  if (opt$resume) {
    stopifnot(!file.exists(file.path(out, "COMPLETE")), identical(dget(meta), signature))
  } else dput(signature, file = meta)
  parts <- lapply(seq_along(blocks), function(i) {
    path <- file.path(out, sprintf("checkpoint_%02d.rds", i))
    if (file.exists(path)) return(readRDS(path))
    b <- blocks[[i]]
    worker <- function(j) s2_replay_one(b[j, ], original_ids, settings)
    results <- if (opt$cores > 1L) parallel::mclapply(seq_len(nrow(b)), worker, mc.cores = opt$cores)
               else lapply(seq_len(nrow(b)), worker)
    failed <- vapply(results, inherits, logical(1), "try-error")
    if (any(failed)) stop("Replay failed in ", names(blocks)[i], ": ", results[[which(failed)[1L]]])
    saveRDS(results, paste0(path, ".partial"))
    stopifnot(file.rename(paste0(path, ".partial"), path))
    message(names(blocks)[i], ": ", nrow(b), " replications")
    results
  })
  res <- s2_replay_rows(parts)
  s2_csv(res, file.path(out, "rep_results.csv"))
  s2_csv(s2_replay_summary(res), file.path(out, "lr_policy_summary.csv"))
  file.create(file.path(out, "COMPLETE"))
  invisible(out)
}

if (sys.nframe() == 0L) s2_replay_main()
