## Fresh ordinal-score pooling replications (research only; no package changes).
## Run FROM THE WORKTREE ROOT, e.g.:
##   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 POOL_SMOKE=true POOL_REPS=2 \
##     POOL_WORKERS=1 POOL_OUTPUT=/tmp/ordinal-pooling-smoke \
##     Rscript data-raw/sim_res_ordinal_pooling_extension.R
## Definition only (does not load devtools or fit anything):
##   POOL_DEFINE_ONLY=true Rscript data-raw/sim_res_ordinal_pooling_extension.R
## Full design opt-in example (still exploratory):
##   POOL_SMOKE=false POOL_REPS=20 POOL_SEED=918273 POOL_WORKERS=4 \
##     POOL_OUTPUT=data-local/ordinal-pooling-extension-v1 \
##     Rscript data-raw/sim_res_ordinal_pooling_extension.R
## Defaults: smoke=true, reps=2, workers=1, seed=918273 (NOT archive seed).
## POOL_SMOKE_GROUPS=2 or 3; smoke uses n=50/symmetric and J=1/G.
## Full design: n=50/500 x symmetric/skewed; nested J=1/10/50.
## POOL_ARM=unequal runs a separate unequal-size arm: each of the J cluster
## sizes is drawn as n_j * {0.5, 1, 1.5}, equally likely, preserving n_j as
## the expected cluster size. The drawn sizes are
## stored per checkpoint (`sizes`, `size_draw`) and per pool row (`size_draw`,
## `mean_size`, `min_size`). The model and null are unchanged; only cluster
## membership differs. The equal arm remains the default (POOL_ARM=equal).
## POOL_ALLOW_LARGE=true required for >200 reps. ~7,300 USABLE independent
## replications are needed for a .005 95% half-width near .05 (normal planning
## approximation). Neither a smoke batch nor the old 100-rep archive establishes
## calibration. Responses and J prefixes are paired, NOT independent replicates.
##
## Output schema (all RDS writes use same-directory temporary + atomic rename):
## manifest-v1.rds: immutable design/settings/options, RNG plan, source MD5s,
##   archive-manifest MD5 + contents, R/lavaan versions and git revision.
## cell-XX-rep-XXXXXX.rds: manifest, condition, replication, RNG before/after,
##   data MD5, local data.frame, components list, pools data.frame.
## local: response/cluster/setting/test, raw_T/raw_df (structural), T/df (local
##   reference df), scaling/trace1/trace2, convergence/admissibility/availability,
##   warnings/errors; component_id indexes exact args, resolved Options and tests.
## pools: method, setting/response/J/policy/cohort, actual IDs, full-cohort flag,
##   raw sum, structural df, local effective-df sum, reference df, scale/moments/p.
## results-v1.rds: manifest, pooled records, summary, contrasts; CSV copies of
##   the latter three tables. Summary: attempted/usable/unavailable/full counts,
##   rejection MCSE and Wilson CI; contrasts: paired rates, Wilson CIs,
##   rejection difference/paired MCSE, discordances, replication denominators.
## 'own_available' estimates each method on its own usable IDs; 'matched_all'
## recomputes ALL candidates on their common intersection (also across the two
## responses), so every reported contrast has identical contributing IDs.
## Available-statistic and admissible-only policies are kept separate. Empty
## cohorts have NA p-values, never nonrejections. Full-cohort rates are conditional
## on complete availability and have their OWN denominator.
##
## Numeric category scores, NOT ordered/categorical likelihood or WLSMV.
## All estimates are ML; inference formulas and information settings are explicit
## independent factors, not mislabeled estimator shortcuts. MLR_YB_mplus denotes
## the Mplus Yuan-Bentler formula, MLR_YB denotes original Yuan-Bentler; only the
## appropriate observed-Hessian setting is default-MLR-like. MLM_SB similarly
## means the SB formula, not a claim that all settings are shortcut defaults.
## The additional 'canonical_shortcut_like' comparison uses expected/structured
## for ML/SB/MLMVS and observed-Hessian/structured for both YB formulas. Each
## pool row's source_setting identifies the actual information choice, including
## in this deliberately mixed-setting comparison. No estimator shortcut is used.
## Global Satterthwaite is EXPERIMENTAL/APPROXIMATE: only complete independent
## configural MLMVS mean.var.adjusted components, C=sum(trace2)/sum(trace1),
## nu=sum(trace1)^2/sum(trace2), T=sum(raw_T)/C. No shifted MLMV, no Swain,
## no cross-cluster constraints, missing-data extension, or df substitution.
## No existing archive is used as a replication or overwritten. Single writer
## per output directory (lock); worker count can change on resume.

pool_source <- "data-raw/sim_res_ordinal_pooling_extension.R"
pool_parent <- "data-raw/sim_res_ordinal_information.R"

## Reuse ONLY audited definitions, not the parent's load_all()/runner. This also
## avoids altering INFO_DEFINE_ONLY or the caller's package/search-path state.
pool_helpers <- new.env(parent = globalenv())
pool_reuse <- c("info_model", "info_settings", "info_design", "info_integer",
                "info_attempt", "info_save", "info_restore_rng", "info_rng",
                "info_generate", "info_fit_args", "info_rate")
for (expr in parse(pool_parent)) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% pool_reuse) {
    eval(expr, pool_helpers)
  }
}
stopifnot(all(vapply(pool_reuse, exists, logical(1), envir = pool_helpers,
                     inherits = FALSE)))
pool_tests <- c("standard", "satorra.bentler", "yuan.bentler",
                "yuan.bentler.mplus", "mean.var.adjusted")
pool_methods <- c(ML = "standard", MLM_SB = "satorra.bentler",
                  MLR_YB = "yuan.bentler", MLR_YB_mplus = "yuan.bentler.mplus",
                  MLMVS_global_experimental = "mean.var.adjusted")

## Replication RNG planner keyed to the (possibly extended) design length.
## Mirrors the audited info_rng() substream scheme but takes the number of
## design cells explicitly, so the unequal arm (8 cells) is planned correctly.
pool_rng <- function(seed, reps, n_cells) {
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old <- if (had_seed) get(".Random.seed", .GlobalEnv) else NULL
  on.exit(pool_helpers$info_restore_rng(kind, had_seed, old), add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  stream <- .Random.seed
  lapply(seq_len(n_cells), function(i) {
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

## Unequal-size arm uses three size multipliers symmetrically around the nominal
## cluster size, so the expected total N matches the corresponding equal-size
## condition. Sampling advances the current replication stream; the actual size
## vector is stored in every checkpoint.
pool_sizes <- function(condition, J) {
  if (!"sizes" %in% names(condition) || identical(condition$sizes, "equal")) {
    return(rep(condition$n_j, J))
  }
  if (!identical(condition$sizes, "mixed")) {
    stop("Unknown sizes pattern: ", condition$sizes, call. = FALSE)
  }
  as.integer(round(condition$n_j * sample(c(.5, 1, 1.5), J, replace = TRUE)))
}

pool_generate <- function(condition, N) {
  f <- rnorm(N)
  y <- vapply(1:4, function(k) .7 * f + sqrt(.51) * rnorm(N), numeric(N))
  colnames(y) <- paste0("y", 1:4)
  probs <- if (condition$shape == "symmetric") rep(.2, 5L) else c(.6, .2, .1, .07, .03)
  cuts <- qnorm(cumsum(probs)[-5L])
  list(continuous = as.data.frame(y),
       ordinal = as.data.frame(apply(y, 2L, function(z) findInterval(z, cuts) + 1L)))
}

pool_hash_object <- function(x) {
  p <- tempfile("pool-hash-")
  on.exit(unlink(p))
  saveRDS(x, p, version = 3)
  unname(tools::md5sum(p))
}
pool_scalar <- function(x) if (is.numeric(x) && length(x) == 1L) as.numeric(x) else NA_real_

pool_local <- function(dat, cluster, response, settings) {
  rows <- components <- vector("list", nrow(settings))
  for (i in seq_len(nrow(settings))) {
    setting <- settings[i, ]
    args <- pool_helpers$info_fit_args(dat, setting)
    args$test <- pool_tests
    ## Fresh fit for each information setting: no private-slot cache mutation.
    at <- pool_helpers$info_attempt({
      fit <- do.call(lavaan::cfa, args)
      list(tests = lavaan::lavInspect(fit, "test"),
           options = lavaan::lavInspect(fit, "options"),
           converged = isTRUE(lavaan::lavInspect(fit, "converged")),
           admissible = isTRUE(lavaan::lavInspect(fit, "post.check")),
           nobs = sum(lavaan::lavInspect(fit, "nobs")))
    })
    ok <- !nzchar(at$error)
    z <- if (ok) at$value else list()
    id <- paste(response, cluster, setting$setting, sep = "/")
    args$data <- NULL
    components[[i]] <- list(component_id = id, arguments = args,
      resolved_options = z$options, tests = z$tests, nobs = z$nobs,
      data_md5 = pool_hash_object(dat), warnings = at$warnings, error = at$error)
    rows[[i]] <- do.call(rbind, lapply(pool_tests, function(test) {
      v <- z$tests[[test]]
      raw <- z$tests$standard
      T <- pool_scalar(v$stat); df <- pool_scalar(v$df)
      scale <- if (test == "standard") 1 else pool_scalar(v$scaling.factor)
      m1 <- pool_scalar(v$trace.UGamma); m2 <- pool_scalar(v$trace.UGamma2)
      valid <- ok && isTRUE(z$converged) && is.finite(T) && T >= 0 &&
        is.finite(df) && df > 0 && is.finite(scale) && scale > 0
      if (test == "mean.var.adjusted") {
        ## Use direct moments only; unsupported components remain unavailable.
        valid <- valid && is.finite(m1) && m1 > 0 && is.finite(m2) && m2 > 0 &&
          is.finite(pool_scalar(raw$stat)) && pool_scalar(raw$stat) >= 0 &&
          isTRUE(all.equal(scale, m2/m1, tolerance = 1e-7)) &&
          isTRUE(all.equal(df, m1^2/m2, tolerance = 1e-7)) &&
          isTRUE(all.equal(T, pool_scalar(raw$stat)/scale, tolerance = 1e-7))
      }
      reason <- if (valid) "" else if (nzchar(at$error)) at$error else if (!isTRUE(z$converged)) {
        "fit did not converge"
      } else "missing/invalid test statistic, df, scale or MLMVS moment identity"
      data.frame(component_id = id, response = response, cluster = cluster,
        n_j = nrow(dat), setting = setting$setting, estimator = "ML", test = test,
        converged = isTRUE(z$converged), admissible = isTRUE(z$admissible),
        available = valid, unavailable_reason = reason,
        T = T, df = df, scaling = scale, trace1 = m1, trace2 = m2,
        raw_T = pool_scalar(raw$stat), raw_df = pool_scalar(raw$df),
        warnings = at$warnings, error = at$error, stringsAsFactors = FALSE)
    }))
  }
  list(local = do.call(rbind, rows), components = components)
}

pool_aggregate <- function(z, method) {
  ans <- c(raw_T_sum = NA, structural_df = NA, local_df_sum = NA,
           trace1_sum = NA, trace2_sum = NA, scale = NA, T = NA, df = NA, p = NA)
  if (!nrow(z)) return(ans)
  raw <- sum(z$raw_T); structural <- sum(z$raw_df)
  local_df <- sum(z$df)
  m1 <- sum(z$trace1); m2 <- sum(z$trace2)
  if (method == "MLMVS_global_experimental") {
    stopifnot(all(z$test == "mean.var.adjusted"), all(z$trace1 > 0),
              all(z$trace2 > 0))
    scale <- m2/m1; df <- m1^2/m2; numerator <- raw
  } else {
    ## Match pool_cluster_chisq(): use the selected test's df for both the
    ## scale weights and reference distribution. For ordinary ML this equals
    ## structural df; robust tests can report their own effective df.
    df <- local_df
    scale <- sum(z$scaling * z$df)/local_df
    ## Match the package's reconstruction from selected local tests. Keep the
    ## sum of raw standard statistics as a separate diagnostic above.
    numerator <- sum(z$T * z$scaling)
  }
  T <- numerator/scale
  c(raw_T_sum = raw, structural_df = structural, local_df_sum = local_df,
    trace1_sum = m1, trace2_sum = m2, scale = scale, T = T, df = df,
    p = pchisq(T, df, lower.tail = FALSE))
}

pool_pools <- function(local, Js) {
  out <- list()
  canonical <- c(ML = "expected_structured", MLM_SB = "expected_structured",
    MLR_YB = "hessian_structured", MLR_YB_mplus = "hessian_structured",
    MLMVS_global_experimental = "expected_structured")
  for (setting in c(unique(local$setting), "canonical_shortcut_like")) for (J in Js) {
    x <- local[local$cluster <= J, ]
    for (policy in c("available", "admissible")) {
      candidates <- list()
      for (response in c("continuous", "ordinal")) for (method in names(pool_methods)) {
        source_setting <- if (setting == "canonical_shortcut_like") canonical[[method]] else setting
        z <- x[x$response == response & x$test == pool_methods[[method]] &
                 x$setting == source_setting, ]
        z <- z[z$available & (policy == "available" | z$admissible), ]
        candidates[[paste(response, method, sep = ":")]] <- z
      }
      common <- Reduce(intersect, lapply(candidates, function(z) z$cluster))
      for (response in c("continuous", "ordinal")) for (method in names(pool_methods)) {
        z <- candidates[[paste(response, method, sep = ":")]]
        for (cohort in c("own_available", "matched_all")) {
          y <- if (cohort == "matched_all") z[z$cluster %in% common, ] else z
          y <- y[order(y$cluster), ]
          out[[length(out) + 1L]] <- data.frame(setting = setting, response = response,
            source_setting = if (setting == "canonical_shortcut_like") canonical[[method]] else setting,
            method = method, J = J, policy = policy, cohort = cohort,
            experimental = method == "MLMVS_global_experimental",
            n_clusters = nrow(y), full_cohort = nrow(y) == J,
            cluster_ids = paste(y$cluster, collapse = ","),
            as.list(pool_aggregate(y, method)), stringsAsFactors = FALSE)
        }
      }
    }
  }
  do.call(rbind, out)
}

pool_replication <- function(condition, replication, rng, manifest) {
  kind <- RNGkind(); had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", .GlobalEnv) else NULL
  on.exit(pool_helpers$info_restore_rng(kind, had, old))
  assign(".Random.seed", rng, .GlobalEnv)
  J <- max(manifest$J)
  sizes <- pool_sizes(condition, J)
  generated <- pool_generate(condition, N = sum(sizes))
  offsets <- c(0L, cumsum(sizes))
  locals <- components <- list()
  for (response in names(generated)) for (j in seq_len(J)) {
    dat <- generated[[response]][seq.int(offsets[[j]] + 1L, offsets[[j + 1L]]), ]
    stopifnot(!anyNA(dat), nrow(dat) == sizes[[j]])
    z <- pool_local(dat, j, response, manifest$settings)
    z$local$size_pattern <- if ("sizes" %in% names(condition)) {
      condition$sizes[[1L]]
    } else {
      "equal"
    }
    locals[[length(locals)+1L]] <- z$local
    components <- c(components, z$components)
  }
  local <- do.call(rbind, locals)
  pools <- pool_pools(local, manifest$J)
  for (nm in names(condition)) pools[[nm]] <- condition[[nm]]
  pools$replication <- replication
  pools$size_draw <- paste(sizes, collapse = ",")
  pools$mean_size <- mean(sizes)
  pools$min_size <- min(sizes)
  pools$total_n <- sum(sizes)
  list(manifest = manifest, condition = condition, replication = replication,
       rng_before = rng, rng_after = get(".Random.seed", .GlobalEnv),
       sizes = sizes, generated_md5 = pool_hash_object(generated), local = local,
       components = components, pools = pools)
}

pool_validate <- function(x, condition, replication, rng, manifest) {
  stopifnot(identical(x$manifest, manifest), identical(x$condition, condition),
    identical(x$replication, replication), identical(x$rng_before, rng),
    length(x$rng_after) == length(rng), length(x$generated_md5) == 1L)
  l <- x$local
  stopifnot(nrow(l) == 2L * max(manifest$J) * nrow(manifest$settings) * length(pool_tests),
    !anyDuplicated(l[c("response", "cluster", "setting", "test")]),
    setequal(l$cluster, seq_len(max(manifest$J))),
    setequal(l$response, c("continuous", "ordinal")),
    all(l$raw_df[is.finite(l$raw_df)] == 2),
    length(x$components) == 2L * max(manifest$J) * nrow(manifest$settings))
  expected_sizes <- if ("sizes" %in% names(condition) && identical(condition$sizes, "mixed")) {
    allowed <- round(condition$n_j * c(.5, 1, 1.5))
    stopifnot(all(x$sizes %in% allowed), min(x$sizes) > 4L)
    x$sizes
  } else rep(condition$n_j, max(manifest$J))
  stopifnot(identical(x$sizes, expected_sizes))
  ## Each cluster's rows must carry its drawn size.
  stopifnot(all(vapply(split(l$n_j, l$cluster), function(v) length(unique(v)) == 1L, logical(1))),
    identical(as.integer(tapply(l$n_j, l$cluster, function(v) v[[1L]])),
              as.integer(expected_sizes)))
  ## Detect damaged/stale derived pools too; no refits on resume.
  p <- pool_pools(l, manifest$J)
  stopifnot(identical(x$pools[names(p)], p))
  invisible(TRUE)
}

pool_extend_design <- function(design, arm) {
  if (identical(arm, "equal")) {
    design$sizes <- "equal"
    return(design)
  }
  if (!identical(arm, "unequal")) stop("Unknown POOL_ARM: ", arm, call. = FALSE)
  design$sizes <- "mixed"
  design$cell_id <- seq_len(nrow(design))
  design
}

pool_groups <- function(x, dimensions) {
  split(x, do.call(paste, c(x[dimensions], sep = "|")))
}
pool_summary <- function(pools) {
  dims <- c("cell_id", "n_j", "shape", "sizes", "setting", "response", "method", "J", "policy", "cohort")
  dims <- dims[dims %in% names(pools)]
  do.call(rbind, lapply(pool_groups(pools, dims), function(x) {
    do.call(rbind, lapply(c("available", "full_cohort"), function(scope) {
      keep <- is.finite(x$p) & (scope == "available" | x$full_cohort)
      r <- pool_helpers$info_rate(as.numeric(x$p[keep] < .05))
      data.frame(x[1L, dims], scope = scope, attempted = nrow(x),
        available = sum(is.finite(x$p)), unavailable = sum(!is.finite(x$p)),
        full_available = sum(is.finite(x$p) & x$full_cohort), usable = r["n"],
        rejection = r["rate"], mcse = r["mcse"], lower = r["lower"], upper = r["upper"],
        mean_clusters = mean(x$n_clusters),
        mean_cluster_size = if ("mean_size" %in% names(x)) mean(x$mean_size) else NA_real_,
        mean_total_n = if ("total_n" %in% names(x)) mean(x$total_n) else NA_real_,
        row.names = NULL)
    }))
  }))
}
pool_contrasts <- function(pools) {
  ## All method/response pairs within each setting, NEVER unmatched own cohorts.
  dims <- c("cell_id", "n_j", "shape", "sizes", "setting", "J", "policy")
  dims <- dims[dims %in% names(pools)]
  x <- pools[pools$cohort == "matched_all", ]
  x$candidate <- paste(x$response, x$method, sep = ":")
  do.call(rbind, lapply(pool_groups(x, dims), function(z) {
    pairs <- combn(unique(z$candidate), 2L, simplify = FALSE)
    do.call(rbind, lapply(pairs, function(pair) {
      a <- z[z$candidate == pair[1L], ]; b <- z[z$candidate == pair[2L], ]
      b <- b[match(a$replication, b$replication), ]
      stopifnot(identical(a$cluster_ids, b$cluster_ids), !anyNA(b$replication))
      do.call(rbind, lapply(c("available", "full_cohort"), function(scope) {
        keep <- is.finite(a$p) & is.finite(b$p) &
          (scope == "available" | (a$full_cohort & b$full_cohort))
        ya <- as.numeric(a$p[keep] < .05); yb <- as.numeric(b$p[keep] < .05)
        ra <- pool_helpers$info_rate(ya); rb <- pool_helpers$info_rate(yb)
        delta <- ya-yb; n <- length(delta)
        data.frame(z[1L, dims], a = pair[1L], b = pair[2L], scope = scope,
          attempted = nrow(a), paired = n, unavailable_pair = sum(!is.finite(a$p) | !is.finite(b$p)),
          rejection_a = ra["rate"], a_lower = ra["lower"], a_upper = ra["upper"],
          rejection_b = rb["rate"], b_lower = rb["lower"], b_upper = rb["upper"],
          difference = if (n) mean(delta) else NA_real_,
          paired_mcse = if (n > 1L) sd(delta)/sqrt(n) else NA_real_,
          a_only = sum(delta == 1), b_only = sum(delta == -1), row.names = NULL)
      }))
    }))
  }))
}

run_pooling_extension <- function() {
  stopifnot(file.exists("DESCRIPTION"))
  if (!requireNamespace("lavaan", quietly = TRUE)) stop("Install lavaan first.")
  flag <- function(name, default) {
    x <- Sys.getenv(name, default)
    if (!x %in% c("true", "false")) stop(name, " must be true or false")
    x == "true"
  }
  smoke <- flag("POOL_SMOKE", "true")
  reps <- pool_helpers$info_integer("POOL_REPS", 2L)
  workers <- pool_helpers$info_integer("POOL_WORKERS", 1L)
  seed <- pool_helpers$info_integer("POOL_SEED", 918273L)
  arm <- Sys.getenv("POOL_ARM", "equal")
  if (!arm %in% c("equal", "unequal")) stop("POOL_ARM must be 'equal' or 'unequal'.")
  if (reps > 200L && !flag("POOL_ALLOW_LARGE", "false")) stop("Set POOL_ALLOW_LARGE=true explicitly.")
  ## Archive seed is forbidden: fresh streams rather than reused pilot draws.
  archive_path <- "data-local/ordinal-information-100/manifest.rds"
  archive <- if (file.exists(archive_path)) readRDS(archive_path) else NULL
  if (seed %in% c(20261118L, archive$seed)) stop("Choose a fresh seed, not the archive seed.")
  design <- pool_extend_design(pool_helpers$info_design(), arm)
  Js <- c(1L, 10L, 50L)
  if (smoke) {
    G <- pool_helpers$info_integer("POOL_SMOKE_GROUPS", 3L)
    if (!G %in% 2:3) stop("Smoke groups must be 2 or 3.")
    design <- design[1L, , drop = FALSE]; Js <- c(1L, G)
  }
  output <- Sys.getenv("POOL_OUTPUT", if (smoke)
    "data-local/ordinal-pooling-extension-smoke-v1" else
    if (identical(arm, "unequal")) "data-local/ordinal-pooling-extension-unequal-v1" else
      "data-local/ordinal-pooling-extension-v1")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  output <- normalizePath(output, mustWork = TRUE)
  if (length(list.files(output, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(file.path(output, "manifest-v1.rds"))) stop("Output is nonempty without extension manifest; use a new directory.")
  lock <- file.path(output, ".runner-lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Output locked; another runner or stale lock: ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  code <- c(pool_source, pool_parent, "DESCRIPTION", sort(list.files("R", full.names = TRUE)))
  revision <- tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE), error = function(e) "unknown")
  ## Plan replication streams against the EXTENDED design (the reused
  ## info_rng() is keyed to the parent's four-cell design and would index out
  ## of bounds for the unequal arm).
  states <- pool_rng(seed, reps, nrow(design))
  manifest <- list(schema = "ordinal-pooling-extension-v1", smoke = smoke,
    arm = arm, design = design, reps = reps, seed = seed, J = Js, model = pool_helpers$info_model,
    settings = pool_helpers$info_settings, tests = pool_tests, methods = pool_methods,
    fit_arguments_template = lapply(seq_len(nrow(pool_helpers$info_settings)), function(i) {
      a <- pool_helpers$info_fit_args(NULL, pool_helpers$info_settings[i, ]); a$test <- pool_tests; a
    }), rng = "L'Ecuyer-CMRG: condition streams, replication substreams",
    source_md5 = tools::md5sum(code), git_revision = revision,
    R = R.version.string, lavaan = as.character(utils::packageVersion("lavaan")),
    lavaan_path = find.package("lavaan"), archive_manifest = archive,
    archive_manifest_md5 = if (!is.null(archive)) tools::md5sum(archive_path) else NULL,
    alpha = .05, complete_data = TRUE, constraint = "configural", swain = FALSE,
    global_status = "experimental/approximate", matched_across_responses = TRUE)
  path <- file.path(output, "manifest-v1.rds")
  if (file.exists(path)) {
    if (!identical(readRDS(path), manifest)) stop("Manifest differs: use a NEW POOL_OUTPUT.")
  } else pool_helpers$info_save(manifest, path)
  jobs <- expand.grid(cell = seq_len(nrow(design)), replication = seq_len(reps))
  work <- function(i) {
    job <- jobs[i, ]; condition <- design[job$cell, , drop = FALSE]
    rng <- states[[condition$cell_id]][[job$replication]]
    p <- file.path(output, sprintf("cell-%02d-rep-%06d.rds", condition$cell_id, job$replication))
    if (file.exists(p)) {
      pool_validate(readRDS(p), condition, job$replication, rng, manifest)
    } else {
      x <- pool_replication(condition, job$replication, rng, manifest)
      pool_validate(x, condition, job$replication, rng, manifest)
      pool_helpers$info_save(x, p)
    }
    p
  }
  paths <- if (workers == 1L) lapply(seq_len(nrow(jobs)), work) else {
    if (.Platform$OS.type == "windows") stop("Parallel mode requires fork support; use POOL_WORKERS=1.")
    parallel::mclapply(seq_len(nrow(jobs)), work, mc.cores = workers,
                      mc.set.seed = FALSE, mc.preschedule = FALSE)
  }
  if (any(vapply(paths, inherits, logical(1), "try-error"))) stop("Worker failed; inspect and resume.")
  pools <- do.call(rbind, lapply(paths, function(p) readRDS(p)$pools))
  summary <- pool_summary(pools); contrasts <- pool_contrasts(pools)
  pool_helpers$info_save(list(manifest = manifest, pools = pools, summary = summary,
    contrasts = contrasts), file.path(output, "results-v1.rds"))
  for (name in c("pools", "summary", "contrasts")) {
    tmp <- tempfile(".csv-", tmpdir = output)
    tryCatch({
      utils::write.csv(get(name), tmp, row.names = FALSE)
      if (!file.rename(tmp, file.path(output, paste0(name, ".csv")))) stop("CSV rename failed")
    }, finally = unlink(tmp))
  }
  message("Completed ", nrow(jobs), " independent datasets (paired responses); output: ", output)
  invisible(list(summary = summary, contrasts = contrasts))
}
if (Sys.getenv("POOL_DEFINE_ONLY", "false") != "true") run_pooling_extension()
