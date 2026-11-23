#!/usr/bin/env Rscript
# Independent validation driver. Same frozen design and statistic as Phase 4,
# fresh disjoint seeds, and the approved conservative gate. Only the explicit
# formal mode generates cohorts; prepare and verify do not simulate data.

started <- proc.time()
root <- "data-raw"
manifest_path <- file.path(root, "conservative-tetrad-cell-manifest.csv")
generator_path <- file.path(root, "conservative-tetrad-design-manifest.R")
reference_path <- file.path(root, "phase4-null-references.txt")
prototype <- file.path(root, "tetrad-aggregate-prototype.R")
prototype_commit <- "957459fde598c988c48e23b37a4ecb762a8ba4f9"
stopifnot(unname(tools::md5sum(prototype)) == "df69d3521d479817214ab4b60df39ee3")
p3 <- new.env(parent = baseenv())
defs <- as.list(parse(prototype))
keys <- c("one_factor", "zero_diag", "sdo", "two_factor", "kl_one_factor",
          "starts", "helmert_contrasts", "cluster_tetrads", "simulate_cohort",
          "hotelling_p", "product_p", "S0", "S0_alt", "W", "h_vec", "H",
          "alternatives", "flip", "flip_sigma")
for (expr in defs) {
  if (!is.call(expr)) next
  assignment <- identical(expr[[1L]], as.name("<-"))
  if ((assignment && is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% keys) ||
      (assignment && identical(expr[[2L]], quote(W[1, 2]))) ||
      (identical(expr[[1L]], as.name("for")) && identical(expr[[2L]], as.name("loading")))) {
    eval(expr, p3)
  }
}
stopifnot(all(vapply(keys, exists, logical(1), envir = p3, inherits = FALSE)),
          length(p3$starts) == 12L, p3$W[1, 2] == p3$S0[1, 2] + .12,
          identical(p3$W, t(p3$W)))

m <- utils::read.csv(manifest_path, colClasses = c(
  "integer", "character", "character", "character", "integer", "integer",
  "character", "character", "character", "integer", "character", "character",
  "integer"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
phase4_seeds <- utils::read.csv(file.path(root, "phase4-cell-manifest.csv"))$seed
benchmark_forbidden <- local({
  set.seed(20261127L)
  sample.int(.Machine$integer.max, 44L)
})
forbidden_seeds <- unique(c(phase4_seeds, benchmark_forbidden,
                            20261123L, 20261124L, 20261125L, 20261126L, 20261127L))
draw_disjoint_seeds <- function() {
  set.seed(20261126L)
  repeat {
    candidate <- sample.int(.Machine$integer.max, 440L)
    if (!any(candidate %in% forbidden_seeds)) return(candidate)
  }
}
stopifnot(nrow(m) == 440L, identical(m$cell_index, seq_len(440L)),
          identical(m$cell_id, sprintf("CELL-%03d", seq_len(440L))),
          all(m$attempted == 1900L),
          identical(m$scale[m$arm == "null"],
                    ifelse(m$scenario[m$arm == "null"] == "heterogeneous_scales",
                           "heterogeneous", "none")),
          identical(m$seed, draw_disjoint_seeds()))
alt_rows <- which(m$arm == "alternative")
alt_ids <- sprintf("ALT-%03d", seq_along(alt_rows))
lambda <- c(.8, .7, .6, .5)
test_names <- c("signed", "product")

scales <- function(J) exp(seq(log(.5), log(2), length.out = J))

tetrad <- function(S) c(S[1, 2] * S[3, 4] - S[1, 3] * S[2, 4],
                        S[1, 2] * S[3, 4] - S[1, 4] * S[2, 3])

alt_design <- function(row) {
  j <- seq_len(row$J)
  s <- if (row$scale == "common") rep(1, row$J) else scales(row$J)
  group <- as.integer(j <= row$affected)
  if (row$scenario == "balanced_cancellation") {
    group <- ifelse(j %% 2L == 1L, 1L, 2L)
    w <- vapply(1:2, function(i) sum(s[group == i]^4), numeric(1))
    delta <- c(.12, -.12) * min(w) / w
    targets <- lapply(delta, function(d) {
      S <- p3$S0
      S[1, 2] <- S[2, 1] <- S[1, 2] + d
      S
    })
    t <- vapply(j, function(i) tetrad(s[i]^2 * targets[[group[i]]]), numeric(2))
    stopifnot(all(t[1, ] != 0), all(abs(rowSums(t)) <= 1e-12 * rowSums(abs(t))))
  } else {
    targets <- list(p3$alternatives[[row$scenario]])
  }
  list(group = group, s = s, targets = targets)
}

project <- function(target) {
  fits <- lapply(p3$starts, function(start) tryCatch(
    stats::optim(start, p3$kl_one_factor, target = target, method = "L-BFGS-B",
                 lower = c(rep(-2, 4), rep(1e-6, 4)),
                 upper = c(rep(2, 4), rep(5, 4))),
    error = function(e) NULL))
  valid <- vapply(fits, function(fit) {
    !is.null(fit) && fit$convergence == 0L && is.finite(fit$value) &&
      fit$value < 1e6 && all(is.finite(fit$par))
  }, logical(1))
  if (!any(valid)) stop("No converged admissible KL candidate")
  candidates <- which(valid)
  chosen <- candidates[which.min(vapply(fits[candidates], `[[`, numeric(1), "value"))]
  fit <- fits[[chosen]]
  list(loading = fit$par[1:4], psi = fit$par[5:8], kl = unname(as.numeric(fit$value)),
       start = chosen, convergence = fit$convergence,
       sigma = p3$one_factor(fit$par[1:4], fit$par[5:8]))
}

freeze_references <- function() {
  cache <- new.env(parent = emptyenv())
  project_once <- function(target) {
    key <- paste(sprintf("%a", target), collapse = ":")
    if (!exists(key, cache, inherits = FALSE)) assign(key, project(target), cache)
    get(key, cache, inherits = FALSE)
  }
  stats::setNames(lapply(alt_rows, function(i)
    lapply(alt_design(m[i, ])$targets, project_once)), paste0("Q-", alt_ids))
}

verify_references <- function(refs) {
  stopifnot(identical(names(refs), paste0("Q-", alt_ids)))
  for (k in seq_along(alt_ids)) {
    target <- alt_design(m[alt_rows[k], ])$targets
    set <- refs[[k]]
    stopifnot(length(set) == length(target))
    for (i in seq_along(set)) {
      q <- set[[i]]
      stopifnot(q$convergence == 0L, q$start %in% seq_along(p3$starts),
                all(is.finite(q$loading)), all(abs(q$loading) <= 2),
                all(q$psi >= 1e-6 & q$psi <= 5),
                identical(q$sigma, p3$one_factor(q$loading, q$psi)),
                min(eigen(q$sigma, symmetric = TRUE, only.values = TRUE)$values) > 1e-8,
                is.finite(q$kl), q$kl >= -1e-12,
                abs(q$kl - p3$kl_one_factor(c(q$loading, q$psi), target[[i]])) <= 1e-12)
    }
  }
  invisible(refs)
}

cell_sigmas <- function(i, refs) {
  row <- m[i, ]
  j <- seq_len(row$J)
  if (row$arm == "singular_null") return(NULL)
  if (row$arm == "null") {
    return(switch(row$scenario,
      homogeneous = rep(list(p3$S0), row$J),
      heterogeneous_loadings = lapply(j, function(k) if (k %% 2L) p3$S0 else p3$S0_alt),
      heterogeneous_scales = lapply(scales(row$J), function(s) s^2 * p3$S0),
      mixed_signs = lapply(j, function(k) if (k %% 2L) p3$flip_sigma(p3$S0) else p3$S0),
      near_boundary_psi001 = rep(list(p3$one_factor(lambda, c(.01, rep(.36, 3)))), row$J),
      near_boundary_psi005 = rep(list(p3$one_factor(lambda, c(.05, rep(.36, 3)))), row$J),
      exact_boundary_pd = rep(list(p3$one_factor(lambda, c(0, rep(.36, 3)))), row$J),
      stop("Unknown null scenario")))
  }
  target <- if (row$arm == "alternative") i else alt_rows[match(row$matched_alt_id, alt_ids)]
  d <- alt_design(m[target, ])
  q <- if (row$arm == "alternative") d$targets else
    lapply(refs[[row$matched_covariance_id]], `[[`, "sigma")
  stopifnot(length(q) == length(d$targets))
  lapply(j, function(k) d$s[k]^2 * if (d$group[k] == 0L) p3$S0 else q[[d$group[k]]])
}

verify_design <- function(refs) {
  verify_references(refs)
  for (i in seq_len(nrow(m))) {
    row <- m[i, ]
    stopifnot(row$J >= 3L, all(rep(5:10, length.out = row$J) >= 5L))
    if (row$arm %in% c("matched_calibration", "matched_audit")) {
      a <- m[alt_rows[match(row$matched_alt_id, alt_ids)], ]
      stopifnot(row$scenario == paste0("matched_", a$scenario),
                row$matched_covariance_id == paste0("Q-", row$matched_alt_id),
                all(row[c("J", "affected", "scale", "placement")] ==
                      a[c("J", "affected", "scale", "placement")]))
    }
    sigmas <- cell_sigmas(i, refs)
    if (row$arm != "singular_null") {
      stopifnot(length(sigmas) == row$J)
      for (S in sigmas) chol(S)
    }
  }
  for (arm in c("matched_calibration", "matched_audit"))
    stopifnot(identical(m$matched_alt_id[m$arm == arm], alt_ids))
  invisible(TRUE)
}

simulate_rank_one <- function(J, N) {
  signed <- array(0, c(N, J, 2))
  product <- matrix(0, N, J)
  for (j in seq_len(J)) {
    z <- matrix(stats::rnorm(N * 4L), N, 4L)
    t <- p3$cluster_tetrads(lapply(seq_len(4L), function(r) outer(z[, r], lambda)))
    signed[, j, ] <- t$signed
    product[, j] <- t$product
  }
  list(signed = signed, product = product)
}

sample_cell <- function(i, refs, seed) {
  row <- m[i, ]
  set.seed(seed)
  singular <- row$arm == "singular_null"
  sim <- if (singular) simulate_rank_one(row$J, row$attempted) else
    p3$simulate_cohort(cell_sigmas(i, refs), row$attempted)
  values <- cbind(signed = p3$hotelling_p(sim$signed), product = p3$product_p(sim$product))
  artifacts <- if (singular) colSums(is.finite(values)) else c(signed = 0L, product = 0L)
  if (!singular && any(is.finite(values) & (values < 0 | values > 1)))
    stop("Out-of-range p-value in ", row$cell_id)
  values[!is.finite(values) | singular] <- NA_real_
  share <- if (singular) NA_real_ else {
    x <- matrix(abs(sim$signed), nrow = row$attempted)
    fraction <- apply(x, 1L, max) / rowSums(x)
    if (any(is.finite(fraction))) mean(fraction[is.finite(fraction)]) else NA_real_
  }
  list(p = values, artifacts = artifacts, share = share)
}

interval <- function(R, N, wilson) {
  if (!N || is.na(R)) return(c(NA_real_, NA_real_))
  if (!wilson) return(unname(as.numeric(stats::binom.test(R, N)$conf.int)))
  p <- R / N
  z <- stats::qnorm(.975)
  mid <- p + z^2 / (2 * N)
  width <- z * sqrt(p * (1 - p) / N + z^2 / (4 * N^2))
  pmin(1, pmax(0, (mid + c(-1, 1) * width) / (1 + z^2 / N)))
}

cutoff <- function(p) {
  p <- sort(p[is.finite(p)])
  M <- length(p)
  if (M < 1800L)
    return(list(M = M, c = NA_real_, lo = NA_real_, hi = NA_real_, ties = NA_integer_))
  c <- p[floor(.05 * (M + 1L))]
  list(M = M, c = c, lo = p[max(1, stats::qbinom(.025, M, .05))],
       hi = p[min(M, stats::qbinom(.975, M, .05) + 1)], ties = sum(p == c))
}

report_rate <- function(p, c, wilson) {
  N <- length(p)
  A <- sum(is.finite(p))
  R <- if (is.na(c)) NA_integer_ else sum(p < c, na.rm = TRUE)
  ci <- interval(R, A, wilson)
  oi <- interval(R, N, wilson)
  c(attempted = N, available = A, rejected = R, conditional = if (A) R / A else NA,
    operational = R / N, conditional_lo = ci[1], conditional_hi = ci[2],
    operational_lo = oi[1], operational_hi = oi[2])
}

summarize_run <- function(samples, indices) {
  available_samples <- stats::setNames(samples, indices)
  do.call(rbind, lapply(indices, function(i) {
    row <- m[i, ]
    s <- available_samples[[as.character(i)]]
    alt <- row$arm == "alternative"
    singular <- row$arm == "singular_null"
    match_id <- if (alt) alt_ids[match(i, alt_rows)] else row$matched_alt_id
    k <- which(m$arm == "matched_calibration" & m$matched_alt_id == match_id)
    cal <- if (length(k)) available_samples[[as.character(k)]] else NULL
    do.call(rbind, lapply(test_names, function(test) {
      p <- s$p[, test]
      nominal <- report_rate(p, .05, alt)
      A <- nominal[["available"]]
      N <- nominal[["attempted"]]
      stopifnot(N == row$attempted)
      base <- data.frame(row[names(row) != "attempted"], test, generation_failures = 0L,
                         test_failures = if (singular) 0L else N - A,
                         structural_unavailable = if (singular) N else 0L,
                         finite_artifacts = unname(s$artifacts[test]),
                         signed_max_share = if (test == "signed") s$share else NA_real_)
      out <- data.frame(base, reference = "nominal", cutoff = .05, t(nominal),
                        nominal_audit_above_tolerance = if (row$arm == "matched_audit")
                          nominal[["conditional"]] > .07 else NA,
                        calibration_n = NA_integer_, ties = NA_integer_,
                        cutoff_lo = NA_real_, cutoff_hi = NA_real_,
                        sensitivity_cond_lo = NA_real_, sensitivity_cond_hi = NA_real_,
                        sensitivity_oper_lo = NA_real_, sensitivity_oper_hi = NA_real_)
      if (alt || row$arm == "matched_audit") {
        if (is.null(cal)) stop("Missing matched calibration cell")
        cc <- cutoff(cal$p[, test])
        lo <- report_rate(p, cc$lo, alt)
        hi <- report_rate(p, cc$hi, alt)
        out <- rbind(out, data.frame(base, reference = "matched", cutoff = cc$c,
          t(report_rate(p, cc$c, alt)), nominal_audit_above_tolerance = NA,
          calibration_n = cc$M, ties = cc$ties,
          cutoff_lo = cc$lo, cutoff_hi = cc$hi,
          sensitivity_cond_lo = lo[["conditional"]], sensitivity_cond_hi = hi[["conditional"]],
          sensitivity_oper_lo = lo[["operational"]], sensitivity_oper_hi = hi[["operational"]]))
      }
      out
    }))
  }))
}

upper95 <- function(R, A) {
  if (is.na(R) || !A) return(NA_real_)
  if (R >= A) return(1)
  stats::qbeta(.95, R + 1, A - R)
}

gate_results <- function(x, full = TRUE) {
  y <- x[x$reference == "nominal" & x$arm %in% c("alternative", "null"), ]
  y$upper95 <- mapply(upper95, y$rejected, y$available)
  y$size_pass <- y$power_pass <- y$availability_pass <- NA
  primary <- y$arm == "null" & y$J >= 25L &
    y$scenario %in% c("homogeneous", "heterogeneous_loadings", "mixed_signs",
                      "near_boundary_psi001", "near_boundary_psi005", "exact_boundary_pd")
  size_rows <- primary & y$test == "signed"
  y$size_pass[size_rows] <- !is.na(y$upper95[size_rows]) & y$upper95[size_rows] <= .07
  thresholds <- c(O30_25 = .65, O20_50 = .70, D20_100 = .60, F50_100 = .40, O30_50 = .90)
  t <- unname(thresholds[paste(y$scenario, y$J, sep = "_")])
  power <- which(y$test == "signed" & y$arm == "alternative" &
    y$scale == "common" & y$affected == y$J & !is.na(t))
  availability <- primary | (y$arm == "alternative" & y$scale == "common" & y$J >= 25L)
  y$availability_pass[availability] <- y$available[availability] / y$attempted[availability] >= .995
  if (full) stopifnot(sum(size_rows) == 18L, length(power) == 5L)
  y$power_pass[power] <- y$operational[power] >= t[power]
  y
}

verify_reports <- function() {
  indices <- seq_len(nrow(m))
  # Deterministic fake p-values; these exercise reporting, not the DGP.
  samples <- lapply(indices, function(i) {
    p <- if (m$arm[i] == "singular_null") rep(NA_real_, m$attempted[i]) else
      seq_len(m$attempted[i]) / m$attempted[i]
    list(p = cbind(signed = p, product = p),
         artifacts = c(signed = 0L, product = 0L), share = NA_real_)
  })
  results <- summarize_run(samples, indices)
  stopifnot(nrow(results) == (440L + 2L * 136L) * 2L,
            !anyDuplicated(names(results)), !anyDuplicated(results[c("cell_id", "test", "reference")]),
            all(results$attempted - results$available ==
                  results$test_failures + results$generation_failures + results$structural_unavailable))
  gates <- gate_results(results)
  stopifnot(all(gates$availability_pass[!is.na(gates$availability_pass)]),
            all(gates$size_pass[!is.na(gates$size_pass)]),
            identical(sum(!is.na(gates$power_pass)), 5L),
            !any(gates$power_pass, na.rm = TRUE))
}

benchmark_indices <- function() {
  sort(unlist(lapply(c(10L, 25L, 50L, 100L), function(J) {
    a <- which(m$arm == "alternative" & m$J == J)
    a <- a[c(1L, ceiling(length(a) / 2), length(a))]
    ids <- alt_ids[match(a, alt_rows)]
    c(a, which(m$matched_alt_id %in% ids),
      which(m$J == J & (m$scenario == "homogeneous" | m$arm == "singular_null")))
  })))
}

write_run <- function(dir, results, gates, samples, indices, seeds, benchmark) {
  stopifnot(dir.create(dir))
  csv <- function(x, name) utils::write.csv(x, file.path(dir, name), row.names = FALSE, na = "")
  csv(results, "rates.csv")
  csv(gates, "gates.csv")
  saveRDS(stats::setNames(samples, m$cell_id[indices]),
          file.path(dir, "cohort-p-values.rds"))
  stopifnot(all(file.copy(c(manifest_path, reference_path), dir)))
  cpu <- grep("^model name\\s*:", readLines("/proc/cpuinfo"), value = TRUE)
  metadata <- file.path(dir, "run-metadata.txt")
  inputs <- c(prototype, manifest_path, generator_path, reference_path,
              file.path(root, "conservative-tetrad-validation.R"),
              file.path(root, "conservative-tetrad-validation-protocol.md"))
  writeLines(c(paste("Mode:", if (benchmark) "benchmark" else "formal"),
               paste("CPU:", sub("^[^:]*:\\s*", "", cpu[1L])),
               paste("Frozen prototype commit:", prototype_commit),
               paste("Driver commit:", system2("git", c("rev-parse", "HEAD"), stdout = TRUE)),
               capture.output(sessionInfo()), capture.output(print(RNGkind())),
               capture.output(print(tools::md5sum(inputs))),
               "Cell IDs and actual seeds:", paste(m$cell_id[indices], seeds)),
             metadata)
}

main <- function(args) {
  if (identical(args, "prepare")) {
    refs <- freeze_references()
    verify_design(refs)
    text <- capture.output(dput(refs, control = c("keepNA", "keepInteger", "niceNames",
                                                "showAttributes", "hexNumeric")))
    writeLines(sub("[[:blank:]]+$", "", text), reference_path)
    return(invisible(NULL))
  }
  if (!length(args) || !args[1] %in% c("verify", "benchmark", "formal"))
    stop("Usage: Rscript data-raw/conservative-tetrad-validation.R prepare|verify|benchmark|formal")
  refs <- dget(reference_path)
  verify_design(refs)
  if (identical(args, "verify")) {
    stopifnot(identical(refs, freeze_references()),
              cutoff(rep(.02, 1800L))$ties == 1800L,
              is.na(cutoff(rep(.02, 1799L))$c),
              report_rate(c(.05, .01, NA), .05, FALSE)[["rejected"]] == 1,
              is.na(report_rate(rep(NA_real_, 2L), .05, FALSE)[["conditional"]]),
              upper95(114, 1900) <= .07, upper95(115, 1900) > .07,
              upper95(0, 1900) < .07, is.na(upper95(NA_real_, 1900)))
    verify_reports()
    cat("Verified all 440 design cells, independent seeds, and matched-null references; no cohorts generated.\n")
    return(invisible(NULL))
  }
  benchmark <- identical(args, "benchmark")
  if (!benchmark && !identical(args, c("formal", "--reviewed-freeze")))
    stop("Formal execution requires the reviewed freeze and explicit --reviewed-freeze flag")
  indices <- if (benchmark) benchmark_indices() else seq_len(nrow(m))
  if (benchmark) {
    stopifnot(length(indices) == 44L)
    set.seed(20261127L)
    seeds <- sample.int(.Machine$integer.max, length(indices))
    stopifnot(!any(seeds %in% m$seed), !any(seeds %in% phase4_seeds))
  } else {
    seeds <- m$seed
  }
  out_dir <- file.path(root, "conservative-tetrad-formal-output")
  if (!benchmark && file.exists(out_dir)) stop("Formal output directory already exists")
  if (benchmark) {
    out_dir <- tempfile("phase4-benchmark-")
    on.exit(unlink(out_dir, recursive = TRUE))
  }
  # Sequential execution; all 1,900 cohorts in a cell are generated in one batch.
  # A generation or driver error aborts the entire run before writing results.
  projection <- if (benchmark) system.time(invisible(freeze_references())) else NULL
  workload <- system.time({
    samples <- Map(function(i, seed) sample_cell(i, refs, seed), indices, seeds)
    results <- summarize_run(samples, indices)
    gates <- gate_results(results, full = !benchmark)
    write_run(out_dir, results, gates, samples, indices, seeds, benchmark)
  })
  total <- proc.time() - started
  cat("\nTotal timing, including input verification and metadata writes",
      "(excluding this timing footer):\n", file = file.path(out_dir, "run-metadata.txt"), append = TRUE)
  cat(capture.output(print(total)), sep = "\n",
      file = file.path(out_dir, "run-metadata.txt"), append = TRUE)
  if (benchmark) {
    print(sessionInfo())
    print(rbind(projections = projection, benchmark_44_cells = workload,
                benchmark_total = total, projected_full = total + 9 * workload))
  }
}

main(commandArgs(trailingOnly = TRUE))
