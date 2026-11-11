test_that("pool_cluster_mi aggregates candidate MIs and adjusts p-values", {
  skip_if_not_installed("lavaan")
  dat <- lavaan::Demo.twolevel
  dat <- dat[dat$cluster <= 4, , drop = FALSE]
  model <- '
    level: 1
      fw =~ y1 + y2 + y3 + y4
    level: 2
      y1 ~~ y2 + y3 + y4
      y2 ~~ y3 + y4
      y3 ~~ y4
  '
  ref <- suppressWarnings(lavaan::cfa(model, data = dat, cluster = "cluster"))
  cf <- cluster_fit(ref, constraint = "none", return_lavaan = TRUE,
                    warn = FALSE, check.gradient = FALSE)
  fits <- cluster_lavaan_fits(cf)
  good <- names(fits)[vapply(fits, inherits, logical(1), what = "lavaan")]
  cf <- cf[as.character(cf$cluster) %in% good, , drop = FALSE]
  attr(cf, "lavaan_fits") <- fits[good]
  cf$admissible <- TRUE

  got <- pool_cluster_mi(cf, op = "~~")
  expect_true(nrow(got) > 0)
  expect_true(all(got$op == "~~"))
  expect_true(all(got$df.pooled == got$n_clusters))
  expect_equal(got$p.value, stats::pchisq(
    got$mi.pooled, got$df.pooled, lower.tail = FALSE
  ))
  expect_equal(got$p.value.adj, stats::p.adjust(got$p.value, method = "BH"))
  expect_true(all(got$proportion_epc_positive >= 0 &
                  got$proportion_epc_positive <= 1))
  expect_true(all(vapply(got$clusters, length, integer(1)) == nrow(cf)))

  fits <- cluster_lavaan_fits(cf)
  per_fit <- lapply(fits, lavaan::modindices)
  first <- per_fit[[1L]]
  pair <- first[first$op == "~~" & first$lhs != first$rhs, ][1, ]
  same <- vapply(per_fit, function(mi) {
    mi$mi[mi$lhs == pair$lhs & mi$op == pair$op & mi$rhs == pair$rhs][1]
  }, numeric(1))
  row <- got[got$lhs == pair$lhs & got$op == pair$op & got$rhs == pair$rhs, ]
  expect_equal(row$mi.pooled, sum(same))
  expect_equal(row$n_clusters, length(same))
  expect_equal(row$df.pooled, length(same))
  expect_equal(row$p.value, pchisq(sum(same), df = length(same), lower.tail = FALSE))
  expect_equal(row$clusters[[1]], names(fits))

  mixed <- cf
  mixed$admissible <- rep(c(TRUE, FALSE, NA), length.out = nrow(mixed))
  mixed_ids <- as.character(mixed$cluster[
    !is.na(mixed$admissible) & mixed$admissible
  ])
  filtered <- pool_cluster_mi(mixed, op = "~~", adjust = NULL)
  expected <- lapply(fits[mixed_ids], lavaan::modindices)
  pair_expected <- vapply(expected, function(mi) {
    mi$mi[mi$lhs == pair$lhs & mi$op == pair$op & mi$rhs == pair$rhs][1]
  }, numeric(1))
  filtered_pair <- filtered[filtered$lhs == pair$lhs & filtered$op == pair$op &
                              filtered$rhs == pair$rhs, ]
  expect_equal(filtered_pair$mi.pooled, sum(pair_expected))
  expect_equal(filtered_pair$clusters[[1]], mixed_ids)
  expect_equal(filtered_pair$df.pooled, length(mixed_ids))

  raw <- pool_cluster_mi(cf, op = "~~", adjust = NULL, admissible = FALSE)
  expect_false("p.value.adj" %in% names(raw))
  expect_true(all(raw$n_clusters >= got$n_clusters))

  chosen <- names(fits)[c(1L, 3L)]
  selected <- pool_cluster_mi(cf, op = "~~", clusters = chosen,
                              admissible = FALSE, adjust = NULL)
  expect_true(all(vapply(selected$clusters, function(ids) {
    setequal(ids, chosen)
  }, logical(1))))
  expect_error(pool_cluster_mi(cf, clusters = "not-a-cluster"),
               "Unknown cluster ID")
  expect_error(pool_cluster_mi(cf, clusters = NA), "clusters.*character/numeric")
})

test_that("pool_cluster_mi validates the input and requires stored fits", {
  expect_error(pool_cluster_mi(data.frame()), "cluster_fit")
  cf <- structure(data.frame(cluster = 1L), class = c("cluster_fit", "data.frame"))
  expect_error(pool_cluster_mi(cf), "No lavaan objects stored")
})

test_that("pool_cluster_mi rejects statistic-dependent filters and invalid options", {
  skip_if_not_installed("lavaan")
  dat <- lavaan::Demo.twolevel
  dat <- dat[dat$cluster <= 3, , drop = FALSE]
  model <- '
    level: 1
      fw =~ y1 + y2 + y3 + y4
    level: 2
      y1 ~~ y2 + y3 + y4
      y2 ~~ y3 + y4
      y3 ~~ y4
  '
  ref <- suppressWarnings(lavaan::cfa(model, data = dat, cluster = "cluster"))
  cf <- cluster_fit(ref, constraint = "none", return_lavaan = TRUE,
                    warn = FALSE, check.gradient = FALSE)
  fits <- cluster_lavaan_fits(cf)
  good <- names(fits)[vapply(fits, inherits, logical(1), what = "lavaan")]
  cf <- cf[as.character(cf$cluster) %in% good, , drop = FALSE]
  attr(cf, "lavaan_fits") <- fits[good]
  expect_error(pool_cluster_mi(cf, minimum_value = 0.1), "filter candidate parameters")
  expect_error(pool_cluster_mi(cf, minimum_val = 0.1), "filter candidate parameters")
  expect_error(pool_cluster_mi(cf, minimum.value = 0.1), "filter candidate parameters")
  expect_error(pool_cluster_mi(cf, maximum_number = 5), "filter candidate parameters")
  expect_error(pool_cluster_mi(cf, maximum_num = 1), "filter candidate parameters")
  expect_error(pool_cluster_mi(cf, maximum.number = 1), "filter candidate parameters")
  expect_error(pool_cluster_mi(cf, free_remove = FALSE), "already-free")
  expect_error(pool_cluster_mi(cf, free.remove = FALSE), "already-free")
  expect_error(pool_cluster_mi(cf, free_remove = 0), "must be TRUE")
  expect_error(pool_cluster_mi(cf, free_remove = NA), "must be TRUE")
  expect_error(pool_cluster_mi(cf, free_rem = 0), "must be TRUE")
  expect_error(pool_cluster_mi(cf, na_remove = TRUE), "controlled internally")
  expect_error(pool_cluster_mi(cf, na.remove = TRUE), "controlled internally")
  for (bad in list(NA, numeric(), c(TRUE, FALSE), 1, "TRUE")) {
    expect_error(pool_cluster_mi(cf, admissible = bad), "non-missing logical")
  }
  expect_error(pool_cluster_mi(cf, information = "bogus"), "information")
})

test_that("pool_cluster_mi exposes partial failure and inference qualifications", {
  skip_if_not_installed("lavaan")
  dat <- lavaan::Demo.twolevel
  dat <- dat[dat$cluster <= 3, , drop = FALSE]
  model <- '
    level: 1
      fw =~ y1 + y2 + y3 + y4
    level: 2
      y1 ~~ y2 + y3 + y4
      y2 ~~ y3 + y4
      y3 ~~ y4
  '
  ref <- suppressWarnings(lavaan::cfa(model, data = dat, cluster = "cluster"))
  cf <- cluster_fit(ref, constraint = "none", return_lavaan = TRUE,
                    warn = FALSE, check.gradient = FALSE)
  fits <- cluster_lavaan_fits(cf)
  good <- names(fits)[vapply(fits, inherits, logical(1), what = "lavaan")]
  cf <- cf[as.character(cf$cluster) %in% good, , drop = FALSE]
  attr(cf, "lavaan_fits") <- fits[good]
  cf$admissible <- TRUE
  fits <- cluster_lavaan_fits(cf)
  invalid_id <- names(fits)[1]
  missing_id <- names(fits)[2]
  fits[[invalid_id]] <- list(not = "lavaan")
  fits[[missing_id]] <- NULL
  attr(cf, "lavaan_fits") <- fits

  expect_warning(result <- pool_cluster_mi(cf), "2 of 3 selected cluster")
  failures <- attr(result, "mi_failures")
  expect_setequal(failures$cluster, c(invalid_id, missing_id))
  expect_match(failures$reason[failures$cluster == invalid_id], "not a lavaan fit")
  expect_match(failures$reason[failures$cluster == missing_id], "No stored lavaan fit")
  expect_true(all(vapply(result$clusters, function(ids) !invalid_id %in% ids && !missing_id %in% ids,
                         logical(1))))

  attr(cf, "constraint") <- "loadings"
  attr(cf, "is_scaled") <- TRUE
  qualified <- suppressWarnings(pool_cluster_mi(cf))
  expect_true(all(grepl("reuse reference estimates", qualified$inference_note)))
  expect_true(all(grepl("not robustly scaled", qualified$inference_note)))

  cf$admissible <- FALSE
  expect_error(pool_cluster_mi(cf), "No selected clusters")
})

test_that("pool_cluster_mi accounts for candidate-level unavailable indices", {
  skip_if_not_installed("lavaan")
  dat <- lavaan::Demo.twolevel
  dat <- dat[dat$cluster <= 3, , drop = FALSE]
  model <- '
    level: 1
      fw =~ y1 + y2 + y3 + y4
    level: 2
      y1 ~~ y2 + y3 + y4
      y2 ~~ y3 + y4
      y3 ~~ y4
  '
  ref <- suppressWarnings(lavaan::cfa(model, data = dat, cluster = "cluster"))
  cf <- cluster_fit(ref, constraint = "none", return_lavaan = TRUE,
                    warn = FALSE, check.gradient = FALSE)
  fits <- cluster_lavaan_fits(cf)
  good <- names(fits)[vapply(fits, inherits, logical(1), what = "lavaan")]
  cf <- cf[as.character(cf$cluster) %in% good, , drop = FALSE]
  fits <- fits[good]
  attr(cf, "lavaan_fits") <- fits
  cf$admissible <- TRUE

  original <- clustinvar:::.cluster_modindices
  calls <- 0L
  target <- NULL
  fixed_key <- NULL
  injected <- function(fit, information, na_remove_formal, dots) {
    calls <<- calls + 1L
    mi <- original(fit, information, na_remove_formal, dots)
    if (calls == 1L) {
      candidate <- which(is.finite(mi$mi))[1L]
      target <<- mi[candidate, c("lhs", "op", "rhs"), drop = FALSE]
      mi$mi[candidate] <- NA_real_

      fixed <- lavaan::parameterTable(fit)
      fixed <- fixed[fixed$free == 0L, c("lhs", "op", "rhs"), drop = FALSE]
      fixed_key <<- paste(fixed$lhs[1], fixed$op[1], fixed$rhs[1])
      fixed_row <- mi[1, , drop = FALSE]
      fixed_row$lhs <- fixed$lhs[1]
      fixed_row$op <- fixed$op[1]
      fixed_row$rhs <- fixed$rhs[1]
      fixed_row$mi <- NA_real_
      mi <- rbind(mi, fixed_row)
    }
    mi
  }
  local_mocked_bindings(.cluster_modindices = injected)

  expect_warning(result <- pool_cluster_mi(cf), "1 of 3 selected cluster")
  failures <- attr(result, "mi_failures")
  target_key <- paste(target$lhs, target$op, target$rhs)
  failure_key <- paste(failures$lhs, failures$op, failures$rhs)
  expect_true(any(failures$cluster == names(fits)[1] & failure_key == target_key),
              info = paste("target:", target_key, "failures:",
                           paste(failures$cluster, failure_key, failures$reason,
                                 collapse = ";")))
  expect_false(any(failure_key == fixed_key))

  pooled <- result[result$lhs == target$lhs & result$op == target$op &
                     result$rhs == target$rhs, , drop = FALSE]
  expect_equal(pooled$df.pooled, length(fits) - 1L)
  expect_equal(pooled$n_clusters, length(fits) - 1L)
  expect_setequal(pooled$clusters[[1]], names(fits)[-1L])
})

test_that("finite EPC summaries discard infinite and missing values", {
  expect_equal(clustinvar:::.finite_median(c(1, Inf, NA, 3)), 2)
  expect_equal(clustinvar:::.finite_median(c(1, Inf, NA, 3), absolute = TRUE), 2)
  expect_identical(clustinvar:::.finite_median(c(Inf, NaN, NA)), NA_real_)

  mi <- data.frame(
    lhs = c("f", "f"), op = c("=~", "=~"), rhs = c("marker", "candidate"),
    mi = c(NA_real_, NA_real_), stringsAsFactors = FALSE
  )
  marker <- data.frame(lhs = c("f", "f"), op = c("=~", "~1"),
                       rhs = c("marker", ""))
  unavailable <- clustinvar:::.unavailable_mi_rows(mi, marker)
  expect_equal(unavailable$rhs, "candidate")
})
