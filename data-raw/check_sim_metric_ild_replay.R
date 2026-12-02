#!/usr/bin/env Rscript
# Run from the repository root against the installed clustinvar, or source
# after pkgload::load_all() to test the working tree.
local({
  source("data-raw/sim_metric_ild_replay.R", local = TRUE)
  S2_ITEMS <- paste0("y", 1:6)
  S2_WITHIN <- "fw =~ 1*y1 + y2 + y3 + y4 + y5 + y6"
  s2_capture <- function(expr) {
    out <- tryCatch(expr, error = identity)
    if (inherits(out, "error")) list(error = conditionMessage(out), warnings = "")
    else list(value = out, error = "", warnings = "")
  }
  s2_line <- function(x) paste(x[nzchar(x)], collapse = " | ")
  s2_num <- function(x, what) {
    v <- x[[what]]
    if (length(v) == 1L && is.finite(v)) as.numeric(v) else NA_real_
  }
  settings <- list(marker = "y1", max_steps = 20L, control = list(retry_markers = S2_ITEMS[-1L]))
  s2_replay_preflight(settings, "current")
  incompatible <- tryCatch(s2_replay_preflight(settings, "old-sha", metric = function(...) NULL),
                           error = identity)
  stopifnot(inherits(incompatible, "error"),
            grepl("old-sha.*missing.*admissibility", conditionMessage(incompatible)))
  wrong_slots <- tryCatch(s2_replay_preflight(settings, "wrong-slots",
    metric = function(..., admissibility) {
      fit <- clustinvar::cluster_metric(..., admissibility = "require")
      fit
    }), error = identity)
  stopifnot(inherits(wrong_slots, "error"),
            grepl("wrong-slots.*allow did not return", conditionMessage(wrong_slots)))

  ids <- c("a", "b")
  for (policy in c("require", "allow")) {
    failed <- s2_replay_fit(NULL, ids, policy, settings,
                           metric = function(...) stop("conditional failure"))
    nonreportable <- s2_replay_fit(NULL, ids, policy, settings,
      metric = function(...) list(cluster = ids, profile = list(
        status = "line_search_failed", attempts = list(list(marker = "y1")))))
    stopifnot(failed$row$status == "profile_error", failed$row$error == "conditional failure",
              nonreportable$row$status == "line_search_failed",
              length(nonreportable$attempts) == 1L)
    for (z in list(failed, nonreportable)) {
      stopifnot(all(is.na(z$row[c("lr", "lr_df", "regular_p", "sensitivity_nominal_p")])))
    }
  }
  rep_fits <- function(seed) {
    fits <- list(full = failed, subset = nonreportable)
    lapply(fits, function(fit) {
      fit$row$seed <- seed
      fit
    })
  }
  parts <- list(list(rep_fits(1L), rep_fits(2L)), list(rep_fits(3L)))
  rows <- s2_replay_rows(parts)
  stopifnot(identical(rows$seed, rep(1:3, each = 2)),
            identical(rows$status, rep(c("profile_error", "line_search_failed"), 3)),
            all(is.na(rows$lr)))

  block <- function(phase, cohort, policy, seed, lr, design = "hom") {
    data.frame(phase, condition = paste0(design, "_j50t30"), design, metric_null = design == "hom",
               J = 50L, T = 30L, cohort, policy, seed = seed + seq_along(lr), lr,
               regular_p = if (policy == "require") pchisq(lr, 245, lower.tail = FALSE) else NA_real_,
               sensitivity_nominal_p = if (policy == "allow") pchisq(lr, 245, lower.tail = FALSE) else NA_real_)
  }
  x <- rbind(
    block("eval", "admissible_subset", "require", 100, c(5, NA), "balanced"),
    block("eval", "admissible_subset", "allow", 100, c(5, NA), "balanced"),
    block("calibrate", "admissible_subset", "require", 200, c(rep(1, 19), NA)),
    block("calibrate", "admissible_subset", "allow", 200, c(rep(10, 18), NA, NA)),
    block("calibrate", "unscreened", "allow", 200, rep(1, 20)),
    block("calibrate", "admissible_subset", "allow", 300, rep(1, 20), "factor")
  )
  summary <- s2_replay_summary(x)
  strict <- subset(summary, policy == "require")
  relaxed <- subset(summary, policy == "allow")
  stopifnot(nrow(summary) == 2L,
            strict$n_total == 2L, strict$n_available == 1L,
            strict$n_ref_total == 20L, strict$n_ref_available == 19L,
            strict$n_calibrated == 1L, strict$calibrated_rate == 1,
            strict$calibrated_all_lower == .5, strict$calibrated_all_upper == 1,
            relaxed$n_ref_total == 20L, relaxed$n_ref_available == 18L,
            relaxed$n_calibrated == 0L, is.na(relaxed$calibrated_rate),
            relaxed$calibrated_all_lower == 0, relaxed$calibrated_all_upper == 1)
})
