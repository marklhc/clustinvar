# Run from the clustinvar root. See sim_timss_ex2.md for the protocol.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 5L || any(args %in% c("-h", "--help"))) {
    cat("Usage: Rscript --vanilla data-raw/sim_timss_ex2.R",
        "[reps [out_dir [workers [seed [schools_csv]]]]]\n")
    quit(status = if (length(args) > 5L) 1L else 0L)
}
arg <- function(i, default) if (length(args) < i) default else args[[i]]
positive_int <- function(x, name) {
    n <- suppressWarnings(as.integer(x))
    if (!grepl("^[0-9]+$", x) || is.na(n) || n < 1L)
        stop(name, " must be a positive integer.", call. = FALSE)
    n
}
reps <- positive_int(arg(1L, "1"), "reps")
out_dir <- arg(2L, "")
workers <- min(reps, positive_int(arg(3L, "1"), "workers"))
seed <- positive_int(arg(4L, "201902"), "seed")
csv <- path.expand(arg(5L, "~/ild_invariance/manuscript/figures/timss2019_schools.csv"))
if (workers > 1L && .Platform$OS.type == "windows") stop("Use one worker on Windows.")
if (nzchar(out_dir) && file.exists(out_dir)) stop("Choose a new output directory.")
if (!file.exists("DESCRIPTION") || read.dcf("DESCRIPTION", fields = "Package") != "clustinvar")
    stop("Run this script from the clustinvar source root.")
if (!file.exists(csv)) stop("School-size CSV not found: ", csv)
sizes <- utils::read.csv(csv, colClasses = c(cluster = "character"))
stopifnot(all(c("cluster", "n_j") %in% names(sizes)),
          !anyNA(sizes$cluster), all(nzchar(sizes$cluster)), !anyDuplicated(sizes$cluster),
          is.numeric(sizes$n_j), all(is.finite(sizes$n_j)), all(sizes$n_j == trunc(sizes$n_j)))
n <- sizes$n_j
p <- 9L
cutoff <- max(50L, 2L * p)
stopifnot(nrow(sizes) == 282L, sum(n) == 7312L, min(n) == 5L,
          stats::median(n) == 26.5, max(n) == 56L, sum(n <= p) == 8L,
          sum(n >= cutoff) == 3L)
if (!requireNamespace("pkgload", quietly = TRUE)) stop("Install pkgload to run this study.")
pkgload::load_all(".", quiet = TRUE)

items <- paste0("ASBM02", LETTERS[seq_len(p)])
model <- paste0("fw =~ ", paste(items, collapse = " + "), "\nASBM02B ~~ ASBM02C")
lambda <- c(.864, -.558, -.660, .655, .908, .728, .857, .855, .831)
theta <- diag(1 - lambda^2)
theta[2L, 3L] <- theta[3L, 2L] <- .386
invisible(chol(theta))
root <- chol(tcrossprod(lambda) + theta)
df_null <- choose(p + 1L, 2L) - (2L * p + 1L)
alpha <- .05
arms <- c("Wishart_raw", "Wishart_Swain", "Wishart_Yuan2005",
          "Wishart_Yuan2015_research", "MLM", "MLM_Swain")

valid <- function(t, df) is.finite(t) & t >= 0 & is.finite(df) & df == df_null
fit_status <- function(fit, base_valid) {
    ifelse(!base_valid, "failed_or_invalid",
           ifelse(fit$admissible %in% TRUE, "admissible", "inadmissible"))
}
mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_

pool_p <- function(fit, keep, col, swain = FALSE) {
    x <- fit[keep, , drop = FALSE]
    pooled <- clustinvar::pool_cluster_chisq(x, chisq_col = col, use_swain = swain,
                                            pooling = "legacy", verbose = FALSE)
    stopifnot(identical(attr(pooled, "chisq_source"), if (swain) paste0(col, ".swain") else col),
              setequal(attr(pooled, "included_clusters"), x$cluster),
              pooled$n_clusters == nrow(x), pooled$n_total == sum(x$n_j),
              pooled$df == nrow(x) * df_null, is.finite(pooled$p.value))
    pooled$p.value
}

simulate <- function(r) {
    assign(".Random.seed", streams[[r]], envir = .GlobalEnv)
    z <- matrix(stats::rnorm(sum(n) * p), ncol = p) %*% root
    colnames(z) <- items
    group <- rep(seq_along(n), n)
    rows <- split(seq_len(nrow(z)), group)
    screen <- ifelse(n <= p, "size_le_9", "passed")
    for (j in which(n > p)) {
        s <- stats::cov(z[rows[[j]], , drop = FALSE])
        if (qr(s)$rank != p || inherits(try(chol(s), silent = TRUE), "try-error"))
            screen[j] <- "invalid_covariance"
    }
    ok <- which(screen == "passed")
    d <- data.frame(school = group, z)[group %in% ok, , drop = FALSE]
    ml <- clustinvar::cluster_fit(d, cluster = "school", model = model, constraint = "none",
        estimator = "ML", likelihood = "wishart", test = "standard", missing = "listwise",
        meanstructure = FALSE, warn = FALSE, adjust = "none", swain_correction = TRUE,
        fit_measures = c("chisq", "df", "pvalue"))
    # Same fit and covariance-only verdict; the repository uses this same
    # Yuan 2005 factor for its public correction on these ordinary fits.
    ml <- clustinvar:::.with_yuan2005_correction(ml, k = 1L)
    mlm <- clustinvar::cluster_fit(d, cluster = "school", model = model, constraint = "none",
        estimator = "MLM", likelihood = "normal", missing = "listwise",
        meanstructure = TRUE, se = "robust.sem", information = "expected",
        warn = FALSE, adjust = "none", swain_correction = TRUE,
        fit_measures = c("chisq.scaled", "df.scaled", "pvalue.scaled", "chisq.scaling.factor"))
    stopifnot(all(c("chisq", "df", "chisq.swain", "chisq.yuan2005") %in% names(ml)),
              all(c("chisq.scaled", "df.scaled", "chisq.scaled.swain",
                    "chisq.scaling.factor") %in% names(mlm)),
              identical(as.integer(ml$cluster), ok), identical(as.integer(mlm$cluster), ok),
              all(ml$n_j == n[ok]), all(mlm$n_j == n[ok]),
              all(ml$df[is.finite(ml$df)] == df_null),
              all(mlm$df.scaled[is.finite(mlm$df.scaled)] == df_null))
    ml_status <- fit_status(ml, valid(ml$chisq, ml$df))
    mlm_status <- fit_status(mlm, valid(mlm$chisq.scaled, mlm$df.scaled) &
                             is.finite(mlm$chisq.scaling.factor) & mlm$chisq.scaling.factor > 0)

    # Research-only extrapolation: arithmetic does NOT create public
    # Yuan 2015 eligibility records, or pass through the public pooler.
    y15 <- ml$chisq * clustinvar:::.yuan2015_correction_factor(ml$df, ml$n_j, p)
    stat <- cbind(ml$chisq, ml$chisq.swain, ml$chisq.yuan2005, y15,
                  mlm$chisq.scaled, mlm$chisq.scaled.swain)
    available <- is.finite(stat) & stat >= 0 &
        cbind(matrix(ml_status == "admissible", nrow = length(ok), ncol = 4L),
              matrix(mlm_status == "admissible", nrow = length(ok), ncol = 2L))
    keep <- rowSums(available) == length(arms)
    tails <- stats::pchisq(stat, df_null, lower.tail = FALSE)
    tails[!available] <- NA_real_
    n_matched <- sum(keep)

    pooled <- if (!n_matched) rep(NA_real_, length(arms)) else c(
        pool_p(ml, keep, "chisq"),
        pool_p(ml, keep, "chisq", swain = TRUE),
        pool_p(ml, keep, "chisq.yuan2005"),
        stats::pchisq(sum(y15[keep]), sum(ml$df[keep]), lower.tail = FALSE),
        pool_p(mlm, keep, "chisq.scaled"),
        pool_p(mlm, keep, "chisq.scaled", swain = TRUE)
    )
    # Retain arm-specific tails before matching; `matched` marks what was used.
    school_tails <- matrix(NA_real_, length(n), length(arms),
                           dimnames = list(NULL, paste0("p_", arms)))
    school_tails[ok, ] <- tails
    schools <- data.frame(rep = r, school_slot = seq_along(n), n = n, screen = screen,
                          ml_status = NA_character_, mlm_status = NA_character_, matched = FALSE,
                          school_tails)
    schools$ml_status[ok] <- ml_status
    schools$mlm_status[ok] <- mlm_status
    schools$matched[ok] <- keep

    list(schools = schools, replications = data.frame(
        rep = r, arm = arms, screened_in = length(ok), available = colSums(available),
        matched = n_matched, matched_ge50 = sum(n[ok][keep] >= cutoff),
        pooled_p = pooled, pooled_reject = pooled < alpha,
        individual_rate = apply(tails[keep, , drop = FALSE], 2L,
                                function(x) mean_or_na(x < alpha))))
}

# Give each replication a fixed stream so workers and total reps do not change it.
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(seed)
streams <- vector("list", reps)
streams[[1L]] <- .Random.seed
for (i in seq_len(reps)[-1L]) streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
cat(sprintf("TIMSS Example 2 Gaussian null: %d rep(s), %d worker(s), seed %d\n",
            reps, workers, seed))
cat(sprintf("%d schools, %d with N <= %d, %d with N >= %d; df/school = %d\n",
            length(n), sum(n <= p), p, sum(n >= cutoff), cutoff, df_null))
result <- if (workers == 1L) lapply(seq_len(reps), simulate) else
    parallel::mclapply(seq_len(reps), simulate, mc.cores = workers, mc.set.seed = FALSE)
if (any(!vapply(result, is.list, logical(1)))) stop("A simulation worker failed.")
schools <- do.call(rbind, lapply(result, `[[`, "schools"))
replications <- do.call(rbind, lapply(result, `[[`, "replications"))

mcse <- function(x) if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_
summary <- do.call(rbind, lapply(arms, function(arm) {
    x <- replications[replications$arm == arm, ]
    local <- x$individual_rate[!is.na(x$individual_rate)]
    pool <- x$pooled_reject[!is.na(x$pooled_reject)]
    data.frame(arm = arm, mean_available = mean(x$available), mean_matched = mean(x$matched),
        mean_matched_ge50 = mean(x$matched_ge50),
        full_screened_reps = sum(x$matched > 0 & x$matched == x$screened_in),
        partial_screened_reps = sum(x$matched > 0 & x$matched < x$screened_in),
        unavailable_reps = sum(x$matched == 0), pooled_reps = length(pool),
        individual_reject = mean_or_na(local), individual_mcse = mcse(local),
        pooled_reject = mean_or_na(pool), pooled_mcse = mcse(pool))
}))
print(summary, row.names = FALSE, digits = 4)
cat("\nSchool screening totals across replications:\n")
print(table(schools$screen))
cat("\nML status totals among covariance-screened schools:\n")
print(table(schools$ml_status))
cat("\nMLM status totals among covariance-screened schools:\n")
print(table(schools$mlm_status))
if (nzchar(out_dir)) {
    if (!dir.create(out_dir, recursive = TRUE)) stop("Could not create output directory.")
    utils::write.csv(summary, file.path(out_dir, "summary.csv"), row.names = FALSE)
    utils::write.csv(replications, file.path(out_dir, "replications.csv"), row.names = FALSE)
    utils::write.csv(schools, file.path(out_dir, "schools.csv"), row.names = FALSE)
    writeLines(c(sprintf("reps=%d workers=%d seed=%d", reps, workers, seed),
        paste("schools_csv:", normalizePath(csv)), paste("csv_md5:", tools::md5sum(csv)),
        paste("RNG:", paste(RNGkind(), collapse = ", ")),
        capture.output(utils::sessionInfo())), file.path(out_dir, "run.txt"))
}
