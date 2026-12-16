# Small research pilot; run from the package root. The incomplete-data
# candidate is deliberately not part of the package API.
pkgload::load_all(".", quiet = TRUE)

reps <- 100L
n <- 120L
vars <- paste0("x", 1:6)
model <- paste("f =~", paste(vars, collapse = " + "))
design <- expand.grid(distribution = c("Gaussian", "heavy-tailed"),
                      missingness = c("complete", "MCAR", "MAR"))

generate <- function(distribution, missingness) {
    draw <- if (distribution == "Gaussian") rnorm else function(k) (rchisq(k, 3) - 3) / sqrt(6)
    x <- draw(n) %o% seq(.9, .65, length.out = length(vars)) +
        .7 * matrix(draw(n * length(vars)), n)
    if (missingness == "MCAR") {
        x[matrix(runif(length(x)) < .12, n)] <- NA_real_
    } else if (missingness == "MAR") {
        for (j in 2:6) {
            x[runif(n) < plogis(-1.8 + .9 * scale(x[, 1L])), j] <- NA_real_
        }
    }
    x <- as.data.frame(x)
    names(x) <- vars
    x
}

# Heuristic: plug complete-case Mardia estimates into the retained-N e20
# regression, with the incomplete-data SB spectrum. The covariance-scale
# conversion is borrowed from the complete-data arm, not proved for missingness.
candidate <- function(fit, sb) {
    x <- lavaan::lavInspect(fit, "data")
    x <- x[complete.cases(x), , drop = FALSE]
    if (nrow(x) <= ncol(x)) return(NA_real_)
    x <- scale(x, scale = FALSE)
    moments <- .yuan2017_mardia(x %*% backsolve(
        chol(crossprod(x) / nrow(x)), diag(ncol(x))))
    spectrum <- attr(sb, "spectrum")
    calibration <- ((sb$n - 1) / sb$n)^2
    .yuan2017_e20(sb$n, ncol(x), sb$df, spectrum$rank,
        spectrum$t1 * calibration, spectrum$t2 * calibration^2,
        moments[["skew"]], moments[["kurt"]],
        sb$chisq.sb.fiml / calibration, spectrum$eigenvalues * calibration,
        n_minus = FALSE)$p_value
}

run_one <- function(distribution, missingness, seed) {
    set.seed(seed)
    x <- generate(distribution, missingness)
    out <- c(SB = NA_real_, Swain = NA_real_, e20 = NA_real_,
             absolute_difference = NA_real_, relative_difference = NA_real_)
    fit <- suppressWarnings(lavaan::cfa(model, x, missing = "ml", se = "none",
        information = "expected", h1.information = "structured", baseline = FALSE))
    if (!suppressWarnings(lavaan::lavInspect(fit, "post.check"))) return(out)
    sb <- tryCatch(.fiml_sb_fit(fit, swain_correction = TRUE, spectrum = TRUE),
                   error = function(e) NULL)
    if (is.null(sb)) return(out)
    out["SB"] <- sb$pvalue.sb.fiml
    out["Swain"] <- sb$pvalue.sb.fiml.swain
    if (missingness == "complete") {
        corrected <- .yuan2017_fiml_fit_info(fit, TRUE, sb)
        if (nzchar(corrected$issue)) return(out)
        out["e20"] <- corrected$p_value
        wishart <- suppressWarnings(lavaan::cfa(model, x, estimator = "MLM",
            test = "satorra.bentler", likelihood = "wishart", se = "none",
            information = "expected", h1.information = "structured", baseline = FALSE))
        ref <- .yuan2017_fit_info(wishart, suppressWarnings(lavaan::lavInspect(wishart, "post.check")))
        if (!nzchar(ref$issue)) {
            out["absolute_difference"] <- abs(corrected$statistic - ref$statistic)
            out["relative_difference"] <- out["absolute_difference"] / max(1, ref$statistic)
        }
    } else {
        out["e20"] <- tryCatch(candidate(fit, sb), error = function(e) NA_real_)
    }
    out
}

rows <- lapply(seq_len(nrow(design)), function(i) {
    cell <- design[i, ]
    runs <- t(vapply(seq_len(reps), function(j) {
        run_one(cell$distribution, cell$missingness, 270021L + j)
    }, numeric(5)))
    colnames(runs) <- c("SB", "Swain", "e20", "absolute_difference", "relative_difference")
    arms <- c("SB-FIML", "SB-FIML + Swain",
              if (cell$missingness == "complete") "complete e20" else "CANDIDATE e20")
    summary <- lapply(seq_len(3L), function(j) {
        available <- is.finite(runs[, j])
        rate <- mean(runs[available, j] < .05)
        data.frame(cell, arm = arms[j], available = sum(available), reps = reps,
            availability = mean(available), rejection = rate,
            mcse = sqrt(rate * (1 - rate) / sum(available)))
    })
    list(runs = runs, summary = do.call(rbind, summary))
})
summary <- do.call(rbind, lapply(rows, `[[`, "summary"))
equivalence <- do.call(rbind, lapply(rows[design$missingness == "complete"], function(cell) {
    runs <- cell$runs
    diffs <- runs[, "absolute_difference"]
    c(paired = sum(is.finite(diffs)), max_absolute = max(diffs, na.rm = TRUE),
      max_relative = max(runs[, "relative_difference"], na.rm = TRUE))
}))
dir.create("data-local", showWarnings = FALSE)
write.csv(summary, "data-local/sim_fiml_sb_yuan2017.csv", row.names = FALSE)
saveRDS(list(design = design, rows = rows, equivalence = equivalence),
        "data-local/sim_fiml_sb_yuan2017.rds")
print(summary, row.names = FALSE)
print(equivalence)
