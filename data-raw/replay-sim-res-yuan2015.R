# Replay the Wishart configural arm of the same-design sim_res companion.
# Run from the package root; the CSV is written to standard output.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
    stop("Usage: Rscript data-raw/replay-sim-res-yuan2015.R COMPANION_ARCHIVE")
}
archive <- args[[1L]]
manifest <- readRDS(file.path(archive, "manifest.rds"))
stopifnot(manifest$schema == 1L, manifest$mode == "production", manifest$reps == 2500L,
          identical(manifest$git, "23d8b799aa52788cc9ba96c502fe1e241903a946"))
pkgload::load_all(".", quiet = TRUE)

bundled <- new.env(parent = emptyenv())
load("data/sim_res.rda", envir = bundled)
design <- manifest$design
keys <- c("J", "n_j_base", "balance")
historical <- bundled$sim_res
stopifnot(nrow(historical) == nrow(design),
          all(vapply(keys, function(key) all(historical[[key]] == design[[key]]), logical(1))))

read_cell <- function(cell, spec) {
    batches <- split(seq_len(manifest$reps), (seq_len(manifest$reps) - 1L) %/% 50L)
    parts <- lapply(seq_along(batches), function(batch) {
        path <- file.path(archive, sprintf("cell-%02d-batch-%02d.rds", cell, batch))
        x <- readRDS(path)$local
        x <- x[x$estimator == "ML" & x$test == "standard" &
                   x$likelihood == "wishart" & x$constraint == "none", ]
        stopifnot(nrow(x) == length(batches[[batch]]) * spec$J,
                  setequal(x$rep, batches[[batch]]),
                  !anyDuplicated(x[c("rep", "cluster")]),
                  all(x$task_seed == 12345L + x$rep + 2500L * (cell - 1L)))
        x[c("rep", "n", "admissible", "valid", "raw", "raw_df", "stat", "df",
            "swain", "yuan")]
    })
    rows <- do.call(rbind, parts)
    expected_sizes <- if (spec$balance == "balanced") {
        rep(spec$n_j_base, spec$J)
    } else {
        rep(spec$n_j_base * c(1, 9) / 5, each = spec$J / 2)
    }
    stopifnot(all(vapply(split(rows$n, rows$rep), function(n) {
        all(sort(n) == expected_sizes)
    }, logical(1))))
    rows
}

summarize_cell <- function(cell) {
    spec <- design[cell, , drop = FALSE]
    x <- read_cell(cell, spec)
    verified <- x$valid %in% TRUE
    stopifnot(all(x$df[verified] == 2), all(x$raw_df[verified] == 2),
              isTRUE(all.equal(x$raw[verified], x$stat[verified], tolerance = 1e-12)))

    # p = 4, so the retained-N gate is 50. The archive has no raw covariance
    # inputs for rerunning the current API's provenance checks.
    passes_n <- x$n >= 50L
    matched <- passes_n & verified & x$admissible %in% TRUE &
        is.finite(x$swain) & x$swain >= 0 & is.finite(x$yuan) & x$yuan >= 0
    rep_id <- factor(x$rep[matched], levels = seq_len(manifest$reps))
    used <- tabulate(as.integer(rep_id), manifest$reps)
    max_eligible <- sum(passes_n) / manifest$reps
    empty <- used == 0L
    stat <- cbind(raw = x$stat[matched], swain = x$swain[matched], hb_yuan = x$yuan[matched],
                  yuan2015 = x$stat[matched] * clustinvar:::.yuan2015_correction_factor(
                      x$df[matched], x$n[matched], 4L))
    stopifnot(all(is.finite(stat)), all(stat >= 0))
    reject <- matrix(NA, nrow = manifest$reps, ncol = ncol(stat),
                     dimnames = list(NULL, colnames(stat)))
    if (any(!empty)) {
        pooled <- rowsum(stat, as.integer(rep_id))
        index <- as.integer(rownames(pooled))
        reject[index, ] <- pchisq(pooled, 2L * used[index], lower.tail = FALSE) < .05
    }

    scope <- list(available = !empty, full_requested = used == spec$J,
                  partial_requested = !empty & used < spec$J,
                  full_size_eligible = !empty & used == max_eligible)
    do.call(rbind, lapply(names(scope), function(name) {
        keep <- scope[[name]]
        n <- sum(keep)
        hits <- colSums(reject[keep, , drop = FALSE])
        rates <- if (n) hits / n else hits + NA_real_
        delta <- as.numeric(reject[keep, "yuan2015"]) - reject[keep, "hb_yuan"]
        data.frame(spec, scope = name, attempted = manifest$reps,
                   size_eligible_per_pool = max_eligible, n_pools = n,
                   min_clusters = if (n) min(used[keep]) else NA_integer_,
                   cluster_contributions = sum(used[keep]),
                   method = names(hits), rejected = unname(hits), rate = unname(rates),
                   mcse = unname(sqrt(rates * (1 - rates) / n)),
                   yuan2015_only = sum(delta == 1L), hb_yuan_only = sum(delta == -1L),
                   paired_mcse = if (n > 1L) sd(delta) / sqrt(n) else NA_real_,
                   bundled_raw = historical$Rej_wishart_config[cell],
                   bundled_swain = historical$Rej_swain_wishart_config[cell],
                   row.names = NULL)
    }))
}

result <- do.call(rbind, lapply(seq_len(nrow(design)), summarize_cell))
write.csv(result, stdout(), row.names = FALSE, na = "")
