# Reanalyse saved local test records without refitting.
# By default compare shortcut-like information choices: expected/structured
# for ML, SB, and MLMVS; Hessian/structured for both YB tests. Set
# POOL_REPROCESS_ALL_SETTINGS=true for all six information settings (slower).
# Set POOL_REPROCESS_LIMIT to a positive checkpoint count for a smoke run.
# Run from the repository root; source archive is read-only.

input_dir <- "data-local/ordinal-information-100"
output_dir <- Sys.getenv("POOL_REPROCESS_OUTPUT",
                         "data-local/ordinal-pooling-comparison-reanalysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
manifest <- readRDS(file.path(input_dir, "manifest.rds"))
files <- sort(list.files(input_dir,
    pattern = "^cell-[0-9]+-rep-[0-9]+\\.rds$", full.names = TRUE))
stopifnot(length(files) == nrow(manifest$design) * manifest$reps)
limit <- suppressWarnings(as.integer(Sys.getenv("POOL_REPROCESS_LIMIT", "0")))
if (!is.finite(limit) || limit < 0L) stop("POOL_REPROCESS_LIMIT must be zero or a positive integer.")
if (limit > 0L) files <- files[seq_len(min(limit, length(files)))]
source_md5 <- tools::md5sum(files)
processor_md5 <- tools::md5sum("data-raw/reprocess-ordinal-pooling-comparison.R")

alpha <- .05
test_for <- c(
    ML = "standard",
    MLM_SB = "satorra.bentler",
    MLR_YB = "yuan.bentler",
    MLR_YB_mplus = "yuan.bentler.mplus",
    MLMVS = "mean.var.adjusted"
)
candidate_defs <- do.call(rbind, lapply(names(test_for), function(method) {
    rules <- switch(method,
        ML = "raw_sum",
        MLMVS = c("global_satterthwaite", "legacy_scaled", "sum_adjusted"),
        c("legacy_scaled", "sum_adjusted"))
    data.frame(method = method, test = unname(test_for[method]),
               pool_rule = rules, stringsAsFactors = FALSE)
}))
candidate_defs$candidate <- paste(candidate_defs$method,
                                  candidate_defs$pool_rule, sep = "__")
canonical_source_setting <- c(ML = "expected_structured",
    MLM_SB = "expected_structured", MLR_YB = "hessian_structured",
    MLR_YB_mplus = "hessian_structured", MLMVS = "expected_structured")
candidate_defs$canonical_source_setting <-
    unname(canonical_source_setting[candidate_defs$method])

.pool_one <- function(z, definition) {
    empty <- list(raw_T_sum = NA_real_, structural_df = NA_real_,
        local_effective_df_sum = NA_real_, M1 = NA_real_, M2 = NA_real_,
        scale = NA_real_, statistic = NA_real_, reference_df = NA_real_,
        p.value = NA_real_)
    if (!nrow(z)) return(empty)
    raw_sum <- sum(z$raw_T)
    structural_df <- sum(z$raw_df)
    local_df <- sum(z$df)
    rule <- definition$pool_rule[[1L]]
    if (rule == "raw_sum") {
        statistic <- raw_sum
        reference_df <- structural_df
        scale <- 1
        M1 <- M2 <- NA_real_
    } else if (rule == "global_satterthwaite") {
        M1 <- sum(z$trace1)
        M2 <- sum(z$trace2)
        scale <- M2 / M1
        reference_df <- M1^2 / M2
        statistic <- raw_sum / scale
    } else if (rule == "sum_adjusted") {
        M1 <- sum(z$trace1)
        M2 <- sum(z$trace2)
        scale <- NA_real_
        statistic <- sum(z$T)
        reference_df <- local_df
    } else {
        M1 <- sum(z$trace1)
        M2 <- sum(z$trace2)
        ## Mirrors pool_cluster_chisq(): selected local df defines both the
        ## scale weighting and the pooled chi-square reference distribution.
        scale <- sum(z$scaling * z$df) / local_df
        statistic <- sum(z$T * z$scaling) / scale
        reference_df <- local_df
    }
    if (!all(is.finite(c(raw_sum, structural_df, local_df, statistic,
                         reference_df))) || reference_df <= 0 || statistic < 0 ||
        (rule %in% c("global_satterthwaite", "legacy_scaled") &&
         (!is.finite(scale) || scale <= 0))) {
        stop("Invalid aggregate for ", definition$candidate[[1L]], call. = FALSE)
    }
    list(raw_T_sum = raw_sum, structural_df = structural_df,
        local_effective_df_sum = local_df, M1 = M1, M2 = M2, scale = scale,
        statistic = statistic, reference_df = reference_df,
        p.value = stats::pchisq(statistic, reference_df, lower.tail = FALSE))
}

.make_pool_row <- function(z, cell, replication, response, setting, source_setting,
                           J, policy, cohort, definition, ids) {
    src_setting <- source_setting
    z <- z[z$cluster %in% ids, , drop = FALSE]
    z <- z[order(z$cluster), , drop = FALSE]
    if (nrow(z) != length(ids) || any(!z$valid) || any(!is.finite(z$raw_T)) ||
        any(!is.finite(z$raw_df))) {
        stop("Requested pooled cohort does not match valid local records.", call. = FALSE)
    }
    if (definition$pool_rule[[1L]] %in%
        c("global_satterthwaite", "legacy_scaled", "sum_adjusted") &&
        any(!is.finite(z$T) | !is.finite(z$df) | !is.finite(z$scaling) |
            z$scaling <= 0)) {
        stop("Invalid adjusted local ingredients for ", definition$candidate[[1L]],
             call. = FALSE)
    }
    if (definition$pool_rule[[1L]] == "global_satterthwaite" &&
        (any(!is.finite(z$trace1) | z$trace1 <= 0 |
             !is.finite(z$trace2) | z$trace2 <= 0) ||
         any(abs(z$scaling - z$trace2 / z$trace1) >
             1e-6 * pmax(1, abs(z$scaling))) ||
         any(abs(z$df - z$trace1^2 / z$trace2) >
             1e-6 * pmax(1, abs(z$df))) ||
         any(abs(z$T - z$raw_T / z$scaling) >
             1e-6 * pmax(1, abs(z$T))))) {
        stop("Saved MLMVS moments/statistics fail reconstruction checks.", call. = FALSE)
    }
    agg <- .pool_one(z, definition)
    if (definition$pool_rule[[1L]] == "global_satterthwaite" && J == 1L &&
        nrow(z) == 1L) {
        stopifnot(isTRUE(all.equal(agg$statistic, z$T[[1L]], tolerance = 1e-7)),
                  isTRUE(all.equal(agg$reference_df, z$df[[1L]], tolerance = 1e-7)))
    }
    data.frame(cell_id = cell, replication = replication,
        response = response, setting = setting, source_setting = src_setting,
        n_j = if (nrow(z)) unique(z$n_j)[[1L]] else NA_integer_,
        shape = NA_character_, J = J,
        cohort_policy = policy, cohort = cohort,
        method = definition$method[[1L]], test = definition$test[[1L]],
        pool_rule = definition$pool_rule[[1L]],
        experimental = definition$pool_rule[[1L]] == "global_satterthwaite",
        n_requested = J, n_clusters = length(ids), full_cohort = length(ids) == J,
        cluster_ids = paste(ids, collapse = ","),
        raw_T_sum = agg$raw_T_sum, structural_df = agg$structural_df,
        local_effective_df_sum = agg$local_effective_df_sum,
        M1 = agg$M1, M2 = agg$M2, scale = agg$scale,
        statistic = agg$statistic, reference_df = agg$reference_df,
        p.value = agg$p.value, reject = is.finite(agg$p.value) && agg$p.value < alpha,
        stringsAsFactors = FALSE)
}

.wilson <- function(k, n, conf = .95) {
    if (!n) return(c(rate = NA_real_, lower = NA_real_, upper = NA_real_, mcse = NA_real_))
    p <- k / n
    z <- qnorm(1 - (1 - conf) / 2)
    den <- 1 + z^2 / n
    center <- (p + z^2 / (2 * n)) / den
    half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
    c(rate = p, lower = center - half, upper = center + half,
      mcse = sqrt(p * (1 - p) / n))
}

.summarize_pools <- function(pools) {
    dims <- c("cell_id", "n_j", "shape", "setting", "response",
              "method", "test", "pool_rule", "J", "cohort_policy", "cohort")
    groups <- split(pools, interaction(pools[dims], drop = TRUE))
    do.call(rbind, lapply(groups, function(x) {
        do.call(rbind, lapply(c("available", "full_cohort"), function(scope) {
            keep <- is.finite(x$p.value) &
                (scope == "available" | x$full_cohort)
            ci <- .wilson(sum(x$reject[keep]), sum(keep))
            data.frame(x[1L, dims], scope = scope, attempted = nrow(x),
                usable = sum(keep), unavailable = sum(!is.finite(x$p.value)),
                full_available = sum(is.finite(x$p.value) & x$full_cohort),
                rejection = ci["rate"], mcse = ci["mcse"],
                lower = ci["lower"], upper = ci["upper"],
                mean_clusters = if (sum(keep)) mean(x$n_clusters[keep]) else NA_real_,
                row.names = NULL)
        }))
    }))
}

.contrast_pairs <- function(candidates) {
    ## Targeted contrasts limit redundant pairwise testing while covering
    ## pooling-rule differences, robust-family differences, and paired response.
    within <- list(
        c("MLM_SB__legacy_scaled", "MLM_SB__sum_adjusted"),
        c("MLR_YB__legacy_scaled", "MLR_YB__sum_adjusted"),
        c("MLR_YB_mplus__legacy_scaled", "MLR_YB_mplus__sum_adjusted"),
        c("MLMVS__global_satterthwaite", "MLMVS__legacy_scaled"),
        c("MLMVS__global_satterthwaite", "MLMVS__sum_adjusted"),
        c("MLMVS__legacy_scaled", "MLMVS__sum_adjusted"),
        c("MLM_SB__legacy_scaled", "MLR_YB__legacy_scaled"),
        c("MLR_YB__legacy_scaled", "MLR_YB_mplus__legacy_scaled"),
        c("MLM_SB__sum_adjusted", "MLR_YB__sum_adjusted"),
        c("MLR_YB__sum_adjusted", "MLR_YB_mplus__sum_adjusted"),
        c("MLM_SB__legacy_scaled", "MLMVS__global_satterthwaite"),
        c("MLR_YB__legacy_scaled", "MLMVS__global_satterthwaite")
    )
    Filter(function(p) all(p %in% candidates), within)
}

.paired_contrasts <- function(pools) {
    matched <- pools[pools$cohort == "matched_all", , drop = FALSE]
    matched$candidate <- paste(matched$response,
        paste(matched$method, matched$pool_rule, sep = "__"), sep = ":")
    dims <- c("cell_id", "n_j", "shape", "setting", "J", "cohort_policy")
    groups <- split(matched, interaction(matched[dims], drop = TRUE))
    out <- list()
    for (g in groups) {
        candidates <- unique(g$candidate)
        ## Response-paired contrasts use identical method and cohort IDs.
        for (base in intersect(sub("^continuous:", "", candidates[startsWith(candidates, "continuous:")]),
                               sub("^ordinal:", "", candidates[startsWith(candidates, "ordinal:")]))) {
            pair <- c(paste0("continuous:", base), paste0("ordinal:", base))
            out[[length(out) + 1L]] <- .one_contrast(g, dims, pair)
        }
        ## Targeted pooling and robust-family contrasts within each response.
        candidate_defs <- unique(g[c("response", "method", "pool_rule")])
        labels <- paste(candidate_defs$method, candidate_defs$pool_rule, sep = "__")
        for (response in c("continuous", "ordinal")) {
            for (pair in .contrast_pairs(unique(labels))) {
                if (length(pair) != 2L || !all(pair %in% labels)) next
                out[[length(out) + 1L]] <- .one_contrast(g[g$response == response, ],
                    dims, paste0(response, ":", pair))
            }
        }
    }
    if (length(out)) do.call(rbind, out) else data.frame()
}

.one_contrast <- function(x, dims, pair) {
    a <- x[x$candidate == pair[[1L]], , drop = FALSE]
    b <- x[x$candidate == pair[[2L]], , drop = FALSE]
    if (!nrow(a) || !nrow(b)) return(NULL)
    b <- b[match(a$replication, b$replication), , drop = FALSE]
    stopifnot(!anyNA(b$replication), identical(a$cluster_ids, b$cluster_ids))
    do.call(rbind, lapply(c("available", "full_cohort"), function(scope) {
        keep <- is.finite(a$p.value) & is.finite(b$p.value) &
            (scope == "available" | (a$full_cohort & b$full_cohort))
        ya <- a$reject[keep]; yb <- b$reject[keep]
        ca <- .wilson(sum(ya), length(ya)); cb <- .wilson(sum(yb), length(yb))
        d <- as.numeric(ya) - as.numeric(yb)
        data.frame(a[1L, dims], contrast_a = pair[[1L]], contrast_b = pair[[2L]],
            scope = scope, attempted = nrow(a), paired = length(d),
            unavailable_pair = sum(!keep), rejection_a = ca["rate"],
            a_lower = ca["lower"], a_upper = ca["upper"],
            rejection_b = cb["rate"], b_lower = cb["lower"], b_upper = cb["upper"],
            difference = if (length(d)) mean(d) else NA_real_,
            paired_mcse = if (length(d) > 1L) sd(d) / sqrt(length(d)) else NA_real_,
            a_only = sum(d == 1), b_only = sum(d == -1), row.names = NULL)
    }))
}

records <- list()
anchor_checks <- 0L
for (path in files) {
    checkpoint <- readRDS(path)
    checkpoint_records <- list()
    local <- checkpoint$local
    cell <- checkpoint$cell_id
    replication <- checkpoint$replication
    design <- manifest$design[manifest$design$cell_id == cell, , drop = FALSE]
    stopifnot(nrow(design) == 1L)
    local$shape <- design$shape[[1L]]
    local$n_j <- design$n_j[[1L]]
    all_settings <- identical(Sys.getenv("POOL_REPROCESS_ALL_SETTINGS", "false"), "true")
    comparison_settings <- if (all_settings) manifest$settings$setting else "canonical_shortcut_like"
    for (setting in comparison_settings) {
        for (J in manifest$J) {
            prefix <- seq_len(J)
            definitions <- candidate_defs
            candidates <- vector("list", nrow(definitions) * 2L)
            names(candidates) <- as.vector(outer(definitions$candidate,
                c("continuous", "ordinal"), paste, sep = ":"))
            for (r in seq_len(nrow(definitions))) for (response in c("continuous", "ordinal")) {
                def <- definitions[r, , drop = FALSE]
                src <- if (setting == "canonical_shortcut_like") {
                    def$canonical_source_setting[[1L]]
                } else if (def$test[[1L]] == "standard") {
                    "expected_structured"
                } else setting
                z <- local[local$response == response & local$setting == src &
                    local$test == def$test[[1L]] & local$cluster %in% prefix, , drop = FALSE]
                valid <- z$valid & is.finite(z$T) & is.finite(z$df) &
                    is.finite(z$raw_T) & is.finite(z$raw_df)
                if (def$pool_rule[[1L]] == "global_satterthwaite") {
                    valid <- valid & is.finite(z$trace1) & z$trace1 > 0 &
                        is.finite(z$trace2) & z$trace2 > 0 & z$df > 0
                }
                valid <- valid & (z$cluster %in% prefix)
                candidates[[paste(def$candidate[[1L]], response, sep = ":")]] <- z[valid, , drop = FALSE]
            }
            for (policy in c("available", "admissible")) {
                eligible <- lapply(candidates, function(z) {
                    z[z$valid & (policy == "available" | z$admissible), , drop = FALSE]
                })
                common <- if (length(eligible)) Reduce(intersect,
                    lapply(eligible, function(z) z$cluster)) else integer()
                for (r in seq_len(nrow(definitions))) for (response in c("continuous", "ordinal")) {
                    def <- definitions[r, , drop = FALSE]
                    key <- paste(def$candidate[[1L]], response, sep = ":")
                    z <- eligible[[key]]
                    src_setting <- if (setting == "canonical_shortcut_like") {
                        def$canonical_source_setting[[1L]]
                    } else if (def$test[[1L]] == "standard") {
                        "expected_structured"
                    } else setting
                    for (cohort in c("own_available", "matched_all")) {
                        ids <- if (cohort == "own_available") sort(z$cluster) else sort(intersect(z$cluster, common))
                        row <- .make_pool_row(z, cell, replication, response,
                            setting, src_setting, J, policy, cohort, def, ids)
                        row$n_j <- design$n_j[[1L]]
                        row$shape <- design$shape[[1L]]
                        checkpoint_records[[length(checkpoint_records) + 1L]] <- row
                        ## Validate legacy scaled calculations against the
                        ## archived package-rule result for the available cohort.
                        if (cohort == "own_available" && policy == "available" &&
                            def$pool_rule[[1L]] == "legacy_scaled") {
                            old <- checkpoint$pools
                            old <- old[old$response == response & old$setting == src_setting &
                                old$test == def$test[[1L]] & old$J == J &
                                old$cohort_policy == "available" & !old$use_swain &
                                old$pooling == "package", , drop = FALSE]
                            if (nrow(old) == 1L && is.finite(row$p.value)) {
                                stopifnot(identical(as.character(ids),
                                                   strsplit(old$cluster_ids, ",", fixed = TRUE)[[1L]]),
                                    isTRUE(all.equal(row$statistic, old$T, tolerance = 1e-8)),
                                    isTRUE(all.equal(row$reference_df, old$df, tolerance = 1e-8)),
                                    isTRUE(all.equal(row$p.value, old$p, tolerance = 1e-8)))
                                anchor_checks <- anchor_checks + 1L
                            }
                        }
                    }
                }
            }
        }
    }
    records[[length(records) + 1L]] <- do.call(rbind, checkpoint_records)
}
pools <- do.call(rbind, records)
expected_rows <- length(files) * length(comparison_settings) * length(manifest$J) *
    2L * 2L * 2L * nrow(candidate_defs)
stopifnot(nrow(pools) == expected_rows)
summary <- .summarize_pools(pools)
contrasts <- .paired_contrasts(pools)
stopifnot(anchor_checks > 0L)
provenance <- list(
    source = "ordinal-information-100 saved checkpoints",
    refit = FALSE, input_md5 = source_md5, processor_md5 = processor_md5,
    source_manifest = manifest, R = R.version.string,
    lavaan = as.character(utils::packageVersion("lavaan")),
    tests = test_for, candidate_definitions = candidate_defs,
    analyzed_settings = if (identical(Sys.getenv("POOL_REPROCESS_ALL_SETTINGS", "false"), "true")) {
        manifest$settings$setting
    } else "canonical_shortcut_like",
    alpha = alpha, anchor_checks = anchor_checks,
    matched_all_across_responses_and_candidates = TRUE,
    admissible_is_distinct_from_statistic_validity = TRUE
)
saveRDS(list(pools = pools, summary = summary, contrasts = contrasts,
             provenance = provenance),
        file.path(output_dir, "comparison-reanalysis.rds"), version = 3)
utils::write.csv(pools, file.path(output_dir, "pools.csv"), row.names = FALSE)
utils::write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
utils::write.csv(contrasts, file.path(output_dir, "contrasts.csv"), row.names = FALSE)
stopifnot(identical(unname(tools::md5sum(files)), unname(source_md5)))
message("Wrote ", nrow(pools), " method/cohort records; package-formula anchors: ",
        anchor_checks, "; output: ", output_dir)
