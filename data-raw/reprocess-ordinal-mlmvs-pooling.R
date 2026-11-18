# Reanalyse saved MLMVS records without refitting. Run from the repository root.
source_only <- Sys.getenv("INFO_DEFINE_ONLY")
stopifnot(identical(source_only, "true"))

input_dir <- "data-local/ordinal-information-100"
output_dir <- "data-local/ordinal-mlmvs-pooling-reanalysis"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
files <- sort(list.files(input_dir, pattern = "^cell-[0-9]+-rep-[0-9]+\\.rds$",
                         full.names = TRUE))
stopifnot(length(files) == 400L)
source_hash <- tools::md5sum(files)
processor_hash <- tools::md5sum("data-raw/reprocess-ordinal-mlmvs-pooling.R")

records <- vector("list", length(files))
for (i in seq_along(files)) {
    checkpoint <- readRDS(files[[i]])
    local <- checkpoint$local
    local <- local[local$test == "mean.var.adjusted", , drop = FALSE]
    cell <- checkpoint$cell_id
    replication <- checkpoint$replication
    settings <- unique(local$setting)
    responses <- unique(local$response)
    stopifnot(length(settings) == 6L, length(responses) == 2L)

    # There are 50 independently generated clusters per dataset; evaluate
    # shared prefixes at J = 1, 10, and 50 under matched available cohorts.
    for (setting in settings) for (response in responses) {
        x <- local[local$setting == setting & local$response == response, , drop = FALSE]
        x <- x[order(x$cluster), , drop = FALSE]
        for (J in c(1L, 10L, 50L)) {
            requested <- seq_len(J)
            y <- x[x$cluster %in% requested, , drop = FALSE]
            valid <- y$valid & is.finite(y$T) & is.finite(y$df) &
                is.finite(y$raw_T) & is.finite(y$trace1) & is.finite(y$trace2) &
                y$trace1 > 0 & y$trace2 > 0 & y$df > 0 &
                y$test == "mean.var.adjusted"
            z <- y[valid, , drop = FALSE]
            if (!nrow(z)) next
            m1 <- z$trace1
            m2 <- z$trace2
            Tsum <- sum(z$raw_T)
            M1 <- sum(m1)
            M2 <- sum(m2)
            C <- M2 / M1
            nu <- M1^2 / M2
            global_stat <- Tsum / C
            global_p <- pchisq(global_stat, nu, lower.tail = FALSE)

            # Existing package scaled pooling and the sum-local comparator.
            scale <- z$scaling
            legacy_scale <- sum(scale * z$df) / sum(z$df)
            legacy_stat <- Tsum / legacy_scale
            legacy_df <- sum(z$df)
            legacy_p <- pchisq(legacy_stat, legacy_df, lower.tail = FALSE)
            local_stat <- sum(z$T)
            local_df <- sum(z$df)
            local_p <- pchisq(local_stat, local_df, lower.tail = FALSE)

            # Archive cross-check: unrounded MLMVS trace components must imply
            # the saved scale and fractional reference df.
            scale_error <- max(abs(z$scaling - m2 / m1))
            df_error <- max(abs(z$df - m1^2 / m2))
            stat_error <- max(abs(z$T - z$raw_T / z$scaling))
            records[[length(records) + 1L]] <- data.frame(
                cell_id = cell, replication = replication, response = response,
                setting = setting, J = J, n_requested = J,
                n_contributing = nrow(z), cohort_policy = "available",
                cluster_ids = paste(z$cluster, collapse = ","),
                T_raw_sum = Tsum, M1 = M1, M2 = M2,
                global_scale = C, global_df = nu, global_statistic = global_stat,
                global_p = global_p, global_reject = global_p < .05,
                legacy_statistic = legacy_stat, legacy_df = legacy_df,
                legacy_p = legacy_p, legacy_reject = legacy_p < .05,
                sum_adjusted_statistic = local_stat, sum_adjusted_df = local_df,
                sum_adjusted_p = local_p, sum_adjusted_reject = local_p < .05,
                max_scale_reconstruction_error = scale_error,
                max_df_reconstruction_error = df_error,
                max_stat_reconstruction_error = stat_error,
                stringsAsFactors = FALSE
            )
        }
    }
}
out <- do.call(rbind, records)
stopifnot(nrow(out) > 0L, length(unique(out$cell_id)) == 4L)
stopifnot(
    max(out$max_scale_reconstruction_error) < 1e-6,
    max(out$max_df_reconstruction_error) < 1e-6,
    max(out$max_stat_reconstruction_error) < 1e-6
)
summary <- do.call(rbind, lapply(
    split(out, interaction(out$cell_id, out$setting, out$response, out$J, drop = TRUE)),
    function(x) data.frame(
        cell_id = x$cell_id[[1L]], setting = x$setting[[1L]], response = x$response[[1L]], J = x$J[[1L]],
        replications = nrow(x),
        n_contributing_mean = mean(x$n_contributing),
        global_rejection = mean(x$global_reject),
        global_mcse = sqrt(mean(x$global_reject) *
                               (1 - mean(x$global_reject)) / nrow(x)),
        legacy_rejection = mean(x$legacy_reject),
        sum_adjusted_rejection = mean(x$sum_adjusted_reject),
        max_scale_reconstruction_error = max(x$max_scale_reconstruction_error),
        max_df_reconstruction_error = max(x$max_df_reconstruction_error),
        max_stat_reconstruction_error = max(x$max_stat_reconstruction_error)
    )
))
zcrit <- qnorm(.975)
summary$global_wilson_lower <- with(summary, {
    phat <- global_rejection; n <- replications
    (phat + zcrit^2 / (2 * n) - zcrit * sqrt(phat * (1 - phat) / n +
        zcrit^2 / (4 * n^2))) / (1 + zcrit^2 / n)
})
summary$global_wilson_upper <- with(summary, {
    phat <- global_rejection; n <- replications
    (phat + zcrit^2 / (2 * n) + zcrit * sqrt(phat * (1 - phat) / n +
        zcrit^2 / (4 * n^2))) / (1 + zcrit^2 / n)
})
contrasts <- do.call(rbind, lapply(
    split(out, interaction(out$cell_id, out$setting, out$response, out$J, drop = TRUE)),
    function(x) data.frame(
        cell_id = x$cell_id[[1L]], setting = x$setting[[1L]], response = x$response[[1L]], J = x$J[[1L]],
        replications = nrow(x),
        global_minus_legacy = mean(x$global_reject - x$legacy_reject),
        global_minus_legacy_mcse = stats::sd(x$global_reject - x$legacy_reject) / sqrt(nrow(x)),
        global_minus_sum_adjusted = mean(x$global_reject - x$sum_adjusted_reject),
        global_minus_sum_adjusted_mcse = stats::sd(x$global_reject - x$sum_adjusted_reject) / sqrt(nrow(x))
    )
))
saveRDS(list(records = out, summary = summary,
             contrasts = contrasts,
             input_md5 = source_hash,
             processor_md5 = processor_hash,
             provenance = list(R = R.version.string,
                               lavaan = as.character(utils::packageVersion("lavaan")),
                               source = "saved ordinal-information-100 checkpoints",
                               refit = FALSE)),
        file.path(output_dir, "reanalysis.rds"))
write.csv(out, file.path(output_dir, "records.csv"), row.names = FALSE)
write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
write.csv(contrasts, file.path(output_dir, "contrasts.csv"), row.names = FALSE)
stopifnot(identical(unname(tools::md5sum(files)), unname(source_hash)))
message("Wrote ", nrow(out), " matched-cohort records to ", output_dir)
