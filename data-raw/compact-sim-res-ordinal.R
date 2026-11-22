## Strip model objects and regenerate summaries WITHOUT generating/refitting data.
## Run from the package root, one writer per archive:
##   Rscript data-raw/compact-sim-res-ordinal.R data-local/ordinal-null-bridge-250
## Checkpoints are atomically replaced after validation. Generation manifests
## remain unchanged. compaction.rds records before/after hashes and byte counts;
## interruptions can be resumed by rerunning this command.

old_define <- Sys.getenv("SIM_DEFINE_ONLY", unset = NA_character_)
Sys.setenv(SIM_DEFINE_ONLY = "true")
source("data-raw/sim_res_ordinal.R")
if (is.na(old_define)) Sys.unsetenv("SIM_DEFINE_ONLY") else Sys.setenv(SIM_DEFINE_ONLY = old_define)

compact_ordinal_replication <- function(entry) {
  for (response in names(entry$analysis)) {
    locals <- entry$analysis[[response]]$local_fits
    for (arm in names(locals)) {
      local <- locals[[arm]]
      if (!is.null(local$results)) {
        if (is.null(local$diagnostics)) local$diagnostics <- ordinal_fit_diagnostics(local$results)
        # The initial feasibility archive requested an unsupported fit measure.
        # Its optimizer convergence cannot be recovered when no fits were saved.
        unknown <- all(is.na(local$diagnostics$fit_retained))
        if (unknown && "converged" %in% names(local$results)) {
          method <- strsplit(arm, "_", fixed = TRUE)[[1L]]
          affected <- entry$results$response == response &
            entry$results$estimator == method[1L] & entry$results$likelihood == method[2L] &
            entry$results$constraint == method[3L]
          entry$results$n_converged[affected] <- NA_real_
        }
        local$results <- ordinal_plain_frame(local$results)
      }
      locals[[arm]] <- local
    }
    entry$analysis[[response]]$local_fits <- locals
  }
  if (!"n_converged_contributing" %in% names(entry$results)) entry$results$n_converged_contributing <- NA_real_
  # Removing models does not supply missing verification in a legacy record.
  if (is.null(ordinal_checkpoint_evidence_issue(entry$results, entry$results$status != "unavailable"))) {
    entry$checkpoint_schema <- 2L
  }
  if (ordinal_contains_model(entry)) stop("Model object remains after compaction.")
  entry
}

compact_ordinal_archive <- function(output) {
  manifest_path <- file.path(output, "manifest.rds")
  manifest_hash <- tools::md5sum(manifest_path)
  manifest <- readRDS(manifest_path)
  plan <- ordinal_checkpoint_plan(manifest, output)
  plan <- plan[file.exists(plan$path), ]
  if (!nrow(plan)) stop("No checkpoints to compact: ", output)
  rng <- ordinal_rng_plan(manifest)
  ledger_path <- file.path(output, "compaction.rds")
  ledger <- if (file.exists(ledger_path)) readRDS(ledger_path) else list(
    generation_manifest_md5 = manifest_hash, files = list(),
    source_summary = "summary-before-lightweight.rds",
    source_pairs = "paired-comparisons-before-lightweight.rds",
    source_response_comparisons = "response-comparisons-before-lightweight.rds"
  )
  if (!identical(ledger$generation_manifest_md5, manifest_hash)) stop("Generation manifest changed during compaction.")
  ledger$source_response_comparisons <- "response-comparisons-before-lightweight.rds"
  # Small derived tables are retained for comparison; bulky model objects are
  # intentionally not backed up. Every data draw is reproducible from its RNG.
  for (name in c("summary", "paired-comparisons", "response-comparisons")) {
    from <- file.path(output, paste0(name, ".rds"))
    to <- file.path(output, paste0(name, "-before-lightweight.rds"))
    if (file.exists(from) && !file.exists(to)) ordinal_save(readRDS(from), to)
  }
  for (b in seq_len(nrow(plan))) {
    path <- plan$path[b]
    name <- basename(path)
    ids <- seq.int(plan$first[b], plan$last[b])
    current_hash <- unname(tools::md5sum(path))
    record <- ledger$files[[name]]
    if (!is.null(record) && current_hash == record$after_md5) {
      ordinal_validate_checkpoint(readRDS(path), manifest, plan$cell_id[b], ids,
                                  rng[[plan$cell_id[b]]][ids], path)
      ledger$files[[name]]$status <- "complete"
      next
    }
    if (!is.null(record) && current_hash != record$before_md5) stop("Checkpoint changed outside compaction: ", path)
    message("Compacting ", b, "/", nrow(plan), ": ", name)
    raw <- readRDS(path)
    ordinal_validate_checkpoint(raw, manifest, plan$cell_id[b], ids, rng[[plan$cell_id[b]]][ids], path)
    original_results <- lapply(raw, `[[`, "results")
    raw <- lapply(raw, compact_ordinal_replication)
    # All scientific results must be unchanged. Only the known-invalid legacy
    # convergence fields may be replaced by missing values or added as missing.
    for (i in seq_along(raw)) {
      original <- original_results[[i]]
      scientific <- setdiff(names(original), c("n_converged", "n_converged_contributing"))
      stopifnot(identical(original[scientific], raw[[i]]$results[scientific]))
    }
    ordinal_validate_checkpoint(raw, manifest, plan$cell_id[b], ids, rng[[plan$cell_id[b]]][ids], path)
    tmp <- tempfile(".ordinal-compact-", tmpdir = output)
    tryCatch({
      saveRDS(raw, tmp)
      reread <- readRDS(tmp)
      stopifnot(identical(raw, reread))
      ledger$files[[name]] <- list(
        before_md5 = current_hash, after_md5 = unname(tools::md5sum(tmp)),
        before_bytes = unname(file.info(path)$size), after_bytes = unname(file.info(tmp)$size),
        status = "prepared"
      )
      ordinal_save(ledger, ledger_path)
      if (!file.rename(tmp, path)) stop("Cannot replace checkpoint: ", path)
      ledger$files[[name]]$status <- "complete"
      ordinal_save(ledger, ledger_path)
    }, finally = unlink(tmp))
    rm(raw, reread, original_results)
    gc(verbose = FALSE)
  }
  ledger$completed <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  ledger$processing_code_md5 <- tools::md5sum(c("data-raw/compact-sim-res-ordinal.R", "data-raw/sim_res_ordinal.R"))
  ordinal_save(ledger, ledger_path)
  stopifnot(identical(manifest_hash, tools::md5sum(manifest_path)))
  selected <- sort(unique(plan$cell_id))
  result <- ordinal_summarize_archive(output, selected)
  before <- sum(vapply(ledger$files, `[[`, numeric(1), "before_bytes"))
  after <- sum(vapply(ledger$files, `[[`, numeric(1), "after_bytes"))
  message("Checkpoint bytes: ", format(before, scientific = FALSE), " -> ", format(after, scientific = FALSE))
  invisible(list(result = result, before_bytes = before, after_bytes = after))
}

if (sys.nframe() == 0L) {
  paths <- commandArgs(trailingOnly = TRUE)
  if (!length(paths)) stop("Supply one or more ordinal simulation archive directories.")
  for (path in paths) compact_ordinal_archive(path)
}
