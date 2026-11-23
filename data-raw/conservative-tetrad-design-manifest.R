#!/usr/bin/env Rscript
# Build the independent-validation manifest: same frozen design as Phase 4,
# fresh disjoint cell seeds. This does not simulate data.

phase4_manifest <- file.path("data-raw", "phase4-cell-manifest.csv")
out_manifest <- file.path("data-raw", "conservative-tetrad-cell-manifest.csv")
master_seed <- 20261126L
benchmark_seed <- 20261127L
n_benchmark_cells <- 44L

p4 <- utils::read.csv(phase4_manifest, stringsAsFactors = FALSE)
stopifnot(nrow(p4) == 440L, identical(p4$cell_index, seq_len(440L)))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(benchmark_seed)
benchmark_seeds <- sample.int(.Machine$integer.max, n_benchmark_cells)
phase4_benchmark_seeds <- local({
  set.seed(20261125L)
  sample.int(.Machine$integer.max, n_benchmark_cells)
})
forbidden <- unique(c(p4$seed, benchmark_seeds, phase4_benchmark_seeds,
                      20261123L, 20261124L, 20261125L, master_seed, benchmark_seed))

draw_disjoint_seeds <- function() {
  set.seed(master_seed)
  repeat {
    candidate <- sample.int(.Machine$integer.max, nrow(p4))
    if (!any(candidate %in% forbidden)) return(candidate)
  }
}

p4$seed <- draw_disjoint_seeds()
stopifnot(!any(p4$seed %in% forbidden), !anyDuplicated(p4$seed),
          identical(p4$cell_index, seq_len(440L)),
          all(p4$attempted == 1900L))

utils::write.csv(p4, out_manifest, row.names = FALSE, na = "")
cat(sprintf("Wrote %d rows, %d attempted cohorts; %d new seeds, disjoint from %d prior seeds.\n",
            nrow(p4), sum(p4$attempted), nrow(p4), length(forbidden)))
cat(sprintf("Master seed %d; first/last cell seeds: %d / %d\n",
            master_seed, p4$seed[1], p4$seed[nrow(p4)]))
