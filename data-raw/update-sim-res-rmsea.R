## Formula-only migration of the ML simulation saved at commit 7d0e261.
## Source this file to define the updater; sourcing it never writes or fits.
## Apply with: update_sim_res_rmsea("data/sim_res.rda")
##
## Historical pooling used E_old = N* - J* for BOTH likelihoods and no
## multigroup multiplier. Current pooling uses E_new = N* - J* (Wishart)
## or N* (normal), and multiplies squared RMSEA by J*. Thus, for every
## replicate, RMSEA_new = RMSEA_old * sqrt(J* * E_old / E_new).
## The same constant multiplier applies to its Monte Carlo mean, including
## Swain-corrected RMSEA. This is NOT RMSEA evaluated at the mean statistic.
##
## Retained cluster counts are verified by the archived mean dfs: configural
## df = 2 J*, metric df = 5 J* - 3. Each equals its maximum possible value
## in every condition, so no successful replicate lost an eligible cluster.
## For unbalanced base-20 conditions, n_j = 4 clusters were always skipped
## (four indicators); only the n_j = 36 half were eligible. All other design
## conditions retained the full intended cohort. Swain factors depend only
## on local df/n/P, are finite and positive for every eligible size here,
## and therefore do not remove additional clusters.
##
## The archive checksum restricts this reasoning to the audited dataset and
## prevents accidental double application. No simulation/model fitting runs.
update_sim_res_rmsea <- function(input, output = input) {
  original_md5 <- "c1200bab57ccf01cbc73126b4635cc31"
  if (!identical(unname(tools::md5sum(input)), original_md5)) {
    stop("Expected the original sim_res archive from commit 7d0e261; ",
         "the file differs or has already been updated.")
  }
  env <- new.env(parent = emptyenv())
  loaded <- load(input, envir = env)
  stopifnot(identical(loaded, "sim_res"))
  old <- env$sim_res
  stopifnot(is.data.frame(old), identical(dim(old), c(12L, 43L)),
            all(old$repetitions == 2500), all(old$seed == 12345))

  small_excluded <- old$balance == "unbalanced" & old$n_j_base == 20
  J_star <- ifelse(small_excluded, old$J / 2, old$J)
  N_star <- ifelse(small_excluded, J_star * 36, old$J * old$n_j_base)
  E_old <- N_star - J_star
  for (likelihood in c("normal", "wishart")) {
    stopifnot(all(old[[paste0("Mean_df_", likelihood, "_config")]] == 2 * J_star),
              all(old[[paste0("Mean_df_", likelihood, "_metric")]] == 5 * J_star - 3))
  }

  updated <- old
  rmsea_cols <- grep("^Mean_RMSEA(_swain)?_(normal|wishart)_(config|metric)$",
                     names(old), value = TRUE)
  stopifnot(length(rmsea_cols) == 8L)
  for (column in rmsea_cols) {
    E_new <- if (grepl("_normal_", column, fixed = TRUE)) N_star else E_old
    stopifnot(all(is.finite(old[[column]]) & old[[column]] >= 0))
    updated[[column]] <- old[[column]] * sqrt(J_star * E_old / E_new)
  }
  stopifnot(identical(updated[setdiff(names(old), rmsea_cols)],
                      old[setdiff(names(old), rmsea_cols)]))
  attr(updated, "rmsea_update") <- list(
    method = "Exact condition-wise rescaling of archived mean RMSEA",
    source_commit = "7d0e2618b6f14456b718acc5de2edbb31f4948ea",
    source_md5 = original_md5,
    n_clusters = J_star,
    n_total = N_star,
    factor_normal = sqrt(J_star * E_old / N_star),
    factor_wishart = sqrt(J_star)
  )
  sim_res <- updated
  # Stage alongside the destination so replacement is atomic on this filesystem.
  staged <- tempfile(pattern = ".sim-res-rmsea-", tmpdir = dirname(output))
  on.exit(unlink(staged), add = TRUE)
  save(sim_res, file = staged, compress = "xz", version = 2)
  if (!file.rename(staged, output)) {
    stop("Could not replace the output archive with the updated data.")
  }
  invisible(sim_res)
}
