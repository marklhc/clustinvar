# Run from a source tree that matches the run manifest. See protocol.
source("data-raw/yuan2015-study-run.R")
bind <- function(x, f, ...) do.call(rbind, lapply(x, f, ...))
avg <- function(x) if (length(x)) mean(x) else NA_real_
mcse <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
quant <- function(x, p) if (length(x)) unname(quantile(x, p)) else NA_real_
groups <- function(x, cols) split(x, unname(x[cols]), drop = TRUE)
pool_state <- function(n, J) ifelse(n == J, "full", ifelse(n, "partial", "empty"))

make_pools <- function(x, cfg, i, cells) {
    # Each cell is pre-keyed against the stored fit grid, not record ordering
    # inferred from successful fits. Missing statistics never become zeros.
    f <- names(families)
    bind(cells, function(cell) {
        d <- x[cell$ix, ]; J <- nrow(d); alt <- d$truth == "alt"
        T <- as.matrix(d[f])
        v <- matrix(valid(T, d$df), J, length(f), dimnames = dimnames(T))
        same <- rowSums(v) == length(f)
        bind(c("matched", "native"), function(cohort) {
            mask <- if (cohort == "matched") matrix(same, J, length(f)) else v
            n <- colSums(mask)
            stat <- vapply(seq_along(f), function(j)
                if (n[j]) sum(T[mask[, j], j]) else NA_real_, numeric(1))
            df <- vapply(seq_along(f), function(j)
                if (n[j]) sum(d$df[mask[, j]]) else NA_real_, numeric(1))
            out <- data.frame(model = cfg$tasks$model[i], replicate = cfg$tasks$replicate[i],
                cell$labels, cohort = cohort, family = f, contributors = unname(n),
                state = pool_state(unname(n), J),
                mask = apply(mask, 2L, function(z) paste(which(z), collapse = ":")),
                n50 = unname(colSums(mask & d$N == 50L)),
                n75 = unname(colSums(mask & d$N == 75L)),
                n100 = unname(colSums(mask & d$N == 100L)),
                alt_slots = unname(colSums(mask & alt)),
                F0_offset = unname(target_F * colSums(mask * ((d$N - 1L) * alt))),
                T = stat, df = df, p = pchisq(stat, df, lower.tail = FALSE),
                row.names = NULL)
            stopifnot(all((out$state == "empty") == is.na(out$p)),
                      all(out$contributors == out$n50 + out$n75 + out$n100))
            out
        })
    })
}

make_cells <- function(cfg) {
    labels <- expand.grid(N_design = size_designs, scenario = scenarios,
                          J = cfg$J, stringsAsFactors = FALSE)
    labels$scope <- ifelse(labels$J == 50L, "main", "prefix")
    lapply(seq_len(nrow(labels)), function(i) {
        z <- labels[i, ]; g <- cell_slots(z$N_design, z$scenario, z$J)
        ix <- match(key(g), key(cfg$grid))
        stopifnot(!anyNA(ix), !anyDuplicated(ix))
        list(labels = z, ix = ix)
    })
}

check_cohorts <- function(cfg) {
    # Deterministic edge-case test, not study data: nonidentical native
    # masks for Swain and Yuan2015, same matched mask for all, and no fallbacks.
    labels <- data.frame(N_design = "alternating", scenario = "null", J = 3L, scope = "test")
    g <- cell_slots("alternating", "null", 3L)
    x <- data.frame(g, df = 252, raw = c(210, 230, 250), swain = c(190, NA, 230),
                    hb = c(180, 200, 220), yuan2015 = c(170, 190, NA))
    build <- function(x) make_pools(x, cfg, 1L, list(list(labels = labels, ix = 1:3)))
    q <- build(x)
    stopifnot(identical(q$mask, c(rep("1", 4), "1:2:3", "1:3", "1:2:3", "1:2")),
              identical(q$T, c(210, 190, 180, 170, 690, 420, 600, 360)),
              identical(q$df, c(rep(252, 4), 756, 504, 756, 504)),
              identical(q$state, c(rep("partial", 4), "full", "partial", "full", "partial")))
    x$yuan2015 <- NA_real_
    q <- build(x)
    stopifnot(all(q$state[c(1:4, 8)] == "empty"), all(is.na(q$p[c(1:4, 8)])),
              q$state[5] == "full")
    cat("Verified synthetic matched, discordant native, partial and empty cohorts\n")
}

wilson <- function(k, n) {
    if (!n) return(c(NA_real_, NA_real_))
    z <- qnorm(.975); p <- k / n
    b <- (p + z^2 / (2*n) + c(-1, 1) * z * sqrt(p * (1-p) / n + z^2 / (4*n^2))) /
        (1 + z^2 / n)
    pmin(1, pmax(0, b))
}
pool_summary <- function(x, cell_id, tries) {
    stopifnot(nrow(x) == tries, !anyDuplicated(x$replicate))
    bind(c("full", "partial", "empty"), function(st) {
        hit <- x$state == st; a <- x[hit & st != "empty", ]; n <- nrow(a)
        r <- sum(a$p < alpha); ar <- sum(hit)
        ci <- wilson(r, n); av <- wilson(ar, tries); rate <- avg(a$p < alpha)
        estimand <- if (x$scenario[1] == "null") "nominal_null_rejection" else
            "nominal_alternative_rejection_not_size_matched"
        data.frame(x[1L, c(cell_id, "family")], estimand = estimand, state = st,
            attempted = tries, in_state = ar, state_rate = ar / tries,
            state_lo = av[1], state_hi = av[2], tested = n, rejections = r,
            rate = rate, rate_minus_alpha = if (x$scenario[1] == "null") rate - alpha else NA_real_,
            reject_mcse = if (n) sqrt(rate * (1 - rate) / n) else NA_real_,
            reject_lo = ci[1], reject_hi = ci[2], mean_T_df = avg(a$T / a$df),
            p_q05 = quant(a$p, .05), p_median = quant(a$p, .5),
            mean_contributors = avg(x$contributors[hit]), mean_alt = avg(x$alt_slots[hit]),
            mean_F0_offset = avg(x$F0_offset[hit]))
    })
}

discordance <- function(a, b) {
    stopifnot(length(a) == length(b), all(is.finite(c(a, b))))
    d <- (b < alpha) - (a < alpha); n <- length(d)
    minus <- sum(d == -1); plus <- sum(d == 1)
    ci <- function(k) if (n) binom.test(k, n, conf.level = .975)$conf.int else c(NA, NA)
    u <- ci(plus); w <- ci(minus)
    data.frame(paired = n, first_only = minus, second_only = plus,
               both_reject = sum(a < alpha & b < alpha),
               neither = sum(a >= alpha & b >= alpha),
               change = avg(d), paired_mcse = mcse(d),
               diff_lo = u[1] - w[2], diff_hi = u[2] - w[1])
}
pair_summary <- function(a, b, tries, by_mask) {
    b <- b[match(a$replicate, b$replicate), ]
    stopifnot(nrow(a) == tries, identical(a$replicate, b$replicate))
    if (by_mask) stopifnot(identical(a$mask, b$mask))
    bind(c("full", "partial"), function(st) {
        ok <- a$state == st & b$state == st
        data.frame(state = st, attempted = tries,
                   masks_differ = sum(a$mask[ok] != b$mask[ok]),
                   discordance(a$p[ok], b$p[ok]))
    })
}

fit_counts <- function(x, cfg, i) {
    bind(groups(x, c("N", "truth")), function(z) data.frame(
        model = cfg$tasks$model[i], N = z$N[1], truth = z$truth[1],
        fits = nrow(z), admissible = sum(z$admissible %in% TRUE),
        inadmissible = sum(z$admissible %in% FALSE), admissibility_unknown = sum(is.na(z$admissible)),
        lapply(z[names(families)], function(T) sum(valid(T, z$df)))))
}

summarize <- function(args) {
    if (!length(args) %in% 1:2)
        stop("Usage: Rscript ...-summarize.R RUN_DIR [NEW_SUMMARY_DIR]; omit output for validation only")
    run <- args[1]; m <- read_manifest(run); cfg <- m$cfg
    stopifnot(identical(unname(sha256(study_files)), unname(m$source[study_files])))
    seen <- list.files(file.path(run, "blocks"), pattern = "^block-")
    stopifnot(all(seen %in% names(cfg$blocks)))
    check_cohorts(cfg)
    if (length(args) == 1L) {
        for (b in seen) invisible(read_block(run, b, cfg))
        cat("Verified", length(seen), "of", length(cfg$blocks), "checkpoint blocks\n")
        return(invisible(NULL))
    }
    if (!setequal(seen, names(cfg$blocks))) stop("Run incomplete; validate or resume before summary")
    dest <- args[2]
    stopifnot(!file.exists(dest), dir.exists(dirname(dest)))
    cells <- make_cells(cfg)
    acc <- lapply(names(cfg$blocks), function(b) {
        x <- read_block(run, b, cfg)
        list(pools = do.call(rbind, Map(make_pools, x$records, list(cfg), x$ids, list(cells))),
             fits = do.call(rbind, Map(fit_counts, x$records, list(cfg), x$ids)))
    })
    pools <- bind(acc, `[[`, "pools")
    counts <- bind(acc, `[[`, "fits")
    rm(acc)
    nfit <- nrow(cfg$tasks) * nrow(cfg$grid)
    stopifnot(sum(counts$fits) == nfit,
              nrow(pools) == nrow(cfg$tasks) * length(cells) * 2L * length(families))
    counts <- aggregate(. ~ model + N + truth, counts, sum)
    # J=1 aliases are duplicated design labels, not independent results.
    if (1L %in% cfg$J) {
        x <- subset(pools, J == 1L)
        keep <- c("model", "replicate", "cohort", "family", "mask", "T", "df", "p")
        fields <- function(z) {
            z <- z[keep]
            rownames(z) <- NULL
            z
        }
        for (s in scenarios)
            eq(fields(subset(x, scenario == s & N_design == "eq50")),
               fields(subset(x, scenario == s & N_design == "alternating")),
               "J=1 equal-50/alternating alias")
        for (nd in size_designs)
            eq(fields(subset(x, N_design == nd & scenario == "null")),
               fields(subset(x, N_design == nd & scenario == "sparse_alt")),
               "J=1 null/sparse alias")
    }
    cell_id <- c("model", "N_design", "scenario", "J", "scope", "cohort")
    cal <- bind(groups(pools, c(cell_id, "family")), function(x)
        pool_summary(x, cell_id, cfg$tries))
    paired <- bind(groups(pools, cell_id), function(x)
        bind(combn(names(families), 2L, simplify = FALSE), function(f) {
            a <- x[x$family == f[1L], ]; b <- x[x$family == f[2L], ]
            data.frame(x[1L, cell_id], first = f[1L], second = f[2L],
                       pair_summary(a, b, cfg$tries, x$cohort[1L] == "matched"),
                       row.names = NULL)
        }))
    scenario_id <- c("model", "N_design", "J", "scope", "cohort", "family")
    signal <- bind(groups(pools, scenario_id), function(x)
        bind(c("sparse_alt", "all_alt"), function(s) data.frame(
            x[1L, scenario_id], first = "null", second = s,
            estimand = "nominal_rejection_change_not_size_matched",
            pair_summary(x[x$scenario == "null", ], x[x$scenario == s, ], cfg$tries, FALSE),
            row.names = NULL)))
    primary <- subset(cal, J == 50L & scenario == "null" & cohort == "matched" & state == "full")
    contrast <- subset(paired, J == 50L & scenario == "null" & cohort == "matched" & state == "full")
    stopifnot(nrow(primary) == 24L, nrow(contrast) == 36L,
              sum(cal$in_state) == nrow(pools),
              all(contrast$masks_differ == 0L))
    temp <- tempfile(".summary-", dirname(dest))
    stopifnot(dir.create(temp))
    on.exit(unlink(temp, recursive = TRUE), add = TRUE)
    tables <- list(primary = primary, `primary-paired` = contrast,
        `pool-summary` = cal, `paired-methods` = paired, `paired-scenarios` = signal,
        `fit-availability` = counts)
    for (n in names(tables))
        write.csv(tables[[n]], file.path(temp, paste0(n, ".csv")), row.names = FALSE)
    saveRDS(pools, file.path(temp, "pools.rds"))
    writeLines(readLines(file.path(run, "manifest-sha256.txt")), file.path(temp, "run-manifest-sha256.txt"))
    stopifnot(!file.exists(dest), file.rename(temp, dest))
    cat("Verified", nfit, "fits,", nrow(pools), "pool rows,", nrow(primary),
        "primary summaries,", nrow(contrast), "primary paired contrasts\n")
}

if (sys.nframe() == 0L) summarize(commandArgs(TRUE))
