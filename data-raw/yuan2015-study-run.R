# From the package root: Rscript --vanilla data-raw/yuan2015-study-run.R ...
# See yuan2015-study.md for commands and protocol. Not package runtime code.
# This is the prespecified study runner. Its checks encode the study-era rule
# that Yuan 2015 was computed only for admissible fits. Later package versions
# intentionally correct structurally inadmissible fits too, so reproduce the
# archived results from the frozen `RUN/source` tree (yuan2015-study-results.md)
# rather than a later checkout.
study_files <- paste0("data-raw/yuan2015-study", c("-run.R", "-summarize.R", ".md"))
p <- 24L
Jmax <- 50L
vars <- paste0("x", seq_len(p))
target_F <- .06
alpha <- .05
families <- c(raw = "chisq", swain = "chisq.swain",
              hb = "chisq.yuan2005", yuan2015 = "chisq.yuan2015")
corrections <- c(raw = "none", swain = "swain", hb = "yuan2005", yuan2015 = "yuan2015")
measures <- c("chisq", "df", "pvalue", "rmsea")
opts <- list(likelihood = "wishart", estimator = "ML", test = "standard",
             missing = "listwise", meanstructure = FALSE, warn = FALSE,
             baseline = FALSE)
valid <- function(T, df) is.finite(T) & T >= 0 & is.finite(df) & df > 0
eq <- function(x, y, label, tol = 1e-7) {
    e <- all.equal(x, y, tolerance = tol)
    if (!isTRUE(e)) stop(label, ": ", paste(e, collapse = "; "))
}

population <- function(k) {
    l <- .76; rho <- .30
    g <- rep(seq_len(k), each = p / k)
    L <- matrix(0, p, k); L[cbind(seq_len(p), g)] <- l
    P <- matrix(rho, k, k); diag(P) <- 1
    S <- L %*% P %*% t(L) + diag(1 - rowSums(L^2))
    dimnames(S) <- list(vars, vars)
    covariance <- function(e) {
        A <- S
        A[1, 2] <- A[2, 1] <- S[1, 2] + e
        A
    }
    model <- paste(vapply(seq_len(k), function(j)
        paste0("f", j, " =~ ", paste(vars[g == j], collapse = " + ")),
        character(1)), collapse = "\n")
    q <- 2 * p + choose(k, 2); df <- choose(p + 1, 2) - q
    check <- function(A) {
        x <- do.call(lavaan::cfa, c(list(model = model, sample.cov = A,
                    sample.nobs = 1001L, sample.cov.rescale = FALSE), opts))
        rank <- qr(lavaan::lavInspect(x, "delta"))$rank
        stopifnot(lavaan::lavInspect(x, "converged"), lavaan::lavInspect(x, "post.check"),
                  rank == q)
        E <- lavaan::fitted(x)$cov
        F <- as.numeric(determinant(E, logarithm = TRUE)$modulus -
             determinant(A, logarithm = TRUE)$modulus + sum(diag(solve(E, A))) - p)
        test <- lavaan::lavInspect(x, "test")$standard
        stopifnot(test$df == df, abs(test$stat / 1000 - F) < 1e-8)
        c(F0 = F, min_eig = min(eigen(A, symmetric = TRUE, only.values = TRUE)$values),
          delta_rank = rank, df = df)
    }
    exact <- check(S)
    eps <- uniroot(function(e) check(covariance(e))[["F0"]] - target_F,
                   c(.01, .28), tol = 1e-11)$root
    A <- covariance(eps); alt <- check(A)
    stopifnot(abs(exact[["F0"]]) < 1e-8, abs(alt[["F0"]] - target_F) < 1e-8,
              exact[["min_eig"]] > 0, alt[["min_eig"]] > 0, qr(L)$rank == k)
    list(k = k, df = df, model = model, root = list(null = chol(S), alt = chol(A)),
         checks = data.frame(k = k, truth = c("null", "alt"),
                             eps = c(0, eps), residual_r = c(0, eps / (1 - l^2)),
                             rbind(exact, alt)))
}

cell_slots <- function(N_design, scenario, J) {
    j <- seq_len(J)
    N <- switch(N_design, eq50 = rep(50L, J), eq75 = rep(75L, J),
                alternating = ifelse(j %% 2L == 1L, 50L, 100L))
    alt <- scenario == "all_alt" |
           (scenario == "sparse_alt" & j %% 10L %in% c(5L, 6L))
    data.frame(slot = j, N = N, truth = ifelse(alt, "alt", "null"))
}
size_designs <- c("eq50", "alternating", "eq75")
scenarios <- c("null", "sparse_alt", "all_alt")
key <- function(x) paste(x$slot, x$N, x$truth, sep = "/")
fit_grid <- function() {
    cells <- expand.grid(N_design = size_designs, scenario = c("null", "all_alt"),
                         stringsAsFactors = FALSE)
    g <- unique(do.call(rbind, Map(cell_slots, cells$N_design, cells$scenario, Jmax)))
    g <- g[order(g$slot, g$N, g$truth), ]
    rownames(g) <- NULL
    stopifnot(nrow(g) == 250L, !anyDuplicated(key(g)))
    for (nd in size_designs) {
        s <- cell_slots(nd, "sparse_alt", Jmax)
        expected <- switch(nd, eq50 = c(50L, 10L),
                           alternating = c(75L, 10L), eq75 = c(75L, 10L))
        stopifnot(identical(c(mean(s$N), sum(s$truth == "alt")), as.numeric(expected)),
                  all(key(s) %in% key(g)))
        if (nd == "alternating")
            stopifnot(identical(as.integer(table(s$N[s$truth == "alt"])), c(5L, 5L)))
    }
    g
}

make_config <- function(mode, prefixes) {
    n <- switch(mode, smoke = 2L, production = 2500L)
    tasks <- expand.grid(replicate = seq_len(n), model = c("one", "six"),
                         stringsAsFactors = FALSE)
    # Independent identified streams per model × replicate. Smoke is not a
    # prefix of production, and neither seed is taken from the pilot.
    seed <- switch(mode, smoke = 90243101L, production = 90243150L)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    set.seed(seed)
    streams <- vector("list", nrow(tasks)); streams[[1L]] <- .Random.seed
    for (i in seq.int(2L, length(streams)))
        streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
    blocks <- split(seq_len(nrow(tasks)),
                    (seq_len(nrow(tasks)) - 1L) %/% if (mode == "smoke") 2L else 10L)
    names(blocks) <- sprintf("block-%05d", seq_along(blocks))
    list(mode = mode, tries = n, J = if (prefixes) c(50L, 1L, 10L) else 50L,
         seed = seed, rng_kind = RNGkind(), tasks = tasks, streams = streams,
         blocks = blocks, grid = fit_grid())
}

data_for <- function(stream, d, g) {
    assign(".Random.seed", stream, envir = .GlobalEnv)
    z <- replicate(Jmax, matrix(rnorm(100L * p), 100L, p), simplify = FALSE)
    out <- lapply(seq_len(nrow(g)), function(i)
        as.data.frame(z[[g$slot[i]]][seq_len(g$N[i]), , drop = FALSE] %*% d$root[[g$truth[i]]]))
    setNames(out, sprintf("%03d", seq_along(out)))
}

resolve <- function(d, api) {
    exact <- as.data.frame(sqrt(49) *
        qr.Q(qr(contr.helmert(50)))[, seq_len(p)] %*% d$root$null)
    init <- do.call(lavaan::cfa, c(list(model = d$model, data = exact), opts))
    api$.resolve_fit_measures(measures, api$.clean_lavaan_options(init), dots = opts)
}

# As in the archived targeted pilot: ask for all eligibility checks on the
# same local fit. Postprocess separately via the package's ordinary paths.
process <- function(ds, d, r, api) {
    fs <- lapply(ds, function(z) api$.fit_one_cluster(
        z, d$model, r$lav_opts, TRUE, integer(), FALSE, r$fit_measures, p,
        fit_function = lavaan::cfa, chisq_family = r$chisq_family, is_wishart = TRUE,
        complete_data = TRUE, check_swain = TRUE, verify_zero_df = TRUE,
        check_yuan2005 = TRUE, check_yuan2015 = TRUE))
    rows <- Map(function(x, z, id) c(list(cluster = id,
        n_j = if (is.null(x$n_j)) nrow(z) else x$n_j), as.list(x$fm),
        x[c("note", "swain_issue", "admissible", "admissibility_note")]),
        fs, ds, names(ds))
    base <- api$.assemble_cluster_results(rows, r$fit_measures)
    prov <- lapply(fs, `[[`, "provenance")
    post <- function(sw = FALSE, hb = NULL, y15 = NULL)
        api$.post_process_cluster_results(base, sw, r$chisq_family, p, "none",
            n_minus = TRUE, swain_issue = if (sw) api$.collect_swain_issues(rows),
            configural_provenance = prov, yuan2005_info = hb, yuan2015_info = y15)
    list(raw = post(), swain = post(TRUE), hb = post(hb = lapply(fs, `[[`, "yuan2005_info")),
         yuan2015 = post(y15 = lapply(fs, `[[`, "yuan2015_info")))
}

multipliers <- function(k, N) {
    q <- 48 + choose(k, 2); df <- 300 - q; h <- (sqrt(1 + 8 * q) - 1) / 2
    b <- function(x) x * (2 * x^2 + 3 * x - 1)
    cbind(raw = rep(1, length(N)), swain = 1 - (b(24) - b(h)) / (12 * df * (N - 1)),
          hb = 1 - (2 * k + 55) / (6 * (N - 1)),
          yuan2015 = (N - (2.381 + .367 * 24 + .003 * (q - 48))) / (N - 1))
}
check_record <- function(x, g, k) {
    stopifnot(identical(x[names(g)], g), is.logical(x$admissible),
              all(x$df[is.finite(x$df)] == 252 - choose(k, 2)))
    for (f in names(families)) {
        v <- valid(x[[f]], x$df)
        stopifnot(all(is.na(x[[f]]) | v), all(!v | valid(x$raw, x$df)),
                  all(abs(x[[f]][v] - x$raw[v] * multipliers(k, x$N)[v, f]) < 1e-6))
    }
    # Study-era eligibility rule: Yuan2015 was only computed for admissible
    # fits. Later package versions intentionally compute it for structurally
    # inadmissible fits, so this prespecified check fails outside the frozen
    # study source (see yuan2015-study-results.md).
    stopifnot(all(!valid(x$yuan2015, x$df) | x$admissible %in% TRUE))
    invisible(x)
}

simulate <- function(i, cfg, designs, resolved, api) {
    d <- designs[[cfg$tasks$model[i]]]; g <- cfg$grid
    ds <- data_for(cfg$streams[[i]], d, g)
    z <- process(ds, d, resolved[[cfg$tasks$model[i]]], api)
    stopifnot(identical(z$raw$cluster, names(ds)), all(z$raw$n_j == g$N))
    vals <- Map(function(f, col) {
        x <- z[[f]][[col]]
        stopifnot(length(x) == nrow(g))
        x[!valid(x, z$raw$df)] <- NA_real_
        x
    }, names(families), families)
    names(vals) <- names(families)
    check_record(data.frame(g, df = z$raw$df, admissible = z$raw$admissible, vals,
        fit_note = z$raw$note, admissibility_note = z$raw$admissibility_note,
        swain_note = z$swain$note, hb_note = z$hb$note, yuan2015_note = z$yuan2015$note),
        g, d$k)
}

public_parity <- function(ds, d, r, api, label) {
    ds <- ds[order(names(ds))]
    dl <- do.call(rbind, Map(function(z, id) transform(z, cluster = id), ds, names(ds)))
    ref <- process(ds, d, r, api)
    pub <- Map(function(f, col) {
        x <- suppressWarnings(do.call(clustinvar::cluster_fit, c(list(
            x = dl, cluster = "cluster", model = d$model, constraint = "none",
            small_sample_correction = corrections[[f]], fit_measures = measures,
            adjust = "none"), opts)))
        stopifnot(identical(as.character(x$cluster), names(ds)))
        for (field in c("n_j", "admissible", "df", col, sub("chisq", "pvalue", col))) {
            stopifnot(field %in% names(x), field %in% names(ref[[f]]))
            eq(x[[field]], ref[[f]][[field]], paste(label, f, field))
        }
        x
    }, names(families), families)
    native <- Map(function(x, col) valid(x[[col]], x$df), pub, families)
    shared <- Reduce(`&`, native)
    for (f in names(families)) {
        col <- families[[f]]
        # Check native pooling (including natural omissions), plus the common
        # keyed cohort with a noncontiguous projection and reverse row order.
        for (idx in list(seq_along(ds), rev(which(shared & seq_along(ds) != 2L)))) {
            ok <- native[[f]][idx]; x <- pub[[f]][idx, , drop = FALSE]
            if (!any(ok)) next
            y <- suppressWarnings(clustinvar::pool_cluster_chisq(x, use_swain = f == "swain",
                          chisq_col = if (f == "swain") "chisq" else col))
            s <- sum(x[[col]][ok]); df <- sum(x$df[ok])
            eq(c(y[[col]], y$df, y$p.value), c(s, df, pchisq(s, df, lower.tail = FALSE)),
               paste(label, f, "pool"))
            stopifnot(identical(attr(y, "included_clusters"), x$cluster[ok]))
        }
    }
    paste(label, "public fit/pool parity; native counts",
          paste(vapply(native, sum, integer(1)), collapse = "/"), "of", length(ds))
}

sha256 <- function(paths) {
    stopifnot(length(paths) > 0L, all(file.exists(paths)), nzchar(Sys.which("sha256sum")))
    out <- unlist(lapply(split(paths, (seq_along(paths) - 1L) %/% 100L), function(x) {
        v <- system2("sha256sum", c("--", shQuote(x)), stdout = TRUE)
        stopifnot(is.null(attr(v, "status")), length(v) == length(x))
        v
    }), use.names = FALSE)
    hash <- substr(out, 1L, 64L)
    stopifnot(all(grepl("^[0-9a-f]{64}$", hash)))
    setNames(hash, paths)
}
source_hash <- function() {
    sha256(sort(c("DESCRIPTION", "NAMESPACE", study_files,
                  list.files("R", recursive = TRUE, full.names = TRUE),
                  list.files("data", recursive = TRUE, full.names = TRUE)),
                method = "radix"))
}
dependency_id <- function() {
    # Installed artifacts for numerical and source-loader dependencies (and
    # all loaded transitive namespaces); record R and numerical libraries.
    deps <- setdiff(sort(loadedNamespaces(), method = "radix"), "clustinvar")
    dep <- lapply(deps, function(pkg) {
        root <- if (pkg == "base") system.file(package = pkg) else
            getNamespaceInfo(asNamespace(pkg), "path")
        dirs <- c("R", "libs", "data", "Meta")
        rel <- c("DESCRIPTION", "NAMESPACE", unlist(lapply(dirs, function(d) {
            leaf <- list.files(file.path(root, d), recursive = TRUE)
            if (length(leaf)) file.path(d, leaf)
        })))
        rel <- rel[file_test("-f", file.path(root, rel))]
        list(version = as.character(packageVersion(pkg)), files =
            setNames(unname(sha256(file.path(root, rel))), rel))
    })
    si <- sessionInfo()
    libs <- c(BLAS = si$BLAS, LAPACK = si$LAPACK)
    libs <- libs[file.exists(libs)]
    list(R = R.version, platform = si$platform, locale = si$locale,
         numerical = list(paths = libs, hashes = if (length(libs)) sha256(unname(libs)),
                          version = extSoftVersion(),
                          threads = Sys.getenv(c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                                                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))),
         packages = setNames(dep, deps))
}

block_path <- function(out, id) file.path(out, "blocks", id)
read_block <- function(out, id, cfg) {
    path <- block_path(out, id)
    file <- file.path(path, "fits.rds")
    if (!identical(readLines(file.path(path, "sha256.txt")), unname(sha256(file))))
        stop("Checkpoint checksum mismatch: ", id)
    x <- readRDS(file)
    stopifnot(identical(x$ids, cfg$blocks[[id]]), length(x$records) == length(x$ids))
    for (j in seq_along(x$ids))
        check_record(x$records[[j]], cfg$grid, if (cfg$tasks$model[x$ids[j]] == "one") 1L else 6L)
    x
}
write_block <- function(out, id, x) {
    path <- block_path(out, id)
    temp <- tempfile(".staging-", dirname(path))
    stopifnot(!file.exists(path), dir.create(temp))
    on.exit(unlink(temp, recursive = TRUE), add = TRUE)
    file <- file.path(temp, "fits.rds")
    saveRDS(x, file)
    writeLines(unname(sha256(file)), file.path(temp, "sha256.txt"))
    stopifnot(file.rename(temp, path))
}

read_manifest <- function(out) {
    path <- file.path(out, "manifest.rds")
    stopifnot(identical(readLines(file.path(out, "manifest-sha256.txt")), unname(sha256(path))))
    m <- readRDS(path)
    files <- names(m$source)
    stopifnot(identical(unname(sha256(file.path(out, "source", files))), unname(m$source)))
    m
}

main <- function(args) {
    if (!length(args) %in% 3:5 || !args[1] %in% c("smoke", "production"))
        stop("Usage: Rscript ...-run.R smoke|production OUT WORKERS [primary|prefixes] [MAX_NEW_BLOCKS]")
    mode <- args[1]; out <- args[2]
    workers <- as.integer(args[3]); scope <- if (length(args) >= 4L) args[4] else "primary"
    limit <- if (length(args) == 5L) as.integer(args[5]) else Inf
    stopifnot(workers >= 1L, scope %in% c("primary", "prefixes"), limit >= 1L,
              workers == 1L || .Platform$OS.type == "unix")
    if (!dir.exists(out)) stopifnot(dir.create(out))
    out <- normalizePath(out)
    lock <- file.path(out, ".run-lock")
    if (!dir.create(lock, showWarnings = FALSE)) stop("Run locked: ", out)
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
    source <- source_hash()
    pkgload::load_all(".", quiet = TRUE, export_all = FALSE, helpers = FALSE)
    api <- asNamespace("clustinvar")
    cfg <- make_config(mode, scope == "prefixes")
    id <- dependency_id()
    if (!file.exists(file.path(out, "manifest.rds"))) {
        stopifnot(identical(list.files(out, all.files = TRUE, no.. = TRUE), ".run-lock"))
        stage <- file.path(out, ".initializing")
        stopifnot(dir.create(stage))
        on.exit(unlink(stage, recursive = TRUE), add = TRUE)
        designs <- list(one = population(1L), six = population(6L))
        resolved <- lapply(designs, resolve, api = api)
        checks <- vapply(names(designs), function(m) {
            i <- which(cfg$tasks$model == m)[1L]
            d <- designs[[m]]
            ds <- data_for(cfg$streams[[i]], d, cfg$grid)
            tests <- list(c("eq50", "null"), c("alternating", "sparse_alt"),
                          c("eq75", "all_alt"))
            paste(vapply(tests, function(pair) {
                ix <- match(key(cell_slots(pair[1], pair[2], 6L)), key(cfg$grid))
                stopifnot(!anyNA(ix))
                public_parity(ds[ix], d, resolved[[m]], api, paste(m, paste(pair, collapse = "/")))
            }, character(1)), collapse = "\n")
        }, character(1))
        # The manifest is published last as the initialization commit marker.
        for (f in names(source)) {
            dest <- file.path(stage, "source", f)
            dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
            stopifnot(file.copy(f, dest))
        }
        stopifnot(identical(unname(sha256(file.path(stage, "source", names(source)))), unname(source)))
        design <- list(cfg = cfg, population = designs, source = source, dependency = id)
        saveRDS(design, file.path(stage, "manifest.rds"))
        writeLines(unname(sha256(file.path(stage, "manifest.rds"))),
                   file.path(stage, "manifest-sha256.txt"))
        writeLines(checks, file.path(stage, "public-parity.txt"))
        writeLines(c(capture.output(sessionInfo()), "", capture.output(Sys.info())),
                   file.path(stage, "session.txt"))
        write.csv(do.call(rbind, lapply(designs, `[[`, "checks")),
                  file.path(stage, "population.csv"), row.names = FALSE)
        stopifnot(dir.create(file.path(stage, "blocks")))
        publish <- c(setdiff(list.files(stage), "manifest.rds"), "manifest.rds")
        for (f in publish) stopifnot(file.rename(file.path(stage, f), file.path(out, f)))
        cat(paste(checks, collapse = "\n"), "\n")
    } else {
        m <- read_manifest(out)
        stopifnot(identical(m$source, source), identical(m$dependency, id),
                  identical(m$cfg, cfg))
        designs <- m$population
        resolved <- lapply(designs, resolve, api = api)
    }
    paths <- list.files(file.path(out, "blocks"), pattern = "^block-")
    stopifnot(all(paths %in% names(cfg$blocks)))
    for (b in paths) invisible(read_block(out, b, cfg))
    todo <- head(setdiff(names(cfg$blocks), paths), if (is.finite(limit)) limit else
                 length(cfg$blocks))
    cat(mode, ":", length(paths), "verified blocks;", length(todo),
        "new blocks; workers =", workers, "\n")
    for (b in todo) {
        ids <- cfg$blocks[[b]]
        result <- parallel::mclapply(ids, simulate, cfg = cfg, designs = designs,
            resolved = resolved, api = api, mc.cores = min(workers, length(ids)),
            mc.set.seed = FALSE, mc.preschedule = FALSE)
        if (!all(vapply(result, is.data.frame, logical(1))))
            stop("Worker failure; no checkpoint written for ", b)
        write_block(out, b, list(ids = ids, records = result))
        cat(b, "committed;", length(ids) * nrow(cfg$grid), "fits attempted\n")
    }
}

if (sys.nframe() == 0L) main(commandArgs(TRUE))
