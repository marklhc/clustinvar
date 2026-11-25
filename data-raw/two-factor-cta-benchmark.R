# Diagnostic single-sample CTA benchmark on a two-factor model.
# Run from the package root with Rscript. Not a calibration study.
pkgload::load_all(quiet = TRUE)

mode <- commandArgs(trailingOnly = TRUE)
if (!length(mode)) mode <- "cross"
stopifnot(length(mode) == 1L, mode %in% c("cross", "three-plus-one"))
set.seed(if (mode == "cross") 20261204L else 20261206L)
B <- 1000L
items <- paste0("x", 1:6)
L <- matrix(0, 6, 2)
L[1:3, 1] <- L[4:6, 2] <- c(.8, .7, .6)
make_sigma <- function(rho) {
    S <- L %*% matrix(c(1, rho, rho, 1), 2, 2) %*% t(L) + diag(.4, 6)
    dimnames(S) <- list(items, items)
    S
}

nk <- expand.grid(i = 2:3, k = 5:6)
indices <- if (mode == "cross") {
    cbind(1L, 4L, nk$k, nk$i)
} else {
    rbind(cbind(1L, 2L, 3L, 4:6), cbind(4L, 5L, 6L, 1:3))
}
tetrads <- matrix(items[indices], ncol = 4L)
S0 <- make_sigma(.4)
S1 <- S0
S1[2, 5] <- S1[5, 2] <- S1[2, 5] + .30

run_cell <- function(n, design) {
    S <- switch(design, null = S0, weak_null = make_sigma(.1),
                zero_null = make_sigma(0), alternative = S1)
    ref <- if (endsWith(design, "_null")) S else S0
    root <- chol(S)
    p <- replicate(B, {
        x <- matrix(rnorm(n * 6L), n) %*% root
        colnames(x) <- items
        tetrad_cta(x, tetrads = tetrads, null.cov = ref)$p.value
    })
    data.frame(n, design, constraints = mode, B, available = sum(is.finite(p)),
               rejects = sum(p < .05, na.rm = TRUE))
}

grid <- expand.grid(n = c(5L, 10L, 25L, 100L, 400L, 2000L, 10000L),
                    design = c("null", "weak_null", "zero_null", "alternative"),
                    stringsAsFactors = FALSE)
ans <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    with(grid[i, ], run_cell(n, design))
}))
ans$rejection_per_attempt <- ans$rejects / ans$B
ans$rejection_if_available <- ifelse(ans$available > 0, ans$rejects / ans$available,
                                     NA_real_)
if (mode == "cross") stopifnot(all(ans$available[ans$design == "zero_null"] == 0L))
write.csv(ans, stdout(), row.names = FALSE)
