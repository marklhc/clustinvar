# Homogeneous branch of manuscript analysis/sim_metric_ild_dgp.R. Keep the
# unused cluster permutation: it advances the RNG before factor scores.
metric_sim2_data <- function(seed, J = 50L, T = 30L) {
    withr::local_seed(seed, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
                     .rng_sample_kind = "Rejection")
    id <- rep(seq_len(J), each = T)
    sample.int(J)
    eta <- rnorm(J * T)
    between <- .30 * .35^abs(outer(1:6, 1:6, "-"))
    mu <- matrix(rnorm(J * 6), J, 6) %*% chol(between)
    loading <- matrix(c(1, rep(.70, 5)), J, 6, byrow = TRUE)
    theta <- matrix(c(.25, rep(.51, 5)), J, 6, byrow = TRUE)
    y <- eta * loading[id, ] + matrix(rnorm(J * T * 6), J * T, 6) *
        sqrt(theta[id, ]) + mu[id, ]
    colnames(y) <- paste0("y", 1:6)
    data.frame(id = id, y)
}

metric_sim2_model <- "fw =~ 1*y1 + y2 + y3 + y4 + y5 + y6"
metric_sim2_retries <- list(retry_markers = paste0("y", 2:6))

metric_sim2_cfg <- function(dat, se = "standard") {
    cluster_fit(dat, cluster = "id", model = metric_sim2_model,
        constraint = "none", estimator = "ML", likelihood = "wishart",
        meanstructure = FALSE, se = se, information = "expected", store.vcov = TRUE,
        warn = FALSE, return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
}
