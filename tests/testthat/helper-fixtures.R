# Cache only deterministic test fixtures. Keys are explicit, serialized values
# (no promises, model calls containing environments, or fitted objects).
# The stored bytes are read-only; each caller gets an independent copy, even
# when a test replaces slots or attributes. Do not cache mutable environments
# or external pointers, or use this for warning/call-count assertions or inside
# mocked code.
test_fixture <- local({
    keys <- values <- list()
    function(kind, inputs, build) {
        key <- serialize(list(kind, inputs), NULL)
        index <- which(vapply(keys, identical, logical(1), y = key))
        if (!length(index)) {
            value <- serialize(build(), NULL)
            index <- length(keys) + 1L
            keys[[index]] <<- key
            values[[index]] <<- value
        }
        unserialize(values[[index]])
    }
})

test_demo_data <- function() {
    dat <- lavaan::Demo.twolevel
    dat[dat$cluster <= 5, ]
}

test_demo_model <- "level: 1
  fw =~ y1 + y2 + y3 + y4
level: 2
  y1 ~~ y2 + y3 + y4
  y2 ~~ y3 + y4
  y3 ~~ y4"

# For non-optimizer tests only: the five-cluster fixture has one slow failed
# fit. Use this cap only for variants checked against the default results.
test_demo_control <- list(iter.max = 250L)

test_demo_reference <- function(..., data = test_demo_data()) {
    args <- list(model = test_demo_model, data = data, cluster = "cluster", ...)
    test_fixture("demo-reference", args, function() do.call(lavaan::cfa, args))
}

test_demo_fit <- function(..., constraint = "none",
                          reference_options = list(), data_frame = FALSE,
                          data = test_demo_data()) {
    fit_options <- c(list(constraint = constraint, warn = FALSE), list(...))
    key <- list(data = data, model = test_demo_model,
                reference_options = reference_options,
                data_frame = data_frame, fit_options = fit_options)
    test_fixture("demo-fit", key, function() {
        ref <- do.call(test_demo_reference, c(list(data = key$data), reference_options))
        args <- if (data_frame) {
            list(key$data, cluster = "cluster", model = ref)
        } else {
            list(ref)
        }
        do.call(cluster_fit, c(args, fit_options))
    })
}

test_tiny_cluster_fit <- function(..., constraint = "none") {
    set.seed(123)
    dat <- data.frame(cluster = rep(1:5, times = c(3, 10, 8, 6, 9)),
                      y1 = rnorm(36), y2 = rnorm(36),
                      y3 = rnorm(36), y4 = rnorm(36))
    model <- "level: 1\n  fw =~ y1 + y2 + y3 + y4\nlevel: 2\n  y1 ~~ y2 + y3 + y4"
    fit_options <- utils::modifyList(
        list(constraint = constraint, warn = FALSE), list(...)
    )
    test_fixture("tiny-cluster-fit", list(data = dat, model = model, fit_options = fit_options),
                 function() {
        ref <- lavaan::cfa(model, data = dat, cluster = "cluster")
        do.call(cluster_fit, c(list(ref), fit_options))
    })
}
