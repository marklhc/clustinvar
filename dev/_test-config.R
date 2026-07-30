library(lavaan)
source("mcfa_test_fun.R")

# 1. Fit the basic random-intercepts model
model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'
fit <- cfa(model, data = Demo.twolevel, cluster = "cluster")

my_measures <- c(
    "chisq",
    "df",
    "pvalue",
    "rmsea",
    "cfi"
)

# Call the function, pushing all speed overrides into the `...` argument
config_results <- fit_cluster_mcfa(
    fit = fit,
    fit_measures = my_measures,
    constraint = "none",
    check.gradient = FALSE,
    check.post = FALSE,
    check.vcov = FALSE,
    warn = FALSE
)

# Metric invariance
metric_results <- fit_cluster_mcfa(
    fit = fit,
    fit_measures = my_measures,
    constraint = "loadings",
    check.gradient = FALSE,
    check.post = FALSE,
    check.vcov = FALSE,
    warn = FALSE
)

# Compare to multi-group metric
model_mg <- "
  fw =~ y1 + y2 + y3 + y4
"
metric_mg_fit <- cfa(
    model_mg,
    data = Demo.twolevel,
    group = "cluster",
    se = "none",
    group.equal = "loadings"
)