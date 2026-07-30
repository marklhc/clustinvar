library(lavaan)
source("mcfa_test_fun.R")

westhoff_dat <- openesm::get_dataset("0008_westhoff")$data
# Drop rows with missing id
westhoff_dat <- westhoff_dat[!is.na(westhoff_dat$id), ]
# Rescale the items by dividing by 20 to bring them close to the 0-5 range
westhoff_dat[, c("depressed", "anxious", "stressed", "angry")] <-
  westhoff_dat[, c("depressed", "anxious", "stressed", "angry")] / 20

# 1. Fit the basic random-intercepts model
model <- '
  level: 1
    fw =~ depressed + anxious + stressed + angry
  level: 2
    depressed ~~ anxious + stressed + angry
    anxious ~~ stressed + angry
    stressed ~~ angry
'
fit <- cfa(model, data = westhoff_dat, cluster = "id", missing = "fiml")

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
  fw =~ depressed + anxious + stressed + angry
"
# Exclude group 63, 73
westhoff_no63_73 <- westhoff_dat[
    !westhoff_dat$id %in% unique(westhoff_dat$id)[c(63, 73)],
]
metric_mg_fit <- cfa(
    model_mg,
    data = westhoff_no63_73,
    group = "id",
    se = "none",
    group.equal = "loadings",
    missing = "fiml"
)
# Chisq values are quite similar

# Export to Mplus
# mplus_dat <- westhoff_dat[, c("id", "depressed", "anxious", "stressed", "angry")]
# # Check for clusters with zero variance
# which(tapply(mplus_dat$anxious, mplus_dat$id, var, na.rm = TRUE) == 0)
# mplus_dat <- mplus_dat[!is.na(mplus_dat$id) & !(mplus_dat$id %in% c(68714, 69674)), ]
# mplus_dat$id <- as.integer(factor(mplus_dat$id))
# mplus_dat[, c("depressed", "anxious", "stressed", "angry")] <-
#   mplus_dat[, c("depressed", "anxious", "stressed", "angry")] / 20
# write.table(
#     mplus_dat,
#     file = "westhoff_data.txt",
#     row.names = FALSE, col.names = FALSE,
#     na = "-99"
# )

# Fit one cluster with lavaan and starting values
# pta_fit <- partable(fit)
# pta_fit1 <- pta_fit[pta_fit$level == 1, ]
# cluster_data <- westhoff_dat[
#     westhoff_dat$id == unique(westhoff_dat$id)[1],
#     c("depressed", "anxious", "stressed", "angry")
# ]
# h1_fit <- cfa(pta_fit1, data = data_j, missing = "fiml", h1 = TRUE, do.fit = FALSE)
# em_means <- lavInspect(h1_fit, "sampstat")$mean
# pta_fit1[10:13, "est"] <- em_means
# pta_fit1[10:13, "free"] <- 9:12
# cluster_fit <- lavaan(
#     pta_fit1,
#     data = cluster_data,
#     meanstructure = FALSE,
#     do.fit = FALSE,
#     estimator = "ML",
#     test = "standard",
#     optim.force.converged = TRUE
# )

config_fit_6 <- cfa(
    model,
    data = subset(westhoff_dat, id == unique(id)[6]),
    missing = "fiml",
    estimator = "MLR",
    information = "expected",
    se = "none",
)
# With missing data, options are
# - robust 2-stage: Satorra-bentler (MLM)
# - FIML: Yuan-Bentler (MLR), or regular

# 1. Filter out any clusters that failed to converge (NAs)
valid_stats <- cluster_stats[!is.na(cluster_stats$chisq_scaled), ]
J <- nrow(valid_stats)

# 2. Back-calculate the unadjusted chi-square for each cluster
# T_unadj = T_scaled * c
unadj_chisq_j <- valid_stats$chisq_scaled * valid_stats$scale_factor

# 3. Sum to get the global unadjusted chi-square
global_unadj_chisq <- sum(unadj_chisq_j)

# 4. Calculate the global scaling factor (mean of the cluster scale factors)
global_scale_factor <- mean(valid_stats$scale_factor)

# 5. Calculate the global scaled chi-square
global_scaled_chisq <- global_unadj_chisq / global_scale_factor

# 6. Calculate the global degrees of freedom
# Assuming all clusters have the same df (extract from the first valid row)
df_j <- valid_stats$df[1]
global_df <- J * df_j

# 7. Compute the omnibus p-value
global_p_value <- pchisq(global_scaled_chisq, df = global_df, lower.tail = FALSE)

# Combine into a final result
omnibus_test <- data.frame(
  Test = "Simulated Multi-Group MLR",
  Chisq.Scaled = round(global_scaled_chisq, 3),
  df = global_df,
  Scaling.Factor = round(global_scale_factor, 4),
  p_value = format.pval(global_p_value, digits = 4)
)

print(omnibus_test)