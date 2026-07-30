#' Simulation results of different overall chi-square statistics
#'
#' Based on the simulation study with 10 clusters and varying cluster
#' sizes (`n_j_base`), as well as balanced (equal sizes across clusters) and
#' unbalanced (half clusters with `n_j_base` / 5 and half clusters with
#' 5 `n_j_base` / 9) cluster sizes.
#'
#' @format ## `sim_res`
#' A data frame with 6 rows and 40 columns. It covers unscaled (ML) and
#' scaled (MLR) tests, as well as the corrected versions with Swain's
#' correction and p values based on the F test. The mean and variance
#' of the test statistics are also included to evaluate approximation to
#' the chi-square distribution.
"sim_res"