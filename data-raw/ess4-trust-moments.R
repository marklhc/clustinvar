# Rebuild data/ess4_trust_moments.rda from a locally obtained ESS Round 4 file.
# The archive is not included in this package; obtain ESS Round 4 edition 4.5
# through the ESS Data Portal and set `archive` below to its local path.

archive <- "ESS4MDWe04.5.spss.zip"
stopifnot(file.exists(archive))

if (!requireNamespace("haven", quietly = TRUE) ||
    !requireNamespace("tidyselect", quietly = TRUE)) {
    stop("Install the 'haven' and 'tidyselect' packages to rebuild these data.")
}

items <- c("trstprl", "trstlgl", "trstplc", "trstplt", "trstprt")
all_trust <- c(items, "trstep", "trstun")
countries <- c(
    "BE", "BG", "HR", "CY", "CZ", "DK", "EE", "FI", "FR", "DE", "GR", "HU", "IE", "IL",
    "LV", "NL", "NO", "PL", "PT", "RO", "SK", "SI", "ES", "SE", "CH", "TR", "UA", "GB"
)
sav_name <- "ESS4MDWe04.5_F1.sav"
temp <- tempfile()
dir.create(temp)
utils::unzip(archive, files = sav_name, exdir = temp)
raw <- haven::read_sav(file.path(temp, sav_name),
                       col_select = tidyselect::all_of(c("cntry", all_trust)))
trust <- as.data.frame(lapply(raw[all_trust], as.numeric))
trust[trust < 0 | trust > 10] <- NA_real_
keep <- raw$cntry %in% countries & stats::complete.cases(trust)

ess4_trust_moments <- lapply(countries, function(country) {
    x <- trust[keep & raw$cntry == country, items, drop = FALSE]
    list(covariance = stats::cov(x), mean = colMeans(x), n = nrow(x))
})
names(ess4_trust_moments) <- countries

save(ess4_trust_moments, file = "data/ess4_trust_moments.rda", compress = "xz")
unlink(temp, recursive = TRUE)
