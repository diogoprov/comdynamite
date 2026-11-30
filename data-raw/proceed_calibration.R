# Calibration of the rates of evolution of the simulations of block K against PROCEED, the
# Phenotypic Rates of Change Evolutionary and Ecological Database (Gotanda & Gorné 2022, version
# 6.2, Borealis, doi:10.5683/SP3/NXSL3Q, CC0 1.0; described by Gorné et al. 2025, Ecology 106:
# e70009, doi:10.1002/ecy.70009). The file of rates (about 11 MB) is
# downloaded to a temporary folder, or read from PROCEED_FILE, and not kept in the package.
#
# Haldanes follow the basic code distributed with the database (PROCEEDv6.2_BasicCode.txt):
# records need both standard deviations, both sample sizes and the number of generations; records
# with a standard deviation of 0 or a coefficient of variation below 0.1% or above 1000% are left
# out; the haldane is the difference of means over the pooled standard deviation, divided by the
# number of generations, here in absolute value.
#
# The targets for the calibrated runs of data-raw/urban_gradient.R,
# data-raw/selection_gradients.R and data-raw/selection_design.R are the median haldanes of the
# records with intervals of 100 to 1000 generations, since haldanes fall with the length of the
# interval and the simulations span hundreds of generations.
#
# Result (2026-11-29): 7290 records passed the checks. Median haldanes fell with the interval:
# 0.75 with up to one generation, 0.12 with 1 to 10, 0.011 with 10 to 100 and 0.0036 with 100
# to 1000 (2728 records; 10th to 90th percentile 0.00055 to 0.0138). The median total change
# was 0.50 standard deviations.
#
# Run from the root of the package: Rscript data-raw/proceed_calibration.R. Writes
# data-raw/proceed_calibration.rds (summaries only).
proceed_doi <- "doi:10.5683/SP3/NXSL3Q"

proceed_file <- function() {
  f <- Sys.getenv("PROCEED_FILE")
  if (nzchar(f)) return(f)
  meta <- jsonlite::fromJSON(paste0("https://borealisdata.ca/api/datasets/:persistentId/",
                                    "?persistentId=", proceed_doi))
  files <- meta$data$latestVersion$files
  id <- files$dataFile$id[files$dataFile$filename == "PROCEEDv6.2_RatesDB.tab"]
  out <- file.path(tempdir(), "PROCEEDv6.2_RatesDB.csv")
  utils::download.file(paste0("https://borealisdata.ca/api/access/datafile/", id,
                              "?format=original"), out, mode = "wb", quiet = TRUE)
  out
}

haldanes <- function(x) {
  ok <- !(is.na(x$sd1) | is.na(x$sd2) | is.na(x$n1) | is.na(x$n2) | is.na(x$generations)) &
    x$sd1 > 0 & x$sd2 > 0
  cv1 <- abs(x$sd1 / x$mean1) * 100
  cv2 <- abs(x$sd2 / x$mean2) * 100
  ok <- ok & !(cv1 < 0.1 | cv1 > 1000 | cv2 < 0.1 | cv2 > 1000)
  ok[is.na(ok)] <- FALSE
  pooled <- sqrt(((x$n1 - 1) * x$sd1^2 + (x$n2 - 1) * x$sd2^2) / (x$n1 + x$n2 - 2))
  change <- abs((x$mean2 - x$mean1) / pooled)
  data.frame(class = x$class, genphen = x$genphen, disturbance = x$urban_disturbance,
             generations = x$generations, change = change,
             haldanes = change / x$generations)[ok, ]
}

if (sys.nframe() == 0) {
  x <- utils::read.csv(proceed_file(), check.names = FALSE)
  h <- haldanes(x)
  probs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  h$interval <- cut(h$generations, c(0, 1, 10, 100, 1000, Inf),
                    c("up to 1", "1 to 10", "10 to 100", "100 to 1000", "over 1000"))
  by_interval <- stats::aggregate(haldanes ~ interval, h, function(v) {
    c(n = length(v), stats::quantile(v, probs))
  })
  target <- h[h$generations > 100 & h$generations <= 1000, ]
  out <- list(records = nrow(h), quantiles = stats::quantile(h$haldanes, probs),
              change = stats::quantile(h$change, probs), by_interval = by_interval,
              target_haldanes = stats::median(target$haldanes),
              target_change = stats::median(h$change), date = Sys.Date(),
              source = paste("PROCEED v6.2, Borealis,", proceed_doi))
  saveRDS(out, "data-raw/proceed_calibration.rds", version = 2)
  print(out$by_interval)
  cat("median haldanes, 100 to 1000 generations:", signif(out$target_haldanes, 3), "\n")
  cat("median total change (standard deviations):", signif(out$target_change, 3), "\n")
}
