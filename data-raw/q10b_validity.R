# Validity of the runs of data-raw/q10b_run.R (V2, V4, V5), without the effects of evolution.
# Usage: Rscript data-raw/q10b_validity.R JOBS
jobs_dir <- commandArgs(TRUE)[1]
res <- lapply(list.files(jobs_dir, "[.]rds$", full.names = TRUE), readRDS)
inv <- do.call(rbind, lapply(res, `[[`, "invasions"))
full <- do.call(rbind, lapply(res, `[[`, "full"))
cat("communities", length(res), " NA in the IGR", sum(!is.finite(inv$igr)),
    " seconds per community",
    round(mean(vapply(res, `[[`, 0, "seconds")), 1), "\n")
inv$v2 <- abs(inv$resident_growth) < 0.01
v2 <- stats::aggregate(v2 ~ cell + setting, inv, mean)
own <- inv[inv$kind == "own" & inv$size %in% c(1, 100), ]
both <- merge(own, full, by = c("cell", "rep", "setting", "species"))
grows <- both[both$igr > 0.005, ]
grows$v4 <- grows$total > 1
v4 <- stats::aggregate(v4 ~ cell + setting, grows, mean)
validity <- merge(v2, v4, all = TRUE)
validity$valid <- validity$v2 >= 0.95 & (is.na(validity$v4) | validity$v4 >= 0.90)
cat("valid", sum(validity$valid), "of", nrow(validity), "\n")
print(validity[!validity$valid, ], digits = 3)
drift <- inv[inv$size > 1, ]
if (nrow(drift)) {
  cat("V5, SD of the IGR among copies\n")
  print(stats::aggregate(sd_copies ~ size + setting, drift, stats::median), digits = 2)
}
