# Package A, question 16: part A on the paired tributaries of Milesi and Melo (2026), with the
# fit to the simulations (B4). Criteria: dev/criterios-riachos-pergunta-16.md, amendment 2. To be
# run only after stream_power.R with DATA=tributaries, whose results are committed first.
#
#   FIELD=<folder with the data> Rscript data-raw/tributary_field.R
#
# Writes data-raw/tributary_field.rds.
source("data-raw/tributary_design.R")

# Settings ----
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"), "tributaries")
gates <- readRDS("data-raw/stream_power_tributaries.rds")
f <- read_tributaries(field_dir, composition = TRUE)
cat(nrow(f$y), "sites;", ncol(f$y), "taxa; mean richness", round(mean(rowSums(f$y > 0)), 1), "\n")

# D, with a p value from the simulations without an effect of position and another from all the
# changes of sign of the pairs ----
test_d <- function(y, x, basins = 1:9) {
  i <- c(basins, 9 + basins)
  y <- y[i, ]
  y <- y[, colSums(y) > 0]
  m <- mismatch(y, x[i])
  k <- length(basins)
  d <- m[seq_len(k)] - m[k + seq_len(k)]
  d <- d[!is.na(d)]
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(d))))
  all_d <- as.numeric(signs %*% d) / length(d)
  null <- gates$control
  c(d = mean(d), p_control = min(1, 2 * min(mean(null >= mean(d)), mean(null <= mean(d)))),
    p_sign = mean(abs(all_d) >= abs(mean(d)) - 1e-12), pairs = length(d),
    pairs_above = sum(d > 0))
}
main <- test_d(f$y, f$x)
cat("\nPart A, D > 0 is more mismatch in the headwater tributaries\n")
print(round(main, 4))
pattern <- main[["p_control"]] < 0.05 && main[["p_sign"]] < 0.05
cat("Pattern:", if (!pattern) "none" else if (main[["d"]] > 0) "isolation" else "mass effect",
    "\n")
observed <- c(pair_stats(f$y, f$x), empirical_stats(f$y, NULL, f$x))

# Robustness ----
runs <- lapply(1:9, function(b) test_d(f$y, f$x, setdiff(1:9, b)))
names(runs) <- paste0("without_basin_", 1:9)
runs$second_axis <- test_d(f$y, f$x2)
runs$no_size <- test_d(f$y, stats::prcomp(f$env[, setdiff(colnames(f$env), c("Prof", "Larg"))],
                                          scale. = TRUE)$x[, 1])
runs$taxa_3_sites <- test_d(f$y[, colSums(f$y > 0) >= 3], f$x)
runs$presence <- test_d((f$y > 0) * 1, f$x)
runs <- as.data.frame(do.call(rbind, runs))
cat("\nRobustness\n")
print(round(runs, 4))
robust <- if (pattern) {
  all(sign(runs$d) == sign(main[["d"]])) && mean(runs$p_sign < 0.05) >= 0.75
} else mean(runs$p_sign >= 0.05) >= 0.75
cat(if (robust) "Robust" else "Sensitive", "\n")

# B4: distance of the data to each model ----
x <- do.call(rbind, lapply(list.files(jobs_dir, "^job_.*rds$", full.names = TRUE), readRDS))
v <- names(observed)
x <- x[!x$implicit & stats::complete.cases(x[v]), ]
fit <- do.call(rbind, lapply(sort(unique(x$model)), function(k) {
  s <- as.matrix(x[x$model == k, v])
  inv <- solve(stats::cov(s))
  d <- stats::mahalanobis(s, colMeans(s), inv, inverted = TRUE)
  d0 <- stats::mahalanobis(observed, colMeans(s), inv, inverted = TRUE)
  ci <- apply(s, 2, stats::quantile, c(0.025, 0.975))
  out <- v[observed < ci[1, ] | observed > ci[2, ]]
  data.frame(model = k, percentile = mean(d < d0), fits = mean(d < d0) < 0.99,
             n_outside = length(out), outside = paste(out, collapse = " "))
}))
cat("\nObserved, and the median and central 95% of the simulations on the rivers\n")
print(round(cbind(observed, t(apply(x[v], 2, stats::quantile, c(0.5, 0.025, 0.975)))), 3))
cat("\nB4\n")
print(fit, digits = 3, row.names = FALSE)
saveRDS(list(main = main, pattern = pattern, robustness = runs, robust = robust,
             observed = observed, fit = fit), "data-raw/tributary_field.rds")
