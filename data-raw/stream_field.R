# Package A, question 16: part A on the streams of Green et al. (2022), with the fit to the
# simulations (B4). Criteria: dev/criterios-riachos-pergunta-16.md. To be run only after
# stream_power.R, whose results are committed first.
#
#   FIELD=<folder with the data> Rscript data-raw/stream_field.R
#
# Writes data-raw/stream_field.rds.
source("data-raw/stream_design.R")

# Settings ----
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"), "streams")
n_rot <- 4999L
seed <- 1L
gates <- readRDS("data-raw/stream_power_streams.rds")
f <- read_streams(field_dir, composition = TRUE)
cat(nrow(f$y), "sites;", ncol(f$y), "genera; mean richness", round(mean(rowSums(f$y > 0)), 1),
    "; sites per network:", table(f$network), "\n")

# T, with a p value from the simulations without an effect of position and another from
# rotations of the residual mismatch along each network ----
test_t <- function(y, x, head, network, more = NULL) {
  up <- upstream(head, network)
  covariates <- cbind(x, x^2, more)
  a <- residual(mismatch(y, x), network, covariates)
  ok <- !is.na(a)
  up[!ok] <- NA
  b <- residual(up, network, covariates)[ok]
  a <- a[ok]
  sites <- split(seq_along(a), network[ok])
  # each rotation is adjusted again for the network and the gradient (Freedman-Lane)
  design <- qr(stats::model.matrix(~ network + covariates)[ok, ])
  t0 <- stats::cor(a, b)
  set.seed(seed)
  rot <- replicate(n_rot, {
    i <- unlist(lapply(sites, function(s) {
      s[(seq_along(s) + sample.int(length(s), 1) - 1L) %% length(s) + 1L]
    }))
    r <- a
    r[unlist(sites)] <- a[i]
    stats::cor(qr.resid(design, r), b)
  })
  null <- gates$control
  c(t = t0, p_control = min(1, 2 * min(mean(null >= t0), mean(null <= t0))),
    p_rotation = (1 + sum(abs(rot) >= abs(t0) - 1e-12)) / (n_rot + 1), sites = length(a))
}
main <- test_t(f$y, f$x, f$head, f$network)
cat("\nPart A, T > 0 is more mismatch near the headwaters\n")
print(round(main, 4))
pattern <- main[["p_control"]] < 0.05 && main[["p_rotation"]] < 0.05
cat("Pattern:", if (!pattern) "none" else if (main[["t"]] > 0) "isolation" else
  "network position", "\n")
observed <- c(position_stats(f$y, f$x, f$head, f$network), empirical_stats(f$y, NULL, f$x))

# Robustness ----
cut_sites <- function(i, y = f$y) {
  y <- y[i, , drop = FALSE]
  list(y = y[, colSums(y) > 0], i = i)
}
runs <- list()
for (k in unique(f$network)) {
  s <- cut_sites(which(f$network != k))
  runs[[paste0("without_", k)]] <- test_t(s$y, f$x[s$i], f$head[s$i], f$network[s$i])
}
runs$lake <- test_t(f$y, f$x, f$head, f$network, f$lake)
runs$second_axis <- test_t(f$y, f$x, f$head, f$network, cbind(f$x2, f$x2^2))
within <- apply(as.matrix(f$env), 2, function(v) v - stats::ave(v, f$network))
runs$centred_env <- test_t(f$y, stats::prcomp(within, scale. = TRUE)$x[, 1], f$head, f$network)
y5 <- f$y[, colSums(f$y > 0) >= 5]
i <- which(rowSums(y5) > 0)
runs$genera_5_sites <- test_t(y5[i, ], f$x[i], f$head[i], f$network[i])
runs$presence <- test_t((f$y > 0) * 1, f$x, f$head, f$network)
runs <- as.data.frame(do.call(rbind, runs))
cat("\nRobustness\n")
print(round(runs, 4))
robust <- if (pattern) {
  all(sign(runs$t) == sign(main[["t"]])) && mean(runs$p_rotation < 0.05) >= 0.75
} else mean(runs$p_rotation >= 0.05) >= 0.75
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
cat("\nObserved, and the median and central 95% of the simulations on the river\n")
print(round(cbind(observed, t(apply(x[v], 2, stats::quantile, c(0.5, 0.025, 0.975)))), 3))
cat("\nB4\n")
print(fit, digits = 3, row.names = FALSE)
saveRDS(list(main = main, pattern = pattern, robustness = runs, robust = robust,
             observed = observed, fit = fit), "data-raw/stream_field.rds")
