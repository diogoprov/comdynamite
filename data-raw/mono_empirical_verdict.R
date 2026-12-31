# Package A, question 7: gate P4 and the verdict, with the traits. Criteria and amendments:
# dev/criterios-comparacao-empirica.md. To be run only after P1 to P3.
#
#   DATA=brans Rscript data-raw/mono_empirical_verdict.R
#
# Writes data-raw/mono_empirical_verdict_<data>.rds.
source("data-raw/mono_empirical_data.R")
s <- readLines("data-raw/mono_empirical_power.R")           # classifiers, with the same seeds
eval(parse(text = s[seq_len(grep("^# P1 ----", s) - 1)]))

# Settings ----
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
n_perm <- 200L
limit <- 0.99
p3 <- readRDS(sprintf("data-raw/mono_empirical_fit_%s.rds", data_set))
stopifnot(any(p3$fit$fits))

field <- read_field(data_set, field_dir, traits = TRUE)
cat("Populations with trait:", sum(!is.na(field$z)), "of", sum(field$y > 0), "\n")

fits <- list(main = fit_both(v), no_share = fit_both(setdiff(v, "itv_share")),
             trait = fit_both(stat_groups$trait))
three <- function(y, z, x, use = "main") {
  d <- as.data.frame(t(empirical_stats(y, z, x)))
  c(p_all = unname(p_all(fits[[use]]$all, d)),
    p_pair = unname(stats::predict(fits[[use]]$pair, d)$predictions[, "E"]),
    p_trait = unname(stats::predict(fits$trait$pair, d)$predictions[, "E"]))
}
verdict <- function(n, top = "") {
  if (n[["p_all"]] <= 0.1 && top %in% c("sorting", "priority", "broad")) return("no signal")
  if (n[["p_pair"]] <= 0.1) return("plasticity")
  if (n[["p_all"]] >= 0.9 && n[["p_pair"]] >= 0.9 && n[["p_trait"]] > 0.5) return("evolution")
  if (n[["p_all"]] >= 0.9) return("adaptive, origin open")
  "unresolved"
}
top_model <- function(y, z, x, use = "main") {
  p <- stats::predict(fits[[use]]$all, as.data.frame(t(empirical_stats(y, z, x))))$predictions
  colnames(p)[which.max(p)]
}

# P4 ----
x1 <- axis1(field$e)
observed <- empirical_stats(field$y, field$z, x1)
stopifnot(!anyNA(observed))
p4 <- do.call(rbind, lapply(sort(unique(x$model)), function(k) {
  sims <- as.matrix(x[x$model == k, v])
  inv <- solve(stats::cov(sims))
  d <- stats::mahalanobis(sims, colMeans(sims), inv, inverted = TRUE)
  d0 <- stats::mahalanobis(observed[v], colMeans(sims), inv, inverted = TRUE)
  ci <- apply(sims, 2, stats::quantile, c(0.025, 0.975))
  out <- v[observed[v] < ci[1, ] | observed[v] > ci[2, ]]
  data.frame(model = k, percentile = mean(d < d0), fits = mean(d < d0) < limit,
             n_outside = length(out), outside = paste(out, collapse = " "))
}))
cat("\nObserved, and the median and central 95% of all the simulations\n")
print(round(cbind(observed = observed[v],
                  t(apply(x[v], 2, stats::quantile, c(0.5, 0.025, 0.975)))), 3))
cat("\nP4, distance of the data to each model\n")
print(p4, digits = 3, row.names = FALSE)
cat("P4:", if (any(p4$fits)) "PASS" else "FAIL: no verdict", "\n")

# Main result ----
main <- three(field$y, field$z, x1)
prob <- stats::predict(fits$main$all, as.data.frame(t(observed)))$predictions
cat("\nProbability of each model\n")
print(round(prob, 3))
print(round(main, 3))
result <- verdict(main, top_model(field$y, field$z, x1))
cat("VERDICT:", if (any(p4$fits)) result else "none, P4 failed", "\n")

# Permutation of the traits among the sites of each species ----
set.seed(seed)
perm <- t(replicate(n_perm, {
  z <- apply(field$z, 2, function(a) {
    i <- which(!is.na(a))
    a[i] <- a[i[sample.int(length(i))]]
    a
  })
  three(field$y, z, x1)
}))
cat("\nPermutations: share below the observed value\n")
print(round(colMeans(perm < rep(main, each = n_perm)), 3))
print(round(apply(perm, 2, stats::quantile, c(0.05, 0.5, 0.95)), 3))

# Robustness ----
cut_field <- function(f, sites = TRUE, min_sites = 1L) {
  y <- f$y[sites, , drop = FALSE]
  sp <- colSums(y > 0) >= min_sites
  y <- y[, sp, drop = FALSE]
  keep <- rowSums(y) > 0
  list(y = y[keep, , drop = FALSE], z = f$z[sites, sp, drop = FALSE][keep, , drop = FALSE],
       e = f$e[sites, , drop = FALSE][keep, , drop = FALSE])
}
runs <- list(no_share = c(field, list(use = "no_share", x = x1)))
for (k in colnames(field$e)) runs[[paste0("gradient_", k)]] <- c(field, list(x = field$e[, k]))
if (data_set == "brans") {
  f <- cut_field(field, min_sites = 5L)
  runs$species_5_ponds <- c(f, list(x = axis1(f$e)))
} else {
  for (g in c("SAANA", "MALLA")) {
    f <- cut_field(field, field$group == g)
    runs[[g]] <- c(f, list(x = axis1(f$e)))
  }
  f <- read_field(data_set, field_dir, traits = TRUE, trait = "median_height")
  runs$height <- c(f, list(x = axis1(f$e)))
}
robust <- do.call(rbind, lapply(names(runs), function(n) {
  r <- runs[[n]]
  use <- if (is.null(r$use)) "main" else r$use
  p <- three(r$y, r$z, r$x, use)
  data.frame(run = n, t(p), verdict = verdict(p, top_model(r$y, r$z, r$x, use)))
}))
cat("\nRobustness\n")
print(robust, digits = 3, row.names = FALSE)
cat("Same verdict in", round(mean(robust$verdict == result), 2), "of the runs:",
    if (mean(robust$verdict == result) >= 0.75) "robust" else "sensitive", "\n")

# Amendment 5: without the species that has 10 measured plots only after merging repeated rows
without <- NULL
if (data_set == "tundra") {
  sp <- colnames(field$y) != "Trichophorum cespitosum"
  stopifnot(sum(!sp) == 1)
  f <- list(y = field$y[, sp], z = field$z[, sp], e = field$e)
  keep <- rowSums(f$y) > 0
  f <- lapply(f, function(m) m[keep, ])
  p <- three(f$y, f$z, axis1(f$e))
  without <- list(p = p, verdict = verdict(p, top_model(f$y, f$z, axis1(f$e))))
  cat("\nWithout Trichophorum cespitosum:", round(p, 3), without$verdict, "\n")
}

saveRDS(list(observed = observed, p4 = p4, prob = prob, main = main, verdict = result,
             perm = perm, robust = robust, without = without),
        sprintf("data-raw/mono_empirical_verdict_%s.rds", data_set))
