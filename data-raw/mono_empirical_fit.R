# Package A, question 7: gate P3, do the simulations reproduce the composition of the field data
# and its relation to the gradient? Criteria: dev/criterios-comparacao-empirica.md.
# The traits are not read here.
#
#   DATA=brans Rscript data-raw/mono_empirical_fit.R
#
# FIELD is the folder with the downloaded data, which are not versioned. Writes
# data-raw/mono_empirical_fit_<data>.rds.
source("data-raw/mono_empirical_stats.R")

# Settings ----
data_set <- Sys.getenv("DATA", "brans")
field_dir <- Sys.getenv("FIELD", "data-raw/mono_empirical")
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"), paste0("empirical_", data_set))
limit <- 0.99

# Field data: y sites x species, and the first axis of a PCA of the standardized gradients ----
read_brans <- function() {
  find <- function(k) {
    list.files(file.path(field_dir, "cladocera_brans2017"), paste0("data", k, "_"),
               full.names = TRUE)
  }
  freq <- utils::read.delim(find(2), check.names = FALSE)
  y <- t(as.matrix(freq[-1]))
  colnames(y) <- freq$Species
  y <- y[rownames(y) != "PL4_GRE", ]                        # no cladoceran in this pond
  stopifnot(!anyNA(y), all(y >= 0), nrow(y) == 83)
  cat("Sum of the frequencies per pond:", range(rowSums(y)), "\n")
  urban <- utils::read.delim(find(3), check.names = FALSE)
  e <- as.matrix(urban[match(rownames(y), urban$PONDCODE), -1])
  stopifnot(!anyNA(e))
  list(y = y[, colSums(y) > 0], e = e)
}
field <- switch(data_set, brans = read_brans(), stop("no reader yet for ", data_set))
pca <- stats::prcomp(field$e, scale. = TRUE)
cat("Variance of the gradients on the first axis:", round(summary(pca)$importance[2, 1], 3), "\n")
observed <- empirical_stats(field$y, NULL, pca$x[, 1])

# Distance to each model ----
v <- c(stat_groups$composition, stat_groups$gradient)
x <- do.call(rbind, lapply(list.files(jobs_dir, "^job_.*rds$", full.names = TRUE), readRDS))
fit <- do.call(rbind, lapply(sort(unique(x$model)), function(k) {
  s <- as.matrix(x[x$model == k, v])
  centre <- colMeans(s)
  inv <- solve(stats::cov(s))
  d <- stats::mahalanobis(s, centre, inv, inverted = TRUE)
  d0 <- stats::mahalanobis(observed[v], centre, inv, inverted = TRUE)
  ci <- apply(s, 2, stats::quantile, c(0.025, 0.975))
  out <- v[observed[v] < ci[1, ] | observed[v] > ci[2, ]]
  data.frame(model = k, percentile = mean(d < d0), fits = mean(d < d0) < limit,
             n_outside = length(out), outside = paste(out, collapse = " "))
}))
cat("\nObserved, and the median and central 95% of all the simulations\n")
print(round(cbind(observed = observed[v],
                  t(apply(x[v], 2, stats::quantile, c(0.5, 0.025, 0.975)))), 3))
cat("\nMahalanobis distance of the data, as a percentile of the simulations of each model\n")
print(fit, digits = 3, row.names = FALSE)
cat("P3:", if (any(fit$fits)) "PASS" else "FAIL", "\n")
saveRDS(list(observed = observed, fit = fit, pca = summary(pca)$importance[2, ]),
        sprintf("data-raw/mono_empirical_fit_%s.rds", data_set))
