# Post hoc checks of question 7 (package A, dev/plano-pacote-monopolizacao.md), chosen after the
# results were read: the AUC with the trait of each population was 1.000, too good to take as it
# is. The simulation measures the trait in the units of the environment, which no field study
# does. Here only measures that do not depend on that scale are kept: itv_share (part of the
# trait variance within species) and itv_cor (correlation of trait and environment within
# species). Same split and forest as mono_analysis.R. Run from the package root, after
# mono_run.R; prints only.
# RUN LOG 2026-12-30: about 20 s on 16 cores.
seed <- 1 # split of the communities and the forests
cores <- 16
files <- list.files("data-raw/mono_jobs/q07", "^job", full.names = TRUE)
stopifnot(length(files) > 0)
x <- as.data.frame(dplyr::bind_rows(parallel::mclapply(files, readRDS, mc.cores = cores)))
cat("Communities per model\n")
print(table(x$model))

auc <- function(score, positive) {
  r <- rank(score)
  (sum(r[positive]) - sum(positive) * (sum(positive) + 1) / 2) / (sum(positive) * sum(!positive))
}
composition <- c("alpha", "gamma", "beta", "occupancy", "occupancy_sd", "abundance", "evenness",
                 "evenness_regional", "sad_sd", "dominance")
sets <- list(composition = composition, share_and_cor = c("itv_share", "itv_cor"),
             share = "itv_share", cor = "itv_cor",
             composition_share_cor = c(composition, "itv_share", "itv_cor"))
keep <- stats::complete.cases(x[c(composition, "itv_share", "itv_cor")])
cat("Rows left out for a missing statistic:", sum(!keep), "of", length(keep), "\n")
x <- x[keep, ]
set.seed(seed)
ids <- unique(x$community)
test <- x$community %in% sample(ids, round(0.3 * length(ids)))
rivals <- setdiff(unique(x$model), "evolution")
out <- lapply(names(sets), function(n) {
  v <- sets[[n]]
  train <- data.frame(y = factor(x$model == "evolution"), x[v])[!test, ]
  f <- ranger::ranger(y ~ ., train, probability = TRUE, num.trees = 500, seed = seed,
                      class.weights = c(1, 4), num.threads = cores)
  p <- stats::predict(f, x[test, v, drop = FALSE])$predictions[, "TRUE"]
  m <- x$model[test]
  each <- vapply(rivals, function(o) {
    k <- m %in% c("evolution", o)
    auc(p[k], m[k] == "evolution")
  }, numeric(1))
  data.frame(set = n, all = auc(p, m == "evolution"), t(each))
})
cat("\nAUC of evolution against all and each model\n")
print(do.call(rbind, out), digits = 3, row.names = FALSE)
