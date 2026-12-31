# Package A, question 7: gates P1 (power) and P2 (calibration), from simulations only.
# Criteria: dev/criterios-comparacao-empirica.md. Reads the jobs of mono_empirical_run.R.
#
#   DATA=brans Rscript data-raw/mono_empirical_power.R      PILOT=1 to test the script
#
# Writes data-raw/mono_empirical_power_<data>.rds (not with PILOT=1).
source("data-raw/mono_empirical_stats.R")

# Settings ----
data_set <- Sys.getenv("DATA", "brans")
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "4"))
seed <- 1L           # split of the jobs and forests
trees <- 1000L
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0("empirical_", data_set, if (pilot) "_pilot" else ""))

auc <- function(score, positive) {
  r <- rank(score)
  (sum(r[positive]) - sum(positive) * (sum(positive) + 1) / 2) / (sum(positive) * sum(!positive))
}

files <- list.files(jobs_dir, "^job_.*rds$", full.names = TRUE)
x <- do.call(rbind, lapply(files, readRDS))
v <- unlist(stat_groups, use.names = FALSE)
x$evolves <- x$model %in% c("evolution", "both")
full <- stats::complete.cases(x[v])
cat(data_set, ":", length(files), "jobs;", sum(!full), "of", nrow(x), "simulations left out:\n")
print(table(x$model, left_out = !full))
x <- x[full, ]
set.seed(seed)
test_jobs <- sample(unique(x$job), round(0.3 * length(unique(x$job))))
test <- x$job %in% test_jobs

forest <- function(d, y, vars) {
  ranger::ranger(y ~ ., data.frame(y = y, d[vars]), probability = TRUE, num.trees = trees,
                 seed = seed, num.threads = cores)
}
p_all <- function(f, d) {
  rowSums(stats::predict(f, d)$predictions[, c("evolution", "both"), drop = FALSE])
}
# evolution against plasticity in equal parts: as many of each as there are of plasticity
pair <- function(d) {
  e <- which(d$evolves)
  k <- which(d$model == "plastic")
  d[c(k, sample(e, min(length(k), length(e)))), ]
}
fit_both <- function(vars) {
  tr <- x[!test, ]
  set.seed(seed)
  tp <- pair(tr)
  list(all = forest(tr, factor(tr$model), vars),
       pair = forest(tp, factor(ifelse(tp$evolves, "E", "plastic")), vars))
}
set.seed(seed + 1L)
te <- x[test, ]
te_pair <- pair(te)

# P1 ----
sets <- list(all_13 = v, no_share = setdiff(v, "itv_share"),
             composition_gradient = c(stat_groups$composition, stat_groups$gradient),
             trait = stat_groups$trait)
fits <- lapply(sets, fit_both)
p1 <- do.call(rbind, lapply(names(sets), function(n) {
  p <- p_all(fits[[n]]$all, te)
  q <- stats::predict(fits[[n]]$pair, te_pair)$predictions[, "E"]
  data.frame(set = n, e_vs_plastic = auc(q, te_pair$evolves), e_vs_all = auc(p, te$evolves),
             pure_vs_plastic = auc(q[te_pair$model != "both"],
                                   te_pair$evolves[te_pair$model != "both"]))
}))
cat("\nP1 AUC (0.80 goes on, 0.65 to 0.80 evidence at most weak, below 0.65 stop)\n")
print(p1, digits = 3, row.names = FALSE)
gate <- p1$e_vs_plastic[1]
cat("P1:", if (gate >= 0.8) "PASS" else if (gate >= 0.65) "WEAK" else "STOP", "\n")

# P2, for both classifiers ----
calibrate <- function(p, y) {
  data.frame(n_high = sum(p >= 0.9), e_in_high = mean(y[p >= 0.9]),
             n_low = sum(p <= 0.1), e_in_low = mean(y[p <= 0.1]),
             undecided = mean(p > 0.1 & p < 0.9))
}
passes <- function(k) {
  isTRUE(k$e_in_high >= 0.85 || k$n_high == 0) && isTRUE(k$e_in_low <= 0.15 || k$n_low == 0)
}
p_te <- p_all(fits$all_13$all, te)
q_te <- stats::predict(fits$all_13$pair, te_pair)$predictions[, "E"]
p2 <- rbind(six_models = calibrate(p_te, te$evolves), pair = calibrate(q_te, te_pair$evolves))
cat("\nP2 calibration at 0.90 and 0.10\n")
print(p2, digits = 3)
cat("P2:", if (passes(p2[1, ]) && passes(p2[2, ])) "PASS" else "RECALIBRATE", "\n")

# Verdicts that each true model would get, with the rule of the criteria ----
q_all <- stats::predict(fits$all_13$pair, te)$predictions[, "E"]
verdict <- ifelse(p_te >= 0.9 & q_all >= 0.9, "evolution",
           ifelse(p_te >= 0.9 & q_all > 0.1, "adaptive, origin open",
           ifelse(q_all <= 0.1, "plasticity", "unresolved")))
top <- colnames(stats::predict(fits$all_13$all, te)$predictions)[
  max.col(stats::predict(fits$all_13$all, te)$predictions, ties.method = "first")]
verdict[p_te <= 0.1 & top %in% c("sorting", "priority", "broad")] <- "no signal"
cat("\nVerdict by true model, share of the test simulations\n")
verdicts <- prop.table(table(te$model, verdict), 1)
print(round(verdicts, 3))

# Can M be predicted with this sampling? ----
fit_m <- ranger::ranger(m ~ ., data.frame(m = x$m, x[v])[!test & x$evolves, ],
                        num.trees = trees, seed = seed, num.threads = cores)
e <- te[te$evolves, ]
r2_m <- 1 - sum((e$m - stats::predict(fit_m, e)$predictions)^2) / sum((e$m - mean(e$m))^2)
cat("\nM with evolution: mean", round(mean(x$m[x$evolves]), 3), ", 95% quantile",
    round(stats::quantile(x$m[x$evolves], 0.95), 3), "; test R2", round(r2_m, 3), "\n")
if (!pilot) {
  saveRDS(list(p1 = p1, p2 = p2, verdicts = verdicts, r2_m = r2_m,
               left_out = sum(!full), jobs = length(files)),
          sprintf("data-raw/mono_empirical_power_%s.rds", data_set))
}
