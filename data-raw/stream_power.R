# Package A, question 16: what the simulations say before the composition is opened. Null
# distribution and power of T, and gates B1 to B3. Criteria:
# dev/criterios-riachos-pergunta-16.md. No field composition is read here.
#
#   DATA=streams Rscript data-raw/stream_power.R      streams (Green et al.) or tributaries
#                                                     (Milesi and Melo); PILOT=1 only tests it
source("data-raw/tributary_design.R")

# Settings ----
data_set <- Sys.getenv("DATA", "streams")
position <- list(streams = position_names, tributaries = pair_names)[[data_set]]
pilot <- Sys.getenv("PILOT", "0") == "1"
cores <- as.integer(Sys.getenv("CORES", "4"))
seed <- 1L
trees <- 1000L
jobs_dir <- file.path(Sys.getenv("JOBS", "data-raw/mono_jobs"),
                      paste0(data_set, if (pilot) "_pilot" else ""))

auc <- function(score, positive) {
  r <- rank(score)
  (sum(r[positive]) - sum(positive) * (sum(positive) + 1) / 2) / (sum(positive) * sum(!positive))
}
files <- list.files(jobs_dir, "^job_.*rds$", full.names = TRUE)
x <- do.call(rbind, lapply(files, readRDS))
v <- c(position, stat_groups$composition, stat_groups$gradient)
full <- stats::complete.cases(x[v])
cat(length(files), "jobs;", sum(!full), "of", nrow(x), "simulations left out\n")
print(table(paste(x$model, ifelse(x$implicit, "control", "river")), left_out = !full))
x$t_main <- x[[position[1]]]
control <- x[full & x$implicit, ]
x <- x[full & !x$implicit, ]
x$evolves <- x$model %in% c("evolution", "both")

# Part A: T without an effect of position, and its power on the river ----
limits <- stats::quantile(control$t_main, c(0.025, 0.975))
cat("\nT in the control: median", round(stats::median(control$t_main), 3), "; central 95%",
    round(limits, 3), "\n")
print(round(tapply(control$t_main, control$model, stats::median), 3))
part_a <- do.call(rbind, lapply(split(x, x$model), function(d) {
  data.frame(model = d$model[1], median_t = stats::median(d$t_main),
             above = mean(d$t_main > limits[2]), below = mean(d$t_main < limits[1]))
}))
cat("\nT on the river: share detected above and below the control\n")
print(part_a, digits = 3, row.names = FALSE)

# B1: is monopolization higher near the headwaters in these networks? ----
d_m <- x$d_m[x$evolves]
b1 <- c(mean = mean(d_m), low = mean(d_m) - 1.96 * stats::sd(d_m) / sqrt(length(d_m)),
        high = mean(d_m) + 1.96 * stats::sd(d_m) / sqrt(length(d_m)),
        share_005 = mean(d_m >= 0.05), share_minus_005 = mean(d_m <= -0.05),
        mean_m = mean(x$m[x$evolves]))
cat("\nB1, M near the headwaters minus the rest, with evolution\n")
print(round(b1, 3))
print(round(tapply(x$d_m, x$model, mean), 3))
pass_b1 <- b1[["low"]] > 0 && b1[["share_005"]] >= 0.05
cat("B1:", if (pass_b1) "PASS" else "FAIL", "\n")

# B2 and B3: classifiers ----
set.seed(seed)
test <- x$job %in% sample(unique(x$job), round(0.3 * length(unique(x$job))))
forest <- function(d, y, vars) {
  ranger::ranger(y ~ ., data.frame(y = y, d[vars]), probability = TRUE, num.trees = trees,
                 seed = seed, num.threads = cores)
}
p_all <- function(f, d) {
  rowSums(stats::predict(f, d)$predictions[, c("evolution", "both"), drop = FALSE])
}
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
sets <- list(all_14 = v, position = position, composition_gradient = v[-(1:6)])
fits <- lapply(sets, fit_both)
b2 <- do.call(rbind, lapply(names(sets), function(n) {
  data.frame(set = n, e_vs_all = auc(p_all(fits[[n]]$all, te), te$evolves),
             e_vs_plastic = auc(stats::predict(fits[[n]]$pair, te_pair)$predictions[, "E"],
                                te_pair$evolves))
}))
cat("\nB2, AUC\n")
print(b2, digits = 3, row.names = FALSE)
pass_b2 <- min(b2[b2$set == "position", -1]) >= 0.65
cat("B2:", if (pass_b2) "PASS" else "FAIL", "\n")
p <- p_all(fits$all_14$all, te)
b3 <- c(n_high = sum(p >= 0.9), e_in_high = mean(te$evolves[p >= 0.9]), n_low = sum(p <= 0.1),
        e_in_low = mean(te$evolves[p <= 0.1]), undecided = mean(p > 0.1 & p < 0.9))
cat("\nB3, calibration\n")
print(round(b3, 3))
pass_b3 <- isTRUE(b3[["e_in_high"]] >= 0.85 || b3[["n_high"]] == 0) &&
  isTRUE(b3[["e_in_low"]] <= 0.15 || b3[["n_low"]] == 0)
cat("B3:", if (pass_b3) "PASS" else "RECALIBRATE", "\n")

if (!pilot) {
  saveRDS(list(control = control$t_main, part_a = part_a, b1 = b1, b2 = b2, b3 = b3,
               passes = c(b1 = pass_b1, b2 = pass_b2, b3 = pass_b3), jobs = length(files)),
          sprintf("data-raw/stream_power_%s.rds", data_set))
}
