# Phase 3 of the plan for question 27 (dev/plano-pergunta-27.md): how well each estimator,
# computed on a surveyed world (data-raw/rescue_observed.R), recovers the true phi of phase 2
# (data-raw/rescue_factorial.rds). The criteria were fixed in the plan before the run.
#
# Targets: the phi of a cell, the mean over its replicates (the partition is linear in v, so it
# is the mean of the phi of the replicates). The phi of one replicate also holds the noise of its
# counterfactual runs, which no survey of the factual world can see.
#
# 1. Partitions (trait_change() and function_change()): Spearman correlation, over the 360
#    cells, between the mean of a component over the replicates of a cell and the phi it should
#    track, with a 95% interval by resampling cells.
# 2. ABC regression (abc_fit()): a random forest predicts the phi of the cell from the
#    statistics of one surveyed world; predictions are out of sample, with 5 folds of whole
#    cells; R^2 = 1 - SSE / SST over the worlds, with a 95% interval by resampling cells.
# 3. H5: in the design `good`, R^2 of phi_A (population) among the cells with dispersal 0.001
#    and 0.005 minus R^2 among those with 0.1 and 0.3.
#
# Run from the root of the package after data-raw/rescue_observed.R. INPUT, PHASE2, OUTPUT,
# CORES and NTREE change it.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
input <- Sys.getenv("INPUT", "data-raw/rescue_observed.rds")
phase2 <- Sys.getenv("PHASE2", "data-raw/rescue_factorial.rds")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_observed_analysis.rds")
cores <- as.integer(Sys.getenv("CORES", "6"))
ntree <- as.integer(Sys.getenv("NTREE", "300"))
N_BOOT <- 2000
N_FOLD <- 5
set.seed(2028)

obs <- readRDS(input)
f2 <- readRDS(phase2)
design <- f2$design
stats <- obs$stats
stats <- stats[stats$cell %in% obs$cells_done, ]

# the true phi of each replicate and outcome, then of each cell
v <- f2$values
v <- v[v$outcome %in% c("population", "species", "community") & v$cell %in% obs$cells_done, ]
phi_rep <- do.call(rbind, lapply(split(v, list(v$cell, v$replicate, v$outcome), drop = TRUE),
                                 function(x) {
  vals <- stats::setNames(x$value, x$combination)
  if (anyNA(vals)) return(NULL)
  p <- rescue_shapley(vals)
  data.frame(cell = x$cell[1], replicate = x$replicate[1], outcome = x$outcome[1],
             A = p[["A"]], D = p[["D"]], F = p[["F"]], T = p[["T"]])
}))
phi_cell <- stats::aggregate(cbind(A, D, F, T) ~ cell + outcome, phi_rep, mean)
target <- function(outcome, mech) {
  x <- phi_cell[phi_cell$outcome == outcome, ]
  stats::setNames(x[[mech]], x$cell)
}

boot_cells <- function(cells, fun) {
  u <- unique(cells)
  replicate(N_BOOT, {
    pick <- sample(u, length(u), replace = TRUE)
    fun(unlist(lapply(pick, function(c) which(cells == c))))
  })
}

# 1. the partitions
MAPS <- data.frame(
  component = c("tc_within", "tc_sorting", "tc_turnover", "fc_cde", "fc_gain"),
  outcome = c("population", "population", "community", "population", "community"),
  mechanism = c("A", "D", "T", "A+D", "T"),
  stringsAsFactors = FALSE)
stats$fc_gain <- stats$fc_sre_gain + stats$fc_sce_gain
partitions <- do.call(rbind, lapply(unique(stats$design), function(des) {
  s <- stats[stats$design == des, ]
  do.call(rbind, lapply(seq_len(nrow(MAPS)), function(k) {
    m <- MAPS[k, ]
    est <- tapply(s[[m$component]], s$cell, mean, na.rm = TRUE)
    mechs <- strsplit(m$mechanism, "+", fixed = TRUE)[[1]]
    tru <- Reduce(`+`, lapply(mechs, function(j) target(m$outcome, j)))
    cells <- intersect(names(est)[is.finite(est)], names(tru))
    e <- est[cells]
    t <- tru[cells]
    rho <- stats::cor(e, t, method = "spearman")
    b <- replicate(N_BOOT, {
      i <- sample(length(cells), replace = TRUE)
      stats::cor(e[i], t[i], method = "spearman")
    })
    lo_hi <- stats::quantile(b, c(0.025, 0.975), na.rm = TRUE)
    data.frame(design = des, component = m$component, outcome = m$outcome,
               mechanism = m$mechanism, n_cells = length(cells), rho = rho,
               lower = lo_hi[[1]], upper = lo_hi[[2]],
               recovers = rho >= 0.7 && lo_hi[[1]] >= 0.5)
  }))
}))

# 2. ABC regression
TARGETS <- data.frame(name = c("A_population", "D_population", "F_population", "T_community"),
                      outcome = c("population", "population", "population", "community"),
                      mechanism = c("A", "D", "F", "T"), stringsAsFactors = FALSE)
id_cols <- c("cell", "replicate", "design")
folds <- stats::setNames(sample(rep(seq_len(N_FOLD), length.out = length(obs$cells_done))),
                         obs$cells_done)
abc <- lapply(stats::setNames(unique(stats$design), unique(stats$design)), function(des) {
  s <- stats[stats$design == des, ]
  stat_names <- setdiff(names(s), c(id_cols, "fc_gain"))
  stat_names <- stat_names[colMeans(is.finite(as.matrix(s[stat_names]))) > 0.95]
  for (k in seq_len(nrow(TARGETS))) {
    tg <- target(TARGETS$outcome[k], TARGETS$mechanism[k])
    s[[TARGETS$name[k]]] <- unname(tg[as.character(s$cell)])
  }
  s <- s[stats::complete.cases(s[c(TARGETS$name, stat_names)]), ]
  s$fold <- folds[as.character(s$cell)]
  pred <- do.call(rbind, lapply(seq_len(N_FOLD), function(f) {
    train <- s[s$fold != f, ]
    test <- s[s$fold == f, ]
    fit <- abc_fit(train[c(TARGETS$name, stat_names)], parameters = TARGETS$name,
                   statistics = stat_names, ntree = ntree, ncores = cores)
    p <- stats::predict(fit, test[stat_names], ncores = cores)
    w <- stats::reshape(p[c("observation", "parameter", "estimate")], idvar = "observation",
                        timevar = "parameter", direction = "wide")
    w <- w[order(w$observation), ]
    data.frame(test[c("cell", "replicate", TARGETS$name)],
               stats::setNames(w[paste0("estimate.", TARGETS$name)],
                               paste0("pred_", TARGETS$name)))
  }))
  cat("ABC, design", des, "done\n")
  list(predictions = pred, statistics = stat_names)
})

r2 <- function(y, yhat) 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
abc_r2 <- do.call(rbind, lapply(names(abc), function(des) {
  p <- abc[[des]]$predictions
  do.call(rbind, lapply(TARGETS$name, function(nm) {
    y <- p[[nm]]
    yhat <- p[[paste0("pred_", nm)]]
    est <- r2(y, yhat)
    b <- boot_cells(p$cell, function(i) r2(y[i], yhat[i]))
    lo_hi <- stats::quantile(b, c(0.025, 0.975), na.rm = TRUE)
    data.frame(design = des, target = nm, r2 = est, lower = lo_hi[[1]], upper = lo_hi[[2]],
               recovers = est >= 0.5 && lo_hi[[1]] >= 0.3)
  }))
}))

# 3. H5
p <- abc$good$predictions
p$dispersal <- design$dispersal[match(p$cell, design$cell)]
low <- p$dispersal %in% c(0.001, 0.005)
high <- p$dispersal %in% c(0.1, 0.3)
h5_fun <- function(i) {
  q <- p[i, ]
  l <- q$dispersal %in% c(0.001, 0.005)
  h <- q$dispersal %in% c(0.1, 0.3)
  r2(q$A_population[l], q$pred_A_population[l]) - r2(q$A_population[h], q$pred_A_population[h])
}
h5_est <- h5_fun(seq_len(nrow(p)))
h5_ci <- stats::quantile(boot_cells(p$cell, h5_fun), c(0.025, 0.975), na.rm = TRUE)
h5 <- data.frame(r2_low = r2(p$A_population[low], p$pred_A_population[low]),
                 r2_high = r2(p$A_population[high], p$pred_A_population[high]),
                 difference = h5_est, lower = h5_ci[[1]], upper = h5_ci[[2]],
                 supported = h5_ci[[1]] > 0)

# descriptive: the share of the true populations recorded, by design and dispersal
stats$dispersal <- design$dispersal[match(stats$cell, design$cell)]
recorded <- stats::aggregate(obs_recorded ~ design + dispersal, stats, mean)

cat("\nPartitions (Spearman rho over cells; recovers: rho >= 0.7, lower >= 0.5):\n")
print(partitions, digits = 3, row.names = FALSE)
cat("\nABC (out-of-sample R^2; recovers: R^2 >= 0.5, lower >= 0.3):\n")
print(abc_r2, digits = 3, row.names = FALSE)
cat("\nH5 (design good; R^2 of phi_A, low minus high dispersal):\n")
print(h5, digits = 3, row.names = FALSE)
cat("\nShare of the true populations recorded:\n")
print(stats::reshape(recorded, idvar = "design", timevar = "dispersal", direction = "wide"),
      digits = 3, row.names = FALSE)

saveRDS(list(phi_cell = phi_cell, partitions = partitions, abc_r2 = abc_r2,
             predictions = lapply(abc, `[[`, "predictions"),
             statistics = lapply(abc, `[[`, "statistics"), h5 = h5, recorded = recorded,
             settings = list(n_boot = N_BOOT, n_fold = N_FOLD, ntree = ntree),
             session = utils::sessionInfo()),
        output)
cat("\nSaved to", output, "\n")
