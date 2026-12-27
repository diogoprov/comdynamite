# Robustness of the ABC regression of phase 3 (dev/plano-pergunta-27.md, "Ressalva da regressão
# ABC"). The R^2 of phase 3 may come from the regression recognising the scenario (dispersal,
# pool) from the statistics rather than reading the mechanism. Two tests, in the design `good`,
# with the criteria fixed in the plan before the run:
#
# 1. Leave one level out: for dispersal, pool size and topology, train on the cells without one
#    level and predict the cells with it; the target is the phi of the cell, as in phase 3. R^2
#    over the pooled held-out predictions of a factor. Interior levels carry the criterion; the
#    extreme levels ask the forest to extrapolate and are only described.
# 2. Within cell: does the regression rank the replicates of one cell? (a) A model trained on
#    the phi of each replicate, 5 folds of whole cells; (b) the phase-3 predictions, trained on
#    the phi of the cell, with no new fit. Both against the phi of the replicate, after
#    removing the cell means. Pooled within-cell correlation r_w and within-cell R^2.
#
# Run from the root of the package after data-raw/rescue_observed_analysis.R. INPUT, PHASE2,
# PHASE3, OUTPUT, CORES, NTREE and DESIGN change it.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
input <- Sys.getenv("INPUT", "data-raw/rescue_observed.rds")
phase2 <- Sys.getenv("PHASE2", "data-raw/rescue_factorial.rds")
phase3 <- Sys.getenv("PHASE3", "data-raw/rescue_observed_analysis.rds")
output <- Sys.getenv("OUTPUT", "data-raw/rescue_observed_robustness.rds")
cores <- as.integer(Sys.getenv("CORES", "6"))
ntree <- as.integer(Sys.getenv("NTREE", "300"))
des <- Sys.getenv("DESIGN", "good")
N_BOOT <- 2000
N_FOLD <- 5
set.seed(2029)
t_start <- Sys.time()

obs <- readRDS(input)
f2 <- readRDS(phase2)
f3 <- readRDS(phase3)
design <- f2$design
s <- obs$stats
s <- s[s$cell %in% obs$cells_done & s$design == des, ]
stat_names <- f3$statistics[[des]]

TARGETS <- data.frame(name = c("A_population", "D_population", "F_population", "T_community"),
                      outcome = c("population", "population", "population", "community"),
                      mechanism = c("A", "D", "F", "T"), stringsAsFactors = FALSE)

# the true phi of each replicate (as in the phase-3 analysis) and of each cell
v <- f2$values
v <- v[v$outcome %in% c("population", "community") & v$cell %in% obs$cells_done, ]
phi_rep <- do.call(rbind, lapply(split(v, list(v$cell, v$replicate, v$outcome), drop = TRUE),
                                 function(x) {
  vals <- stats::setNames(x$value, x$combination)
  if (anyNA(vals)) return(NULL)
  p <- rescue_shapley(vals)
  data.frame(cell = x$cell[1], replicate = x$replicate[1], outcome = x$outcome[1],
             A = p[["A"]], D = p[["D"]], F = p[["F"]], T = p[["T"]])
}))
phi_cell <- f3$phi_cell
for (k in seq_len(nrow(TARGETS))) {
  o <- TARGETS$outcome[k]
  m <- TARGETS$mechanism[k]
  pc <- phi_cell[phi_cell$outcome == o, ]
  s[[TARGETS$name[k]]] <- pc[[m]][match(s$cell, pc$cell)]
  pr <- phi_rep[phi_rep$outcome == o, ]
  s[[paste0("rep_", TARGETS$name[k])]] <-
    pr[[m]][match(paste(s$cell, s$replicate), paste(pr$cell, pr$replicate))]
}
rep_names <- paste0("rep_", TARGETS$name)
s <- s[stats::complete.cases(s[c(TARGETS$name, rep_names, stat_names)]), ]
s$dispersal <- design$dispersal[match(s$cell, design$cell)]
s$n_species <- design$n_species[match(s$cell, design$cell)]
s$topology <- design$topology[match(s$cell, design$cell)]

fit_predict <- function(train, test, targets) {
  fit <- abc_fit(train[c(targets, stat_names)], parameters = targets,
                 statistics = stat_names, ntree = ntree, ncores = cores)
  p <- stats::predict(fit, test[stat_names], ncores = cores)
  w <- stats::reshape(p[c("observation", "parameter", "estimate")], idvar = "observation",
                      timevar = "parameter", direction = "wide")
  w <- w[order(w$observation), ]
  stats::setNames(w[paste0("estimate.", targets)], paste0("pred_", targets))
}
r2 <- function(y, yhat) 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
boot_cells <- function(cells, fun) {
  u <- unique(cells)
  idx <- split(seq_along(cells), cells)
  replicate(N_BOOT, fun(unlist(idx[as.character(sample(u, length(u), replace = TRUE))],
                               use.names = FALSE)))
}
ci <- function(b) stats::quantile(b, c(0.025, 0.975), na.rm = TRUE)

# 1. leave one level out
FACTORS <- list(dispersal = list(interior = c(0.005, 0.02, 0.1), extreme = c(0.001, 0.3)),
                n_species = list(interior = 15, extreme = c(5, 30)),
                topology = list(interior = c("grid", "points", "river"), extreme = character()))
lolo_pred <- do.call(rbind, lapply(names(FACTORS), function(fac) {
  levels <- unique(s[[fac]])
  do.call(rbind, lapply(levels, function(lv) {
    held <- s[[fac]] == lv
    p <- fit_predict(s[!held, ], s[held, ], TARGETS$name)
    cat("leave one level out:", fac, "=", lv, "done\n")
    data.frame(factor = fac, level = as.character(lv), s[held, c("cell", "replicate",
                                                                 TARGETS$name)], p)
  }))
}))
lolo <- do.call(rbind, lapply(names(FACTORS), function(fac) {
  do.call(rbind, lapply(c("interior", "extreme"), function(part) {
    lv <- as.character(FACTORS[[fac]][[part]])
    if (length(lv) == 0) return(NULL)
    p <- lolo_pred[lolo_pred$factor == fac & lolo_pred$level %in% lv, ]
    do.call(rbind, lapply(TARGETS$name, function(nm) {
      y <- p[[nm]]
      yhat <- p[[paste0("pred_", nm)]]
      est <- r2(y, yhat)
      lo_hi <- ci(boot_cells(p$cell, function(i) r2(y[i], yhat[i])))
      data.frame(factor = fac, levels = part, target = nm, n_cells = length(unique(p$cell)),
                 r2 = est, lower = lo_hi[[1]], upper = lo_hi[[2]],
                 recovers = if (part == "interior") est >= 0.5 && lo_hi[[1]] >= 0.3 else NA)
    }))
  }))
}))

# 2. within cell
folds <- stats::setNames(sample(rep(seq_len(N_FOLD), length.out = length(unique(s$cell)))),
                         sort(unique(s$cell)))
s$fold <- folds[as.character(s$cell)]
within_pred <- do.call(rbind, lapply(seq_len(N_FOLD), function(f) {
  train <- s[s$fold != f, ]
  test <- s[s$fold == f, ]
  p <- fit_predict(train, test, rep_names)
  cat("within cell: fold", f, "done\n")
  data.frame(test[c("cell", "replicate", rep_names)], p)
}))
p3 <- f3$predictions[[des]]
p3 <- p3[match(paste(within_pred$cell, within_pred$replicate),
               paste(p3$cell, p3$replicate)), ]

centre <- function(x, g) x - stats::ave(x, g)
within_stats <- function(y, yhat, cells, i) {
  yc <- centre(y[i], cells[i])
  hc <- centre(yhat[i], cells[i])
  c(r_w = stats::cor(yc, hc), r2_w = 1 - sum((yc - hc)^2) / sum(yc^2))
}
within <- do.call(rbind, lapply(seq_len(nrow(TARGETS)), function(k) {
  nm <- TARGETS$name[k]
  y <- within_pred[[paste0("rep_", nm)]]
  cells <- within_pred$cell
  icc <- 1 - sum(centre(y, cells)^2) / sum((y - mean(y))^2)
  do.call(rbind, lapply(c("replicate", "cell"), function(trained) {
    yhat <- if (trained == "replicate") within_pred[[paste0("pred_rep_", nm)]] else
      p3[[paste0("pred_", nm)]]
    est <- within_stats(y, yhat, cells, seq_along(y))
    b <- boot_cells(cells, function(i) within_stats(y, yhat, cells, i))
    r_ci <- ci(b["r_w", ])
    r2_ci <- ci(b["r2_w", ])
    data.frame(target = nm, trained_on = trained, between_share = icc,
               r_w = est[["r_w"]], r_lower = r_ci[[1]], r_upper = r_ci[[2]],
               r2_w = est[["r2_w"]], r2_lower = r2_ci[[1]], r2_upper = r2_ci[[2]],
               signal = r_ci[[1]] > 0,
               recovers = est[["r_w"]] >= 0.5 && r_ci[[1]] >= 0.3)
  }))
}))

hours <- as.numeric(difftime(Sys.time(), t_start, units = "hours"))
cat("\nDesign:", des, "\n")
cat("\n1. Leave one level out (R^2 of the cell phi; recovers: R^2 >= 0.5, lower >= 0.3,",
    "interior levels only):\n")
print(lolo, digits = 3, row.names = FALSE)
cat("\n2. Within cell (replicate phi minus cell mean; signal: lower of r_w > 0;",
    "recovers: r_w >= 0.5, lower >= 0.3):\n")
print(within, digits = 3, row.names = FALSE)
cat("\nHours:", round(hours, 2), "\n")

saveRDS(list(design = des, lolo = lolo, lolo_predictions = lolo_pred, within = within,
             within_predictions = within_pred, statistics = stat_names,
             settings = list(n_boot = N_BOOT, n_fold = N_FOLD, ntree = ntree, factors = FACTORS),
             hours = hours, session = utils::sessionInfo()),
        output)
cat("\nSaved to", output, "\n")
