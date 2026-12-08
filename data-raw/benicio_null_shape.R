# Can tree shape alone produce "faster speciation on the coast" in the Benicio et al. (2021) case?
# Appendix S1 of the v2 manuscript (JBI). Stage 1 of data-raw/benicio_unified.R chose faster
# speciation on the coast (posterior 0.72 with the Pyron tree, 0.67 with the Feng tree). State-
# dependent diversification models are known to give false positives when the tree is imbalanced
# for reasons unrelated to the character. Here, data sets are generated in which region does not
# affect speciation, but the tree has the shape of the real one, and the stage-1 forest is asked
# how often it concludes that speciation is faster on the coast.
#
# Null generator (layers 2-4 as in one_run() of data-raw/benicio_unified.R):
#   1. tree of 248 tips from treeshapesim::sim_tree_target(), rescaled to the root age of the real
#      tree, with speciation and extinction independent of region;
#   2. region (coast, inland, both) evolves along the tree as an anagenetic character with
#      trait_mk(): dispersal into the other region (coast -> both, inland -> both) and loss of one
#      region (both -> coast, both -> inland), at rates relative to the splitting rate of the tree
#      ((tips - 2) / total branch length), with the ratios of the stage-1 priors (log_d,
#      log_d_asym, turnover) and the region of the root from root_coast;
#   3. reproductive mode by Mk, assembly in the 14 real areas with the inland filter f, detection
#      in three visits, the 37 statistics, pruning to the species observed: as in stage 1, with
#      the stage-1 priors of log10_q, f, m and p_det.
# Grid of tree shapes (2 x 2), 500 null data sets per cell: gamma at Yule (0) or real (-6.12) x
# normalized Colless at Yule (0) or real (3.02), the values of tree_pyron_248_species.
#
# Criteria fixed before running (2026-12-08):
#   R0  the stage-1 forest refitted on the saved reference tables has a held-out error within
#       0.02 of 0.108 and chooses "fast" for both real trees; otherwise stop before the nulls.
#   N1  main result, real shape (real gamma and real Colless): false positive = "fast" chosen with
#       posterior >= 0.67 (the Feng value). Rate <= 0.10: the result is robust to tree shape;
#       >= 0.25: tree shape alone could produce it; in between: inconclusive. Rates at 0.72 (Pyron)
#       and 0.5 are reported too.
#   N2  tree shape matters: the rate under the real shape exceeds that under the Yule shape by
#       >= 0.10, with 95% Wilson intervals that do not overlap.
#   N3  decomposition, descriptive: which component (gamma or Colless) carries any increase.
#   N4  added after N1-N3 (2026-12-08), before running it: is the excess of false positives a
#       matter of tree shape inside the training model, or of the null being a different model
#       (anagenetic region, no hidden rate classes, no incomplete sampling)? The held-out "eq"
#       runs of stage 1 (region does not change speciation) are split by the gamma statistic of
#       the observed tree (bins < -6, -6 to -3, -3 to 0, >= 0) and the rate of "fast" with
#       posterior >= 0.67 is computed per bin; the held-out "fast" runs give the power per bin.
#       Real observed gamma is -4.53 (Pyron) and -1.68 (Feng). Rule: rate >= 0.25 in the bin of
#       the Pyron tree means negative gamma alone inflates false positives inside the training
#       model; <= 0.15 means the excess in the null comes mainly from the misspecified region
#       model; in between, both. Run with ONLY_N4=1 to add N4 to the existing output.
# Caveat written before running: if speciation is in fact faster on the coast, part of the real
# imbalance comes from that effect and the null inherits it, so the null is conservative.
#
# Run from the root of the package, with hisse, abcrf and treeshapesim 0.3.0 installed:
#   DATA_DIR=<folder with benicio2021/> OUTPUT_DIR=<folder with stage1_eq.rds, stage1_fast.rds> \
#     Rscript data-raw/benicio_null_shape.R
# N_NULL changes the number of null data sets per cell; OUTPUT the file.
Sys.setenv(STAGE = "1")
source("data-raw/benicio_unified.R")   # functions, real data and settings; runs nothing
stopifnot(packageVersion("treeshapesim") >= "0.3.0")

# ⚙️ Settings ----
# ====
n_null <- as.integer(Sys.getenv("N_NULL", "500"))     # null data sets per cell
threshold <- 0.67                                     # posterior of "fast" that counts (N1)
gamma_real <- -6.12                                   # tree_pyron_248_species (Appendix S1, B2)
colless_real <- 3.02
null_output <- Sys.getenv("NULL_OUTPUT", "data-raw/benicio_null_shape.rds")
cells <- expand.grid(gamma = c(0, gamma_real), colless = c(0, colless_real))
cells$label <- paste0(ifelse(cells$gamma == 0, "Yule", "real"), " gamma, ",
                      ifelse(cells$colless == 0, "Yule", "real"), " Colless")

null_prior <- make_prior_1("eq")[c("turnover", "log_d", "log_d_asym", "log10_q", "f", "m",
                                   "p_det", "root_coast")]

null_run <- function(scenario, shared) {
  tree <- treeshapesim::sim_tree_target(n_pool, gamma = shared$gamma, colless = shared$colless,
                                        nsim = 1, tol = 0.5, calibration = shared$calibration,
                                        root_age = root_age)
  if (inherits(tree, "multiPhylo")) tree <- tree[[1]]
  tree$tip.label <- paste0("t", seq_len(Ntip(tree)))
  # region: rates relative to the splitting rate of this tree, ratios as in stage 1
  s_hat <- (Ntip(tree) - 2) / sum(tree$edge.length)
  d <- exp(scenario$log_d) * s_hat
  asym <- exp(scenario$log_d_asym)
  x <- scenario$turnover * s_hat
  q_geo <- matrix(0, 3, 3, dimnames = rep(list(c("both", "coast", "inland")), 2))
  q_geo["coast", "both"] <- 2 * d * asym / (1 + asym)
  q_geo["inland", "both"] <- 2 * d / (1 + asym)
  q_geo["both", "coast"] <- x
  q_geo["both", "inland"] <- x
  root <- if (scenario$root_coast > 0.5) "coast" else "inland"
  geo <- history_states(trait_mk(tree, q = q_geo, root_state = root))$tips[tree$tip.label]
  state <- c(both = 0, coast = 1, inland = 2)[geo]
  # layers 2-4 as in one_run()
  q <- 10^scenario$log10_q
  q_matrix <- matrix(c(0, q / 4, q / 4, q, 0, q / 4, q, q / 4, 0), 3, byrow = TRUE,
                     dimnames = rep(list(c("pond", "stream", "terrestrial")), 2))
  mode <- history_states(trait_mk(tree, q = q_matrix, root_state = "pond"))$tips[tree$tip.label]
  a <- 2 * scenario$m
  b <- 2 * (1 - scenario$m)
  inc_c <- stats::rbeta(n_pool, a, b) * (state %in% c(0, 1))
  inc_i <- stats::rbeta(n_pool, a, b) * (state %in% c(0, 2)) *
    ifelse(mode == "pond", 1, 1 - scenario$f)
  prob <- t(sapply(coast_site, function(cs) if (cs) inc_c else inc_i))
  truth <- matrix(stats::rbinom(length(prob), 1, prob), nrow(prob),
                  dimnames = list(rownames(comm_obs), tree$tip.label))
  seen <- truth * matrix(stats::rbinom(length(truth), 1, 1 - (1 - scenario$p_det)^3),
                         nrow(truth))
  list(comm = seen, tree = tree, mode = mode)
}
wilson <- function(k, n, z = 1.96) {
  p <- k / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(low = centre - half, high = centre + half)
}

if (sys.nframe() == 0) {
  # R0: refit the stage-1 forest ----
  # ====
  stamp("R0: reading stage-1 tables from", output_dir)
  tables <- lapply(c(eq = "eq", fast = "fast"),
                   function(r) readRDS(file.path(output_dir, paste0("stage1_", r, ".rds"))))
  statistics <- readRDS("data-raw/benicio_unified_stage1.rds")$statistics
  ref <- lapply(tables, keep_rows, rows = seq_len(n_ref1))
  held <- do.call(rbind, lapply(names(tables), function(k) {
    data.frame(model = k, as.data.frame(tables[[k]])[n_ref1 + seq_len(n_test1), statistics])
  }))
  held <- held[stats::complete.cases(held[statistics]), ]
  set.seed(6201)
  fit <- abc_choose(ref, statistics = statistics, ntree = ntree, ncores = cores)
  error_r0 <- mean(predict(fit, held[statistics], ntree = ntree, ncores = cores)$model !=
                     held$model)
  observed <- lapply(c(pyron = "tree_pyron_112_species", feng = "tree_feng_112_species"),
                     function(f) summarise_obs(comm_obs, keep.tip(read_tree(f), colnames(comm_obs)),
                                               mode_obs))
  real <- as.data.frame(do.call(rbind, observed))[statistics]
  chosen_real <- predict(fit, real, ntree = ntree, ncores = cores)
  r0 <- abs(error_r0 - 0.108) <= 0.02 && all(chosen_real$model == "fast")
  stamp("R0: error", round(error_r0, 3), "| real", paste(chosen_real$model, collapse = ", "),
        paste(round(chosen_real$probability, 2), collapse = ", "), "| pass", r0)
  results <- list(r0 = r0, error_r0 = error_r0, chosen_real = chosen_real)
  if (!r0) {
    saveRDS(results, null_output)
    stop("R0 failed: the null data sets are not used")
  }

  # N4: false positives by gamma inside the training model ----
  # ====
  pred_held <- predict(fit, held[statistics], ntree = ntree, ncores = cores)
  held$p_fast <- ifelse(pred_held$model == "fast", pred_held$probability,
                        1 - pred_held$probability)
  held$gamma_bin <- cut(held$gamma, c(-Inf, -6, -3, 0, Inf), right = FALSE,
                        labels = c("< -6", "-6 to -3", "-3 to 0", ">= 0"))
  n4 <- do.call(rbind, lapply(split(held, list(held$model, held$gamma_bin)), function(d) {
    if (nrow(d) == 0) return(NULL)
    k <- sum(d$p_fast >= threshold)
    ci <- wilson(k, nrow(d))
    data.frame(model = d$model[1], gamma_bin = d$gamma_bin[1], n = nrow(d),
               rate_67 = k / nrow(d), low = ci[["low"]], high = ci[["high"]])
  }))
  n4 <- n4[order(n4$model, n4$gamma_bin), ]
  rownames(n4) <- NULL
  pyron_bin <- n4[n4$model == "eq" & n4$gamma_bin == "-6 to -3", "rate_67"]
  n4_verdict <- if (pyron_bin >= 0.25) "shape inside the training model" else
    if (pyron_bin <= 0.15) "misspecified region model" else "both"
  print(n4, digits = 3)
  stamp("N4: eq rate in the Pyron bin", round(pyron_bin, 3), "|", n4_verdict)
  if (Sys.getenv("ONLY_N4") == "1") {
    old <- readRDS(null_output)
    old$n4 <- n4
    old$n4_verdict <- n4_verdict
    old$n4_held_gamma <- held[c("model", "gamma", "p_fast")]
    tmp <- paste0(null_output, ".tmp")
    saveRDS(old, tmp, compress = "xz")
    file.rename(tmp, null_output)
    quit(save = "no")
  }
  results <- c(results, list(n4 = n4, n4_verdict = n4_verdict,
                             n4_held_gamma = held[c("model", "gamma", "p_fast")]))

  # Null data sets in the 2 x 2 grid of shapes ----
  # ====
  set.seed(6202)
  calibration <- treeshapesim::calibrate_shape(n_pool, reps = 200)
  null <- list()
  for (i in seq_len(nrow(cells))) {
    stamp("null cell", cells$label[i])
    shared <- list(gamma = cells$gamma[i], colless = cells$colless[i],
                   calibration = calibration)
    future::plan(future::multicore, workers = cores)
    tab <- abc_table(null_prior, null_run, n = n_null, setup = function() shared,
                     summarise = summarise_run, seed = 6210 + i)
    future::plan(future::sequential)
    dat <- as.data.frame(tab)
    ok <- stats::complete.cases(dat[statistics])
    pred <- predict(fit, dat[ok, statistics], ntree = ntree, ncores = cores)
    p_fast <- ifelse(pred$model == "fast", pred$probability, 1 - pred$probability)
    null[[cells$label[i]]] <- data.frame(cell = cells$label[i], gamma_target = cells$gamma[i],
                                         colless_target = cells$colless[i], p_fast = p_fast,
                                         chosen = as.character(pred$model))
    stamp(cells$label[i], ":", sum(ok), "complete of", nrow(dat), "| share fast >= 0.67",
          round(mean(p_fast >= threshold), 3))
  }
  draws <- do.call(rbind, null)
  rates <- do.call(rbind, lapply(split(draws, draws$cell), function(d) {
    k <- c(t50 = sum(d$p_fast >= 0.5), t67 = sum(d$p_fast >= threshold),
           t72 = sum(d$p_fast >= 0.72))
    ci <- wilson(k[["t67"]], nrow(d))
    data.frame(cell = d$cell[1], gamma_target = d$gamma_target[1],
               colless_target = d$colless_target[1], n = nrow(d), mean_p_fast = mean(d$p_fast),
               rate_50 = k[["t50"]] / nrow(d), rate_67 = k[["t67"]] / nrow(d),
               rate_67_low = ci[["low"]], rate_67_high = ci[["high"]],
               rate_72 = k[["t72"]] / nrow(d))
  }))
  real_shape <- rates[rates$gamma_target != 0 & rates$colless_target != 0, ]
  yule_shape <- rates[rates$gamma_target == 0 & rates$colless_target == 0, ]
  n1 <- if (real_shape$rate_67 <= 0.10) "robust" else if (real_shape$rate_67 >= 0.25)
    "not robust" else "inconclusive"
  n2 <- (real_shape$rate_67 - yule_shape$rate_67) >= 0.10 &&
    real_shape$rate_67_low > yule_shape$rate_67_high
  results <- c(results, list(rates = rates, draws = draws, n1 = n1, n2 = n2,
                             settings = list(n_null = n_null, threshold = threshold,
                                             gamma_real = gamma_real,
                                             colless_real = colless_real,
                                             treeshapesim = as.character(
                                               packageVersion("treeshapesim"))),
                             date = format(Sys.time(), "%Y-%m-%d %H:%M %Z",
                                           tz = "America/Campo_Grande")))
  tmp <- paste0(null_output, ".tmp")
  saveRDS(results, tmp, compress = "xz")
  file.rename(tmp, null_output)
  print(rates, digits = 3)
  stamp("N1:", n1, "| N2:", n2)
}
