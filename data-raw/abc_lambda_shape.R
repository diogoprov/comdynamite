# Does tree shape change what community data tell about the phylogenetic signal of the niche?
# Supplementary study of the v2 manuscript (JBI): the design of data-raw/abc_lambda.R repeated in a
# 2 x 2 grid of tree shapes from treeshapesim, plus a check of the shape targets of treeshapesim
# and of the gamma statistic of the Benicio et al. (2021) pool.
#
# Part A: recovery of lambda by ABC with random forests.
#   Design of data-raw/abc_lambda.R (30 species, 5 x 5 grid, same priors, 1,000 steps, one survey
#   at the end, statistics and views of that script), with one change: a new tree is drawn for
#   every simulation from the shape of the cell, so that the effect of shape is not confounded
#   with one particular tree. Cells: beta in {0, -1} (Yule, more imbalanced) x c in {0, -1}
#   (uniform branching, branching concentrated near the root). 10,000 reference simulations and
#   200 pseudo-observations per cell. Views: niche, incidence_niche, optima (reference).
#   Criteria fixed before running (2026-12-08):
#     T1  lambda is recoverable in a cell and view with R2 >= 0.5 and coverage of the 90%
#         interval >= 0.85 (as in data-raw/abc_lambda.R).
#     T2  tree shape matters: in the niche view, the R2 of the best cell minus that of the worst
#         is >= 0.15, and their 95% bootstrap intervals (1,000 resamples of the 200
#         pseudo-observations) do not overlap.
#     T3  direction (hypothesis, recorded, not a criterion of success): R2 is higher with
#         c = -1 than with c = 0 for the same beta.
#
# Part B: check of treeshapesim (version 0.3.0).
#   B1  targets: shape_grid(30, gamma = c(-2, -1, 0), colless = c(0, 0.5, 1)); 200 trees per
#       combination drawn with sim_tree_shape() from the calibrated beta and c; criterion: the
#       mean gamma and the mean normalized Colless are within 0.25 of each target. The
#       acceptance rate of sim_tree_target() (tol 0.5) is recorded, not judged (its trees are
#       within the tolerance by construction).
#   B2  Benicio pool: for 248 tips (the sequenced pool) and 112 tips (the species observed),
#       500 trees each under Yule (beta = 0, c = 0), under incomplete sampling
#       (sampling_fraction 0.5, 0.2, 0.1, 0.05) and under c = -1, -2; recorded: mean gamma and
#       the share of trees with gamma at or below that of the real tree of the same size, and
#       gamma and Colless of the real trees that carry branch lengths (tree_pyron_248_species,
#       tree_pyron_112_species, tree_feng_112_species; the Feng file of 248 species has none).
#       No criterion; descriptive link to stage 0 of data-raw/benicio_unified.R, where gamma of
#       the observed Pyron tree (-4.5) fell outside the generator until sampling entered.
#
# Run from the root of the package, with abcrf and treeshapesim 0.3.0 installed:
#   Rscript data-raw/abc_lambda_shape.R
# N_REF, N_TEST, CORES and NTREE change the size; OUTPUT the file.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
stopifnot(packageVersion("treeshapesim") >= "0.3.0")

# ⚙️ Settings ----
# ====
n_ref <- as.integer(Sys.getenv("N_REF", "10000"))   # reference simulations per cell
n_test <- as.integer(Sys.getenv("N_TEST", "200"))   # pseudo-observations per cell
cores <- as.integer(Sys.getenv("CORES", "16"))
ntree <- as.integer(Sys.getenv("NTREE", "500"))
n_boot <- 1000                                     # bootstrap resamples of R2 (T2)
n_species <- 30
side <- 5
cells <- expand.grid(beta = c(0, -1), c = c(0, -1))
output <- Sys.getenv("OUTPUT", "data-raw/abc_lambda_shape.rds")
benicio_tree <- Sys.getenv(
  "BENICIO_TREE",
  "/Users/diogoborgesprovete/GitHub/comdynamite/data-raw/benicio2021")
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# Same priors, simulation and statistics as data-raw/abc_lambda.R
prior <- list(log_dispersal = log10(c(0.001, 0.5)), inter_max = c(0, 1), sigma_mean = c(2, 30),
              lambda = c(0, 1))
community <- c("alpha", "gamma", "beta", "occupancy", "occupancy_sd", "abundance", "evenness",
               "evenness_regional", "sad_sd", "ses_mpd", "ses_mntd", "decay")
incidence <- c("alpha", "gamma", "beta", "occupancy", "occupancy_sd", "ses_mpd", "ses_mntd",
               "decay")
views <- list(niche = c(community, "niche_k", "niche_dist_cor"),
              incidence_niche = c(incidence, "i_niche_k", "i_niche_dist_cor"),
              optima = c(community, "trait_env", "trait_sd", "trait_k"))

make_run <- function(beta, c) {
  function(scenario, shared) {
    # a new tree per simulation, drawn from the shape of the cell
    tree <- treeshapesim::sim_tree_shape(n_species, beta = beta, c = c)
    sim <- simulate_metacommunity(shared$landscape,
                                  species_traits(tree, scenario$lambda,
                                                 sigma_mean = scenario$sigma_mean, sigma_sd = 2),
                                  competition_matrix(tree, "phylo", inter_max = scenario$inter_max),
                                  dispersal = 10^scenario$log_dispersal, n_steps = 1000)
    attr(sim, "tree") <- tree
    sim
  }
}
summarise_run <- function(sim, shared) {
  tree <- attr(sim, "tree")
  s <- summary_stats(sim, tree, coords = shared$landscape$coords, n_null = 49)
  s <- s[setdiff(names(s), c("cv_population", "cv_site", "cv_regional", "turnover"))]
  presence <- (sim$abundance > 0) * 1
  inc <- niche_stats(presence, sim_niche(sim)$env, tree)
  shape <- treeshapesim::tree_shape(tree)
  c(s, stats::setNames(inc, paste0("i_", names(inc))),
    tree_gamma = shape[["gamma"]], tree_colless = shape[["colless"]])
}
r2 <- function(d) 1 - sum((d$truth - d$estimate)^2) / sum((d$truth - mean(d$truth))^2)

if (sys.nframe() == 0) {
  # Part A ----
  # ====
  set.seed(20261208)
  fixed <- list(landscape = landscape_grid(side = side))
  part_a <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- paste0("beta", cells$beta[i], "_c", cells$c[i])
    cat("⏱️", stamp(), "cell", cell, "\n")
    future::plan(future::multicore, workers = cores)
    started <- Sys.time()
    table <- abc_table(prior, make_run(cells$beta[i], cells$c[i]), n = n_ref + n_test,
                       setup = function() fixed, summarise = summarise_run, seed = 2040 + i)
    future::plan(future::sequential)
    minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
    per_view <- lapply(names(views), function(view) {
      rec <- abc_recovery(table, parameters = "lambda", statistics = views[[view]],
                          n_test = n_test, ntree = ntree, ncores = cores, seed = 2050 + i)
      est <- attr(rec, "estimates")
      est <- est[est$parameter == "lambda", ]
      boot <- replicate(n_boot, r2(est[sample.int(nrow(est), replace = TRUE), ]))
      data.frame(cell = cell, beta = cells$beta[i], c = cells$c[i], view = view,
                 r2 = rec$r2[rec$parameter == "lambda"],
                 r2_low = stats::quantile(boot, 0.025), r2_high = stats::quantile(boot, 0.975),
                 coverage = rec$coverage[rec$parameter == "lambda"],
                 width = rec$width[rec$parameter == "lambda"], row.names = NULL)
    })
    part_a[[cell]] <- list(summary = do.call(rbind, per_view), minutes = minutes,
                           shape = colMeans(table[, c("tree_gamma", "tree_colless")]))
    print(part_a[[cell]]$summary, digits = 3)
    cat("🌳 mean gamma", round(part_a[[cell]]$shape[1], 2), "mean Colless",
        round(part_a[[cell]]$shape[2], 2), "|", round(minutes, 1), "min\n")
  }
  summary_a <- do.call(rbind, lapply(part_a, `[[`, "summary"))
  summary_a$t1 <- summary_a$r2 >= 0.5 & summary_a$coverage >= 0.85
  niche <- summary_a[summary_a$view == "niche", ]
  best <- niche[which.max(niche$r2), ]
  worst <- niche[which.min(niche$r2), ]
  t2 <- (best$r2 - worst$r2) >= 0.15 && best$r2_low > worst$r2_high
  t3 <- sapply(c(0, -1), function(b) niche$r2[niche$beta == b & niche$c == -1] >
                 niche$r2[niche$beta == b & niche$c == 0])
  names(t3) <- c("beta0", "beta-1")

  # Part B ----
  # ====
  cat("⏱️", stamp(), "part B\n")
  set.seed(20261209)
  grid <- treeshapesim::shape_grid(30, gamma = c(-2, -1, 0), colless = c(0, 0.5, 1), reps = 200)
  b1 <- do.call(rbind, lapply(seq_len(nrow(grid)), function(j) {
    trees <- treeshapesim::sim_tree_shape(30, beta = grid$beta[j], c = grid$c[j], nsim = 200)
    m <- rowMeans(sapply(trees, treeshapesim::tree_shape))
    t0 <- Sys.time()
    target <- treeshapesim::sim_tree_target(30, gamma = grid$gamma[j], colless = grid$colless[j],
                                            nsim = 50, tol = 0.5,
                                            calibration = attr(grid, "calibration"))
    data.frame(grid[j, c("gamma", "colless", "beta", "c")], mean_gamma = m[["gamma"]],
               mean_colless = m[["colless"]],
               seconds_50_targets = as.numeric(difftime(Sys.time(), t0, units = "secs")),
               row.names = NULL)
  }))
  b1$pass <- abs(b1$mean_gamma - b1$gamma) <= 0.25 & abs(b1$mean_colless - b1$colless) <= 0.25

  real <- do.call(rbind, lapply(c("tree_pyron_248_species", "tree_pyron_112_species",
                                  "tree_feng_112_species"), function(f) {
    p <- file.path(benicio_tree, f)
    if (!file.exists(p)) return(NULL)
    tr <- suppressWarnings(ape::read.tree(p))
    if (!inherits(tr, "phylo") || is.null(tr$edge.length)) return(NULL)
    data.frame(file = f, tips = ape::Ntip(tr), t(treeshapesim::tree_shape(ape::multi2di(tr))))
  }))
  scen <- rbind(data.frame(label = "Yule", c = 0, rho = 1),
                data.frame(label = paste0("sampling ", c(0.5, 0.2, 0.1, 0.05)), c = 0,
                           rho = c(0.5, 0.2, 0.1, 0.05)),
                data.frame(label = paste0("c = ", c(-1, -2)), c = c(-1, -2), rho = 1))
  b2_draws <- do.call(rbind, lapply(c(248, 112), function(n) {
    do.call(rbind, lapply(seq_len(nrow(scen)), function(j) {
      trees <- treeshapesim::sim_tree_shape(n, c = scen$c[j], nsim = 500,
                                            sampling_fraction = scen$rho[j])
      data.frame(tips = n, label = scen$label[j], gamma = sapply(trees, ape::gammaStat))
    }))
  }))
  real_gamma <- c(`248` = real$gamma[real$file == "tree_pyron_248_species"],
                  `112` = real$gamma[real$file == "tree_pyron_112_species"])
  b2 <- do.call(rbind, lapply(split(b2_draws, list(b2_draws$tips, b2_draws$label), drop = TRUE),
                              function(d) {
    g0 <- real_gamma[as.character(d$tips[1])]
    data.frame(tips = d$tips[1], label = d$label[1], mean_gamma = mean(d$gamma),
               share_at_or_below_real = mean(d$gamma <= g0))
  }))
  saveRDS(list(part_a = part_a, summary_a = summary_a, t2 = t2, t3 = t3, best = best,
               worst = worst, b1 = b1, b2 = b2, b2_draws = b2_draws, real = real,
               settings = list(n_ref = n_ref, n_test = n_test, ntree = ntree, n_boot = n_boot,
                               treeshapesim = as.character(packageVersion("treeshapesim"))),
               date = Sys.Date()),
          output, compress = "xz")
  print(summary_a, digits = 3)
  cat("T2", t2, "| T3", t3, "\n")
  print(b1, digits = 3)
  print(b2)
  print(real)
  cat("✅", stamp(), "done\n")
}
