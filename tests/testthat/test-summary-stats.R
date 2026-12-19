# rOpenSci statistical standards tested in this file (see the srr tags in R/)
#' @srrstats {G5.4b} Tested in this file, as described in R/srr-stats-general.R.
NULL

small <- matrix(c(4, 1, 0, 0,
                  0, 2, 2, 0,
                  1, 0, 0, 5,
                  0, 0, 0, 0), 4, byrow = TRUE,
                dimnames = list(paste0("s", 1:4), paste0("t", 1:4)))
tree <- ape::read.tree(text = "((t1:1,t2:1):2,(t3:2,t4:2):1);")

test_that("community statistics follow their definitions", {
  out <- summary_stats(small)
  expect_equal(out[["alpha"]], 6 / 4)
  expect_identical(out[["gamma"]], 4)
  expect_equal(out[["beta"]], 4 / 1.5)
  expect_equal(out[["occupancy"]], mean(c(2, 2, 1, 1) / 4))
  expect_equal(out[["occupancy_sd"]], sd(c(2, 2, 1, 1) / 4))
  expect_equal(out[["abundance"]], 15 / 4)
  shannon <- function(a) -sum(a / sum(a) * log(a / sum(a)))
  expect_equal(out[["evenness"]], mean(c(shannon(c(4, 1)), shannon(c(2, 2)), shannon(c(1, 5)))) / log(2))
  expect_equal(out[["evenness_regional"]], shannon(c(5, 3, 2, 5)) / log(4))
  expect_equal(out[["sad_sd"]], sd(log(c(5, 3, 2, 5))))
  expect_true(all(is.na(out[c("ses_mpd", "ses_mntd", "decay", "trait_env", "trait_sd", "cv_population",
                              "cv_site", "cv_regional", "turnover")])))
})

test_that("names do not change with the inputs, and an empty community gives no errors", {
  full <- summary_stats(small, tree, c(t1 = 1, t2 = 2, t3 = 3, t4 = 4), 1:4, cbind(1:4, 0), 5)
  expect_named(summary_stats(small), names(full))
  empty <- summary_stats(small * 0, tree, c(t1 = 1, t2 = 2, t3 = 3, t4 = 4), 1:4, cbind(1:4, 0), 5)
  expect_named(empty, names(full))
  expect_identical(empty[["alpha"]], 0)
  expect_true(is.na(empty[["beta"]]))
  expect_true(is.na(empty[["ses_mpd"]]))
  expect_true(is.na(summary_stats(small[, 1, drop = FALSE])[["occupancy_sd"]]))
  expect_true(is.na(summary_stats(small * 0)[["occupancy"]]))
})

test_that("phylogenetic statistics match picante", {
  skip_if_not_installed("picante")
  set.seed(1)
  big_tree <- ape::rcoal(12)
  comm <- matrix(rbinom(10 * 12, 1, 0.4), 10, dimnames = list(NULL, big_tree$tip.label))
  comm[1, ] <- 0
  comm[1, 1] <- 1
  distances <- ape::cophenetic.phylo(big_tree)[colnames(comm), colnames(comm)]
  expect_equal(mean_pairwise(comm, distances)[-1], picante::mpd(comm, distances)[-1])
  expect_equal(unname(mean_nearest(comm, distances))[-1], picante::mntd(comm, distances)[-1])
  ours <- summary_stats(comm, big_tree, n_null = 1999)
  theirs <- picante::ses.mpd(comm, distances, null.model = "taxa.labels", runs = 1999)
  expect_lt(abs(ours[["ses_mpd"]] - mean(theirs$mpd.obs.z, na.rm = TRUE)), 0.05)
  theirs <- picante::ses.mntd(comm, distances, null.model = "taxa.labels", runs = 1999)
  expect_lt(abs(ours[["ses_mntd"]] - mean(theirs$mntd.obs.z, na.rm = TRUE)), 0.05)
})

test_that("the vectorised mean_nearest and the stacked null give the values of the loops", {
  # the implementations before the vectorisation, kept here as the reference
  nearest_loop <- function(presence, distances) {
    diag(distances) <- Inf
    apply(presence, 1, function(site) {
      members <- which(site > 0)
      if (length(members) < 2) return(NA_real_)
      mean(apply(distances[members, members, drop = FALSE], 1, min))
    })
  }
  phylo_loop <- function(comm, tree, n_null) {
    matched <- check_phylo_comm(comm, tree, allow_empty = TRUE)
    presence <- (matched$comm > 0) * 1
    distances <- ape::cophenetic.phylo(matched$tree)[colnames(presence), colnames(presence)]
    null <- lapply(seq_len(n_null), function(r) {
      moved <- sample.int(ncol(presence))
      list(mpd = mean_pairwise(presence, distances[moved, moved]),
           mntd = nearest_loop(presence, distances[moved, moved]))
    })
    effect <- function(observed, statistic) {
      values <- matrix(vapply(null, `[[`, numeric(nrow(presence)), statistic), nrow(presence))
      mean_or_na((observed - rowMeans(values)) / apply(values, 1, stats::sd))
    }
    c(ses_mpd = effect(mean_pairwise(presence, distances), "mpd"),
      ses_mntd = effect(nearest_loop(presence, distances), "mntd"))
  }
  set.seed(5)
  big_tree <- ape::rcoal(30)
  comm <- matrix(rbinom(25 * 30, 1, 0.3), 25,
                 dimnames = list(paste0("s", 1:25), big_tree$tip.label))
  comm[1, ] <- 0                 # empty
  comm[2, ] <- 0
  comm[2, 3] <- 1                # one species
  comm[3, ] <- 1                 # every species
  distances <- ape::cophenetic.phylo(big_tree)[colnames(comm), colnames(comm)]
  expect_equal(mean_nearest(comm, distances), nearest_loop(comm, distances))
  # chunks of a few rows, and ties (an ultrametric tree with equal branch lengths)
  expect_equal(mean_nearest(comm, distances, chunk = 70), nearest_loop(comm, distances))
  star <- ape::compute.brlen(ape::stree(8, "balanced"), 1)
  tied <- matrix(rbinom(8 * 8, 1, 0.6), 8, dimnames = list(NULL, star$tip.label))
  d_tied <- ape::cophenetic.phylo(star)[colnames(tied), colnames(tied)]
  expect_equal(mean_nearest(tied, d_tied), nearest_loop(tied, d_tied))
  expect_identical(mean_nearest(comm[1:2, ], distances), c(s1 = NA_real_, s2 = NA_real_))
  # the site with every species is left out: its null does not vary, and the loop, which
  # summed in another order, turned rounding errors into an effect size (0 / 0 now, dropped)
  for (n_null in c(1, 19)) {
    set.seed(9)
    new <- phylo_stats(comm[-3, ], big_tree, n_null)
    set.seed(9)
    expect_equal(new, phylo_loop(comm[-3, ], big_tree, n_null))
  }
  full <- comm[3:4, ]
  set.seed(9)
  with_full <- phylo_stats(full, big_tree, 19)
  set.seed(9)
  expect_equal(with_full, phylo_stats(full[2, , drop = FALSE], big_tree, 19))
})

test_that("trait_k is Blomberg's K, as picante gives it", {
  skip_if_not_installed("picante")
  set.seed(3)
  big_tree <- ape::rcoal(15)
  trait <- stats::setNames(ape::rTraitCont(big_tree), big_tree$tip.label)
  comm <- matrix(rpois(5 * 15, 2), 5, dimnames = list(NULL, big_tree$tip.label))
  out <- summary_stats(comm, big_tree, trait = trait, n_null = 2)
  expect_equal(out[["trait_k"]], drop(picante::Kcalc(trait[big_tree$tip.label], big_tree)))
  expect_identical(blomberg_k(trait[1:2], big_tree), NA_real_)
  expect_identical(blomberg_k(trait * 0, big_tree), NA_real_)
  expect_identical(blomberg_k(trait, NULL), NA_real_)
  expect_equal(blomberg_k(trait[-1], big_tree),
               drop(picante::Kcalc(trait[big_tree$tip.label[-1]], ape::drop.tip(big_tree, 1))))
})

test_that("niche_k and niche_dist_cor use the realised niche positions of the species present", {
  env <- c(1, 2, 3, 4)
  out <- summary_stats(small, tree, env = env, n_null = 2)
  position <- c(t1 = (4 * 1 + 1 * 3) / 5, t2 = (1 * 1 + 2 * 2) / 3, t3 = 2, t4 = 3)
  expect_equal(out[["niche_k"]], blomberg_k(position, tree))
  d <- ape::cophenetic.phylo(tree)[names(position), names(position)]
  expect_equal(out[["niche_dist_cor"]],
               cor(d[lower.tri(d)], abs(outer(position, position, "-"))[lower.tri(d)]))
  expect_true(all(is.na(summary_stats(small, tree, n_null = 2)[c("niche_k", "niche_dist_cor")])))
  # fewer than three species present
  expect_warning(two <- summary_stats(small[, c(1, 4)], tree, env = env, n_null = 2), "dropped")
  expect_true(all(is.na(two[c("niche_k", "niche_dist_cor")])))
  # incidence gives the unweighted mean environment of the occupied sites
  inc <- summary_stats(small > 0, tree, env = env, n_null = 2)
  expect_equal(inc[["niche_k"]], blomberg_k(c(t1 = 2, t2 = 1.5, t3 = 2, t4 = 3), tree))
})

test_that("decay and traits follow their definitions", {
  coords <- cbind(c(0, 1, 3, 9), 0)
  out <- summary_stats(small, coords = coords)
  occupied <- small[1:3, ]
  bray <- as.matrix(dist(occupied, "manhattan")) / outer(rowSums(occupied), rowSums(occupied), "+")
  expect_equal(out[["decay"]], cor(as.vector(as.dist(bray)), as.vector(dist(coords[1:3, ]))))
  skip_if_not_installed("vegan")
  expect_equal(bray_curtis(occupied), as.vector(vegan::vegdist(occupied)))
  trait <- c(t4 = 40, t3 = 30, t2 = 20, t1 = 10)
  out <- summary_stats(small, trait = trait, env = c(1, 2, 3, 4))
  weighted <- c(sum(c(4, 1) * c(10, 20)) / 5, sum(c(2, 2) * c(20, 30)) / 4, sum(c(1, 5) * c(10, 40)) / 6)
  expect_equal(out[["trait_env"]], cor(weighted, 1:3))
  individuals <- rep(c(10, 20, 30, 40), c(5, 3, 2, 5))
  expect_equal(out[["trait_sd"]], sqrt(mean((individuals - mean(individuals))^2)))
  expect_true(is.na(summary_stats(small, trait = trait)[["trait_env"]]))
  expect_true(is.na(summary_stats(small[c(1, 4, 4), ], coords = cbind(1:3, 0))[["decay"]]))
  expect_true(is.na(summary_stats(small[c(1, 1, 1), ], coords = cbind(1:3, 0))[["decay"]]))
})

test_that("temporal statistics follow their definitions", {
  series <- array(c(small, small * 2, small * 3), c(4, 4, 3),
                  dimnames = list(rownames(small), colnames(small), NULL))
  series[1, 1, 3] <- 0
  out <- summary_stats(series)
  expect_equal(out[["abundance"]], sum(series[, , 3]) / 4)
  populations <- matrix(series, ncol = 3)
  populations <- populations[rowSums(populations) > 0, ]
  expect_equal(out[["cv_population"]], mean(apply(populations, 1, function(v) sd(v) / mean(v))))
  sites <- apply(series, c(1, 3), sum)[1:3, ]
  expect_equal(out[["cv_site"]], mean(apply(sites, 1, function(v) sd(v) / mean(v))))
  regional <- apply(series, c(2, 3), sum)
  expect_equal(out[["cv_regional"]], mean(apply(regional, 1, function(v) sd(v) / mean(v))))
  still <- array(small, c(4, 4, 2), dimnames = list(rownames(small), colnames(small), NULL))
  expect_identical(summary_stats(still)[["turnover"]], 0)
  expect_identical(summary_stats(still)[["cv_population"]], 0)
  expect_true(is.na(summary_stats(series[, , 1, drop = FALSE])[["turnover"]]))
})

test_that("an mc_sim gives its own environment, coordinates, trait and history", {
  set.seed(2)
  traits <- species_traits(tree)
  land <- landscape_grid(side = 3)
  sim <- simulate_metacommunity(land, traits, competition_matrix(tree, "phylo"), n_steps = 12,
                                seed_steps = 1:3, record_steps = c(8, 10, 12))
  out <- summary_stats(sim, tree, n_null = 5)
  expect_false(is.na(out[["decay"]]))
  expect_false(is.na(out[["trait_env"]]))
  expect_false(is.na(out[["turnover"]]))
  same <- summary_stats(sim$abundance, trait = stats::setNames(traits$optimum, rownames(traits)),
                        env = land$env, coords = land$coords)
  expect_identical(out[c("alpha", "decay", "trait_env")], same[c("alpha", "decay", "trait_env")])
  static <- simulate_static(traits, seq(0, 100, length.out = 6))
  expect_false(is.na(summary_stats(static)[["trait_env"]]))
})

test_that("wrong inputs stop", {
  expect_error(summary_stats(small, env = 1:3), "one number per site")
  expect_error(summary_stats(small, env = letters[1:4]), "one number per site")
  expect_error(summary_stats(small, coords = cbind(1:3, 0)), "one row per site")
  expect_error(summary_stats(small, trait = 1:4), "named by species")
  expect_error(summary_stats(small, trait = c(t1 = 1)), "no value")
  expect_error(summary_stats(small, n_null = 1))
})

test_that("the incidence statistics are off by default and do not change the vector", {
  set.seed(4)
  series <- array(rpois(6 * 5 * 4, 1), c(6, 5, 4),
                  dimnames = list(paste0("s", 1:6), paste0("t", 1:5), NULL))
  before <- summary_stats(series)
  expect_named(before, c("alpha", "gamma", "beta", "occupancy", "occupancy_sd", "abundance",
                         "evenness", "evenness_regional", "sad_sd", "ses_mpd", "ses_mntd", "decay",
                         "trait_env", "trait_sd", "trait_k", "niche_k", "niche_dist_cor",
                         "cv_population", "cv_site", "cv_regional", "turnover"))
  with <- summary_stats(series, temporal_pairs = "all", baseline = series, trajectory = TRUE)
  expect_identical(with[names(before)], before)
  expect_identical(summary_stats(series, temporal_pairs = NULL, temporal_index = "jaccard",
                                 baseline = NULL, trajectory = FALSE), before)
  expect_length(incidence_stats(series), 0)
  # the values of the commit before these options (40209988), for a fixed input
  flat <- matrix(c(4, 1, 0, 0, 0, 2, 2, 0, 1, 0, 0, 5), 3, byrow = TRUE,
                 dimnames = list(NULL, paste0("t", 1:4)))
  fixed <- array(c(flat, flat[c(2, 3, 1), ], flat[, c(4, 1, 2, 3)]), c(3, 4, 3),
                 dimnames = list(NULL, colnames(flat), NULL))
  out <- summary_stats(fixed)
  expect_equal(out[!is.na(out)],
               c(alpha = 2, gamma = 4, beta = 2, occupancy = 0.5, occupancy_sd = 0.19245008972987526,
                 abundance = 5, evenness = 0.79065017217857214,
                 evenness_regional = 0.95430634943635628, sad_sd = 0.44398432783169473,
                 cv_population = 1.2017955284859454, cv_site = 0.15767969536691459,
                 cv_regional = 0.24884171504845071, turnover = 0.60336700336700333),
               tolerance = 1e-14)
})

test_that("the dissimilarity between pairs of steps follows its definition", {
  series <- array(0, c(3, 4, 3), dimnames = list(NULL, paste0("t", 1:4), c("2018", "2021", "2023")))
  series[1, , ] <- c(1, 1, 0, 0,  1, 0, 1, 0,  0, 0, 1, 1)
  series[2, , ] <- c(5, 0, 0, 0,  0, 0, 0, 0,  2, 3, 0, 0)
  series[3, , ] <- c(0, 0, 0, 0,  0, 0, 0, 0,  1, 1, 1, 1)
  out <- summary_stats(series, temporal_pairs = "all")
  # site 3 has no species in 2018 and 2021, so it is left out of that pair
  expect_equal(out[["sor_2018_2021"]], mean(c(1 - 2 / 4, 1)))
  expect_equal(out[["sor_2018_2023"]], mean(c(1, 1 - 2 / 3, 1)))
  expect_equal(out[["sor_2021_2023"]], mean(c(1 - 2 / 4, 1, 1)))
  expect_equal(out[["sor_undefined"]], 1 / 9)
  jac <- summary_stats(series, temporal_pairs = "consecutive", temporal_index = "jaccard")
  expect_equal(jac[["jac_2018_2021"]], mean(c(1 - 1 / 3, 1)))
  expect_equal(jac[["jac_2021_2023"]], mean(c(1 - 1 / 3, 1, 1)))
  expect_false("jac_2018_2023" %in% names(jac))
  expect_equal(jac[["jac_undefined"]], 1 / 6)
  # pairs by label and by position, in the order given
  by_label <- summary_stats(series, temporal_pairs = rbind(c("2023", "2018"), c("2018", "2021")))
  by_position <- summary_stats(series, temporal_pairs = rbind(c(3, 1), 1:2))
  expect_identical(by_label, by_position)
  expect_identical(tail(names(by_label), 3), c("sor_2023_2018", "sor_2018_2021", "sor_undefined"))
  expect_equal(by_label[["sor_2023_2018"]], out[["sor_2018_2023"]])
  # positions name the steps without labels; abundances count as presences
  dimnames(series)[[3]] <- NULL
  expect_identical(unname(summary_stats(series * 7, temporal_pairs = "all")[names(out) == "sor_2018_2023"]),
                   out[["sor_2018_2023"]])
  expect_true("sor_1_3" %in% names(summary_stats(series, temporal_pairs = "all")))
})

test_that("the incidence statistics match vegan", {
  skip_if_not_installed("vegan")
  set.seed(8)
  series <- array(rbinom(7 * 9 * 4, 1, 0.6), c(7, 9, 4))
  other <- array(rbinom(7 * 9 * 4, 1, 0.6), c(7, 9, 4))
  expect_true(all(apply(series, c(1, 3), sum) > 0) && all(apply(other, c(1, 3), sum) > 0))
  for (index in c("sorensen", "jaccard")) {
    method <- if (index == "sorensen") "bray" else "jaccard"
    prefix <- substr(index, 1, 3)
    between <- function(a, b) mean(vapply(1:7, function(s) {
      as.numeric(vegan::vegdist(rbind(a[s, ], b[s, ]), method, binary = TRUE))
    }, numeric(1)))
    out <- summary_stats(series, temporal_pairs = "all", temporal_index = index, baseline = other)
    expect_equal(out[[paste0(prefix, "_1_4")]], between(series[, , 1], series[, , 4]))
    expect_equal(out[[paste0(prefix, "_2_3")]], between(series[, , 2], series[, , 3]))
    expect_equal(out[[paste0(prefix, "_within")]],
                 mean(vapply(1:4, function(t) between(series[, , t], other[, , t]), numeric(1))))
    expect_identical(out[[paste0(prefix, "_within_undefined")]], 0)
  }
})

test_that("the baseline takes a matrix, an mc_data and an mc_sim, and leaves out empty pairs", {
  first <- small
  second <- small[c(2, 1, 3, 4), ]
  rownames(second) <- rownames(small)
  out <- summary_stats(first, baseline = second)
  # sites 1 and 2 share t2 (richness 2 and 2), site 3 is the same, site 4 is empty in both
  expect_equal(out[["sor_within"]], mean(c(0.5, 0.5, 0)))
  expect_equal(out[["sor_within_undefined"]], 1 / 4)
  expect_identical(summary_stats(first, baseline = mc_data(second)), out)
  expect_identical(summary_stats(first, baseline = as.data.frame(second)), out)
  expect_identical(summary_stats(first, baseline = first)[["sor_within"]], 0)
  set.seed(5)
  sim <- simulate_metacommunity(landscape_grid(side = 3), species_traits(tree),
                                competition_matrix(tree, "phylo"), n_steps = 12,
                                seed_steps = 1:3, record_steps = c(8, 10, 12))
  seen <- observe_detection(sim, detection = 0.5)
  again <- observe_detection(sim, detection = 0.5)
  both <- summary_stats(seen, baseline = again, temporal_pairs = "consecutive", trajectory = TRUE)
  expect_true(both[["sor_within"]] > 0)
  expect_identical(summary_stats(sim, baseline = sim)[["sor_within"]], 0)
  expect_true(all(c("sor_step8_step10", "sor_step10_step12") %in% names(both)))
  expect_error(summary_stats(first, baseline = first[1:3, ]), "sites, species and steps")
  expect_error(summary_stats(seen, baseline = first), "sites, species and steps")
  expect_error(summary_stats(first, baseline = replace(first, 1, NA)), "missing")
  expect_error(summary_stats(first, baseline = "a"), "sites, species and steps")
})

test_that("trajectory statistics match ecotraj", {
  skip_if_not_installed("ecotraj")
  skip_if_not_installed("vegan")
  set.seed(11)
  series <- array(rbinom(5 * 10 * 5, 1, 0.4), c(5, 10, 5))
  long <- do.call(rbind, lapply(1:5, function(s) t(series[s, , ])))
  # Jaccard is a metric, so no triplet needs the correction in which ecotraj drops triplets
  d <- vegan::vegdist(long, "jaccard", binary = TRUE)
  traj <- ecotraj::defineTrajectories(d, sites = rep(1:5, each = 5), surveys = rep(1:5, 5))
  out <- summary_stats(series, trajectory = TRUE, temporal_index = "jaccard")
  expect_equal(out[["traj_length"]], mean(ecotraj::trajectoryLengths(traj)$Path))
  expect_equal(out[["traj_net"]],
               mean(ecotraj::trajectoryLengths(traj, relativeToInitial = TRUE)[, 4]))
  expect_equal(out[["traj_directionality"]],
               mean(ecotraj::trajectoryDirectionality(traj, add = TRUE)))
  expect_identical(out[["traj_undefined"]], 0)
  d <- vegan::vegdist(long, "bray", binary = TRUE)
  traj <- ecotraj::defineTrajectories(d, sites = rep(1:5, each = 5), surveys = rep(1:5, 5))
  out <- summary_stats(series, trajectory = TRUE)
  expect_equal(out[["traj_length"]], mean(ecotraj::trajectoryLengths(traj)$Path))
  expect_equal(out[["traj_net"]],
               mean(ecotraj::trajectoryLengths(traj, relativeToInitial = TRUE)[, 4]))
})

test_that("directionality follows its definition, with the triangle correction", {
  # sides ab, bc and ac of one triplet, as a site with three steps
  one <- function(ab, bc, ac) {
    among <- array(c(0, ab, ac, ab, 0, bc, ac, bc, 0), c(1, 3, 3))
    trajectory_sites(among)
  }
  expect_equal(one(1, 1, 2)[[1, "directionality"]], 1)                 # straight
  expect_equal(one(3, 4, 5)[[1, "directionality"]], 0.5)               # right angle
  expect_equal(one(1, 1, 1)[[1, "directionality"]], 1 / 3)             # 120 degrees
  expect_equal(one(1, 1, 3)[[1, "directionality"]], 1)                 # corrected: straight
  expect_equal(one(1, 2, 0.5)[[1, "directionality"]], 0)               # corrected: turns back
  expect_true(is.na(one(1, 1, 0)[[1, "directionality"]]))              # returns to the start
  expect_true(is.na(one(0, 1, 1)[[1, "directionality"]]))
  expect_equal(unname(one(3, 4, 5)[, c("length", "net")]), c(7, 5))
  # triplets are weighted by the length of their two segments
  among <- array(0, c(1, 4, 4))
  among[1, , ] <- as.matrix(dist(cbind(c(0, 1, 1, 3), c(0, 0, 2, 2))))
  theta <- function(ab, bc, ac) acos((ab^2 + bc^2 - ac^2) / (2 * ab * bc)) / pi
  d <- among[1, , ]
  triplets <- combn(4, 3)
  weight <- apply(triplets, 2, function(v) d[v[1], v[2]] + d[v[2], v[3]])
  straight <- apply(triplets, 2, function(v) theta(d[v[1], v[2]], d[v[2], v[3]], d[v[1], v[3]]))
  expect_equal(trajectory_sites(among)[[1, "directionality"]], sum(weight * straight) / sum(weight))
})

test_that("degenerate trajectories are left out and reported", {
  series <- array(0, c(4, 3, 4))
  series[1, , ] <- c(1, 1, 0)                                   # never changes
  series[2, , ] <- c(1, 0, 0,  0, 0, 0,  0, 0, 0,  0, 1, 1)     # empty in two steps
  series[3, , ] <- c(1, 0, 0,  1, 1, 0,  1, 1, 1,  0, 1, 1)
  series[4, , ] <- c(1, 1, 1,  0, 0, 0,  1, 1, 0,  1, 0, 0)     # empty in one step
  sites <- trajectory_sites(step_dissimilarity(series, "sorensen"))
  expect_identical(unname(sites[1, ]), c(0, 0, NA_real_))
  expect_true(all(is.na(sites[2, ])))
  expect_equal(sites[[3, "length"]], 1 / 3 + 1 / 5 + 1 / 5)
  expect_equal(sites[[3, "net"]], 1)
  expect_equal(sites[[4, "length"]], 1 + 1 + 1 / 3)
  out <- summary_stats(series, trajectory = TRUE)
  expect_equal(out[["traj_length"]], mean(sites[c(1, 3, 4), "length"]))
  expect_equal(out[["traj_net"]], mean(sites[c(1, 3, 4), "net"]))
  expect_equal(out[["traj_directionality"]], mean(sites[3:4, "directionality"]))
  expect_equal(out[["traj_undefined"]], 1 / 4)
  two <- summary_stats(series[, , 3:4], trajectory = TRUE)
  expect_true(is.na(two[["traj_directionality"]]))
  expect_equal(two[["traj_length"]], two[["traj_net"]])
  flat <- summary_stats(series[, , 1], trajectory = TRUE, temporal_pairs = "all")
  expect_true(all(is.na(flat[c("traj_length", "traj_net", "traj_directionality", "traj_undefined",
                               "sor_undefined")])))
  # one site and one species keep their dimensions
  single <- summary_stats(series[3, , , drop = FALSE], trajectory = TRUE, temporal_pairs = "all")
  expect_equal(single[["traj_length"]], sites[[3, "length"]])
  expect_equal(single[["sor_1_4"]], 1)
  expect_identical(summary_stats(series[, 1, , drop = FALSE], temporal_pairs = "all")[["sor_1_2"]], 0.5)
})

test_that("with the options on, names depend on the arguments and the steps, not on the values", {
  set.seed(6)
  series <- array(rbinom(5 * 6 * 4, 1, 0.5), c(5, 6, 4))
  arguments <- list(temporal_pairs = "all", baseline = series, trajectory = TRUE)
  full <- do.call(summary_stats, c(list(series), arguments))
  arguments$baseline <- series * 0
  empty <- do.call(summary_stats, c(list(series * 0), arguments))
  expect_named(empty, names(full))
  expect_identical(tail(names(full), 13),
                   c("sor_1_2", "sor_1_3", "sor_1_4", "sor_2_3", "sor_2_4", "sor_3_4",
                     "sor_undefined", "sor_within", "sor_within_undefined", "traj_length", "traj_net",
                     "traj_directionality", "traj_undefined"))
  expect_true(all(is.na(empty[c("sor_1_2", "sor_within", "traj_length")])))
  expect_identical(empty[["sor_undefined"]], 1)
  expect_identical(empty[["traj_undefined"]], 1)
})

test_that("wrong incidence options stop", {
  series <- array(1, c(2, 3, 3))
  expect_error(summary_stats(series, temporal_pairs = "some"), "consecutive")
  expect_error(summary_stats(series, temporal_pairs = 1:2), "two columns")
  expect_error(summary_stats(series, temporal_pairs = cbind(1, 4)), "does not have")
  expect_error(summary_stats(series, temporal_pairs = cbind(1.5, 2)), "does not have")
  expect_error(summary_stats(series, temporal_pairs = cbind("a", "b")), "does not have")
  expect_error(summary_stats(series, temporal_pairs = cbind(2, 2)), "different steps")
  expect_error(summary_stats(series, temporal_pairs = rbind(1:2, 1:2)), "twice")
  expect_error(summary_stats(series, temporal_index = "bray"))
  expect_error(summary_stats(series, trajectory = NA), "TRUE or FALSE")
  expect_identical(tail(names(summary_stats(series, temporal_pairs = data.frame(a = 1, b = 3))), 2),
                   c("sor_1_3", "sor_undefined"))
})
