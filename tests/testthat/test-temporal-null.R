set.seed(21)
counts <- array(rpois(4 * 5 * 6, 0.9), c(4, 5, 6),
                dimnames = list(paste0("s", 1:4), paste0("t", 1:5), NULL))

test_that("permute keeps the values of each species in each site", {
  set.seed(1)
  for (draw in 1:20) {
    moved <- temporal_draw(counts, "permute")
    expect_identical(dimnames(moved), dimnames(counts))
    expect_identical(apply(moved, 1:2, sort), apply(counts, 1:2, sort))
  }
  expect_false(identical(moved, counts))
})

test_that("shift rotates each series, with wrap-around", {
  rotations <- function(v) vapply(seq_along(v), function(h) {
    paste(v[c(seq_along(v)[-seq_len(h)], seq_len(h))], collapse = " ")
  }, character(1))
  set.seed(2)
  offsets <- character()
  for (draw in 1:30) {
    moved <- temporal_draw(counts, "shift")
    for (site in 1:4) for (species in 1:5) {
      expect_true(paste(moved[site, species, ], collapse = " ") %in%
                    rotations(counts[site, species, ]))
    }
    offsets <- c(offsets, paste(moved[1, 1, ], collapse = " "))
  }
  # the circular lag-1 product of each series does not change
  circular <- function(a) apply(a, 1:2, function(v) sum(v * v[c(2:6, 1)]))
  expect_identical(circular(moved), circular(counts))
  expect_gt(length(unique(offsets)), 1)
  # species of a site move independently
  ramp <- array(rep(1:6, each = 2), c(1, 2, 6))
  set.seed(3)
  apart <- vapply(1:40, function(i) {
    moved <- temporal_draw(ramp, "shift")
    !identical(moved[1, 1, ], moved[1, 2, ])
  }, logical(1))
  expect_true(any(apart))
})

test_that("communities keeps every community and changes only their order", {
  set.seed(4)
  for (draw in 1:20) {
    moved <- temporal_draw(counts, "communities")
    for (site in 1:4) {
      expect_identical(sort(apply(moved[site, , ], 2, paste, collapse = " ")),
                       sort(apply(counts[site, , ], 2, paste, collapse = " ")))
    }
  }
  expect_false(identical(moved, counts))
  # statistics that treat the steps alike are the same in every draw
  symmetric <- function(a) {
    among <- step_dissimilarity(a, "sorensen")
    c(mean_all = mean_or_na(apply(among, 1, function(d) mean(d[lower.tri(d)]))),
      temporal_stats(a)["cv_site"])
  }
  expect_warning(out <- temporal_null(counts[, , 1:3], "communities", statistic = symmetric, n = 20),
                 NA)
  expect_equal(out$table$null_sd, c(0, 0), tolerance = 1e-12)
  expect_true(all(is.na(out$table$ses)))
  expect_identical(out$table$p, c(1, 1))
})

test_that("the table follows its definitions", {
  set.seed(5)
  out <- temporal_null(counts, "permute", n = 49)
  expect_s3_class(out, "temporal_null")
  expect_identical(out$table$statistic,
                   c(paste("sor", 1:5, 2:6, sep = "_"), "traj_length", "traj_net",
                     "traj_directionality"))
  expect_identical(colnames(out$null), out$table$statistic)
  expect_identical(dim(out$null), c(49L, 8L))
  observed <- summary_stats(counts, temporal_pairs = "consecutive", trajectory = TRUE)
  expect_equal(out$table$observed, unname(observed[out$table$statistic]))
  expect_equal(out$table$null_mean, unname(colMeans(out$null)))
  expect_equal(out$table$null_sd, unname(apply(out$null, 2, sd)))
  expect_equal(out$table$ses, (out$table$observed - out$table$null_mean) / out$table$null_sd)
  greater <- (colSums(sweep(out$null, 2, out$table$observed) >= -1e-8) + 1) / 50
  less <- (colSums(sweep(out$null, 2, out$table$observed) <= 1e-8) + 1) / 50
  expect_equal(out$table$p, unname(pmin(1, 2 * pmin(greater, less))))
  expect_identical(out$table$n, rep(49, 8))
  set.seed(5)
  expect_equal(temporal_null(counts, "permute", n = 49, alternative = "greater")$table$p,
               unname(greater))
  set.seed(5)
  expect_equal(temporal_null(counts, "permute", n = 49, alternative = "less")$table$p,
               unname(less))
  set.seed(5)
  expect_identical(temporal_null(counts, "permute", n = 49), out)
  expect_output(print(out), "permute")
  expect_output(print(out), "traj_directionality")
  # pairs, index and step labels
  labelled <- counts
  dimnames(labelled)[[3]] <- 2001:2006
  set.seed(6)
  jac <- temporal_null(labelled, "shift", n = 9, pairs = rbind(c("2001", "2006")), index = "jaccard")
  expect_identical(jac$table$statistic,
                   c("jac_2001_2006", "traj_length", "traj_net", "traj_directionality"))
  expect_equal(jac$table$observed[1], jac$table$observed[3])
})

test_that("a directional change is detected and an mc_data or an mc_sim is accepted", {
  set.seed(7)
  series <- array(rbinom(15 * 10 * 6, 1, 0.3), c(15, 10, 6))
  for (site in 1:15) for (species in 1:4) series[site, species, ] <- as.numeric(1:6 > sample(5, 1))
  out <- temporal_null(series, "permute", n = 99)
  net <- out$table[out$table$statistic == "traj_net", ]
  expect_gt(net$ses, 2)
  expect_identical(net$p, 0.02)
  dimnames(series) <- list(paste0("s", 1:15), paste0("t", 1:10), NULL)
  set.seed(8)
  from_array <- temporal_null(series, "shift", n = 9)
  set.seed(8)
  from_data <- temporal_null(mc_data(series[, , 6], series = series), "shift", n = 9)
  expect_identical(from_data, from_array)
  tree <- ape::read.tree(text = "((t1:1,t2:1):2,(t3:2,t4:2):1);")
  set.seed(9)
  sim <- simulate_metacommunity(landscape_grid(side = 3), species_traits(tree),
                                competition_matrix(tree, "phylo"), n_steps = 12,
                                seed_steps = 1:3, record_steps = c(6, 8, 10, 12))
  set.seed(10)
  from_sim <- suppressWarnings(temporal_null(sim, "communities", n = 9))
  expect_identical(from_sim$steps, 4L)
  expect_true("sor_step6_step8" %in% from_sim$table$statistic)
})

test_that("a statistic of the user is used, with abundances", {
  gain <- function(a) mean(a[, , 6]) - mean(a[, , 1])
  set.seed(11)
  out <- temporal_null(counts, "communities", statistic = gain, n = 19)
  expect_identical(out$table$statistic, "stat1")
  expect_equal(out$table$observed, gain(counts))
  named <- function(a) c(first = mean(a[, , 1]), last = mean(a[, , 6]))
  set.seed(11)
  expect_identical(temporal_null(counts, "shift", statistic = named, n = 9)$table$statistic,
                   c("first", "last"))
  # two steps are enough for a statistic of the user
  set.seed(12)
  two <- suppressWarnings(temporal_null(counts[, , 1:2], "permute", statistic = gain_two <- function(a) {
    mean(a[, , 2]) - mean(a[, , 1])
  }, n = 19))
  expect_identical(two$steps, 2L)
  expect_gt(two$table$null_sd, 0)
  expect_error(temporal_null(counts, statistic = function(a) "a", n = 5), "numeric vector")
  expect_error(temporal_null(counts, statistic = function(a) numeric(), n = 5), "numeric vector")
  ragged <- local({
    calls <- 0
    function(a) {
      calls <<- calls + 1
      seq_len(min(calls, 2))
    }
  })
  expect_error(temporal_null(counts, statistic = ragged, n = 5), "same length")
  expect_error(temporal_null(counts, statistic = 1, n = 5), "function")
})

test_that("the number of steps and of null configurations is checked", {
  expect_error(temporal_null(counts[, , 1:2], n = 9), "3 steps or more")
  expect_error(temporal_null(counts[, , 1, drop = FALSE], statistic = mean, n = 9),
               "2 steps or more")
  # with two steps no algorithm changes the incidence dissimilarity between them
  set.seed(13)
  two <- array(rbinom(6 * 8 * 2, 1, 0.4), c(6, 8, 2))
  for (algorithm in c("permute", "shift", "communities")) {
    moved <- temporal_draw(two, algorithm)
    for (index in c("sorensen", "jaccard")) {
      expect_equal(step_dissimilarity(moved, index)[, 1, 2], step_dissimilarity(two, index)[, 1, 2])
    }
  }
  # distinct configurations
  one <- array(c(1, 0, 0, 1, 1, 0, 0, 0), c(1, 2, 4))  # series 1 0 1 0 and 0 1 0 0
  expect_equal(10^null_configurations(one, "permute"), choose(4, 2) * choose(4, 1))
  expect_equal(10^null_configurations(one, "shift"), 2 * 4)      # the first has period 2
  expect_equal(10^null_configurations(one, "communities"), 24 / 2)  # two identical communities
  constant <- array(1, c(2, 3, 4))
  expect_identical(null_configurations(constant, "permute"), 0)
  expect_identical(null_configurations(constant, "shift"), 0)
  expect_identical(null_configurations(constant, "communities"), 0)
  expect_equal(10^null_configurations(counts[1:2, , 1:3] + array(1:3, c(1, 1, 3))[c(1, 1), rep(1, 5), ],
                                      "communities"), 36)
  expect_warning(out <- temporal_null(one[, , c(1:4, 1), drop = FALSE], "shift", n = 99),
                 "distinct null configurations")
  expect_lt(out$log10_configurations, log10(99))
  expect_warning(temporal_null(counts[1, , 1:3, drop = FALSE], "communities", n = 99), "only 6 distinct")
  expect_warning(temporal_null(counts, "communities", n = 99), NA)
})

test_that("wrong inputs stop", {
  expect_error(temporal_null(counts[, , 1]), "array of sites x species x steps")
  expect_error(temporal_null("a"), "array of sites x species x steps")
  expect_error(temporal_null(mc_data(counts[, , 1])), "array of sites x species x steps")
  expect_error(temporal_null(replace(counts, 1, NA)), "missing values")
  expect_error(temporal_null(counts[0, , , drop = FALSE]), "needs sites, species and steps")
  expect_error(temporal_null(counts, "swap"))
  expect_error(temporal_null(counts, n = 0), "whole number")
  expect_error(temporal_null(counts, pairs = "some", n = 5), "`pairs` must be")
  expect_error(temporal_null(counts, pairs = cbind(1, 9), n = 5), "`pairs` has steps")
  expect_error(temporal_null(counts, index = "bray", n = 5))
  expect_error(temporal_null(counts, alternative = "both", n = 5))
})
