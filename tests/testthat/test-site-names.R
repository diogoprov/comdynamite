# arguments with names of sites in another order than the main one, and rows without a site

sites <- paste0("s", 1:12)
flip <- c(12:7, 1:6)
set.seed(1)
env <- stats::setNames(stats::rnorm(12), sites)
coords <- matrix(stats::runif(24), 12, 2, dimnames = list(sites, c("x", "y")))

test_that("env_surrogates() matches coordinates and strata by name", {
  draw <- function(coords, method, strata = NULL) {
    set.seed(2)
    unclass(env_surrogates(env, coords, n = 2, method = method, strata = strata))
  }
  strata <- stats::setNames(rep(c("a", "b"), each = 6), sites)
  for (method in c("variogram", "parametric")) {
    expect_identical(draw(coords[flip, ], method), draw(coords, method))
    # the sites keep their names while the values move
    expect_identical(rownames(draw(coords, method)[[2]]), sites)
    expect_identical(draw(coords, method, strata[flip]), draw(coords, method, strata))
  }
  other <- coords
  rownames(other)[1] <- "elsewhere"
  expect_error(env_surrogates(env, other), "different names")
})

test_that("a list of surrogates follows the names of the sites", {
  set.seed(3)
  tree <- ape::rcoal(6)
  comm <- matrix(stats::rpois(72, 3) + 1, 12, dimnames = list(sites, tree$tip.label))
  sur <- env_surrogates(env, coords, n = 19)
  test <- function(comm, null) {
    set.seed(4)
    phylo_beta_test(comm, tree, env, n_perm = 19, null = null)
  }
  p_site <- function(x) unlist(x$tests[grep("p", names(x$tests))])
  expect_equal(p_site(test(comm[flip, ], sur)), p_site(test(comm, sur)))
  # matrices of permuted rows carry their names in different orders, and stay permuted
  permuted <- lapply(1:3, function(i) as.matrix(env)[sample(12), , drop = FALSE])
  expect_identical(surrogates_by_site(permuted, sites), permuted)
  expect_identical(surrogates_by_site(lapply(sur, unname), sites), lapply(sur, unname))
})

test_that("visits, environments and kernels are matched by site", {
  set.seed(5)
  land <- landscape_grid(3)
  traits <- data.frame(optimum = c(30, 60), sigma = 40, r_max = 4, row.names = c("a", "b"))
  sim <- simulate_metacommunity(land, traits, diag(0.03, 2) + 0.02, n_steps = 30,
                                record_steps = c(20, 30))
  named <- rownames(sim$abundance)
  visits <- matrix(c(1, 1, 1, 1, 4, 4, 4, 4, 4, 2, 2, 2, 2, 3, 3, 3, 3, 3), 9,
                   dimnames = list(named, dimnames(sim$history)[[3]]))
  data <- as_mc_data(sim)
  expect_identical(detection_visits(visits[9:1, 2:1], data), visits)
  by_step <- stats::setNames(c(2, 5), colnames(visits))
  expect_identical(detection_visits(rev(by_step), data), detection_visits(by_step, data))
  expect_identical(detection_visits(unname(visits), data), unname(visits))

  site_env <- stats::setNames(land$env, named)
  sampled <- function(env) {
    set.seed(7)
    sample_individuals(sim, n = 2, env = env)
  }
  expect_identical(sampled(rev(site_env)), sampled(site_env))

  kernel <- land$dispersal
  dist <- land$dist
  dimnames(kernel) <- dimnames(dist) <- list(named, named)
  expect_equal(kernel_sigma(kernel, dist[9:1, 9:1]), kernel_sigma(kernel, dist))
  expect_equal(kernel_sigma(kernel, stats::as.dist(dist[9:1, 9:1])), kernel_sigma(kernel, dist))
  # distances without names of sites are taken in the order given
  expect_equal(kernel_sigma(kernel, stats::dist(land$coords[1:9, ] * 0 + 1:9)),
               kernel_sigma(kernel, unname(as.matrix(stats::dist(land$coords[1:9, ] * 0 + 1:9)))))
})

test_that("landscapes match the environment, coordinates and distances by site", {
  points <- landscape_points(coords, env * 10, disp_scale = 0.3)
  expect_identical(landscape_points(coords, env[flip] * 10, disp_scale = 0.3), points)
  d <- as.matrix(stats::dist(coords))
  kernel <- dispersal_kernel(d, 0.3)
  dimnames(kernel) <- dimnames(d)
  whole <- landscape_matrix(kernel, env, coords, d)
  expect_equal(landscape_matrix(kernel[, flip], env[flip], coords[flip, ], d[flip, flip]), whole)
  expect_equal(landscape_matrix(unname(kernel), unname(env), `rownames<-`(coords, NULL), unname(d)),
               whole)

  e <- env_pulse(env, n_steps = 3, sites = 1:2, start = 1, value = c(s2 = 5, s1 = 9))
  expect_identical(e[1:2, 1], c(9, 5))

  set.seed(8)
  land <- landscape_river(river_network(6))
  w <- stats::setNames(c(5, 4, 3, 2, 1, 6), land$network$site)
  expect_identical(river_covariance(land, tail_up = c(1, 5), weights = rev(w)),
                   river_covariance(land, tail_up = c(1, 5), weights = w))
  flood <- function(size) {
    set.seed(9)
    river_floods(land, n_steps = 20, period = 5, size = size)
  }
  expect_identical(flood(rev(w)), flood(w))
  series <- function(mean) {
    set.seed(9)
    env_river(land, mean = mean, nugget = 1)
  }
  expect_identical(series(rev(w)), series(w))
})

test_that("gradients in a list are matched by site", {
  traits <- data.frame(optimum = c(0, 1), sigma = 1, r_max = 1, row.names = c("a", "b"))
  second <- stats::setNames(seq(-1, 1, length.out = 12), sites)
  both <- list(traits, traits)
  expect_identical(growth_rates(list(env, second[flip]), both),
                   growth_rates(list(env, second), both))
  expect_identical(
    simulate_static(both, list(env, second[flip]), sampling = "expected")$abundance,
    simulate_static(both, list(env, second), sampling = "expected")$abundance)
})

test_that("names on one side of `W` are those of both", {
  W <- matrix(c(2, 0.5, 0.5, 1), 2, dimnames = list(c("x", "y"), c("x", "y")))
  one_side <- W[2:1, 2:1]
  colnames(one_side) <- NULL
  expect_identical(drift_w_given(one_side, c("x", "y")), W)
  expect_identical(drift_w_given(t(one_side), c("x", "y")), W)
})

test_that("rows without a site or species stop with the name of the column", {
  ind <- data.frame(site = rep(c("a", "b", NA), each = 6), species = rep(c("x", "y"), 9),
                    trait = stats::rnorm(18), abundance = 1, step = rep(1:2, 9))
  expect_error(community_index(ind, stats::var, n_perm = 0), "`site` has missing")
  expect_error(tstats(ind, n_perm = 0), "`site` has missing")
  expect_error(trait_gradient(ind), "`site` has missing")
  expect_error(trait_densities(ind), "`site` has missing")
  expect_error(trait_change(ind), "`site` has missing")
})

test_that("coordinates of other sites are refused by population_stats()", {
  ind <- expand.grid(id = 1:4, site = sites, species = "x", stringsAsFactors = FALSE)
  ind$env <- env[ind$site]
  ind$trait <- ind$env + stats::rnorm(nrow(ind))
  expect_no_warning(population_stats(ind, coords = coords))
  expect_true(is.na(population_stats(ind, coords = coords[-1, ])[["near"]]))
  rownames(coords) <- letters[1:12]
  expect_error(population_stats(ind, coords = coords), "no site of `individuals`")
})

test_that("trees and communities outside the assumptions stop with a clear message", {
  set.seed(10)
  tree <- ape::rcoal(6)
  comm <- matrix(stats::rpois(72, 3) + 1, 12, dimnames = list(sites, tree$tip.label))
  expect_error(pcps_test(comm[rep(1, 12), ], tree, unname(env), n_perm = 9),
               "do not differ in phylogenetic composition")
  flat <- negative <- tree
  flat$edge.length[] <- 0
  negative$edge.length[1] <- -1
  expect_error(trait_bm(flat), "length 0")
  expect_error(trait_bm(negative), "missing, infinite or negative")
  bare <- tree
  bare$edge.length <- NULL
  trait <- trait_bm(tree)
  expect_error(summary_stats(comm, bare, trait, n_null = 9), "needs branch lengths")
  text <- comm
  text[] <- as.character(comm)
  expect_error(pcc_test(text, tree, env, n_perm = 9), "`comm` is not numeric")

  # species at distance 0 have the same value, and K is not defined
  twins <- ape::read.tree(text = "((a:0,b:0):1,(c:0.5,d:0.5):0.5);")
  x <- trait_bm(twins)
  expect_equal(x[["a"]], x[["b"]])
  expect_true(is.na(blomberg_k(x, twins)))
  covariance <- ape::vcv(twins)
  expect_equal(crossprod(covariance_root(covariance)), covariance)

  one <- data.frame(site = rep(letters[1:4], each = 3), species = tree$tip.label[1],
                    trait = stats::rnorm(12))
  expect_error(trait_gradient_test(trait_gradient(one), n_null = 9, null = "bm", tree = tree),
               "two or more species")
})

test_that("baseline, folds and groups with the same names are matched by name", {
  set.seed(11)
  series <- array(stats::rbinom(12 * 5 * 3, 1, 0.5), c(12, 5, 3),
                  list(sites, letters[1:5], paste0("step", 1:3)))
  second <- series
  second[sample(length(second), 30)] <- 1
  within <- function(x, b) summary_stats(x, baseline = b)[["sor_within"]]
  expect_equal(within(series, second[flip, 5:1, 3:1]), within(series, second))
  expect_equal(within(series[, , 1], second[flip, 5:1, 1]), within(series[, , 1], second[, , 1]))
  expect_equal(within(series, unname(second)), within(series, second))

  data <- mc_data(series[, , 1] + 1)
  folds <- stats::setNames(rep(1:3, 4), sites)
  first_site <- function(folds) fold_summarise(folds, function(x, shared) c(n = sum(x$comm)))(data)
  expect_equal(first_site(folds[flip]), first_site(folds))
  expect_equal(first_site(stats::setNames(folds, rev(LETTERS)[1:12])), first_site(folds))

  x <- stats::setNames(stats::rnorm(12), paste0("i", 1:12))
  group <- stats::setNames(rep(c("p", "q"), each = 6), names(x))
  d <- matrix(c(0, 1, 1, 0), 2, dimnames = list(c("p", "q"), c("p", "q")))
  expect_equal(wright(x, group[flip], d, 0.5), wright(x, group, d, 0.5))
})

test_that("tips at the same distance from all others and trees without depth are handled", {
  set.seed(12)
  twins <- ape::read.tree(text = "((a:0,b:0):1,(c:0.5,d:0.5):0.5);")
  nodes <- bm_nodes(twins, 1, c(a = 1, b = 1, c = 2, d = 3))
  expect_true(all(is.finite(nodes)))
  # the ancestor of two tips at distance 0 has their value
  expect_equal(nodes[["6"]], 1)
  covariance <- ape::vcv(ape::rcoal(5))
  expect_equal(covariance_inverse(covariance), unname(solve(covariance)))
  tree <- ape::rcoal(6)
  comm <- matrix(stats::rpois(72, 3) + 1, 12, dimnames = list(sites, tree$tip.label))
  tree$edge.length[] <- 0
  expect_error(pcps_test(comm, tree, env, n_perm = 9), "length 0")
  expect_error(phylo_beta_test(comm, tree, env, n_perm = 9), "do not differ|length 0")
})

test_that("sites are matched with one step, a matrix of environments and empty sites", {
  comm <- matrix(1:36, 12, dimnames = list(sites, c("a", "b", "c")))
  visits <- matrix(1:12, 12, dimnames = list(sites, NULL))
  expect_identical(detection_visits(visits[flip, , drop = FALSE], mc_data(comm)), visits)

  steps <- matrix(env, 12, 3, dimnames = list(sites, NULL))
  pulse <- env_pulse(steps, sites = 1:2, start = 2, value = c(s2 = 5, s1 = 9))
  expect_equal(unname(pulse[1:2, ]), cbind(unname(env[1:2]), c(9, 5), c(9, 5)))

  land <- landscape_river(river_network(6))
  expect_error(river_covariance(land, tail_up = c(1, 5), weights = 1:3), "one positive value")

  # surrogates of the occupied sites only, when a site is empty
  predictor <- as.matrix(env)
  draws <- list(occupied = sites != "s3")
  occupied <- predictor[-3, , drop = FALSE]
  null <- function(rows) {
    site_null(list(rows), draws, predictor, occupied, NULL, 1)$env_at(1)
  }
  expect_identical(null(occupied[11:1, , drop = FALSE]), occupied)
  expect_identical(null(predictor[flip, , drop = FALSE]), occupied)
  expect_error(null(occupied[-1, , drop = FALSE]), "one row per site")
})
