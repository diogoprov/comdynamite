# recruitment = "lottery" with several traits (criteria LM0 to LM4 of
# data-raw/validation_lottery_mv.R; the tests here are the fast ones). All data are simulated.

lmv <- local({
  ls <- landscape_points(cbind(c(0, 1, 2), c(0, 0, 1)), c(1, -1, 0.5), disp_scale = 0.8)
  sp <- c("sp1", "sp2")
  tr <- function(opt, sigma, r) {
    data.frame(optimum = opt, sigma = sigma, r_max = r, row.names = sp)
  }
  list(ls = ls, sp = sp, tr = tr,
       niche = list(axis1 = tr(c(0, 0.5), 1.5, 3), axis2 = tr(c(0, -0.2), 2, 1)),
       alpha = matrix(0.01, 2, 2, dimnames = list(sp, sp)),
       # two populations start absent, so that they are founded by immigrants
       start = matrix(c(40L, 0L, 30L, 0L, 35L, 30L), 3, 2, dimnames = list(NULL, sp)),
       env = data.frame(axis1 = c(1, -1, 0.5), axis2 = c(0.3, -0.2, 0)),
       G = matrix(c(0.5, 0.2, 0.2, 0.3), 2), E = diag(c(0.2, 0.1)))
})

test_that("LM0: the paths that existed before the lottery with several traits are unchanged", {
  # reference values from the package before the change (main at 8fd4e8c1), with 17
  # significant digits; the tolerance allows for the last digit of other platforms
  mv <- function(imm) {
    set.seed(5)
    simulate_metacommunity(
      lmv$ls, lmv$niche, lmv$alpha, dispersal = 0.1, n_steps = 25, seed_steps = integer(0),
      initial = lmv$start, env = lmv$env,
      evolution = evolution_control(genetic_var = lmv$G, env_var = lmv$E, ne_ratio = 1,
                                    immigrant_selection = imm))
  }
  # (a) one trait with a lottery, drift, adults that survive and populations founded
  set.seed(5)
  one <- simulate_metacommunity(
    lmv$ls, lmv$niche$axis1, lmv$alpha, dispersal = 0.1, n_steps = 25,
    seed_steps = integer(0), initial = lmv$start,
    evolution = evolution_control(genetic_var = 0.5, env_var = 0.2, ne_ratio = 1),
    recruitment = "lottery", microsites = 60, mortality = 0.5)
  expect_identical(as.vector(one$abundance), c(49L, 4L, 13L, 11L, 56L, 47L))
  expect_equal(as.vector(one$evolution$genetic),
               c(0.85880197918896295, 0.69916696289160218, 1.0306342805811406,
                 -0.057681666425534781, -0.48909144451695191, 0.059452262304312255),
               tolerance = 1e-12)
  # (b) several traits with Beverton-Holt and drift
  bh <- mv(FALSE)
  expect_identical(as.vector(bh$abundance), c(84L, 84L, 67L, 67L, 63L, 63L))
  expect_equal(as.vector(bh$evolution$genetic),
               c(0.67437204306870524, -0.064067654994638651, 0.45408657307640721,
                 0.63740213171582927, -0.18105326129103114, 0.20385072268499724,
                 0.41597426488832184, -0.10923917393768631, 0.11168247815328593,
                 -0.12302914142285044, -0.34391474095343044, 0.053214373552789268),
               tolerance = 1e-12)
  # (c) several traits with Beverton-Holt and immigrant_selection = "two_class"
  two <- mv("two_class")
  expect_identical(as.vector(two$abundance), c(58L, 71L, 73L, 85L, 81L, 52L))
  expect_equal(as.vector(two$evolution$genetic),
               c(0.34669009390265731, -0.45176647225422645, 0.13959026569642641,
                 0.39579701252838534, -0.28028469363772274, 0.14326791557932594,
                 0.39548260078071323, -0.20147648152886261, -0.030258496270191886,
                 0.15514209779990626, -0.19021610765758223, 0.037750214988582505),
               tolerance = 1e-12)
})

test_that("LM1: a lottery with two traits reduces to one trait when the second is neutral", {
  # axis 2 without selection, diagonal G and E, no drift and no sampling of founders: no
  # trait draw is made, so that the abundances are identical to those of the one-trait run
  one_sp <- function(sigma, r) data.frame(optimum = 0, sigma = sigma, r_max = r,
                                          row.names = "sp1")
  alpha1 <- matrix(0.002, 1, 1, dimnames = list("sp1", "sp1"))
  start <- matrix(150L, 3, 1, dimnames = list(NULL, "sp1"))
  run <- function(traits, env, G, E) {
    set.seed(11)
    simulate_metacommunity(
      lmv$ls, traits, alpha1, dispersal = 0.1, n_steps = 40, seed_steps = integer(0),
      initial = start, record_steps = c(10, 25, 40), env = env,
      evolution = evolution_control(genetic_var = G, env_var = E, ne_ratio = Inf,
                                    founder = FALSE),
      recruitment = "lottery", microsites = 200, mortality = 0.5)
  }
  two <- run(list(axis1 = one_sp(1.5, 5), axis2 = one_sp(Inf, 1)), lmv$env,
             diag(c(0.5, 0.3)), diag(c(0.2, 0.1)))
  one <- run(one_sp(1.5, 5), NULL, 0.5, 0.2)
  expect_identical(two$abundance, one$abundance)
  expect_equal(unname(two$evolution$history[, 1, "axis1", ]),
               unname(one$evolution$history[, 1, ]), tolerance = 1e-12)
  # without selection or drift, the means of axis 2 stay at the mean of the pool
  expect_equal(as.vector(two$evolution$history[, 1, "axis2", ]), rep(0, 9), tolerance = 1e-12)
})

test_that("neutral drift under a lottery with several traits has the covariances of G", {
  demes <- 300
  size <- 20
  G <- matrix(c(1, 0.5, 0.5, 1), 2)
  neutral <- data.frame(optimum = 0, sigma = Inf, r_max = 5, row.names = "sp1")
  among <- function(mortality) {
    set.seed(21)
    sim <- simulate_metacommunity(
      landscape_implicit(demes), list(axis1 = neutral, axis2 = neutral),
      matrix(0.002, 1, 1, dimnames = list("sp1", "sp1")), dispersal = 0, n_steps = 20,
      seed_steps = integer(0), initial = matrix(size, demes, 1, dimnames = list(NULL, "sp1")),
      env = data.frame(axis1 = rep(0, demes), axis2 = rep(0, demes)),
      evolution = evolution_control(genetic_var = G, env_var = diag(2), ne_ratio = 1),
      recruitment = "lottery", microsites = size, mortality = mortality)
    stats::cov(matrix(sim$evolution$genetic, demes))
  }
  # non-overlapping generations: the variance among demes grows by G / N per step
  b <- among(1)
  expect_equal(sum(diag(b)), 20 * sum(diag(G)) / size, tolerance = 0.25)
  expect_equal(stats::cov2cor(b)[1, 2], 0.5, tolerance = 0.25)
  # adults that survive: survivors and recruits both drift with the covariances of G, and
  # more slowly than with non-overlapping generations
  b_half <- among(0.5)
  expect_equal(stats::cov2cor(b_half)[1, 2], 0.5, tolerance = 0.25)
  expect_lt(sum(diag(b_half)), sum(diag(b)))
  expect_gt(sum(diag(b_half)), 0.25 * sum(diag(b)))
})

test_that("a lottery with several traits runs with founders, seeds and \"two_class\"", {
  run <- function(imm, founder = TRUE, seed_steps = integer(0), ne_ratio = 1) {
    set.seed(7)
    simulate_metacommunity(
      lmv$ls, lmv$niche, lmv$alpha, dispersal = 0.1, n_steps = 25, seed_steps = seed_steps,
      initial = lmv$start, env = lmv$env, record_steps = c(1, 25),
      evolution = evolution_control(genetic_var = lmv$G, env_var = lmv$E,
                                    ne_ratio = ne_ratio, founder = founder,
                                    immigrant_selection = imm),
      recruitment = "lottery", microsites = 60, mortality = 0.5)
  }
  for (sim in list(run(FALSE), run("two_class"), run(TRUE), run(FALSE, founder = FALSE),
                   run("two_class", seed_steps = 1:5))) {
    g <- sim$evolution$genetic
    expect_identical(dim(g), c(3L, 2L, 2L))
    # the populations founded by immigrants have means, the absent ones have none
    expect_identical(as.vector(is.finite(g)), rep(as.vector(sim$abundance > 0), 2))
    expect_true(all(rowSums(sim$abundance) <= 60))
    expect_true(all(sim$abundance[c(2, 4)] > 0))
  }
  # the two classes change the means: they are not those of the merged population
  merged <- run(FALSE, ne_ratio = Inf)
  classes <- run("two_class", ne_ratio = Inf)
  expect_gt(max(abs(classes$evolution$genetic - merged$evolution$genetic)), 1e-6)
})

test_that("a lottery keeps one step per generation, with one trait or several", {
  expect_error(
    simulate_metacommunity(
      lmv$ls, lmv$niche, lmv$alpha, n_steps = 2, initial = lmv$start, env = lmv$env,
      evolution = evolution_control(genetic_var = lmv$G, steps_per_generation = 2),
      recruitment = "lottery", microsites = 60),
    "keep `steps_per_generation = 1`")
  expect_error(
    simulate_metacommunity(
      lmv$ls, lmv$niche$axis1, lmv$alpha, n_steps = 2, initial = lmv$start,
      evolution = evolution_control(genetic_var = 0.5, steps_per_generation = 2),
      recruitment = "lottery", microsites = 60),
    "keep `steps_per_generation = 1`")
  # the dynamics of the genetic variance stay unavailable with several traits
  expect_error(
    simulate_metacommunity(
      lmv$ls, lmv$niche, lmv$alpha, n_steps = 2, initial = lmv$start, env = lmv$env,
      evolution = evolution_control(genetic_var = lmv$G, mutation_var = 0.01),
      recruitment = "lottery", microsites = 60),
    "`mutation_var` is not yet available with several traits")
})
