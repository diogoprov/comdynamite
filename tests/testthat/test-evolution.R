# rOpenSci statistical standards tested in this file (see the srr tags in R/)
#' @srrstats {G5.3} Tested in this file, as described in R/srr-stats-general.R.
NULL

start <- function(n, m) matrix(n, m, 1, dimnames = list(NULL, "sp1"))
evo_traits <- function(optimum = 0, sigma = 1e6, r_max = 5) {
  data.frame(optimum = optimum, sigma = sigma, r_max = r_max, row.names = "sp1")
}

test_that("without genetic variance, evolution leaves abundances as they were", {
  set.seed(1)
  ls <- landscape_implicit(15)
  tr <- ape::rcoal(6)
  traits <- species_traits(tr)
  a <- competition_matrix(tr, "phylo")
  set.seed(2)
  s0 <- simulate_metacommunity(ls, traits, a, n_steps = 150, extirpation = 0.01)
  for (nu in c(Inf, 1)) {
    set.seed(2)
    s1 <- simulate_metacommunity(ls, traits, a, n_steps = 150, extirpation = 0.01,
                                 evolution = evolution_control(0, ne_ratio = nu))
    expect_identical(s1$abundance, s0$abundance)
    present <- s1$abundance > 0
    expect_identical(s1$evolution$genetic[present],
                     matrix(traits$optimum, 15, 6, byrow = TRUE)[present])
    expect_true(all(is.na(s1$evolution$genetic[!present])))
  }
})

test_that("drift alone accumulates G times the sum of 1 / Ne (Lande 1976)", {
  set.seed(3)
  m <- 1000
  ev <- evolution_control(genetic_var = 1, ne_ratio = 0.5, founder = FALSE,
                          env = rep(0, m), traits = evo_traits())
  steps <- 40
  out <- mc_dynamics(matrix(5, m, 1), matrix(0.05), dispersal = 0, n_steps = steps,
                     seed_steps = numeric(0), initial = start(80L, m),
                     record_steps = seq_len(steps), evolution = ev)
  n <- out$history[, 1, ]
  ok <- apply(n > 0, 1, all)
  expected <- mean(rowSums(1 / (0.5 * n[ok, ])))
  expect_equal(var(out$evolution$genetic[ok, 1]), expected, tolerance = 0.15)
})

test_that("two populations reach the divergence of migration-selection balance", {
  set.seed(4)
  env <- c(0, 10)
  a <- 4 / (10^2 + 4)
  p <- 0.05
  ev <- evolution_control(genetic_var = 4, ne_ratio = Inf, env = env,
                          traits = evo_traits(optimum = 5, sigma = 10))
  out <- mc_dynamics(matrix(5, 2, 1), matrix(0.001), dispersal = p, n_steps = 1500,
                     seed_steps = numeric(0), initial = start(4000L, 2), evolution = ev)
  d <- unname(diff(out$evolution$genetic[, 1]))
  expected <- (1 - 2 * p) * a * diff(env) / (1 - (1 - 2 * p) * (1 - a))
  expect_equal(d, expected, tolerance = 0.05)
})

test_that("full plasticity around the optimum removes selection on the genetic mean", {
  set.seed(5)
  ev <- evolution_control(genetic_var = 4, ne_ratio = Inf, plasticity = 1, env = c(0, 10),
                          traits = evo_traits(optimum = 5, sigma = 3))
  out <- mc_dynamics(matrix(5, 2, 1), matrix(0.01), dispersal = 0.01, n_steps = 200,
                     seed_steps = numeric(0), initial = start(100L, 2), evolution = ev)
  expect_equal(out$evolution$genetic[, 1], c(site1 = 5, site2 = 5))
  expect_identical(unname(out$evolution$plastic[, 1]), c(-5, 5))
})

test_that("founder sampling makes new populations differ from their source", {
  m <- 200
  run <- function(founder) {
    set.seed(6)
    ev <- evolution_control(genetic_var = 1, ne_ratio = Inf, founder = founder,
                            env = rep(0, m), traits = evo_traits())
    mc_dynamics(matrix(5, m, 1), matrix(0.05), dispersal = 0.001, n_steps = 50,
                seed_steps = 1, seed_mean = 0.5, extirpation = 0.05, evolution = ev)
  }
  without <- run(FALSE)$evolution$genetic[, 1]
  with <- run(TRUE)$evolution$genetic[, 1]
  expect_identical(unique(stats::na.omit(without)), 0)
  expect_gt(stats::sd(with, na.rm = TRUE), 0.05)
})

test_that("steps per generation slow the response", {
  run <- function(per) {
    set.seed(7)
    ev <- evolution_control(genetic_var = 4, ne_ratio = Inf, steps_per_generation = per,
                            founder = FALSE,
                            env = 10, traits = evo_traits(optimum = 0, sigma = 10))
    mc_dynamics(matrix(5, 1, 1), matrix(0.01), dispersal = 0, n_steps = 10,
                seed_steps = numeric(0), initial = start(100L, 1),
                evolution = ev)$evolution$genetic[1, 1]
  }
  a <- 4 / 104
  expect_equal(run(1), 10 * (1 - (1 - a)^10))
  expect_equal(run(2), 10 * (1 - (1 - a / 2)^10))
})

test_that("evolution is recorded and checked", {
  set.seed(8)
  ls <- landscape_grid(4)
  tr <- ape::rcoal(4)
  traits <- species_traits(tr)
  a <- competition_matrix(tr, "phylo")
  sim <- simulate_metacommunity(ls, traits, a, n_steps = 60, record_steps = c(30, 60),
                                evolution = evolution_control(1))
  expect_identical(dim(sim$evolution$history), c(16L, 4L, 2L))
  expect_identical(sim$evolution$history[, , 2], sim$evolution$genetic)
  expect_s3_class(sim$evolution$settings, "mc_evolution")
  expect_output(print(evolution_control(1)), "mc_evolution")
  expect_error(evolution_control(), "genetic_var")
  expect_error(evolution_control(1, steps_per_generation = 0.5))
  expect_error(simulate_metacommunity(ls, traits, a, n_steps = 5, evolution = list(1)),
               "evolution_control")
  # several axes: one trait per axis, with G = diag(1)
  two <- simulate_metacommunity(ls, list(traits, traits), a, n_steps = 5,
                                env = cbind(ls$env, ls$env), evolution = evolution_control(1))
  expect_identical(dim(two$evolution$genetic), c(16L, 4L, 2L))
  expect_error(mc_dynamics(matrix(5, 2, 1), matrix(0.05), 0, n_steps = 5,
                           evolution = evolution_control(1)), "env")
})

test_that("founders from divergent sources carry the variance among them", {
  em <- matrix(c(1, 1, 0))
  z <- matrix(c(0, 10, NA))
  mean_in <- immigrant_mean(em, z, NULL, z)
  between <- immigrant_mean(em, z^2, NULL, z^2) - mean_in^2
  expect_identical(mean_in[3], 5)
  expect_identical(between[3], 25)
})

test_that("evolution follows env_time and checks its settings", {
  set.seed(9)
  ls <- landscape_implicit(5)
  tr <- ape::rcoal(3)
  traits <- species_traits(tr)
  a <- competition_matrix(tr, "phylo")
  env_time <- matrix(rep(seq(0, 50, length.out = 40), each = 5), 5, 40)
  sim <- simulate_metacommunity(ls, traits, a, n_steps = 40, env_time = env_time,
                                evolution = evolution_control(1, plasticity = 1))
  present <- sim$abundance > 0
  expect_equal(sim$evolution$plastic[present],
               (50 - mean(env_time[, 1])) * rep(1, sum(present)))
  ev <- function(...) evolution_control(1, ...)
  r <- matrix(5, 2, 1)
  expect_error(mc_dynamics(r, matrix(0.05), 0, n_steps = 2, evolution = list(1)),
               "evolution_control")
  expect_error(mc_dynamics(r, matrix(0.05), 0, n_steps = 2,
                           evolution = ev(env = 1:3, traits = evo_traits())), "one value per site")
  expect_error(mc_dynamics(r, matrix(0.05), 0, n_steps = 2,
                           evolution = ev(env = 1:2, traits = rbind(evo_traits(), evo_traits()))),
               "one row per species")
  expect_error(mc_dynamics(r, matrix(0.05), 0, n_steps = 2,
                           evolution = evolution_control(c(1, 2), env = 1:2,
                                                         traits = evo_traits())),
               "one value or one per species")
})

test_that("simulate_metacommunity() checks alpha and dispersal", {
  ls <- landscape_implicit(3)
  tr <- ape::rcoal(2)
  traits <- species_traits(tr)
  expect_error(simulate_metacommunity(ls, traits, diag(3), n_steps = 2), "one row and one column")
  a <- diag(2)
  dimnames(a) <- list(c("x", "y"), c("x", "y"))
  expect_error(simulate_metacommunity(ls, traits, a, n_steps = 2), "names of species")
  expect_error(mc_dynamics(matrix(5, 1, 1), matrix(0.05), dispersal = 0.1, n_steps = 2),
               "at least two sites")
})

test_that("immigrant_selection filters maladapted immigrants source by source", {
  xy <- expand.grid(x = 0:4, y = 0:3)
  env <- rep(c(40, 60), 10)
  ls <- landscape_points(xy, env, disp_scale = 1)
  tr <- data.frame(optimum = c(40, 60), sigma = 5, r_max = 5, row.names = c("sp1", "sp2"))
  init <- cbind(sp1 = (env == 40) * 100L, sp2 = (env == 60) * 100L)
  run <- function(sel) {
    set.seed(4)
    simulate_metacommunity(ls, tr, matrix(0.04, 2, 2), dispersal = 0.2, n_steps = 30,
                           seed_steps = integer(0), initial = init,
                           evolution = evolution_control(genetic_var = 1, ne_ratio = Inf,
                                                         immigrant_selection = sel))
  }
  plain <- run(FALSE)
  filtered <- run(TRUE)
  # maladapted immigrants are mostly filtered: fewer individuals of each species in the
  # patch type of the other, and their populations closer to the local environment
  wrong <- function(s) sum(s$abundance[env == 60, "sp1"]) + sum(s$abundance[env == 40, "sp2"])
  expect_lt(wrong(filtered), wrong(plain))
  # the helper weights each source by its fitness in the destination
  disp <- matrix(c(0, 1, 1, 0), 2)
  sel <- immigrants_selected(matrix(c(10, 0), 2, 1), matrix(c(40, 0), 2, 1),
                             matrix(c(40, 0), 2, 1), c(40, 60), 25, disp)
  expect_equal(sel$lambda[2, 1], 10 * exp(-400 / 50))
  expect_identical(sel$mean[2, 1], 40)
  # a species without emigrants sends no one and keeps its own mean
  none <- immigrants_selected(matrix(0, 2, 1), matrix(c(40, 45), 2, 1), matrix(c(40, 45), 2, 1),
                              c(40, 60), 25, disp)
  expect_identical(none$lambda, matrix(0, 2, 1))
  expect_identical(none$mean, matrix(c(40, 45), 2, 1))
  expect_error(evolution_control(1, immigrant_selection = NA))
  expect_error(simulate_metacommunity(landscape_implicit(5), tr, matrix(0.04, 2, 2),
                                      n_steps = 5,
                                      evolution = evolution_control(1, immigrant_selection = TRUE)),
               "spatially explicit")
})

test_that("mutation_var gives each population a genetic variance with mutation-drift dynamics", {
  ls <- landscape_points(expand.grid(x = 1:3, y = 1:2), rep(50, 6), disp_scale = 1)
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  a <- matrix(0.01, dimnames = list("sp1", "sp1"))
  init <- cbind(sp1 = rep(400L, 6))
  run <- function(vm, g = 10, n_steps = 300, nu = 0.5) {
    set.seed(5)
    simulate_metacommunity(ls, tr, a, dispersal = 0, n_steps = n_steps,
                           seed_steps = integer(0), initial = init,
                           evolution = evolution_control(genetic_var = g, ne_ratio = nu,
                                                         mutation_var = vm))
  }
  # equilibrium 2 Ne Vm: Ne = 0.5 x N (N about 395), so Vm = 0.025 keeps G near 10
  eq <- run(0.025, n_steps = 1000)
  expect_equal(mean(eq$evolution$genetic_variance), 0.025 * mean(eq$abundance), tolerance = 0.1)
  # no mutation: the variance decays by about 1 / (2 Ne) per generation
  dec <- run(0, n_steps = 100)
  expected <- 10 * (1 - 1 / mean(dec$abundance))^100
  expect_equal(mean(dec$evolution$genetic_variance), expected, tolerance = 0.03)
  # constant G has no genetic_variance
  expect_null(run(NULL)$evolution$genetic_variance)
  expect_error(evolution_control(1, mutation_var = -1), "mutation_var")
  expect_error(evolution_control(1, ne_ratio = Inf, mutation_var = 0.1), "finite")
  # founders: a population founded by few immigrants starts with less variance
  xy <- expand.grid(x = 0:3, y = 0:1)
  ls2 <- landscape_points(xy, rep(50, 8), disp_scale = 0.5)
  init2 <- cbind(sp1 = c(400L, rep(0L, 7)))
  set.seed(6)
  sim <- simulate_metacommunity(ls2, tr, a, dispersal = 0.01, n_steps = 40,
                                seed_steps = integer(0), initial = init2,
                                evolution = evolution_control(genetic_var = 10, ne_ratio = 0.5,
                                                              mutation_var = 0.025,
                                                              immigrant_selection = TRUE))
  v <- sim$evolution$genetic_variance
  expect_true(any(v[-1] < v[1], na.rm = TRUE))
  # growth with one variance per population matches the vector version
  p <- matrix(c(40, 55), 2, 1)
  expect_identical(evolution_growth_cells(p, c(50, 50), 20, 5, matrix(3, 2, 1)),
                   evolution_growth(p, c(50, 50), 20, 5, 3))
})

test_that("mutation_var works with seeding and with gene flow without immigrant selection", {
  ls <- landscape_points(expand.grid(x = 1:4, y = 1:3), rep(c(40, 60), 6), disp_scale = 1)
  tr <- data.frame(optimum = c(45, 55), sigma = 20, r_max = 5, row.names = c("sp1", "sp2"))
  set.seed(7)
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, 2, 2), dispersal = 0.05, n_steps = 150,
                                evolution = evolution_control(genetic_var = 10, ne_ratio = 0.5,
                                                              mutation_var = 0.025))
  v <- sim$evolution$genetic_variance
  present <- sim$abundance > 0
  expect_true(any(present))
  expect_true(all(is.finite(v[present]) & v[present] > 0))
  expect_true(all(is.na(v[!present])))
})

test_that("variance_selection erodes the variance to the mutation-selection-drift balance", {
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp")
  ls <- landscape_points(cbind(c(0, 10), c(0, 0)), env = c(50, 50), disp_scale = 1)
  init <- matrix(400L, 2, 1, dimnames = list(NULL, "sp"))
  set.seed(2)
  ev <- evolution_control(genetic_var = 0, env_var = 4, ne_ratio = 0.5, mutation_var = 0.5,
                          variance_selection = TRUE)
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, 1, 1, dimnames = list("sp", "sp")),
                                dispersal = 0, n_steps = 2000, seed_steps = integer(0),
                                initial = init, evolution = ev)
  n <- sim$abundance[, 1]
  # equilibrium of G / (2 Ne) + G^2 / (sigma^2 + G + VE) = Vm with Ne = N / 2
  g_eq <- vapply(n, function(N) {
    stats::uniroot(function(G) G / N + G^2 / (404 + G) - 0.5, c(0, 500))$root
  }, numeric(1))
  expect_equal(unname(sim$evolution$genetic_variance[, 1]), unname(g_eq), tolerance = 0.02)
  expect_error(evolution_control(genetic_var = 1, variance_selection = TRUE), "mutation_var")
  expect_error(evolution_control(genetic_var = 1, mutation_var = 1, ne_ratio = 0.5,
                                 variance_selection = NA), "TRUE or FALSE")
})

test_that("variance_selection = 'sexual' keeps the Bulmer reduction as transient disequilibrium", {
  skip_on_cran() # slow
  ev <- list(vm = 0, nu = Inf)
  g <- matrix(10)
  # without selection (infinite width), the disequilibrium halves each generation
  up <- variance_update_sexual(g, matrix(-4), matrix(100), matrix(Inf), ev, 1, 1)
  expect_identical(up$d, matrix(-2))
  expect_identical(up$g, matrix(12))
  # half a generation: 2^(-1/2) of it is left
  up <- variance_update_sexual(g, matrix(-4), matrix(100), matrix(Inf), ev, 1, 0.5)
  expect_equal(up$d, matrix(-4 / sqrt(2)))
  # without drift or mutation, d settles at -G^2 / width, G = genic + d
  st <- list(g = matrix(10), d = matrix(0))
  for (i in 1:200) st <- variance_update_sexual(st$g, st$d, matrix(100), 20 + st$g, ev, 1, 1)
  expect_equal(st$d, -st$g^2 / (20 + st$g), tolerance = 1e-8)
  expect_equal(st$g - st$d, matrix(10), tolerance = 1e-8)
  # the disequilibrium never takes more than the genic variance
  up <- variance_update_sexual(matrix(1), matrix(0), matrix(100), matrix(1e-3), ev, 1, 1)
  expect_gte(up$g[1], 0)
  # in the engine: the variance settles at the mutation-selection-drift balance with a
  # transient reduction, far above the clonal one
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp")
  ls <- landscape_points(cbind(c(0, 10), c(0, 0)), env = c(50, 50), disp_scale = 1)
  init <- matrix(400L, 2, 1, dimnames = list(NULL, "sp"))
  run <- function(vs) {
    set.seed(2)
    ev <- evolution_control(genetic_var = 0, env_var = 4, ne_ratio = 0.5, mutation_var = 0.5,
                            variance_selection = vs)
    simulate_metacommunity(ls, tr, matrix(0.01, 1, 1, dimnames = list("sp", "sp")),
                           dispersal = 0, n_steps = 2000, seed_steps = integer(0),
                           initial = init, evolution = ev)
  }
  sex <- run("sexual")
  g_sex <- sex$evolution$genetic_variance[, 1]
  d_sex <- sex$evolution$linkage_disequilibrium[, 1]
  keep <- 1 - 1 / sex$abundance[, 1]
  # d at its balance given G: d (1 - keep / 2) = -G^2 / (2 (sigma^2 + G + VE))
  expect_equal(d_sex, -g_sex^2 / ((404 + g_sex) * (2 - keep)), tolerance = 0.01)
  # the genic variance approaches 2 Ne Vm = N Vm
  expect_equal(unname(g_sex - d_sex), 0.5 * unname(sex$abundance[, 1]), tolerance = 0.1)
  expect_true(all(g_sex > 5 * run("clonal")$evolution$genetic_variance[, 1]))
  # "clonal" is TRUE, and only "sexual" returns the disequilibrium
  expect_identical(run("clonal")$evolution$genetic_variance, run(TRUE)$evolution$genetic_variance)
  expect_null(run(TRUE)$evolution$linkage_disequilibrium)
  expect_error(evolution_control(genetic_var = 1, mutation_var = 1, ne_ratio = 0.5,
                                 variance_selection = "both"), "TRUE or FALSE")
  expect_error(evolution_control(genetic_var = 1, variance_selection = "sexual"), "mutation_var")
})

test_that("variance_selection = 'sexual' with gene flow, seeds, founders and a lottery", {
  ls <- landscape_points(expand.grid(x = 1:4, y = 1:3), rep(c(40, 60), 6), disp_scale = 1)
  tr <- data.frame(optimum = c(45, 55), sigma = 20, r_max = 5, row.names = c("sp1", "sp2"))
  ev <- evolution_control(genetic_var = 10, ne_ratio = 0.5, mutation_var = 0.025,
                          variance_selection = "sexual")
  check <- function(sim) {
    v <- sim$evolution$genetic_variance
    d <- sim$evolution$linkage_disequilibrium
    present <- sim$abundance > 0
    expect_true(any(present))
    expect_true(all(is.finite(d[present]) & d[present] <= 0 & v[present] >= 0))
    expect_true(all(is.na(d[!present])))
    expect_true(any(d[present] < 0))
  }
  set.seed(7)
  check(simulate_metacommunity(ls, tr, matrix(0.01, 2, 2), dispersal = 0.05, n_steps = 150,
                               evolution = ev))
  set.seed(8)
  ev_imm <- evolution_control(genetic_var = 10, ne_ratio = 0.5, mutation_var = 0.025,
                              variance_selection = "sexual", immigrant_selection = TRUE)
  check(simulate_metacommunity(ls, tr, matrix(0.01, 2, 2), dispersal = 0.05, n_steps = 150,
                               evolution = ev_imm, immigration = "poisson"))
  set.seed(9)
  check(simulate_metacommunity(ls, tr, matrix(0.01, 2, 2), dispersal = 0.05, n_steps = 60,
                               evolution = ev, recruitment = "lottery", microsites = 200,
                               mortality = 0.2))
  set.seed(10)
  check(simulate_metacommunity(ls, tr, matrix(0.01, 2, 2), dispersal = 0.05, n_steps = 60,
                               evolution = ev, recruitment = "lottery", microsites = 200))
})

test_that("evolution under lottery recruitment: adaptation, drift on recruits and variance", {
  skip_on_cran() # slow
  tr <- data.frame(optimum = 40, sigma = 20, r_max = 5, row.names = "sp")
  ls <- landscape_points(cbind(c(0, 10), c(0, 0)), env = c(60, 60), disp_scale = 1)
  init <- matrix(400L, 2, 1, dimnames = list(NULL, "sp"))
  set.seed(4)
  ev <- evolution_control(genetic_var = 100, env_var = 4, ne_ratio = 0.5)
  disc <- simulate_metacommunity(ls, tr, matrix(0.01, 1, 1, dimnames = list("sp", "sp")),
                                 dispersal = 0.01, n_steps = 30, seed_steps = integer(0),
                                 initial = init, evolution = ev, recruitment = "lottery",
                                 microsites = 400)
  over <- simulate_metacommunity(ls, tr, matrix(0.01, 1, 1, dimnames = list("sp", "sp")),
                                 dispersal = 0.01, n_steps = 30, seed_steps = integer(0),
                                 initial = init, evolution = ev, recruitment = "lottery",
                                 microsites = 400, mortality = 0.1)
  # 30 generations close the mismatch of 20 almost fully; 3 generations (30 steps at
  # mortality 0.1) close about a fifth of it per generation
  expect_true(all(disc$evolution$genetic[, 1] > 57))
  expect_true(all(over$evolution$genetic[, 1] > 45 & over$evolution$genetic[, 1] < 55))
  # mutation-drift variance from zero: with mortality 0.1 drift is close to a Moran model,
  # with a loss of about 1 / (Ne) per generation, so the variance approaches Vm Ne = 100
  ev <- evolution_control(genetic_var = 0, env_var = 4, ne_ratio = 0.5, mutation_var = 0.5)
  sim <- simulate_metacommunity(landscape_points(cbind(c(0, 10), c(0, 0)), env = c(40, 40),
                                                 disp_scale = 1), tr,
                                matrix(0.01, 1, 1, dimnames = list("sp", "sp")), dispersal = 0,
                                n_steps = 4000, seed_steps = integer(0), initial = init,
                                evolution = ev, recruitment = "lottery", microsites = 400,
                                mortality = 0.1)
  expect_equal(unname(sim$evolution$genetic_variance[, 1]), rep(100 * (1 - exp(-2)), 2),
               tolerance = 0.05)
  expect_error(simulate_metacommunity(ls, list(a = tr, b = tr), matrix(0.01, 1, 1,
                                                                      dimnames = list("sp", "sp")),
                                      env = cbind(a = c(60, 60), b = c(60, 60)),
                                      evolution = evolution_control(genetic_var = diag(2),
                                                                    mutation_var = 0.1),
                                      recruitment = "lottery", microsites = 10), "several traits")
})

test_that("lottery founders carry the variance of their source with mutation_var", {
  tr <- data.frame(optimum = 40, sigma = 20, r_max = 5, row.names = "sp")
  ls <- landscape_points(cbind(c(0, 10), c(0, 0)), env = c(40, 40), disp_scale = 1)
  init <- matrix(c(400L, 0L), 2, 1, dimnames = list(NULL, "sp"))
  ev <- evolution_control(genetic_var = 100, env_var = 4, ne_ratio = 0.5, mutation_var = 0.25)
  set.seed(7)
  sim <- simulate_metacommunity(ls, tr, matrix(0.01, 1, 1, dimnames = list("sp", "sp")),
                                dispersal = 0.05, n_steps = 20, seed_steps = integer(0),
                                initial = init, evolution = ev, recruitment = "lottery",
                                microsites = 400)
  # the empty site is founded by recruits, which bring a variance close to the source's
  expect_gt(sim$abundance[2, 1], 0)
  expect_true(all(is.finite(sim$evolution$genetic_variance[, 1])))
  expect_gt(sim$evolution$genetic_variance[2, 1], 20)
})

test_that("evolution_state() needs an object from evolution_control()", {
  expect_error(evolution_state(list(), 2, 2, c("a", "b")),
               "`evolution` is not an object from `evolution_control\\(\\)`")
})

test_that("a run with evolution that starts empty and gets no seeds stays empty", {
  land <- landscape_implicit(3)
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 3, row.names = c("a", "b"))
  empty <- matrix(0, 3, 2, dimnames = list(NULL, c("a", "b")))
  for (several in c(FALSE, TRUE)) {
    sim <- simulate_metacommunity(
      land, if (several) list(x = traits, y = traits) else traits, diag(0.05, 2), n_steps = 20,
      seed_steps = numeric(0), initial = empty, record_steps = c(1, 20),
      env = if (several) data.frame(x = land$env, y = land$env),
      evolution = evolution_control(genetic_var = if (several) diag(4, 2) else 4))
    expect_true(all(sim$history == 0))
    expect_true(all(is.na(sim$evolution$growth_history)))
    expect_false(anyDuplicated(names(sim)) > 0)
  }
})
