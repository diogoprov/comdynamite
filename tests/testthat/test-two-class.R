# `immigrant_selection = "two_class"` of evolution_control(): residents and immigrants kept as
# two classes from gene flow to the next selection step. All data are simulated.

# three sites and two species, with drift; one trait or two
tc_run <- function(several, sel, dispersal = 0.1, ...) {
  ls <- landscape_points(cbind(c(0, 1, 2), c(0, 0, 1)), c(1.5, -1.5, 0.5), disp_scale = 0.8)
  sp <- c("sp1", "sp2")
  one <- function(optimum, sigma, r_max) {
    data.frame(optimum = optimum, sigma = sigma, r_max = r_max, row.names = sp)
  }
  alpha <- matrix(c(0.004, 0.002, 0.002, 0.004), 2, 2, dimnames = list(sp, sp))
  start <- matrix(c(300L, 200L, 250L, 150L, 300L, 200L), 3, 2, dimnames = list(NULL, sp))
  set.seed(42)
  if (several) {
    env <- data.frame(axis1 = c(1.5, -1.5, 0.5), axis2 = c(1, -1, 0))
    simulate_metacommunity(
      ls, list(axis1 = one(c(0.5, -0.5), 2, 5), axis2 = one(c(0, 0), 3, 1)), alpha,
      dispersal = dispersal, n_steps = 30, seed_steps = integer(0), initial = start,
      record_steps = c(10, 30), env = env,
      evolution = evolution_control(genetic_var = matrix(c(1, 0.4, 0.4, 0.8), 2),
                                    env_var = matrix(c(0.6, -0.3, -0.3, 1.2), 2),
                                    plasticity = c(0.3, 0.1), immigrant_selection = sel), ...)
  } else {
    simulate_metacommunity(
      ls, one(c(0.5, -0.5), 1.5, 5), alpha, dispersal = dispersal, n_steps = 30,
      seed_steps = integer(0), initial = start, record_steps = c(10, 30),
      evolution = evolution_control(genetic_var = 0.5, env_var = 0.2, plasticity = 0.2,
                                    immigrant_selection = sel), ...)
  }
}

# the evolutionary output without the settings, which differ in `immigrant_selection`
tc_evolved <- function(sim) sim$evolution[names(sim$evolution) != "settings"]

# the total abundance, the genetic means at the last step and the sum of the recorded means;
# the stored values have 15 significant digits, and the comparison allows 1e-10 because the
# last digit differs between platforms (libm), while the abundances, which are counts, and
# any change of the random stream would differ far more
tc_values <- function(sim) {
  c(sum(sim$abundance), as.vector(sim$evolution$genetic),
    sum(sim$evolution$history, na.rm = TRUE))
}
tc_expect <- function(got, want) expect_equal(got, as.numeric(want), tolerance = 1e-10)

test_that("immigrant_selection FALSE and TRUE give the results of before \"two_class\"", {
  # criterion T0 of data-raw/validation_two_class.R: values from the package before the
  # option (b833ccf4, whose R code is that of main at f411ef90)
  tc_expect(tc_values(tc_run(FALSE, FALSE)),
                   c("3034", "0.677330446744366", "-0.270858597011409", "0.288278617529861",
                     "0.674343252740451", "-0.314208287029785", "0.303584293157765",
                     "2.54284522786173"))
  tc_expect(tc_values(tc_run(FALSE, TRUE)),
                   c("2973", "0.928753513878304", "-0.754730082200476", "0.28103998226822",
                     "0.849453549252642", "-0.719431546457754", "0.296120417208249",
                     "1.84401741751607"))
  tc_expect(tc_values(tc_run(TRUE, FALSE)),
                   c("2779", "0.582789744103624", "-0.312411078776382", "0.260158131858457",
                     "0.700620618646351", "-0.277763549489523", "0.277155867137442",
                     "0.240576226352444", "-0.309233925637721", "-0.0267774725606062",
                     "0.454028650787253", "-0.158869011981939", "0.130342967590321",
                     "3.04366807538564"))
  tc_expect(tc_values(tc_run(TRUE, TRUE)),
                   c("2659", "0.974671818532613", "-0.463453420183939", "0.322937701637586",
                     "0.820340029666653", "-0.523553631575976", "0.278875046302919",
                     "0.49025048499888", "-0.578866436770625", "-0.0401950031109024",
                     "0.690112790538963", "-0.230165845357366", "0.0732299916407678",
                     "3.0978530989136"))
})

test_that("\"two_class\" is the default without immigrants, and differs with them", {
  for (several in c(FALSE, TRUE)) {
    plain <- tc_run(several, FALSE, dispersal = 0)
    two <- tc_run(several, "two_class", dispersal = 0)
    expect_identical(two$abundance, plain$abundance)
    expect_identical(tc_evolved(two), tc_evolved(plain))
    # with immigrants the classes are selected apart
    expect_false(identical(tc_run(several, "two_class")$evolution$genetic,
                           tc_run(several, FALSE)$evolution$genetic))
  }
  plain <- tc_run(FALSE, FALSE, dispersal = 0, recruitment = "lottery", microsites = 600)
  two <- tc_run(FALSE, "two_class", dispersal = 0, recruitment = "lottery", microsites = 600)
  expect_identical(two$abundance, plain$abundance)
  expect_identical(tc_evolved(two), tc_evolved(plain))
})

test_that("\"two_class\" settles at the divergence of the two-class recursion", {
  # two sites with optima D apart, W = sigma^2 + P = 1, K = G / W; a lottery with many
  # microsites holds demography constant and ne_ratio = Inf removes drift
  K <- 0.2
  m <- 0.1
  D <- 2
  e <- c(D / 2, -D / 2)
  a <- c(0, 0)
  for (i in 1:2000) {
    new <- a
    for (s in 1:2) {
      o <- 3 - s
      w_res <- (1 - m) * exp(-(e[s] - a[s])^2 / 2)
      w_imm <- m * exp(-(e[s] - a[o])^2 / 2)
      new[s] <- (w_res * (a[s] + K * (e[s] - a[s])) + w_imm * (a[o] + K * (e[s] - a[o]))) /
        (w_res + w_imm)
    }
    a <- new
  }
  # the adults after dispersal, the state that the engine records
  expected <- (1 - 2 * m) * (a[1] - a[2])
  ls <- landscape_points(cbind(c(0, 1), c(0, 0)), e, disp_scale = 0.5)
  tr <- data.frame(optimum = 0, sigma = sqrt(1 - 2 * K), r_max = 50, row.names = "sp1")
  run <- function(sel, recruitment = "lottery", microsites = 1e5) {
    set.seed(1)
    sim <- simulate_metacommunity(
      ls, tr, matrix(0.002, 1, 1, dimnames = list("sp1", "sp1")), dispersal = m, n_steps = 120,
      seed_steps = integer(0), initial = matrix(2000, 2, 1, dimnames = list(NULL, "sp1")),
      record_steps = 81:120, recruitment = recruitment, microsites = microsites,
      evolution = evolution_control(genetic_var = K, env_var = K, ne_ratio = Inf,
                                    immigrant_selection = sel))
    h <- sim$evolution$history
    mean(h[1, 1, ] - h[2, 1, ])
  }
  expect_equal(run("two_class"), expected, tolerance = 0.02)
  # the merged default settles well below
  expect_lt(run(FALSE), 0.8 * expected)
  # and so does the default demography, whose populations stay of similar size
  expect_equal(run("two_class", "beverton_holt", NULL), expected, tolerance = 0.02)
})

test_that("\"two_class\" runs with implicit landscapes, any immigration and seeds", {
  ls <- landscape_implicit(4)
  tr <- data.frame(optimum = c(40, 60), sigma = 10, r_max = 5, row.names = c("sp1", "sp2"))
  a <- matrix(0.02, 2, 2, dimnames = list(rownames(tr), rownames(tr)))
  ev <- evolution_control(genetic_var = 4, immigrant_selection = "two_class")
  set.seed(3)
  sim <- simulate_metacommunity(ls, tr, a, dispersal = 0.1, n_steps = 30, evolution = ev)
  expect_s3_class(sim, "mc_sim")
  expect_true(all(is.finite(sim$evolution$genetic[sim$abundance > 0])))
  grid <- landscape_grid(3, disp_scale = 1)
  set.seed(3)
  sim <- simulate_metacommunity(grid, tr, a, dispersal = 0.1, n_steps = 30, evolution = ev,
                                immigration = "multinomial")
  expect_true(all(is.finite(sim$evolution$genetic[sim$abundance > 0])))
  # with the dynamics of the genetic variance
  set.seed(3)
  sim <- simulate_metacommunity(
    grid, tr, a, dispersal = 0.1, n_steps = 30,
    evolution = evolution_control(genetic_var = 4, mutation_var = 0.01,
                                  variance_selection = "sexual",
                                  immigrant_selection = "two_class"))
  expect_true(all(is.finite(sim$evolution$genetic[sim$abundance > 0])))
  # generations of several steps, and a lottery with adults that survive and seeds
  set.seed(3)
  sim <- simulate_metacommunity(
    grid, tr, a, dispersal = 0.1, n_steps = 30,
    evolution = evolution_control(genetic_var = 4, steps_per_generation = 2,
                                  immigrant_selection = "two_class"))
  expect_true(all(is.finite(sim$evolution$genetic[sim$abundance > 0])))
  set.seed(3)
  sim <- simulate_metacommunity(grid, tr, a, dispersal = 0.1, n_steps = 30, evolution = ev,
                                recruitment = "lottery", microsites = 200, mortality = 0.5,
                                seed_steps = 1:10)
  expect_true(all(is.finite(sim$evolution$genetic[sim$abundance > 0])))
  expect_true(all(sim$abundance >= 0))
  expect_output(print(ev), "mc_evolution")
})

test_that("\"two_class\" is checked and refused where it has no place", {
  expect_identical(evolution_control(1, immigrant_selection = "two_class")$immigrant_selection,
                   "two_class")
  for (bad in list("yes", NA, c(TRUE, FALSE), 1, c("two_class", "two_class"), NULL)) {
    expect_error(evolution_control(1, immigrant_selection = bad),
                 "`immigrant_selection` must be TRUE, FALSE or \"two_class\"")
  }
  expect_error(evolution_control(loci = list(n = 10, effect = 5, mutation = 1e-4),
                                 immigrant_selection = "two_class"),
               "`loci` cannot go with `immigrant_selection")
  # with `trophic`, "two_class" runs (test-trophic-evolution-mv.R)
  sp <- c("R", "N")
  attack <- matrix(c(0, 5, 0, 0), 2, 2, dimnames = list(sp, sp))
  expect_no_error(
    mc_dynamics(matrix(1, 1, 2), diag(c(0.01, 0)), dispersal = 0, n_steps = 1,
                seed_steps = numeric(0), species = sp,
                trophic = trophic_control(attack, deterministic = TRUE),
                initial = matrix(c(5, 0.5), 1, 2, dimnames = list(NULL, sp)),
                evolution = evolution_control(
                  genetic_var = 0.1, env = 0, immigrant_selection = "two_class",
                  traits = data.frame(optimum = c(0, 0), sigma = 1, r_max = 1, row.names = sp))))
  ls <- landscape_points(cbind(0:2, 0), env = rep(50, 3), disp_scale = 1)
  anc <- data.frame(optimum = 50, sigma = 20, r_max = 2, row.names = "sp1")
  init <- matrix(20L, 3, 1, dimnames = list(NULL, "sp1"))
  ev <- evolution_control(1, immigrant_selection = "two_class")
  expect_error(simulate_evolving_metacommunity(ls, anc, speciation_control("point", rate = 0.1),
                                               evolution = ev, dispersal = 0.1, n_steps = 2,
                                               initial = init),
               "`immigrant_selection = \"two_class\"` is not available")
  expect_error(simulate_individuals(ls, anc, init, dispersal = 0.1, n_steps = 2,
                                    evolution = ev),
               "`immigrant_selection`")
})

test_that("\"two_class\" with several traits takes seeds into populations with immigrants", {
  ls <- landscape_points(cbind(c(0, 1, 2), c(0, 0, 1)), c(1.5, -1.5, 0.5), disp_scale = 0.8)
  sp <- c("sp1", "sp2")
  one <- function(optimum, sigma, r_max) {
    data.frame(optimum = optimum, sigma = sigma, r_max = r_max, row.names = sp)
  }
  alpha <- matrix(c(0.004, 0.002, 0.002, 0.004), 2, 2, dimnames = list(sp, sp))
  start <- matrix(c(300L, 200L, 250L, 150L, 300L, 200L), 3, 2, dimnames = list(NULL, sp))
  set.seed(5)
  sim <- simulate_metacommunity(
    ls, list(axis1 = one(c(0.5, -0.5), 2, 5), axis2 = one(c(0, 0), 3, 1)), alpha,
    dispersal = 0.1, n_steps = 20, seed_steps = c(5, 10, 15), initial = start,
    env = data.frame(axis1 = c(1.5, -1.5, 0.5), axis2 = c(1, -1, 0)),
    evolution = evolution_control(genetic_var = matrix(c(1, 0.4, 0.4, 0.8), 2),
                                  env_var = matrix(c(0.6, -0.3, -0.3, 1.2), 2),
                                  immigrant_selection = "two_class"))
  expect_true(all(is.finite(sim$evolution$genetic[sim$abundance > 0])))
})
