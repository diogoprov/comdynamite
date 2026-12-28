# a resource R, a prey N whose trait x sets its consumption (g x) and its vulnerability
# (f x^shape), and a predator P, as in Guariento et al. (2026)
te_species <- c("R", "N", "P")

te_attack <- function(g = 5, f = 4) {
  a <- matrix(0, 3, 3, dimnames = list(te_species, te_species))
  a["N", "R"] <- g
  a["P", "N"] <- f
  a
}

te_trait <- function(shape = 2, range = NULL) {
  out <- list(consumption = function(x) x, vulnerability = function(x) x^shape)
  if (!is.null(range)) out$range <- range
  list(N = out)
}

te_evolution <- function(x0, g_var, r_max = 1, m = 1, ...) {
  tr <- data.frame(optimum = c(0, x0, 0), sigma = 1, r_max = c(r_max, 1, 1),
                   row.names = te_species)
  evolution_control(genetic_var = c(0, g_var, 0), ne_ratio = Inf, founder = FALSE,
                    env = rep(0, m), traits = tr, ...)
}

te_run <- function(troph, evo, start = c(5, 0.5, 0.2), n_steps = 1, m = 1, ...) {
  mc_dynamics(matrix(1, m, 3), diag(c(0.01, 0, 0)), dispersal = 0, n_steps = n_steps,
              seed_steps = numeric(0), species = te_species, evolution = evo, trophic = troph,
              initial = matrix(start, m, 3, byrow = TRUE, dimnames = list(NULL, te_species)),
              ...)
}

test_that("without trait_attack, results with evolution and trophic are as before", {
  set.seed(1)
  ls <- landscape_grid(4)
  tr <- ape::rcoal(5)
  traits <- species_traits(tr)
  alpha <- competition_matrix(tr, "phylo")
  sp <- rownames(traits)
  a <- matrix(0, 5, 5, dimnames = list(sp, sp))
  # no consumers: the engine with evolution is the one without `trophic`
  evo <- evolution_control(genetic_var = 0.5, ne_ratio = 1)
  set.seed(3)
  plain <- simulate_metacommunity(ls, traits, alpha, n_steps = 60, evolution = evo)
  set.seed(3)
  zero <- simulate_metacommunity(ls, traits, alpha, n_steps = 60, evolution = evo,
                                 trophic = trophic_control(a))
  expect_identical(zero$abundance, plain$abundance)
  expect_identical(zero$evolution$genetic, plain$evolution$genetic)
  # consumers and no genetic variance: the abundances of `trophic` without evolution
  a[sp[1], sp[2:3]] <- 0.05
  troph <- trophic_control(a, efficiency = 0.5, mortality = 0.5)
  expect_null(troph$trait_attack)
  set.seed(3)
  fed <- simulate_metacommunity(ls, traits, alpha, n_steps = 60, trophic = troph)
  set.seed(3)
  fixed <- simulate_metacommunity(ls, traits, alpha, n_steps = 60, trophic = troph,
                                  evolution = evolution_control(genetic_var = 0))
  expect_identical(fixed$abundance, fed$abundance)
})

test_that("one step with an evolving trait matches a hand calculation", {
  h <- te_attack(0.2, 0.1)
  dt <- 0.1
  troph <- trophic_control(te_attack(), handling = h, efficiency = 0.1,
                           mortality = c(R = 0, N = 0.3, P = 0.2), step_length = dt,
                           deterministic = TRUE, trait_attack = te_trait(2))
  out <- te_run(troph, te_evolution(0.6, 0.05, r_max = 1.5))
  x <- 0.6
  n <- c(R = 5, N = 0.5, P = 0.2)
  # attack rates of this site: g x on the resource and f x^2 on the prey
  a_nr <- 5 * x
  a_pn <- 4 * x^2
  den_n <- 1 + a_nr * 0.2 * n[["R"]]
  den_p <- 1 + a_pn * 0.1 * n[["N"]]
  eaten_r <- a_nr * n[["N"]] / den_n
  eaten_n <- a_pn * n[["P"]] / den_p
  expect_equal(out$abundance[1, "R"],
               1.5 * 5 / (1 + 0.01 * 5) * exp(-eaten_r * dt))
  expect_equal(out$abundance[1, "N"],
               0.5 * exp((0.1 * a_nr * n[["R"]] / den_n - 0.3) * dt) * exp(-eaten_n * dt))
  expect_equal(out$abundance[1, "P"], 0.2 * exp((0.1 * a_pn * n[["N"]] / den_p - 0.2) * dt))
  # gradient of the growth rate of an individual prey with respect to its own trait
  grad <- 0.1 * 5 * n[["R"]] / den_n^2 - 2 * 4 * x * n[["P"]] / den_p
  expect_equal(out$evolution$genetic[1, "N"], x + 0.05 * grad * dt, tolerance = 1e-7)
  expect_identical(out$evolution$genetic[1, c("R", "P")], c(R = 0, P = 0))
  expect_output(print(troph), "evolving trait of: N")
})

test_that("attack rates by site give the same results as one matrix", {
  att <- array(te_attack(), c(3, 3, 2), list(te_species, te_species, NULL))
  args <- list(efficiency = 0.1, mortality = c(0, 0.3, 0.2), step_length = 0.05,
               deterministic = TRUE, trait_attack = te_trait(2), handling = te_attack(0.1, 0.1))
  evo <- te_evolution(0.5, 0.05, r_max = 1.2, m = 2)
  one <- te_run(do.call(trophic_control, c(list(te_attack()), args)), evo, n_steps = 40, m = 2,
                start = c(5, 0.5, 0.2))
  by_site <- te_run(do.call(trophic_control, c(list(att), args)), evo, n_steps = 40, m = 2,
                    start = c(5, 0.5, 0.2))
  expect_equal(by_site$abundance, one$abundance)
  expect_equal(by_site$evolution$genetic, one$evolution$genetic)
  expect_false(isTRUE(all.equal(unname(one$evolution$genetic[1, "N"]), 0.5)))
})

test_that("selection follows the sign of the trade-off and the trait stays in its range", {
  run <- function(shape, x0, g_var = 0.05, range = NULL, n_steps = 300, start = c(5, 0.5, 0.2)) {
    troph <- trophic_control(te_attack(), efficiency = 0.1, mortality = c(0, 0.3, 0.2),
                             step_length = 0.02, deterministic = TRUE, threshold = 0,
                             trait_attack = te_trait(shape, range))
    te_run(troph, te_evolution(x0, g_var, r_max = 1.1), n_steps = n_steps,
           start = start)$evolution$genetic[1, "N"]
  }
  # without predators only consumption counts: the allocation to competition increases
  expect_gt(run(2, 0.5, start = c(5, 0.5, 0)), 0.5)
  # with many predators and few resources, a convex vulnerability selects for defence
  expect_lt(run(2, 0.9, n_steps = 5, start = c(0.5, 0.5, 5)), 0.9)
  # a strong response cannot leave the range
  expect_identical(unname(run(0.5, 0.9, g_var = 50, start = c(5, 0.5, 0))), 1)
  expect_identical(unname(run(2, 0.5, g_var = 50, n_steps = 5, start = c(0.5, 0.5, 5))), 0)
  expect_identical(unname(run(2, 0.5, g_var = 50, range = c(0.2, 0.8), n_steps = 5,
                              start = c(0.5, 0.5, 5))), 0.2)
  # a start outside the range is brought to its limit
  expect_identical(unname(run(2, 1.4, g_var = 0, n_steps = 1)), 1)
})

test_that("consumers are not selected toward the environment", {
  sp <- c("R", "C")
  a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  tr <- data.frame(optimum = c(1, 1), sigma = 1, r_max = c(2, 1), row.names = sp)
  evo <- evolution_control(genetic_var = 0.2, ne_ratio = Inf, founder = FALSE, env = 0,
                           traits = tr)
  out <- mc_dynamics(matrix(1, 1, 2), diag(c(0.01, 0)), dispersal = 0, n_steps = 20,
                     seed_steps = numeric(0), species = sp, evolution = evo,
                     initial = matrix(c(50, 5), 1, dimnames = list(NULL, sp)),
                     trophic = trophic_control(a, efficiency = 0.1, mortality = 0.1,
                                               step_length = 0.1, deterministic = TRUE))
  expect_identical(out$evolution$genetic[1, "C"], 1)
  expect_lt(out$evolution$genetic[1, "R"], 0.5)
})

test_that("a trait without links changes nothing", {
  zero <- te_attack(0, 0)
  evo <- te_evolution(0.4, 0.05, r_max = 1.5)
  with <- te_run(trophic_control(zero, deterministic = TRUE, trait_attack = te_trait(2)), evo,
                 n_steps = 3)
  without <- te_run(trophic_control(zero, deterministic = TRUE), evo, n_steps = 3)
  expect_identical(with$abundance, without$abundance)
  expect_identical(with$evolution$genetic, without$evolution$genetic)
})

test_that("drift and the dynamics of the variance run with trait-dependent rates", {
  troph <- trophic_control(te_attack(0.02, 0.01), efficiency = 0.5, mortality = c(0, 0.1, 0.1),
                           trait_attack = te_trait(2))
  tr <- data.frame(optimum = c(0, 0.5, 0), sigma = 1, r_max = c(3, 1, 1),
                   row.names = te_species)
  evo <- evolution_control(genetic_var = c(0, 0.01, 0), ne_ratio = 1, env = rep(0, 4),
                           traits = tr, mutation_var = 1e-4)
  set.seed(4)
  out <- mc_dynamics(matrix(1, 4, 3), diag(c(0.01, 0, 0)), dispersal = 0.05, n_steps = 30,
                     seed_steps = 1, seed_mean = 20, species = te_species, evolution = evo,
                     trophic = troph)
  x <- out$evolution$genetic[, "N"]
  expect_true(all(x[!is.na(x)] >= 0 & x[!is.na(x)] <= 1))
  expect_gt(stats::var(x, na.rm = TRUE), 0)
  expect_true(all(out$evolution$genetic_variance[, "N"] > 0, na.rm = TRUE))
})

test_that("the inputs of trait_attack and of evolution with trophic are checked", {
  a <- te_attack()
  f <- function(x) x
  expect_error(trophic_control(a, trait_attack = list(f)), "named by species")
  expect_error(trophic_control(a, trait_attack = list(Z = list(consumption = f))),
               "named by species")
  expect_error(trophic_control(a, trait_attack = list(N = list(consumption = 1))),
               "`consumption`, `vulnerability` or both")
  expect_error(trophic_control(a, trait_attack = list(N = list(range = c(0, 1)))),
               "`consumption`, `vulnerability` or both")
  expect_error(trophic_control(a, trait_attack = list(N = list(consumption = f, other = 1))),
               "`consumption`, `vulnerability` or both")
  expect_error(trophic_control(a, trait_attack = list(N = list(consumption = f,
                                                               range = c(1, 0)))),
               "two finite numbers")
  expect_error(trophic_control(a, trait_attack = list(N = list(vulnerability = function(x) -x))),
               "`vulnerability` of `N`")
  expect_error(trophic_control(a, trait_attack = list(N = list(consumption = function(x) 1))),
               "`consumption` of `N`")
  # repeated names, limits that are not two finite numbers, and values that are not numbers
  expect_error(trophic_control(a, trait_attack = list()), "named by species")
  expect_error(trophic_control(a, trait_attack = list(N = list(consumption = f),
                                                      N = list(vulnerability = f))),
               "named by species")
  expect_error(trophic_control(a, trait_attack = list(N = list(consumption = f,
                                                               consumption = f))),
               "`consumption`, `vulnerability` or both")
  for (limits in list(c(NA, 1), c(0, Inf), c(0, 1, 2), c("a", "b"), 1, c(1, 1))) {
    expect_error(trophic_control(a, trait_attack = list(N = list(consumption = f,
                                                                 range = limits))),
                 "two finite numbers")
  }
  for (g in list(function(x) x * NA, function(x) as.character(x), function(x) 1 / x,
                 function(x) x[1:2])) {
    expect_error(trophic_control(a, trait_attack = list(N = list(consumption = g))),
                 "`consumption` of `N`")
  }
  ok <- trophic_control(a, trait_attack = list(N = list(vulnerability = f, range = c(0, 2))))
  expect_identical(ok$trait_attack$N$range, c(0, 2))
  expect_error(mc_dynamics(matrix(1, 1, 3), diag(3), 0, n_steps = 1, species = te_species,
                           trophic = ok), "needs `evolution`")
  expect_error(mc_dynamics(matrix(1, 1, 3), diag(3), 0, n_steps = 1, species = te_species,
                           trophic = ok, evolution = list()), "evolution_control")
  # `immigrant_selection` keeps its own needs with `trophic` (tests of the options that
  # `trophic` takes are in test-trophic-evolution-mv.R)
  det <- trophic_control(a, deterministic = TRUE, trait_attack = ok$trait_attack)
  expect_error(te_run(det, te_evolution(0.5, 0.05, immigrant_selection = TRUE)),
               "`immigrant_selection` needs a spatially explicit landscape")
  # a lottery works with `trophic` (test-trophic-lottery.R), but not with Ricker basal growth
  expect_error(te_run(trophic_control(a, basal = "ricker"), te_evolution(0.5, 0.05),
                      recruitment = "lottery", microsites = 10),
               "both are forms of the competition among basal species")
})

test_that("interference enters the response with an evolving trait", {
  # constant multipliers: the step is the one without evolution
  flat <- list(N = list(consumption = function(x) 0 * x + 1,
                        vulnerability = function(x) 0 * x + 1))
  settings <- function(trait) {
    trophic_control(te_attack(), handling = 0.1, efficiency = 0.2,
                    mortality = c(R = 0, N = 0.3, P = 0.2), step_length = 0.1,
                    deterministic = TRUE, trait_attack = trait,
                    interference = c(R = 0, N = 0.5, P = 2))
  }
  with_trait <- te_run(settings(flat), te_evolution(0.6, 0.05), n_steps = 3)
  without <- te_run(settings(NULL), NULL, n_steps = 3)
  expect_equal(with_trait$abundance, without$abundance)
  plain <- te_run(trophic_control(te_attack(), handling = 0.1, efficiency = 0.2,
                                  mortality = c(R = 0, N = 0.3, P = 0.2), step_length = 0.1,
                                  deterministic = TRUE), NULL, n_steps = 3)
  expect_gt(plain$abundance[1, "P"], without$abundance[1, "P"])
})

test_that("the selection gradient with interference is the derivative of the growth rate", {
  # N eats R and is eaten by P; the trait of N scales its consumption (x) and its
  # vulnerability (x^2). The gradient of the code is compared with the central difference of
  # the per capita growth rate of a mutant N, written by hand, with the residents at x = 0.6.
  sp <- c("R", "N", "P")
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["N", "R"] <- 5
  a["P", "N"] <- 4
  gradient <- function(q, h) {
    tc <- trophic_control(a, handling = h, efficiency = 0.2, mortality = c(0, 0.3, 0.2),
                          step_length = 0.1, deterministic = TRUE, interference = q,
                          trait_attack = list(N = list(consumption = function(x) x,
                                                       vulnerability = function(x) x^2)))
    troph <- list(attack = a, handling = tc$handling, efficiency = tc$efficiency,
                  mortality = unname(tc$mortality), consumer = unname(tc$consumer), dt = 0.1,
                  trait = trophic_trait_state(tc$trait_attack, sp),
                  interference = unname(tc$interference))
    n <- matrix(c(5, 2, 0.5), 1)
    code <- trophic_lambda_trait(n, n, troph, 1:3, matrix(c(0, 0.6, 0), 1))$gradient[1, 2]
    w <- function(y) {
      0.2 * y * 5 * 5 / (1 + y * 5 * h * 5 + q[2] * 2) -
        y^2 * 4 * 0.5 / (1 + 4 * h * 0.6^2 * 2 + q[3] * 0.5)
    }
    c(code = unname(code), hand = (w(0.6 + 1e-6) - w(0.6 - 1e-6)) / 2e-6)
  }
  for (args in list(list(c(0, 0, 0), 0.1), list(c(0, 0.5, 2), 0.1), list(c(0, 0.5, 0), 0))) {
    g <- do.call(gradient, args)
    expect_equal(g[["code"]], g[["hand"]], tolerance = 1e-6)
  }
})
