test_that("germination of 1 gives the same results as no bank", {
  land <- landscape_grid(side = 5)
  tr <- species_traits(4)
  al <- matrix(0.05, 4, 4)
  set.seed(3)
  a <- simulate_metacommunity(land, tr, alpha = al, n_steps = 60, record_steps = c(30, 60),
                              disturbance = 0.02)
  set.seed(3)
  b <- simulate_metacommunity(land, tr, alpha = al, n_steps = 60, record_steps = c(30, 60),
                              disturbance = 0.02, dormancy = dormancy_control(1, 0.5))
  expect_identical(a$abundance, b$abundance)
  expect_identical(a$history, b$history)
  expect_equal(sum(b$bank), 0)
})

test_that("a bank keeps dormant individuals apart from the active ones", {
  land <- landscape_grid(side = 5)
  tr <- species_traits(4)
  set.seed(4)
  sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 40,
                                record_steps = c(20, 40),
                                dormancy = dormancy_control(0.2, 0.95))
  expect_true(sum(sim$bank) > 0)
  expect_identical(dim(sim$bank), dim(sim$abundance))
  expect_identical(dim(sim$bank_history), dim(sim$history))
  expect_s3_class(sim$dormancy, "dormancy_control")
})

test_that("species that survive only in the bank are kept", {
  set.seed(5)
  start <- matrix(50, 2, 2, dimnames = list(NULL, c("a", "b")))
  out <- mc_dynamics(matrix(0.01, 2, 2), diag(0, 2), dispersal = 0, n_steps = 30,
                     seed_steps = numeric(0), initial = start, species = c("a", "b"),
                     dormancy = dormancy_control(0.05, 1))
  expect_true(all(colSums(out$bank) > 0))
})

test_that("species lost from both the active populations and the bank are dropped", {
  set.seed(7)
  start <- matrix(50, 2, 2, dimnames = list(NULL, c("a", "b")))
  out <- mc_dynamics(cbind(a = c(2, 2), b = c(0.01, 0.01)), diag(0.01, 2), dispersal = 0,
                     n_steps = 30, seed_steps = numeric(0), initial = start,
                     species = c("a", "b"), record_steps = 30,
                     dormancy = dormancy_control(c(0.5, 0.5), c(0.9, 0)))
  expect_true(all(out$abundance[, "b"] == 0 & out$bank[, "b"] == 0))
  expect_true(sum(out$abundance[, "a"]) > 0)
})

test_that("the bank stays inside the pool", {
  set.seed(8)
  start <- matrix(c(20, 0, 20, 20), 2, dimnames = list(NULL, c("a", "b")))
  pool <- matrix(c(TRUE, FALSE, TRUE, TRUE), 2, dimnames = list(NULL, c("a", "b")))
  out <- mc_dynamics(matrix(2, 2, 2), diag(0.01, 2), dispersal = 0.5, n_steps = 10,
                     seed_steps = numeric(0), initial = start, species = c("a", "b"),
                     pool = pool, dormancy = dormancy_control(0.5, 1))
  expect_equal(out$bank[2, "a"], 0)
  expect_true(out$bank[1, "a"] > 0)
})

test_that("deterministic transitions use expected values", {
  att <- matrix(0, 2, 2, dimnames = list(c("R", "C"), c("R", "C")))
  troph <- trophic_control(att, deterministic = TRUE, threshold = 0)
  start <- matrix(10, 2, 2, dimnames = list(NULL, c("R", "C")))
  out <- mc_dynamics(matrix(1, 2, 2), diag(0, 2), dispersal = 0, n_steps = 1,
                     seed_steps = numeric(0), initial = start, species = c("R", "C"),
                     trophic = troph, dormancy = dormancy_control(0.3, 0.9))
  expect_equal(unname(out$abundance), matrix(3, 2, 2))
  expect_equal(unname(out$bank), matrix(0.9 * 7, 2, 2))
})

test_that("consumers with a food cue do not hatch without prey", {
  att <- matrix(c(0, 1, 0, 0), 2, dimnames = list(c("R", "C"), c("R", "C")))
  troph <- trophic_control(att, deterministic = TRUE, threshold = 0)
  start <- matrix(c(0, 0, 4, 4), 2, dimnames = list(NULL, c("R", "C")))
  dorm <- dormancy_control(c(R = 1, C = 0.5), c(R = 1, C = 0.8), cue_half = c(R = NA, C = 2))
  out <- mc_dynamics(matrix(1, 2, 2), diag(0, 2), dispersal = 0, n_steps = 1,
                     seed_steps = numeric(0), initial = start, species = c("R", "C"),
                     trophic = troph, dormancy = dorm)
  expect_equal(unname(out$abundance[, "C"]), c(0, 0))
  expect_equal(unname(out$bank[, "C"]), c(3.2, 3.2))
  # with prey, the hatching probability is g F / (F + K)
  start[, "R"] <- 2
  out <- mc_dynamics(matrix(1, 2, 2), diag(0, 2), dispersal = 0, n_steps = 1,
                     seed_steps = numeric(0), initial = start, species = c("R", "C"),
                     trophic = troph, dormancy = dorm)
  expect_equal(unname(out$bank[, "C"]), rep(0.8 * 4 * (1 - 0.5 * 2 / 4), 2))
})

test_that("food cues work with attack rates by site", {
  att <- array(0, c(2, 2, 2), dimnames = list(c("R", "C"), c("R", "C"), NULL))
  att["C", "R", ] <- c(1, 3)
  troph <- trophic_control(att, deterministic = TRUE, threshold = 0)
  start <- matrix(c(2, 2, 4, 4), 2, dimnames = list(NULL, c("R", "C")))
  dorm <- dormancy_control(c(R = 1, C = 0.5), cue_half = c(R = NA, C = 2))
  out <- mc_dynamics(matrix(1, 2, 2), diag(0, 2), dispersal = 0, n_steps = 1,
                     seed_steps = numeric(0), initial = start, species = c("R", "C"),
                     trophic = troph, dormancy = dorm)
  g <- 0.5 * c(2, 6) / (c(2, 6) + 2)
  expect_equal(unname(out$bank[, "C"]), 4 * (1 - g))
})

test_that("disturbance removes the bank with bank_disturbance = 1", {
  set.seed(6)
  start <- matrix(20, 3, 1, dimnames = list(NULL, "a"))
  out <- mc_dynamics(matrix(2, 3, 1), matrix(0.01), dispersal = 0, n_steps = 3,
                     seed_steps = numeric(0), initial = start, species = "a",
                     disturbance = matrix(c(0, 0, 1), 3, 3),
                     dormancy = dormancy_control(0.5, 1, bank_disturbance = 1))
  expect_equal(out$bank[3, "a"], 0)
  expect_true(all(out$bank[1:2, "a"] > 0))
})

test_that("dormancy_control() checks its arguments", {
  expect_error(dormancy_control(0), "germination")
  expect_error(dormancy_control(1.2), "germination")
  expect_error(dormancy_control(0.5, survival = -1), "survival")
  expect_error(dormancy_control(0.5, bank_disturbance = 2), "bank_disturbance")
  expect_error(dormancy_control(0.5, cue_half = -1), "cue_half")
  expect_error(dormancy_control(0.5, cue_half = NA), "cue_half")
  start <- matrix(5, 2, 2, dimnames = list(NULL, c("a", "b")))
  run <- function(...) mc_dynamics(matrix(1.5, 2, 2), diag(0.01, 2), dispersal = 0,
                                   n_steps = 2, seed_steps = numeric(0), initial = start,
                                   species = c("a", "b"), ...)
  expect_error(run(dormancy = list(germination = 1)), "dormancy_control")
  expect_error(run(dormancy = dormancy_control(c(0.5, 0.5, 0.5))), "one per species")
  expect_error(run(dormancy = dormancy_control(c(x = 0.5, y = 0.5))), "names")
  expect_error(run(dormancy = dormancy_control(0.5, cue_half = 1)), "trophic")
  expect_error(run(dormancy = dormancy_control(0.5), recruitment = "lottery",
                   microsites = 20), "already stores through")
})

test_that("habitat selection with a bank compares g w + (1 - g) s", {
  zero <- matrix(0, 1, 1, dimnames = list("a", "a"))
  det <- trophic_control(zero, deterministic = TRUE, threshold = 1e-300)
  start <- matrix(c(50, 10), 2, 1, dimnames = list(NULL, "a"))
  r <- matrix(c(6, 3), 2, 1)
  run <- function(dormancy) {
    mc_dynamics(r, matrix(0.05), dispersal = 0.4, n_steps = 1, seed_steps = numeric(0),
                species = "a", trophic = det, initial = start,
                dispersal_rule = "habitat_selection", dormancy = dormancy)
  }
  # germination of 1 is the same as no bank
  expect_equal(run(dormancy_control(1, 0.5))$abundance, run(NULL)$abundance)
  # one step by hand: germination, growth, then emigration. Compared by the active
  # individuals alone, site 2 would look better; with the bank counted (competition from
  # g (N + D) and survival of those that stay dormant) site 1 is better, so the emigrants of
  # site 2 settle in site 1 and those of site 1 return
  g <- 0.3
  s <- 0.9
  out <- run(dormancy_control(g, s))
  active <- g * start[, 1]
  bank <- s * (1 - g) * start[, 1]
  grown <- c(r) * active / (1 + 0.05 * active)
  fit_active <- c(r) / (1 + 0.05 * grown)
  fit <- g * c(r) / (1 + 0.05 * g * (grown + bank)) + (1 - g) * s
  expect_gt(fit_active[2], fit_active[1])
  expect_gt(fit[1], fit[2])
  em <- 0.4 * grown
  expect_equal(unname(out$abundance[, 1]), c(grown[1] + em[2], grown[2] - em[2]),
               tolerance = 1e-10)
  expect_equal(unname(out$bank[, 1]), unname(bank), tolerance = 1e-10)
})

test_that("print() describes the settings", {
  x <- dormancy_control(c(a = 0.2, b = 0.4), 0.9, cue_half = c(a = NA, b = 3))
  expect_output(out <- print(x), "germination 0.2 to 0.4")
  expect_output(print(x), "half-saturation 3")
  expect_identical(out, x)
})

test_that("an environmental cue with a floor equal to germination changes nothing", {
  land <- landscape_grid(side = 5)
  tr <- species_traits(4)
  set.seed(1)
  env_time <- matrix(rep(stats::runif(50, 20, 80), each = 25), 25, 50)
  run <- function(dormancy) {
    set.seed(3)
    simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 50,
                           env_time = env_time, dormancy = dormancy)
  }
  a <- run(dormancy_control(0.4, 0.9, env_cue = TRUE, germination_min = 0.4))
  b <- run(dormancy_control(0.4, 0.9))
  expect_identical(a$abundance, b$abundance)
  expect_identical(a$bank, b$bank)
  # with a floor of 0 the cue changes the run, and the settings are returned unchanged
  c <- run(dormancy_control(0.4, 0.9, env_cue = TRUE))
  expect_false(identical(c$bank, b$bank))
  expect_null(c$dormancy$r_max)
})

test_that("germination follows the niche response scaled to a maximum of 1", {
  dorm <- list(g = c(0.5, 0.8), env_cue = list(r_max = c(2, 4), g_min = c(0.1, 0)))
  r_now <- matrix(c(2, 1, 0, 4, 1, 0), 3, 2)
  g <- dormancy_germination(dorm, matrix(1, 3, 2), NULL, 1:2, r_now)
  expect_equal(g, cbind(0.1 + 0.4 * c(1, 0.5, 0), 0.8 * c(1, 0.25, 0)), tolerance = 1e-12)
  # a growth rate above the maximum (no niche response above 1) is capped
  expect_equal(dormancy_germination(dorm, matrix(1, 1, 2), NULL, 1:2, cbind(3, 5)),
               cbind(0.5, 0.8), tolerance = 1e-12)
  # with a food cue the two factors multiply
  dorm$cue <- c(NA, 2)
  troph <- list(attack = matrix(c(0, 1, 0, 0), 2, 2))
  n <- matrix(c(2, 2, 2, 1, 1, 1), 3, 2)
  g2 <- dormancy_germination(dorm, n, troph, 1:2, r_now)
  expect_equal(g2[, 2], 0.8 * c(1, 0.25, 0) * 2 / (2 + 2), tolerance = 1e-12)
})

test_that("species recruit in the steps that suit their niche", {
  # two species with optima at the two ends of a fluctuating environment: each germinates
  # mostly in its own kind of step
  land <- landscape_implicit(n_sites = 10)
  tr <- data.frame(optimum = c(20, 80), sigma = c(10, 10), r_max = c(3, 3),
                   row.names = c("low", "high"))
  steps <- rep(c(20, 80), 20)
  env_time <- matrix(steps, 10, 40, byrow = TRUE)
  set.seed(2)
  sim <- simulate_metacommunity(land, tr, alpha = matrix(0.01, 2, 2), n_steps = 40,
                                env_time = env_time, seed_steps = 1:2, seed_mean = 20,
                                record_steps = 30:40,
                                dormancy = dormancy_control(0.6, 0.95, env_cue = TRUE))
  active <- apply(sim$history, c(2, 3), sum)
  low_steps <- steps[30:40] == 20
  expect_gt(mean(active["low", low_steps]), mean(active["low", !low_steps]))
  expect_gt(mean(active["high", !low_steps]), mean(active["high", low_steps]))
})

test_that("the environmental cue works with several niche axes", {
  land <- landscape_grid(side = 4)
  set.seed(6)
  tr <- list(temperature = species_traits(3), rain = species_traits(3))
  env <- cbind(temperature = land$env, rain = rev(land$env))
  sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 3, 3), env = env,
                                n_steps = 30,
                                dormancy = dormancy_control(0.5, 0.9, env_cue = TRUE))
  expect_identical(dim(sim$bank), dim(sim$abundance))
})

test_that("the environmental cue checks its settings", {
  expect_error(dormancy_control(0.5, env_cue = NA), "env_cue")
  expect_error(dormancy_control(0.5, env_cue = TRUE, germination_min = 0.6),
               "must not exceed")
  expect_error(dormancy_control(0.5, env_cue = TRUE, germination_min = -0.1),
               "germination_min")
  start <- matrix(5, 2, 2, dimnames = list(NULL, c("a", "b")))
  expect_error(mc_dynamics(matrix(1.5, 2, 2), diag(0.01, 2), dispersal = 0, n_steps = 2,
                           seed_steps = numeric(0), initial = start, species = c("a", "b"),
                           dormancy = dormancy_control(0.5, env_cue = TRUE)),
               "simulate_metacommunity")
  land <- landscape_grid(side = 3)
  expect_error(simulate_metacommunity(land, species_traits(2), alpha = matrix(0.05, 2, 2),
                                      n_steps = 5,
                                      dormancy = dormancy_control(c(0.5, 0.2), env_cue = TRUE,
                                                                  germination_min = c(0.1, 0.3))),
               "must not exceed")
  expect_output(print(dormancy_control(0.5, env_cue = TRUE, germination_min = 0.05)),
                "depends on the environment, from 0.05")
})

test_that("with the environmental cue one site is the annual plant model of Chesson (1994)", {
  # deterministic transitions, no dispersal or seeding: the totals (active + dormant) follow
  # T(t+1) = s (1 - g(t)) T(t) + lambda(t) g(t) T(t) / (1 + sum_k alpha g_k(t) T_k(t))
  sp <- c("A", "B")
  tr <- data.frame(optimum = c(35, 65), sigma = 15, r_max = 20, row.names = sp)
  alpha <- matrix(0.01, 2, 2, dimnames = list(sp, sp))
  set.seed(29101)
  env_time <- matrix(stats::runif(2 * 30, 20, 80), 2, 30)
  start <- matrix(10, 2, 2, dimnames = list(NULL, sp))
  sim <- simulate_metacommunity(landscape_implicit(2, c(20, 80)), tr, alpha, dispersal = 0,
                                n_steps = 30, env_time = env_time, seed_steps = numeric(0),
                                initial = start, record_steps = 1:30,
                                dormancy = dormancy_control(0.5, 0.5, env_cue = TRUE,
                                                            germination_min = 0.02),
                                trophic = trophic_control(matrix(0, 2, 2, dimnames = list(sp, sp)),
                                                          deterministic = TRUE,
                                                          threshold = 1e-300))
  total <- sim$history + sim$bank_history
  tot <- start
  for (t in 1:30) {
    f <- exp(-outer(env_time[, t], tr$optimum, "-")^2 / (2 * 15^2))
    g <- 0.02 + 0.48 * f
    tot <- 0.5 * (1 - g) * tot + 20 * f * g * tot / c(1 + (g * tot) %*% alpha)
    expect_equal(unname(total[, , t]), unname(tot), tolerance = 1e-10)
  }
})

test_that("habitat selection works with the environmental cue, and evolution is refused", {
  sp <- c("A", "B")
  traits <- data.frame(optimum = c(35, 65), sigma = 15, r_max = 5, row.names = sp)
  det <- trophic_control(matrix(0, 2, 2, dimnames = list(sp, sp)), deterministic = TRUE)
  land <- landscape_implicit(n_sites = 3, env_range = c(20, 80))
  set.seed(3)
  env_time <- matrix(stats::runif(3 * 10, 20, 80), 3, 10)
  run <- function(...) {
    simulate_metacommunity(land, traits, matrix(0.05, 2, 2), dispersal = 0.2, n_steps = 10,
                           env_time = env_time, seed_steps = numeric(0),
                           initial = matrix(10, 3, 2, dimnames = list(NULL, sp)),
                           trophic = det, dispersal_rule = "habitat_selection", ...)
  }
  cued <- run(dormancy = dormancy_control(0.5, 0.9, env_cue = TRUE, germination_min = 0.1))
  expect_true(all(is.finite(cued$abundance)))
  expect_true(any(cued$bank > 0))
  expect_error(simulate_metacommunity(land, traits, matrix(0.05, 2, 2), n_steps = 2,
                                      evolution = evolution_control(genetic_var = 1),
                                      dormancy = dormancy_control(0.5)),
               "does not yet work with `evolution`")
})
