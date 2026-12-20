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

test_that("habitat selection works with the environmental cue, and not with evolution", {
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
                                      dormancy = dormancy_control(0.5), trophic = det,
                                      dispersal_rule = "habitat_selection"),
               "does not yet work with `evolution`")
})

# the design of data-raw/validation_dormancy_evolution.R: one species in two uncoupled sites,
# deterministic transitions and no drift (ne_ratio = Inf, founder = FALSE)
bank_evolution_design <- function() {
  sp <- "A"
  list(sp = sp, env = c(60, 42),
       traits = data.frame(optimum = 50, sigma = 10, r_max = 20, row.names = sp),
       alpha = matrix(0.01, 1, 1, dimnames = list(sp, sp)),
       initial = matrix(10, 2, 1, dimnames = list(NULL, sp)),
       det = trophic_control(matrix(0, 1, 1, dimnames = list(sp, sp)), deterministic = TRUE,
                             threshold = 1e-300))
}

test_that("with germination 1, evolution with a bank is evolution without one (V1)", {
  set.seed(11)
  land <- landscape_grid(side = 4)
  tr <- species_traits(4)
  run <- function(bank) {
    set.seed(12)
    simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 40,
                           extirpation = 0.02, record_steps = c(10, 40),
                           evolution = evolution_control(genetic_var = 4), dormancy = bank)
  }
  none <- run(NULL)
  bank <- run(dormancy_control(germination = 1, survival = 0.9))
  expect_identical(bank$abundance, none$abundance)
  expect_identical(bank$history, none$history)
  expect_identical(bank$evolution[names(none$evolution)], none$evolution)
  expect_true(all(is.na(bank$evolution$bank_genetic)))
  expect_true(all(is.na(bank$evolution$bank_history)))
  # deterministic runs
  d <- bank_evolution_design()
  det_run <- function(bank) {
    set.seed(1)
    simulate_metacommunity(landscape_implicit(n_sites = 2), d$traits, d$alpha, dispersal = 0,
                           n_steps = 30, env_time = matrix(d$env, 2, 30),
                           seed_steps = numeric(0), initial = d$initial, record_steps = 1:30,
                           evolution = evolution_control(4, ne_ratio = Inf, founder = FALSE),
                           dormancy = bank, trophic = d$det)
  }
  a <- det_run(NULL)
  b <- det_run(dormancy_control(germination = 1, survival = 0.9))
  expect_equal(b$history, a$history, tolerance = 1e-10)
  expect_equal(b$evolution$history, a$evolution$history, tolerance = 1e-10)
})

test_that("the genetic means of the active individuals and of the bank follow the recursion (V2)", {
  d <- bank_evolution_design()
  set.seed(1)
  k <- 40
  sim <- simulate_metacommunity(landscape_implicit(n_sites = 2), d$traits, d$alpha,
                                dispersal = 0, n_steps = k, env_time = matrix(d$env, 2, k),
                                seed_steps = numeric(0), initial = d$initial,
                                record_steps = seq_len(k),
                                evolution = evolution_control(4, ne_ratio = Inf,
                                                              founder = FALSE),
                                dormancy = dormancy_control(0.3, 0.9), trophic = d$det)
  n <- c(10, 10)
  bank <- c(0, 0)
  z <- c(50, 50)
  zb <- c(NA_real_, NA_real_)
  for (t in seq_len(k)) {
    tot <- n + bank
    zp <- ifelse(bank > 0, (n * z + bank * zb) / tot, z)
    act <- 0.3 * tot
    bank <- 0.9 * 0.7 * tot
    r <- 20 * sqrt(100 / 104) * exp(-(d$env - zp)^2 / (2 * 104))
    n <- r * act / (1 + 0.01 * act)
    z <- zp + 4 / 104 * (d$env - zp)
    zb <- zp
    expect_equal(unname(sim$evolution$history[, 1, t]), z, tolerance = 1e-10)
    expect_equal(unname(sim$evolution$bank_history[, 1, t]), zb, tolerance = 1e-10)
    expect_equal(unname(sim$history[, 1, t] + sim$bank_history[, 1, t]), n + bank,
                 tolerance = 1e-10)
  }
  expect_equal(unname(sim$evolution$bank_genetic[, 1]), zb, tolerance = 1e-10)
  expect_identical(dimnames(sim$evolution$bank_genetic), dimnames(sim$bank))
  # the bank lags behind the active individuals, which were selected once more
  expect_true(all(abs(d$env - zb) > abs(d$env - z)))
})

test_that("a population that lost its active individuals is founded again from its bank (V4)", {
  d <- bank_evolution_design()
  st <- mc_state(matrix(20, 2, 1), d$alpha, 0, n_steps = 12, seed_steps = numeric(0),
                 initial = d$initial, species = d$sp,
                 evolution = evolution_control(4, ne_ratio = Inf, founder = FALSE,
                                               env = d$env, traits = d$traits),
                 dormancy = dormancy_control(0.3, 0.9), trophic = d$det)
  for (step in 1:10) mc_step(st, step)
  # the active individuals of site 1 are lost, as by extirpation at the end of a step, and
  # the bank of site 2
  st$n[1, 1] <- 0
  st$z[1, 1] <- NA_real_
  zb <- st$bank_z[1, 1]
  z2 <- st$z[2, 1]
  st$bank[2, 1] <- 0
  st$bank_z[2, 1] <- NA_real_
  expect_gt(abs(zb - 50), 1)
  mc_step(st, 11)
  expect_gt(st$n[1, 1], 0)
  # the mean of the bank and one step of selection, not the mean of the pool (50)
  expect_equal(st$z[1, 1], zb + 4 / 104 * (60 - zb), tolerance = 1e-10)
  expect_equal(st$bank_z[1, 1], zb, tolerance = 1e-10)
  # without a bank the pooled mean is that of the active individuals
  expect_equal(st$bank_z[2, 1], z2, tolerance = 1e-10)
  expect_equal(st$z[2, 1], z2 + 4 / 104 * (42 - z2), tolerance = 1e-10)
  # a bank that is lost takes its mean with it, and a population gone from both parts has none
  st$n[1, 1] <- 0
  st$z[1, 1] <- NA_real_
  st$bank[1, 1] <- 0
  st$bank_z[1, 1] <- NA_real_
  mc_step(st, 12)
  out <- mc_finish(st)
  expect_identical(unname(out$abundance[1, 1]), 0)
  expect_true(is.na(out$evolution$genetic[1, 1]))
  expect_true(is.na(out$evolution$bank_genetic[1, 1]))
  expect_false(is.na(out$evolution$bank_genetic[2, 1]))
  expect_identical(dormancy_pooled_mean(matrix(c(0, 2, 0, 1)), matrix(c(NA, 1, NA, 3)),
                                        matrix(c(0, 0, 4, 1)), matrix(c(NA, NA, 5, 7))),
                   matrix(c(NA, 1, 5, 5)))
})

test_that("with random draws the mean of a bank goes with the bank", {
  set.seed(21)
  land <- landscape_grid(side = 4)
  tr <- species_traits(4)
  sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 4, 4), n_steps = 40,
                                extirpation = 0.1, disturbance = 0.1, record_steps = c(20, 40),
                                evolution = evolution_control(genetic_var = 4),
                                dormancy = dormancy_control(0.3, 0.8, bank_disturbance = 0.5))
  expect_identical(is.na(sim$evolution$bank_genetic), sim$bank == 0)
  expect_identical(is.na(sim$evolution$bank_history), sim$bank_history == 0)
  expect_identical(is.na(sim$evolution$genetic), sim$abundance == 0)
  # populations that persist only in the bank keep a mean
  expect_true(any(sim$bank > 0 & sim$abundance == 0))
  expect_true(all(is.finite(sim$evolution$bank_genetic[sim$bank > 0])))
})

# phase 2 (data-raw/validation_dormancy_evolution_2.R): the options of evolution_control()
# that phase 1 refused. A state with random draws: three species on 12 sites of an implicit
# landscape (or on the grid `land`), after `steps` steps
bank_random_state <- function(evolution, seed, steps = 25, land = NULL) {
  sp <- c("A", "B", "C")
  env <- if (is.null(land)) seq(35, 65, length.out = 12) else land$env
  evolution$env <- env
  evolution$traits <- data.frame(optimum = c(40, 50, 60), sigma = 15, r_max = 5,
                                 row.names = sp)
  set.seed(seed)
  st <- mc_state(matrix(1, length(env), 3), matrix(0.02, 3, 3, dimnames = list(sp, sp)), 0.05,
                 n_steps = steps + 2, disp_matrix = land$dispersal, species = sp,
                 evolution = evolution, dormancy = dormancy_control(0.3, 0.9))
  for (step in seq_len(steps)) mc_step(st, step)
  st
}
# the first phases of mc_step(), up to the pooling of active and dormant individuals
bank_step_to_pool <- function(st, step) {
  assign("step", step, envir = st)
  mc_step_seeds(st)
  mc_step_prune(st)
  invisible(st)
}
bank_loci <- list(n = 20, effect = 1, mutation = 1e-3, origin = 30, frequency = 0.5)

test_that("with germination 1, every option of evolution is as without a bank (P1)", {
  set.seed(31)
  land <- landscape_grid(side = 4)
  tr <- species_traits(4)
  tr_b <- species_traits(4)
  run <- function(evolution, bank, several = FALSE) {
    set.seed(32)
    simulate_metacommunity(land, if (several) list(a = tr, b = tr_b) else tr,
                           alpha = matrix(0.05, 4, 4), n_steps = 30, extirpation = 0.02,
                           record_steps = c(10, 30),
                           env = if (several) cbind(a = land$env, b = rev(land$env)),
                           evolution = evolution, dormancy = bank)
  }
  options <- list(
    mutation_var = evolution_control(genetic_var = 4, mutation_var = 0.02),
    clonal = evolution_control(genetic_var = 4, mutation_var = 0.02, variance_selection = TRUE),
    sexual = evolution_control(genetic_var = 4, mutation_var = 0.02,
                               variance_selection = "sexual"),
    loci = evolution_control(loci = list(n = 20, effect = 2.5, mutation = 1e-3)),
    several = evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 3), 2)),
    selected = evolution_control(genetic_var = 4, immigrant_selection = TRUE),
    two_class = evolution_control(genetic_var = 4, immigrant_selection = "two_class"))
  added <- list(mutation_var = "bank_genetic_variance", clonal = "bank_genetic_variance",
                sexual = c("bank_genetic_variance", "bank_linkage_disequilibrium"),
                loci = c("bank_genetic_variance", "bank_allele_frequency"))
  for (name in names(options)) {
    none <- run(options[[name]], NULL, name == "several")
    bank <- run(options[[name]], dormancy_control(germination = 1, survival = 0.9),
                name == "several")
    expect_identical(bank$abundance, none$abundance, info = name)
    expect_identical(bank$history, none$history, info = name)
    expect_identical(bank$evolution[names(none$evolution)], none$evolution, info = name)
    expect_gt(sum(none$abundance > 0), 0)
    new <- setdiff(names(bank$evolution), names(none$evolution))
    expect_setequal(new, c("bank_genetic", "bank_history", added[[name]]))
    for (el in new) expect_true(all(is.na(bank$evolution[[el]])), info = paste(name, el))
  }
})

test_that("means and variances of active individuals and bank follow the recursion (P2)", {
  d <- bank_evolution_design()
  k <- 30
  vm <- 0.02
  st <- mc_state(matrix(20, 2, 1), d$alpha, 0, n_steps = k, seed_steps = numeric(0),
                 initial = d$initial, species = d$sp,
                 evolution = evolution_control(4, ne_ratio = 1, founder = FALSE,
                                               mutation_var = vm, env = d$env,
                                               traits = d$traits),
                 dormancy = dormancy_control(0.3, 0.9), trophic = d$det)
  # the drift deviates of the mean are the only draws: the recursion takes them from the seed
  set.seed(41)
  dev <- matrix(stats::rnorm(2 * k), k, 2, byrow = TRUE)
  set.seed(41)
  n <- c(10, 10)
  bank <- c(0, 0)
  z <- c(50, 50)
  g <- c(4, 4)
  zb <- gb <- c(NA_real_, NA_real_)
  for (t in seq_len(k)) {
    mc_step(st, t)
    tot <- n + bank
    zp <- ifelse(bank > 0, (n * z + bank * zb) / tot, z)
    gp <- ifelse(bank > 0, (n * g + bank * gb) / tot, g)
    act <- 0.3 * tot
    bank <- 0.9 * 0.7 * tot
    width <- 100 + gp
    n <- 20 * sqrt(100 / width) * exp(-(d$env - zp)^2 / (2 * width)) * act / (1 + 0.01 * act)
    z <- zp + gp / width * (d$env - zp) + dev[t, ] * sqrt(gp / n)
    g <- gp * (1 - 1 / (2 * n)) + vm
    zb <- zp
    gb <- gp
    expect_equal(st$z[, 1], z, tolerance = 1e-10)
    expect_equal(st$bank_z[, 1], zb, tolerance = 1e-10)
    expect_equal(st$vg[, 1], g, tolerance = 1e-10)
    expect_equal(st$bank_vg[, 1], gb, tolerance = 1e-10)
  }
  # the variance changed, and that of the bank lags behind
  expect_true(all(abs(g - 4) > 0.1))
  expect_true(all(gb < g))
  out <- mc_finish(st)
  expect_equal(unname(out$evolution$bank_genetic_variance[, 1]), gb, tolerance = 1e-10)
  expect_identical(dimnames(out$evolution$bank_genetic_variance), dimnames(out$bank))
  expect_null(out$evolution$bank_linkage_disequilibrium)
})

test_that("variance and disequilibrium pool by numbers with sexual variance dynamics", {
  st <- bank_random_state(evolution_control(genetic_var = 4, mutation_var = 0.02,
                                            variance_selection = "sexual"), 42)
  bank_step_to_pool(st, 26)
  n <- st$n
  bank <- st$bank
  both <- n > 0 & bank > 0
  expect_gt(sum(both), 0)
  mixed <- function(x, xb) ((n * x + bank * xb) / (n + bank))[both]
  expected <- list(z = mixed(st$z, st$bank_z), vg = mixed(st$vg, st$bank_vg),
                   vd = mixed(st$vd, st$bank_vd))
  expect_true(any(st$vd[both] != st$bank_vd[both]))
  mc_step_dormancy(st)
  # the split is binomial, so a part may be emptied (its state is then NA): compare the
  # populations that keep both parts
  kept <- (st$n > 0 & st$bank > 0)[both]
  expect_gt(sum(kept), 0)
  expect_true(all(is.na(st$vd[both][!kept] + st$bank_vd[both][!kept])))
  for (v in names(expected)) {
    expect_equal(st[[v]][both][kept], expected[[v]][kept], tolerance = 1e-12)
    expect_equal(st[[paste0("bank_", v)]][both][kept], expected[[v]][kept], tolerance = 1e-12)
  }
  for (step in 26:27) mc_step(st, step)
  out <- mc_finish(st)
  expect_identical(is.na(out$evolution$bank_linkage_disequilibrium), out$bank == 0)
  expect_identical(is.na(out$evolution$bank_genetic_variance), out$bank == 0)
  expect_true(all(out$evolution$bank_linkage_disequilibrium <= 0, na.rm = TRUE))
})

test_that("with several traits the mean vectors follow the recursion given the numbers (P3)", {
  d <- bank_evolution_design()
  k <- 30
  g_mat <- matrix(c(4, 1.5, 1.5, 3), 2)
  traits <- list(a = d$traits,
                 b = data.frame(optimum = 50, sigma = 8, r_max = 1, row.names = d$sp))
  env <- cbind(a = d$env, b = c(45, 58))
  # trophic_control(), which gives deterministic transitions, refuses several traits: the
  # numbers are drawn, and the recursion takes them from the run
  set.seed(43)
  sim <- simulate_metacommunity(landscape_implicit(n_sites = 2), traits, d$alpha,
                                dispersal = 0, n_steps = k, env = env,
                                seed_steps = numeric(0), initial = d$initial,
                                record_steps = seq_len(k),
                                evolution = evolution_control(g_mat, ne_ratio = Inf,
                                                              founder = FALSE),
                                dormancy = dormancy_control(0.3, 0.9))
  response <- g_mat %*% solve(diag(c(10, 8)^2) + g_mat)
  for (i in 1:2) {
    n <- 10
    bank <- 0
    z <- c(50, 50)
    zb <- c(NA_real_, NA_real_)
    for (t in seq_len(k)) {
      zp <- if (bank > 0) (n * z + bank * zb) / (n + bank) else z
      z <- zp + c(response %*% (env[i, ] - zp))
      zb <- zp
      n <- sim$history[i, 1, t]
      bank <- sim$bank_history[i, 1, t]
      expect_gt(min(n, bank), 0)
      expect_equal(unname(sim$evolution$history[i, 1, , t]), z, tolerance = 1e-10)
      expect_equal(unname(sim$evolution$bank_history[i, 1, , t]), zb, tolerance = 1e-10)
    }
    expect_equal(unname(sim$evolution$bank_genetic[i, 1, ]), zb, tolerance = 1e-10)
  }
  expect_identical(dimnames(sim$evolution$bank_genetic), dimnames(sim$evolution$genetic))
  expect_identical(dimnames(sim$evolution$bank_history), dimnames(sim$evolution$history))
})

test_that("with loci the allele frequencies of active individuals and bank pool (P4)", {
  st <- bank_random_state(evolution_control(loci = bank_loci), 44)
  bank_step_to_pool(st, 26)
  n <- st$n
  bank <- st$bank
  p <- st$lp
  pb <- st$bank_lp
  both <- rep(n > 0 & bank > 0, 20)
  expect_gt(sum(both), 0)
  expect_gt(max(abs(p - pb)[both]), 0.01)
  mc_step_dormancy(st)
  weighted <- (rep(n, 20) * p + rep(bank, 20) * pb) / rep(n + bank, 20)
  expect_equal(st$lp[both & rep(st$n > 0, 20)], weighted[both & rep(st$n > 0, 20)],
               tolerance = 1e-12)
  expect_equal(st$bank_lp[both & rep(st$bank > 0, 20)], weighted[both & rep(st$bank > 0, 20)],
               tolerance = 1e-12)
  # mean and variance follow from the frequencies, in both parts
  expect_identical(st$z, loci_mean(st$lp, bank_loci))
  expect_identical(st$vg, loci_variance(st$lp, bank_loci))
  expect_identical(st$bank_z, loci_mean(st$bank_lp, bank_loci))
  expect_identical(st$bank_vg, loci_variance(st$bank_lp, bank_loci))
  expect_identical(is.na(st$lp[, , 1]), st$n == 0)
  expect_identical(is.na(st$bank_lp[, , 1]), st$bank == 0)
})

test_that("a population comes back with the variance, loci or mean vector of its bank (P5)", {
  d <- bank_evolution_design()
  # mutation_var: an effective size so large that neither the mean nor the variance drifts
  st <- mc_state(matrix(20, 2, 1), d$alpha, 0, n_steps = 11, seed_steps = numeric(0),
                 initial = d$initial, species = d$sp,
                 evolution = evolution_control(4, ne_ratio = 1e30, founder = FALSE,
                                               mutation_var = 0.02, env = d$env,
                                               traits = d$traits),
                 dormancy = dormancy_control(0.3, 0.9), trophic = d$det)
  for (step in 1:10) mc_step(st, step)
  st$n[1, 1] <- 0
  st$z[1, 1] <- NA_real_
  st$vg[1, 1] <- NA_real_
  zb <- st$bank_z[1, 1]
  gb <- st$bank_vg[1, 1]
  expect_gt(abs(gb - 4), 0.05)
  mc_step(st, 11)
  expect_gt(st$n[1, 1], 0)
  expect_equal(st$z[1, 1], zb + gb / (gb + 100) * (60 - zb), tolerance = 1e-10)
  expect_equal(st$vg[1, 1], gb + 0.02, tolerance = 1e-10)
  expect_equal(st$bank_vg[1, 1], gb, tolerance = 1e-10)
  expect_equal(st$bank_z[1, 1], zb, tolerance = 1e-10)
  # several traits, with random transitions
  g_mat <- matrix(c(4, 1.5, 1.5, 3), 2)
  env <- cbind(a = d$env, b = c(45, 58))
  set.seed(45)
  st <- mc_state(matrix(20, 2, 1), d$alpha, 0, n_steps = 11, seed_steps = numeric(0),
                 initial = d$initial, species = d$sp,
                 evolution = evolution_control(
                   g_mat, ne_ratio = Inf, founder = FALSE, env = env,
                   traits = list(a = d$traits, b = data.frame(optimum = 50, sigma = 8,
                                                              r_max = 1, row.names = d$sp))),
                 dormancy = dormancy_control(0.3, 0.9))
  for (step in 1:10) mc_step(st, step)
  st$n[1, 1] <- 0L
  st$z[1, 1, ] <- NA_real_
  zb <- st$bank_z[1, 1, ]
  expect_gt(max(abs(zb - 50)), 0.5)
  mc_step(st, 11)
  expect_gt(st$n[1, 1], 0)
  expect_equal(st$z[1, 1, ],
               zb + c(g_mat %*% solve(diag(c(10, 8)^2) + g_mat) %*% (env[1, ] - zb)),
               tolerance = 1e-10)
  expect_equal(st$bank_z[1, 1, ], zb, tolerance = 1e-10)
  # loci: those that germinate carry the frequencies of the bank, not those of the pool
  st <- bank_random_state(evolution_control(loci = bank_loci), 46)
  lost <- st$n > 0 & st$bank > 0
  st$n[lost] <- 0L
  st$lp[rep(lost, 20)] <- NA_real_
  st$z[lost] <- NA_real_
  st$vg[lost] <- NA_real_
  pb <- st$bank_lp
  bank_step_to_pool(st, 26)
  mc_step_dormancy(st)
  back <- rep(lost & st$n > 0, 20)
  expect_gt(sum(back), 0)
  expect_identical(st$lp[back], pb[back])
  expect_gt(max(abs(st$lp[back] - st$pool_p[back])), 0.01)
  expect_identical(st$vg[lost & st$n > 0], loci_variance(pb, bank_loci)[lost & st$n > 0])
})

test_that("with two classes the bank counts as residents (P5)", {
  st <- bank_random_state(evolution_control(genetic_var = 4, immigrant_selection = "two_class"),
                          47)
  bank_step_to_pool(st, 26)
  q <- st$imm_share
  zi <- st$imm_z
  n <- st$n
  bank <- st$bank
  z <- st$z
  zb <- st$bank_z
  two <- q > 0 & bank > 0
  expect_gt(sum(two), 0)
  mc_step_dormancy(st)
  expect_equal(st$imm_share[two], (q * n / (n + bank))[two], tolerance = 1e-12)
  expect_identical(st$imm_share[bank == 0], q[bank == 0])
  expect_identical(st$imm_z, zi)
  # the mean of the residents that the engine recovers from the pooled mean is that of the
  # residents among the active individuals and of the bank
  res <- (z - q * zi) / (1 - q)
  expect_equal(((st$z - st$imm_share * zi) / (1 - st$imm_share))[two & st$n > 0],
               (((1 - q) * n * res + bank * zb) / ((1 - q) * n + bank))[two & st$n > 0],
               tolerance = 1e-10)
  # several traits: the same share
  set.seed(48)
  land <- landscape_implicit(n_sites = 12, env_range = c(35, 65))
  sp <- c("A", "B", "C")
  tr <- data.frame(optimum = c(40, 50, 60), sigma = 15, r_max = c(5, 5, 5), row.names = sp)
  st <- mc_state(matrix(1, 12, 3), matrix(0.02, 3, 3, dimnames = list(sp, sp)), 0.05,
                 n_steps = 27, species = sp,
                 evolution = evolution_control(
                   genetic_var = matrix(c(4, 1.5, 1.5, 3), 2), immigrant_selection = "two_class",
                   env = cbind(a = land$env, b = rev(land$env)),
                   traits = list(a = tr, b = transform(tr, r_max = 1))),
                 dormancy = dormancy_control(0.3, 0.9))
  for (step in 1:25) mc_step(st, step)
  bank_step_to_pool(st, 26)
  q <- st$imm_share
  two <- q > 0 & st$bank > 0
  expected <- (q * st$n / (st$n + st$bank))[two]
  expect_gt(sum(two), 0)
  mc_step_dormancy(st)
  expect_equal(st$imm_share[two], expected, tolerance = 1e-12)
})

test_that("selection of immigrants leaves the bank as it is (P5)", {
  set.seed(49)
  land <- landscape_grid(side = 4)
  st <- bank_random_state(evolution_control(genetic_var = 4), 50, land = land)
  copy <- function(st) list2env(as.list(st, all.names = TRUE), parent = parent.env(st))
  off <- copy(st)
  on <- copy(st)
  on$ev$imm_sel <- TRUE
  set.seed(51)
  mc_step(off, 26)
  set.seed(51)
  mc_step(on, 26)
  expect_gt(sum(off$bank > 0), 0)
  expect_identical(on$bank, off$bank)
  expect_identical(on$bank_z, off$bank_z)
  # the setting acts on the active individuals in this step
  expect_gt(sum(abs(on$z - off$z) > 0, na.rm = TRUE), 0)
})

test_that("every option of evolution runs with a bank, whose state goes with it (P6)", {
  set.seed(52)
  land <- landscape_grid(side = 4)
  tr <- species_traits(4)
  run <- function(evolution, traits = tr, ...) {
    simulate_metacommunity(land, traits, alpha = matrix(0.05, 4, 4), n_steps = 30,
                           extirpation = 0.1, disturbance = 0.1, record_steps = c(15, 30),
                           evolution = evolution,
                           dormancy = dormancy_control(0.3, 0.8, bank_disturbance = 0.5), ...)
  }
  sim <- run(evolution_control(genetic_var = 1, mutation_var = 0.01))
  expect_identical(is.na(sim$evolution$bank_genetic_variance), sim$bank == 0)
  expect_identical(is.na(sim$evolution$bank_genetic), sim$bank == 0)
  expect_true(any(sim$bank > 0 & sim$abundance == 0))
  sim <- run(evolution_control(loci = list(n = 20, effect = 2.5, mutation = 1e-3)))
  expect_identical(is.na(sim$evolution$bank_allele_frequency[, , 1]), sim$bank == 0)
  expect_identical(dimnames(sim$evolution$bank_allele_frequency),
                   dimnames(sim$evolution$allele_frequency))
  expect_equal(sim$evolution$bank_genetic,
               2 * 2.5 * rowSums(sim$evolution$bank_allele_frequency, dims = 2))
  expect_identical(is.na(sim$evolution$bank_history), sim$bank_history == 0)
  for (selection in list(TRUE, "two_class")) {
    sim <- run(evolution_control(genetic_var = 1, immigrant_selection = selection))
    expect_identical(is.na(sim$evolution$bank_genetic), sim$bank == 0)
    expect_true(any(sim$bank > 0))
  }
  sim <- run(evolution_control(genetic_var = diag(2)), traits = list(a = tr, b = tr),
             env = cbind(a = land$env, b = rev(land$env)))
  expect_identical(is.na(sim$evolution$bank_genetic[, , "b"]), sim$bank == 0)
  expect_identical(is.na(sim$evolution$bank_history[, , "a", ]), sim$bank_history == 0)
  expect_true(any(sim$bank > 0 & sim$abundance == 0))
  # what stays refused: settings that are not from evolution_control(), and the lottery
  expect_error(run(list(genetic_var = 1)), "must come from `evolution_control\\(\\)`")
  expect_error(run(evolution_control(genetic_var = 1), recruitment = "lottery",
                   microsites = 50),
               "`dormancy` does not work with `recruitment = \"lottery\"`")
})
