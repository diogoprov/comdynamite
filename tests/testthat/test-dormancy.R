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
                   microsites = 20), "lottery")
})

test_that("print() describes the settings", {
  x <- dormancy_control(c(a = 0.2, b = 0.4), 0.9, cue_half = c(a = NA, b = 3))
  expect_output(out <- print(x), "germination 0.2 to 0.4")
  expect_output(print(x), "half-saturation 3")
  expect_identical(out, x)
})
