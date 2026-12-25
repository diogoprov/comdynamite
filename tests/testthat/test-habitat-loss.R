# habitat_time: sites lost (and restored) during the run

hl_flat <- function(m = 9) {
  list(ls = landscape_grid(sqrt(m)),
       tr = data.frame(optimum = c(0, 0), sigma = Inf, r_max = 2, row.names = c("a", "b")),
       alpha = matrix(0.01, 2, 2, dimnames = list(c("a", "b"), c("a", "b"))),
       init = matrix(50L, m, 2, dimnames = list(NULL, c("a", "b"))))
}

hl_run <- function(habitat_time = NULL, n_steps = 30, ...) {
  s <- hl_flat()
  simulate_metacommunity(s$ls, s$tr, s$alpha, n_steps = n_steps, dispersal = 0.1,
                         initial = s$init, record_steps = seq_len(n_steps),
                         habitat_time = habitat_time, ...)
}

# deterministic flows on three sites, one species: exact numbers
hl_det <- function(habitat_time = NULL, rule = "passive", n_steps = 1, seed_steps = numeric(0),
                   dispersal = 0.2) {
  troph <- trophic_control(matrix(0, dimnames = list("a", "a")), deterministic = TRUE,
                           threshold = 0)
  mc_dynamics(matrix(log(2), 3, 1), matrix(0, dimnames = list("a", "a")), dispersal = dispersal,
              n_steps = n_steps, seed_steps = seed_steps, disp_matrix = (1 - diag(3)) / 2,
              species = "a", trophic = troph, record_steps = seq_len(n_steps),
              initial = matrix(c(10, 20, 40), 3, 1, dimnames = list(NULL, "a")),
              dispersal_rule = rule, habitat_time = habitat_time)
}

test_that("habitat everywhere gives the run without habitat_time", {
  set.seed(1)
  a <- hl_run()
  set.seed(1)
  b <- hl_run(matrix(TRUE, 9, 30))
  set.seed(1)
  d <- hl_run(function(step) rep(1, 9))
  expect_identical(a$history, b$history)
  expect_identical(a$history, d$history)
})

test_that("lost sites are emptied, stay empty, and are recolonised once restored", {
  h <- matrix(TRUE, 9, 30)
  h[1:4, 11:20] <- FALSE
  set.seed(2)
  sim <- hl_run(h)
  total <- apply(sim$history, c(1, 3), sum)
  expect_true(all(total[1:4, 11:20] == 0))
  expect_true(all(total[1:4, 10] > 0))
  expect_true(all(total[5:9, ] > 0))
  expect_true(all(total[1:4, 30] > 0))
  expect_identical(sim$habitat_time, h)
  # the same loss given as a function of the step
  set.seed(2)
  fun <- hl_run(function(step) !(seq_len(9) <= 4 & step >= 11 & step <= 20))
  expect_identical(sim$history, fun$history)
})

test_that("the flows to the other sites do not change and arrivals in a lost site die", {
  h <- matrix(c(TRUE, TRUE, FALSE), 3, 1)
  base <- hl_det()$abundance[, 1]
  lost <- hl_det(h)$abundance[, 1]
  expect_equal(unname(lost), unname(c(base[1:2], 0)))
  # by hand from the abundances after growth (a run without dispersal): 20% leave, half to
  # each other site; those of sites 1 and 2 that go to site 3 die, and its emigrants arrive
  g <- unname(hl_det(dispersal = 0)$abundance[, 1])
  expect_equal(sum(lost[1:2]), sum(g[1:2]) - 0.1 * sum(g[1:2]) + 0.2 * g[3])
  # with habitat selection, emigrants do not choose the lost site: none of sites 1 and 2 is
  # lost, and those of site 3 may settle there
  sel <- hl_det(h, rule = "habitat_selection")$abundance[, 1]
  expect_equal(unname(sel[3]), 0)
  expect_gte(sum(sel[1:2]), sum(g[1:2]) - 1e-9)
})

test_that("habitat selection closes lost sites on top of the sites not yet open", {
  hab_lost <- c(FALSE, TRUE, FALSE)
  expect_identical(habitat_open(NULL, hab_lost, 2), matrix(!hab_lost, 3, 2))
  open_to <- matrix(c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE), 3, 2)
  expect_identical(habitat_open(open_to, hab_lost, 2),
                   matrix(c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE), 3, 2))
})

test_that("seeds do not reach lost sites, and with evolution their populations are gone", {
  h <- matrix(TRUE, 9, 5)
  h[1, ] <- FALSE
  s <- hl_flat()
  set.seed(3)
  sim <- simulate_metacommunity(s$ls, s$tr, s$alpha, n_steps = 5, seed_steps = 1:5,
                                seed_mean = 5, dispersal = 0, habitat_time = h,
                                record_steps = 1:5,
                                evolution = evolution_control(1))
  expect_true(all(sim$history[1, , ] == 0))
  expect_true(all(sim$history[-1, , 5] > 0))
  expect_true(all(is.na(sim$evolution$genetic[1, ])))
  # deterministic seeds, by hand: none in the lost site
  seeded <- hl_det(matrix(c(TRUE, TRUE, FALSE), 3, 1), seed_steps = 1)
  expect_equal(unname(seeded$abundance[3, 1]), 0)
})

test_that("dormant banks of lost sites are lost", {
  h <- matrix(TRUE, 9, 20)
  h[1:2, 10:20] <- FALSE
  set.seed(4)
  sim <- hl_run(h, n_steps = 20, dormancy = dormancy_control(0.5, 0.9))
  expect_true(all(sim$bank[1:2, ] == 0))
  expect_true(any(sim$bank[-(1:2), ] > 0))
  # with evolution, the genetic means of the lost banks are gone too
  set.seed(4)
  ev <- hl_run(h, n_steps = 20, dormancy = dormancy_control(0.5, 0.9),
               evolution = evolution_control(1))
  expect_true(all(ev$bank[1:2, ] == 0))
  expect_true(all(is.na(ev$evolution$bank_genetic[1:2, ])))
  expect_false(all(is.na(ev$evolution$bank_genetic[-(1:2), ])))
})

test_that("simulate_evolving_metacommunity() loses habitat too", {
  ls <- landscape_grid(3)
  anc <- data.frame(optimum = 50, sigma = Inf, r_max = 2, row.names = "sp1")
  h <- matrix(TRUE, 9, 10)
  h[1:3, 5:10] <- FALSE
  set.seed(5)
  sim <- simulate_evolving_metacommunity(
    ls, anc, speciation_control("geographic", Inf), dispersal = 0.1, n_steps = 10,
    initial = matrix(50L, 9, 1, dimnames = list(NULL, "sp1")), habitat_time = h)
  expect_true(all(sim$abundance[1:3, ] == 0))
  expect_true(all(sim$abundance[4:9, ] > 0))
  expect_identical(sim$habitat_time, h)
})

test_that("habitat_time is checked", {
  expect_error(hl_run(matrix(TRUE, 8, 30)), "one row per site")
  expect_error(hl_run(matrix(TRUE, 9, 29)), "one row per site")
  expect_error(hl_run(c(TRUE, FALSE)), "logical matrix")
  expect_error(hl_run(matrix(NA, 9, 30)), "no NA")
  expect_error(hl_run(matrix(2, 9, 30)), "1 or 0")
  expect_error(hl_run(function(step) TRUE), "one value per site")
  late <- function(step) if (step < 3) rep(TRUE, 9) else rep("x", 9)
  expect_error(hl_run(late), "at step 3")
})
