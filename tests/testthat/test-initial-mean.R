# initial_mean of evolution_control(): genetic means at the start in each site

im_run <- function(evolution, m = 9, ...) {
  ls <- landscape_grid(sqrt(m))
  # flat niches, no drift and no founder sampling: the genetic means stay where they start
  tr <- data.frame(optimum = c(20, 60), sigma = Inf, r_max = 2, row.names = c("sp1", "sp2"))
  simulate_metacommunity(ls, tr, matrix(0.01, 2, 2, dimnames = list(rownames(tr), rownames(tr))),
                         n_steps = 3, record_steps = 1:3, dispersal = 0, seed_steps = 0,
                         initial = matrix(50L, m, 2, dimnames = list(NULL, rownames(tr))),
                         evolution = evolution, ...)
}

test_that("populations start from initial_mean, and NA or missing species from the optimum", {
  init <- matrix(c(1:9, rep(NA, 9)), 9, 2, dimnames = list(NULL, c("sp1", "sp2")))
  sim <- im_run(evolution_control(1, ne_ratio = Inf, founder = FALSE, initial_mean = init))
  expect_equal(unname(sim$evolution$history[, "sp1", 3]), 1:9)
  expect_equal(unname(sim$evolution$history[, "sp2", 3]), rep(60, 9))
  # one species, rows matched by name
  only <- matrix(5, 2, 1, dimnames = list(c("site9", "site2"), "sp2"))
  sim <- im_run(evolution_control(1, ne_ratio = Inf, founder = FALSE, initial_mean = only))
  expect_equal(unname(sim$evolution$genetic[, "sp2"]), c(60, 5, rep(60, 6), 5))
  expect_equal(unname(sim$evolution$genetic[, "sp1"]), rep(20, 9))
})

test_that("the optimum as initial_mean, or NULL, gives the run without it", {
  set.seed(4)
  a <- im_run(evolution_control(1))
  set.seed(4)
  b <- im_run(evolution_control(1, initial_mean = matrix(c(20, 60), 9, 2, byrow = TRUE)))
  set.seed(4)
  d <- im_run(evolution_control(1, initial_mean = NULL))
  expect_identical(a$evolution$history, b$evolution$history)
  expect_identical(a$evolution$history, d$evolution$history)
  expect_null(evolution_control(1)$initial_mean)
})

test_that("founders are sampled around initial_mean", {
  set.seed(5)
  sim <- im_run(evolution_control(4, ne_ratio = Inf, initial_mean = matrix(-30, 400, 2)),
                m = 400)
  z <- sim$evolution$genetic
  # 50 founders of variance 4: the mean of the founders has variance 4 / 50
  expect_equal(mean(z), -30, tolerance = 0.01)
  expect_equal(stats::var(as.vector(z)), 4 / 50, tolerance = 0.2)
})

test_that("several traits take an array of sites x species x traits", {
  ls <- landscape_grid(2)
  tr <- data.frame(optimum = 0, sigma = Inf, r_max = 2, row.names = "sp1")
  init <- array(c(1:4, 11:14), c(4, 1, 2))
  sim <- simulate_metacommunity(ls, list(a = tr, b = tr),
                                matrix(0.02, dimnames = list("sp1", "sp1")),
                                env = cbind(a = ls$env, b = 0), dispersal = 0, n_steps = 2,
                                seed_steps = 0,
                                initial = matrix(50L, 4, 1, dimnames = list(NULL, "sp1")),
                                evolution = evolution_control(diag(2), ne_ratio = Inf,
                                                              founder = FALSE,
                                                              initial_mean = init))
  expect_equal(unname(sim$evolution$genetic[, 1, ]), cbind(1:4, 11:14))
  bad <- evolution_control(diag(2), initial_mean = matrix(1, 4, 1))
  expect_error(simulate_metacommunity(ls, list(a = tr, b = tr),
                                      matrix(0.02, dimnames = list("sp1", "sp1")),
                                      env = cbind(a = ls$env, b = 0), n_steps = 1,
                                      evolution = bad), "3 dimensions")
  three <- evolution_control(diag(2), initial_mean = array(1, c(4, 1, 3)))
  expect_error(simulate_metacommunity(ls, list(a = tr, b = tr),
                                      matrix(0.02, dimnames = list("sp1", "sp1")),
                                      env = cbind(a = ls$env, b = 0), n_steps = 1,
                                      evolution = three), "one layer per trait")
})

test_that("initial_mean is checked", {
  expect_error(evolution_control(1, initial_mean = 1:3), "numeric matrix")
  expect_error(evolution_control(1, initial_mean = matrix(Inf, 2, 2)), "finite")
  expect_error(evolution_control(initial_mean = matrix(1, 2, 2),
                                 loci = list(n = 4, effect = 1, mutation = 1e-4)),
               "not available with `loci`")
  expect_error(im_run(evolution_control(1, initial_mean = matrix(1, 8, 2))), "one site per row")
  expect_error(im_run(evolution_control(1, initial_mean = matrix(1, 9, 3))),
               "one species per column")
  named <- matrix(1, 1, 1, dimnames = list("site1", "nope"))
  expect_error(im_run(evolution_control(1, initial_mean = named)), "species that are not")
  named <- matrix(1, 1, 1, dimnames = list("nowhere", "sp1"))
  expect_error(im_run(evolution_control(1, initial_mean = named)), "sites that are not")
  # a species without genetic variance keeps its optimum
  init <- matrix(c(1, NA), 9, 2, byrow = TRUE)
  expect_error(im_run(evolution_control(c(1, 0), initial_mean = matrix(1, 9, 2))),
               "without genetic variance.*sp2")
  expect_silent(im_run(evolution_control(c(1, 0), initial_mean = init)))
  ls <- landscape_grid(side = 2)
  expect_error(simulate_individuals(ls, data.frame(optimum = 50, sigma = 20, r_max = 5,
                                                   row.names = "sp1"),
                                    cbind(sp1 = rep(10, 4)), n_steps = 2,
                                    evolution = evolution_control(1,
                                                                  initial_mean = matrix(1, 4, 1))),
               "not available in `simulate_individuals")
})

test_that("simulate_evolving_metacommunity() starts from initial_mean", {
  ls <- landscape_grid(3)
  anc <- data.frame(optimum = 50, sigma = Inf, r_max = 2, row.names = "sp1")
  sim <- simulate_evolving_metacommunity(
    ls, anc, speciation_control("geographic", Inf), dispersal = 0, n_steps = 2,
    evolution = evolution_control(1, ne_ratio = Inf, founder = FALSE,
                                  initial_mean = matrix(30, 9, 1)),
    initial = matrix(50L, 9, 1, dimnames = list(NULL, "sp1")))
  expect_equal(unname(sim$evolution$genetic[, 1]), rep(30, 9))
})
