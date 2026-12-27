tr_setup <- function() {
  set.seed(1)
  ls <- landscape_grid(4)
  tr <- ape::rcoal(5)
  list(ls = ls, traits = species_traits(tr), alpha = competition_matrix(tr, "phylo"))
}

tr_zero <- function(species) matrix(0, length(species), length(species),
                                    dimnames = list(species, species))

test_that("results are unchanged without consumers", {
  s <- tr_setup()
  set.seed(2)
  plain <- simulate_metacommunity(s$ls, s$traits, s$alpha, n_steps = 60)
  set.seed(2)
  zero <- simulate_metacommunity(s$ls, s$traits, s$alpha, n_steps = 60,
                                 trophic = trophic_control(tr_zero(rownames(s$traits))))
  expect_identical(plain$abundance, zero$abundance)
  expect_s3_class(zero$trophic, "trophic_control")
})

test_that("consumers reduce their prey and persist on them", {
  s <- tr_setup()
  sp <- rownames(s$traits)
  a <- tr_zero(sp)
  a[sp[1], sp[2:3]] <- 0.05
  troph <- trophic_control(a, efficiency = 0.5, mortality = 0.5)
  expect_identical(unname(troph$consumer), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  set.seed(2)
  plain <- simulate_metacommunity(s$ls, s$traits, s$alpha, n_steps = 100)
  set.seed(2)
  fed <- simulate_metacommunity(s$ls, s$traits, s$alpha, n_steps = 100, trophic = troph)
  expect_lt(sum(fed$abundance[, sp[2:3]]), sum(plain$abundance[, sp[2:3]]))
  expect_gt(sum(fed$abundance[, sp[1]]), 0)
  expect_output(print(troph), "1 consumers, 4 basal species, 2 links")
  expect_output(shown <- print(trophic_control(a, deterministic = TRUE)), "deterministic")
  expect_identical(shown$deterministic, TRUE)
})

test_that("one step matches a hand calculation", {
  sp <- c("R", "C")
  a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(sp, sp))
  h <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  troph <- trophic_control(a, handling = h, efficiency = 0.4, mortality = 0.3,
                           step_length = 0.1, deterministic = TRUE)
  out <- mc_dynamics(matrix(c(2, 1), 1), matrix(c(0.1, 0, 0, 0), 2), dispersal = 0,
                     n_steps = 1, seed_steps = numeric(0),
                     initial = matrix(c(5, 2), 1, dimnames = list(NULL, sp)), species = sp,
                     trophic = troph)
  f <- 2 * 5 / (1 + 2 * 0.5 * 5)
  expect_equal(out$abundance[1, "C"], 2 * exp((0.4 * f - 0.3) * 0.1))
  expect_equal(out$abundance[1, "R"], 2 * 5 / (1 + 0.1 * 5) * exp(-f * 2 / 5 * 0.1))
})

test_that("the deterministic mode approaches the equations of Haegeman & Loreau", {
  # one consumer on a logistic resource in one site: equilibrium R = m / (e c), N = b (B - R) / c
  sp <- c("R", "C")
  a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(sp, sp))
  dt <- 0.02
  troph <- trophic_control(a, mortality = 1, step_length = dt, deterministic = TRUE)
  out <- mc_dynamics(matrix(c(1 + dt, 1), 1), matrix(c(dt, 0, 0, 0), 2), dispersal = 0,
                     n_steps = 5000, seed_steps = numeric(0),
                     initial = matrix(c(1, 0.1), 1, dimnames = list(NULL, sp)), species = sp,
                     trophic = troph)
  expect_equal(out$abundance[1, "R"], 0.5, tolerance = 0.02)
  expect_equal(out$abundance[1, "C"], 0.25, tolerance = 0.02)
  # attack rates by site, and populations below the threshold lost
  att <- array(0, c(2, 2, 2), list(sp, sp, c("site1", "site2")))
  att["C", "R", "site1"] <- 2
  troph <- trophic_control(att, mortality = 1, step_length = dt, deterministic = TRUE,
                           threshold = 1e-3)
  out <- mc_dynamics(matrix(c(1 + dt, 1), 2, 2, byrow = TRUE), matrix(c(dt, 0, 0, 0), 2),
                     dispersal = 0, n_steps = 2000, seed_steps = numeric(0),
                     initial = matrix(c(1, 1, 0.1, 0.1), 2, dimnames = list(NULL, sp)),
                     species = sp, trophic = troph)
  expect_gt(out$abundance["site1", "C"], 0.1)
  expect_identical(out$abundance["site2", "C"], 0)
  expect_equal(out$abundance["site2", "R"], 1, tolerance = 1e-6)
})

test_that("deterministic dispersal mixes two sites at the expected rate", {
  troph <- trophic_control(tr_zero("x"), step_length = 1, deterministic = TRUE, threshold = 0)
  out <- mc_dynamics(matrix(1, 2, 1), matrix(0), dispersal = 0.1, n_steps = 1,
                     seed_steps = numeric(0), initial = matrix(c(10, 0), 2,
                                                               dimnames = list(NULL, "x")),
                     species = "x", trophic = troph)
  expect_equal(c(out$abundance), c(9, 1))
  grid <- landscape_grid(2, disp_scale = 1)
  out <- mc_dynamics(matrix(1, 4, 1), matrix(0), dispersal = 0.2, n_steps = 1,
                     disp_matrix = grid$dispersal, seed_steps = 1, seed_mean = 0.5,
                     initial = matrix(c(4, 0, 0, 0), 4, dimnames = list(NULL, "x")),
                     species = "x", trophic = troph)
  expect_equal(sum(out$abundance), 4 + 4 * 0.5)
})

test_that("the deterministic mode respects sites that open later", {
  troph <- trophic_control(tr_zero("x"), deterministic = TRUE, threshold = 0)
  start <- matrix(c(10, 0, 0), 3, dimnames = list(NULL, "x"))
  opens <- matrix(c(1, 1, 3), 3, dimnames = list(NULL, "x"))
  out <- mc_dynamics(matrix(1, 3, 1), matrix(0), dispersal = 0.2, n_steps = 2,
                     seed_steps = numeric(0), initial = start, pool_from = opens,
                     species = "x", record_steps = 1:2, trophic = troph)
  # emigrants that would go to the closed third site stay home, and nothing is lost
  expect_equal(out$history[, , 1], c(9, 1, 0), ignore_attr = TRUE)
  expect_equal(sum(out$abundance), 10)
  grid <- landscape_grid(2, disp_scale = 1)
  out <- mc_dynamics(matrix(1, 4, 1), matrix(0), dispersal = 0.2, n_steps = 1,
                     disp_matrix = grid$dispersal, seed_steps = numeric(0),
                     initial = matrix(c(4, 0, 0, 0), 4, dimnames = list(NULL, "x")),
                     pool_from = matrix(c(1, 1, 1, 5), 4, dimnames = list(NULL, "x")),
                     species = "x", trophic = troph)
  expect_identical(out$abundance[4, 1], 0)
  expect_equal(sum(out$abundance), 4)
})

test_that("consumers that die out leave basal species as without them", {
  sp <- c("R", "C")
  att <- array(0, c(2, 2, 2), list(sp, sp, NULL))
  att["C", "R", ] <- 2
  troph <- trophic_control(att, mortality = 1, deterministic = TRUE)
  start <- matrix(c(1, 1, 0, 0), 2, dimnames = list(NULL, sp))
  with_c <- mc_dynamics(matrix(c(2, 1), 2, 2, byrow = TRUE), diag(c(0.1, 0)), dispersal = 0,
                        n_steps = 30, seed_steps = numeric(0), initial = start, species = sp,
                        trophic = troph)
  expect_equal(unname(with_c$abundance[, "R"]), c(10, 10), tolerance = 1e-6)
})

test_that("inputs are checked", {
  sp <- c("a", "b")
  a <- tr_zero(sp)
  expect_error(trophic_control(matrix(1, 2, 2)), "square numeric matrix")
  bad <- a
  bad[1, 1] <- 1
  expect_error(trophic_control(bad), "cannot eat itself")
  bad <- a
  bad[1, 2] <- -1
  expect_error(trophic_control(bad), "square numeric matrix")
  expect_error(trophic_control(a, handling = 1:2), "one value or a matrix")
  expect_error(trophic_control(a, handling = matrix(1, 3, 3)), "one value or a matrix")
  expect_error(trophic_control(a, efficiency = -1), "0 or more")
  # names of the matrices: those of `attack` in any order, or none
  h <- matrix(1:4, 2, dimnames = list(c("b", "a"), c("b", "a")))
  expect_equal(trophic_control(a, handling = h)$handling, h[sp, sp])
  expect_equal(unname(trophic_control(a, handling = unname(h))$handling), unname(h))
  for (nm in list(list(c("a", "z"), c("a", "z")), list(sp, NULL), list(NULL, sp))) {
    dimnames(h) <- nm
    expect_error(trophic_control(a, handling = h), "rows and columns of `handling`")
    expect_error(trophic_control(a, efficiency = h), "rows and columns of `efficiency`")
  }
  expect_error(trophic_control(tr_zero(c("a", "a"))), "appear once")
  expect_error(trophic_control(tr_zero(c("a", ""))), "a name that is not empty")
  expect_error(trophic_control(tr_zero(c("a", NA))), "appear once")
  # what is not a square numeric matrix named by species on rows and columns
  bad_attack <- list(replace(a, 3, NA), replace(a, 3, Inf), a > 0, as.data.frame(a), NULL, 1:4,
                     unname(a), matrix(0, 2, 2, dimnames = list(sp, NULL)),
                     matrix(0, 2, 2, dimnames = list(sp, rev(sp))),
                     matrix("0", 2, 2, dimnames = list(sp, sp)),
                     matrix(0, 2, 3, dimnames = list(sp, c(sp, "c"))),
                     array(0, c(2, 2, 2, 2), list(sp, sp, NULL, NULL)),
                     array(0, c(2, 2, 0), list(sp, sp, NULL)))
  for (x in bad_attack) expect_error(trophic_control(x), "square numeric matrix")
  expect_error(trophic_control(array(c(0, 0, 0, 0, 1, 0, 0, 0), c(2, 2, 2), list(sp, sp, NULL))),
               "cannot eat itself")
  expect_error(trophic_control(array(0, c(2, 2, 2), list(sp, sp, c("s", "s")))),
               "sites of an array in `attack` must have different names")
  expect_error(trophic_control(a, mortality = matrix(0, 2, 2, dimnames = list(c("s", "s"), sp))),
               "sites of a matrix `mortality` must have different names")
  expect_error(trophic_control(a, mortality = matrix(0, 0, 2)), "matrix `mortality`")
  # values that are missing, infinite, negative or of another kind
  for (x in list(NA, NA_real_, Inf, -1, "1", TRUE, NULL, array(0, c(2, 2, 2)),
                 as.data.frame(a))) {
    expect_error(trophic_control(a, handling = x), "`handling` must")
    expect_error(trophic_control(a, efficiency = x), "`efficiency` must")
  }
  for (x in list(NA, NA_real_, Inf, -1, "1", NULL, list(1, 2), c(1, NA), array(0, c(2, 2, 2)))) {
    expect_error(trophic_control(a, mortality = x), "`mortality` must be one rate")
    expect_error(trophic_control(a, interference = x), "`interference` must be one rate")
  }
  expect_error(trophic_control(a, interference = matrix(0, 2, 2)), "`interference` must")
  expect_error(trophic_control(a, interference = function(step) 0), "`interference` must")
  expect_error(trophic_control(a, mortality = c(a = 1, a = 2)), "names of `mortality`")
  for (x in list(NA, Inf, -1, c(1, 2), "1", NULL)) {
    expect_error(trophic_control(a, step_length = x), "`step_length` must be one finite number")
  }
  for (x in list(NA, Inf, NaN, c(1, 2), "1", NULL)) {
    expect_error(trophic_control(a, threshold = x), "`threshold` must be one finite number")
  }
  for (x in list("yes", 1, c(TRUE, FALSE), NULL)) {
    expect_error(trophic_control(a, deterministic = x), "`deterministic` must be TRUE or FALSE")
  }
  expect_error(trophic_control(a, basal = "logistic"))
  # the default of `basal`, and what the settings hold
  expect_null(trophic_control(a)$basal)
  expect_identical(trophic_control(a, basal = "ricker")$basal, "ricker")
  expect_output(print(trophic_control(a, basal = "ricker")), "Basal growth: Ricker")
  expect_error(trophic_control(a, mortality = c(1, 2, 3)), "one rate")
  expect_error(trophic_control(a, mortality = c(x = 1, y = 2)), "names of `mortality`")
  expect_identical(unname(trophic_control(a, mortality = c(b = 2, a = 1))$mortality), c(1, 2))
  expect_error(trophic_control(a, step_length = 0), "step_length")
  expect_error(trophic_control(a, deterministic = NA), "deterministic")
  expect_error(trophic_control(a, threshold = -1), "threshold")
  r <- matrix(1, 2, 2)
  expect_error(mc_dynamics(r, diag(2), 0.1, n_steps = 1, species = sp, trophic = list()),
               "trophic_control")
  expect_error(mc_dynamics(r, diag(2), 0.1, n_steps = 1, species = c("a", "z"),
                           trophic = trophic_control(a)), "name the species")
  expect_error(mc_dynamics(r, diag(2), 0.1, n_steps = 1, species = sp, recruitment = "lottery",
                           microsites = 10, trophic = trophic_control(a, basal = "ricker")),
               "both are forms of the competition among basal species")
  arr <- array(0, c(2, 2, 3), list(sp, sp, NULL))
  expect_error(mc_dynamics(r, diag(2), 0.1, n_steps = 1, species = sp,
                           trophic = trophic_control(arr)), "one matrix per site")
  arr <- array(0, c(2, 2, 2), list(sp, sp, c("p", "q")))
  expect_error(mc_dynamics(r, diag(2), 0.1, n_steps = 1, species = sp,
                           trophic = trophic_control(arr)), "sites of `attack`")
  expect_error(mc_dynamics(r, diag(2), 0.1, n_steps = 1, species = sp, seed_steps = numeric(0),
                           initial = matrix(-1, 2, 2, dimnames = list(NULL, sp)),
                           trophic = trophic_control(a, deterministic = TRUE)), "zero or more")
  expect_error(mc_dynamics(r, diag(2), 0.1, n_steps = 1, species = sp, seed_steps = numeric(0),
                           pool = matrix(c(TRUE, FALSE), 2, 2, dimnames = list(NULL, sp)),
                           initial = matrix(0.5, 2, 2, dimnames = list(NULL, sp)),
                           trophic = trophic_control(a, deterministic = TRUE)), "outside")
})

test_that("interference among the other consumers only is a change of the coefficients", {
  # as the help says: 1 + a h R + c (N - 1), with a / (1 - c) and c / (1 - c)
  sp <- c("R", "C")
  a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(sp, sp))
  k <- 0.3
  troph <- trophic_control(a / (1 - k), handling = 0.5, efficiency = 0.4, mortality = 0.3,
                           step_length = 0.1, deterministic = TRUE, interference = k / (1 - k))
  out <- mc_dynamics(matrix(c(2, 1), 1), matrix(c(0.1, 0, 0, 0), 2), dispersal = 0, n_steps = 1,
                     seed_steps = numeric(0), species = sp, trophic = troph,
                     initial = matrix(c(5, 4), 1, dimnames = list(NULL, sp)))$abundance
  f <- 2 * 5 / (1 + 2 * 0.5 * 5 + k * (4 - 1))
  expect_equal(out[1, "C"], 4 * exp((0.4 * f - 0.3) * 0.1))
  expect_equal(out[1, "R"], 2 * 5 / (1 + 0.1 * 5) * exp(-f * 4 / 5 * 0.1))
})

test_that("enrichment destabilises a type II response at the threshold of the equations", {
  # Rosenzweig (1971): R* = m / (a (e - m h)), unstable above (e + m h) / (a h (e - m h));
  # data-raw/validation_trophic_type2.R checks the threshold itself
  sp <- c("R", "C")
  a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(sp, sp))
  dt <- 0.02
  top <- (0.5 + 0.4 * 0.4) / (2 * 0.4 * (0.5 - 0.4 * 0.4))
  low <- 0.4 / (2 * (0.5 - 0.4 * 0.4))
  resource <- function(cap) {
    r <- exp(cap * dt)
    troph <- trophic_control(a, handling = 0.4, efficiency = 0.5, mortality = 0.4,
                             step_length = dt, deterministic = TRUE, threshold = 0)
    out <- mc_dynamics(matrix(c(r, 1), 1), diag(c((r - 1) / cap, 0)), dispersal = 0,
                       n_steps = 15000, seed_steps = numeric(0), species = sp, trophic = troph,
                       initial = matrix(c(1.2 * low, 0.5), 1, dimnames = list(NULL, sp)),
                       record_steps = seq(12000, 15000, 25))
    out$history[1, "R", ]
  }
  expect_equal(range(resource(0.8 * top)), c(low, low), tolerance = 1e-3)
  expect_gt(diff(range(resource(1.3 * top))), low)
})

test_that("interference among consumers enters the functional response", {
  sp <- c("R", "C")
  a <- matrix(c(0, 2, 0, 0), 2, dimnames = list(sp, sp))
  h <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  run <- function(troph) {
    mc_dynamics(matrix(c(2, 1), 1), matrix(c(0.1, 0, 0, 0), 2), dispersal = 0, n_steps = 1,
                seed_steps = numeric(0),
                initial = matrix(c(5, 2), 1, dimnames = list(NULL, sp)), species = sp,
                trophic = troph)$abundance
  }
  troph <- trophic_control(a, handling = h, efficiency = 0.4, mortality = 0.3,
                           step_length = 0.1, deterministic = TRUE,
                           interference = c(R = 0, C = 0.7))
  expect_identical(unname(troph$interference), c(0, 0.7))
  out <- run(troph)
  f <- 2 * 5 / (1 + 2 * 0.5 * 5 + 0.7 * 2)
  expect_equal(out[1, "C"], 2 * exp((0.4 * f - 0.3) * 0.1))
  expect_equal(out[1, "R"], 2 * 5 / (1 + 0.1 * 5) * exp(-f * 2 / 5 * 0.1))
  # attack rates by site give the same step
  att <- array(a, c(2, 2, 1), list(sp, sp, NULL))
  site <- run(trophic_control(att, handling = h, efficiency = 0.4, mortality = 0.3,
                              step_length = 0.1, deterministic = TRUE, interference = 0.7))
  expect_equal(site, out)
  # without interference the settings are as before
  expect_null(trophic_control(a)$interference)
  expect_error(trophic_control(a, interference = -1), "one rate")
  expect_error(trophic_control(a, interference = c(x = 1, y = 2)), "names of `interference`")
})
