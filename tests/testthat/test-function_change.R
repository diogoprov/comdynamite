# function_change(): the extended Price partition of Fox & Kerr (2012)

fk <- function(z0, z1) {
  sp <- union(names(z0), names(z1))
  d <- data.frame(site = "a", species = rep(sp, 2), step = rep(1:2, each = length(sp)),
                  abundance = c(z0[sp], z1[sp]))
  d$abundance[is.na(d$abundance)] <- 0
  function_change(d)
}
parts <- c("sre_loss", "sre_gain", "sce_loss", "sce_gain", "cde")

test_that("the five components add up to the change and match eqn 1 by hand", {
  res <- fk(c(a = 10, b = 5, c = 1), c(a = 12, b = 5, d = 8))
  expect_s3_class(res, "function_change")
  expect_equal(sum(res[parts]), res$total)
  expect_equal(res$total, 25 - 16)
  # s = 3, s' = 3, s_c = 2, zbar = 16/3, zbar' = 25/3, zbar_c = 7.5, zbar'_c = 8.5
  expect_equal(res$sre_loss, (2 - 3) * 16 / 3)
  expect_equal(res$sre_gain, (3 - 2) * 25 / 3)
  expect_equal(res$sce_loss, 2 * (7.5 - 16 / 3))
  expect_equal(res$sce_gain, -2 * (8.5 - 25 / 3))
  expect_equal(res$cde, 2 * (8.5 - 7.5))
  expect_identical(c(res$s_from, res$s_to, res$shared), c(3, 3, 2))
})

test_that("the limiting cases of Fox & Kerr (2012, fig. 2)", {
  nonzero <- function(res) parts[abs(unlist(res[parts])) > 1e-12]
  # random loss: an average species lost, nothing else changes
  expect_identical(nonzero(fk(c(a = 2, b = 2), c(a = 2))), "sre_loss")
  # random gain
  expect_identical(nonzero(fk(c(a = 2), c(a = 2, b = 2))), "sre_gain")
  # non-random loss: a below-average species lost
  expect_identical(nonzero(fk(c(a = 2, b = 1), c(a = 2))), c("sre_loss", "sce_loss"))
  expect_gt(fk(c(a = 2, b = 1), c(a = 2))$sce_loss, 0)
  # non-random gain: an above-average species gained
  res <- fk(c(a = 2), c(a = 2, b = 4))
  expect_identical(nonzero(res), c("sre_gain", "sce_gain"))
  expect_gt(res$sce_gain, 0)
  # context dependence only
  expect_identical(nonzero(fk(c(a = 2, b = 1), c(a = 3, b = 1))), "cde")
})

test_that("baselines, simulations, mc_data and arrays", {
  set.seed(2)
  sim <- simulate_metacommunity(landscape_grid(3), species_traits(5),
                                competition_matrix(5, "none"), n_steps = 30,
                                record_steps = c(10, 20, 30), extirpation = 0.05)
  res <- function_change(sim)
  ok <- !is.na(res$cde)
  expect_equal(unname(rowSums(res[ok, parts])), res$total[ok])
  expect_identical(unique(res$from), c(10, 20))
  first <- function_change(sim, baseline = "first")
  expect_identical(unique(first$from), 10)
  expect_identical(unique(first$to), c(20, 30))
  expect_equal(function_change(sim$history), res, ignore_attr = TRUE)
  dat <- as_mc_data(sim)
  expect_equal(function_change(dat), res, ignore_attr = TRUE)
  expect_identical(function_change(sim, steps = c(10, 30))$to, rep(30, 9))
  # no shared species: only the total
  none <- fk(c(a = 2), c(b = 3))
  expect_true(all(is.na(none[parts])))
  expect_identical(none$total, 1)
})

test_that("individuals of a population share its abundance", {
  d <- data.frame(site = "a", species = c("a", "a", "b", "a", "b"), step = c(1, 1, 1, 2, 2),
                  abundance = c(4, 4, 2, 5, 2))
  expect_identical(function_change(d)$total, 1)
  d$abundance[2] <- 3
  expect_error(function_change(d), "share its abundance")
})

test_that("function_change() checks its input", {
  d <- data.frame(site = "a", species = "x", step = 1:2, abundance = c(1, 2))
  expect_error(function_change(d, value = "nope"), "nope")
  bad <- d
  bad$abundance[1] <- -1
  expect_error(function_change(bad), "non-negative")
  bad <- d
  bad$step[1] <- NA
  expect_error(function_change(bad), "numbers")
  expect_error(function_change(list(a = 1)), "must be a simulation")
  expect_error(function_change(mc_data(matrix(1, 1, 1, dimnames = list("a", "x")))),
               "no `series`")
  expect_error(function_change(array(1, c(1, 1, 2))), "named")
  expect_error(function_change(array(-1, c(1, 1, 2), list(NULL, NULL, c("step1", "step2")))),
               "non-negative")
  expect_identical(function_change(array(1, c(1, 1, 2), list(NULL, NULL, 1:2)))$site, "site1")
  expect_error(function_change(d, steps = 3), "at least two")
})
