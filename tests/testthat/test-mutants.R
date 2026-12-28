# Internal results that no other test pinned down, found by changing one operator or constant
# of the engine at a time (data-raw/bughunt_mutants.R): each expectation is computed by hand,
# from the equations of the help, and fails for the changed code.

test_that("immigrants_selected() gives the moments of the immigrants, source by source", {
  em <- cbind(a = c(10, 4, 0), b = c(0, 6, 8))
  za <- cbind(a = c(40, 52, 70), b = c(30, 55, 61))
  pa <- za + cbind(c(1, -2, 0), c(0, 3, -1))
  vg <- cbind(c(2, 3, 9), c(9, 4, 5))
  e <- c(45, 50, 58)
  width <- c(120, 200)
  kernel <- matrix(c(0, 0.7, 0.3, 0.4, 0, 0.6, 0.5, 0.5, 0), 3, byrow = TRUE)
  out <- immigrants_selected(em, za, pa, e, width, kernel, vg)
  for (s in 1:2) for (i in 1:3) {
    flow <- em[, s] * kernel[, i] * exp(-(pa[, s] - e[i])^2 / (2 * width[s]))
    share <- flow / sum(flow)
    mean <- sum(share * za[, s])
    expect_equal(out$lambda[i, s], sum(flow))
    expect_equal(out$mean[i, s], mean)
    expect_equal(out$phenotype[i, s], sum(share * pa[, s]))
    expect_equal(out$variance[i, s], sum(share * vg[, s]))
    expect_equal(out$between[i, s], sum(share * (za[, s] - mean)^2))
  }
  # without emigrants every value is that of the residents, and nothing arrives
  none <- immigrants_selected(0 * em, za, pa, e, width, kernel, vg)
  expect_equal(none[c("lambda", "mean", "between", "phenotype", "variance")],
               list(lambda = unname(0 * em), mean = unname(za), between = unname(0 * em),
                    phenotype = unname(pa), variance = unname(vg)), ignore_attr = TRUE)
})

test_that("variance_update_sexual() follows the recursion of Bulmer (1971) by hand", {
  ev <- list(vm = c(0.5, 0.2), nu = 0.8)
  g <- cbind(c(4, 6), c(3, 5))
  d <- cbind(c(-1, -0.5), c(-0.2, 0))
  n <- cbind(c(20, 50), c(10, 100))
  width <- cbind(c(100, 100), c(60, 60))
  for (f in c(1, 0.25)) {
    out <- variance_update_sexual(g, d, n, width, ev, 1:2, f)
    keep <- (1 - 1 / (2 * 0.8 * n))^f
    genic <- (g - d) * keep + f * rep(ev$vm, each = 2)
    linkage <- d * keep * 0.5^f - (1 - 0.5^f) * g^2 / width
    expect_equal(out$d, linkage)
    expect_equal(out$g, genic + linkage)
  }
  # positive disequilibrium does not arise, whatever the start
  expect_equal(variance_update_sexual(g, abs(d) + 1, n, width, ev, 1:2, 1)$d, 0 * d)
})

test_that("the trophic multipliers and their slopes are those of the functions given", {
  trait <- list(has = c(FALSE, TRUE), axis = rbind(c(NA, NA), c(1L, 1L)),
                lo = rbind(c(NA, NA), c(0, 0)), hi = rbind(c(NA, NA), c(10, 10)),
                consumption = list(NULL, function(z) 1 + z^2),
                vulnerability = list(NULL, function(z) exp(-z / 5)))
  x <- cbind(c(3, 4), c(2, 7))
  out <- trophic_trait_multipliers(x, trait, 1:2)
  expect_equal(out$consumption, cbind(1, 1 + x[, 2]^2))
  expect_equal(out$vulnerability, cbind(1, exp(-x[, 2] / 5)))
  expect_equal(out$d_consumption, cbind(0, 2 * x[, 2]), tolerance = 1e-6)
  expect_equal(out$d_vulnerability, cbind(0, -exp(-x[, 2] / 5) / 5), tolerance = 1e-6)
  # an individual against the background of its site
  field <- list(intake = cbind(c(1, 2), c(3, 4)), busy = cbind(c(0.1, 0.2), c(0.3, 0.4)),
                interf = cbind(c(0, 0.5), c(0.6, 0.7)), pressure = cbind(c(5, 6), c(7, 8)))
  rate <- trophic_class_rate(x, field, trait, 1:2)
  gain <- function(z, i) (1 + z^2) * field$intake[i, 2] /
    (1 + (1 + z^2) * field$busy[i, 2] + field$interf[i, 2])
  loss <- function(z, i) exp(-z / 5) * field$pressure[i, 2]
  slope <- function(f, z, i) (f(z + 1e-4, i) - f(z - 1e-4, i)) / 2e-4
  for (i in 1:2) {
    z <- x[i, 2]
    expect_equal(rate$w[i, 2], gain(z, i) - loss(z, i))
    expect_equal(rate$consumption[i, 2], slope(gain, z, i), tolerance = 1e-6)
    expect_equal(rate$vulnerability[i, 2], -slope(loss, z, i), tolerance = 1e-6)
  }
})

test_that("the per capita result of trophic_lambda() is the abundance divided by its start", {
  troph <- list(handling = matrix(0.1, 2, 2), efficiency = matrix(0.3, 2, 2),
                attack = rbind(c(0, 0), c(0.2, 0)), consumer = c(FALSE, TRUE), dt = 0.5,
                mortality = c(0, 0.4))
  n <- cbind(c(20, 5), c(4, 9))
  intake <- 0.3 * 0.2 * n[, 1] / (1 + 0.2 * 0.1 * n[, 1])
  growth <- exp((intake - 0.4) * 0.5)
  expect_equal(trophic_lambda(n, n, troph, 1:2)[, 2], n[, 2] * growth)
  expect_equal(trophic_lambda(n, 0 * n + 1, troph, 1:2, per_capita = TRUE)[, 2], growth)
})

test_that("a niche of infinite breadth has no cost of the variance, by population too", {
  p <- cbind(c(40, 50), c(40, 50))
  r <- evolution_growth_cells(p, c(45, 45), c(10, Inf), c(3, 4), cbind(c(4, 9), c(4, 9)))
  expect_equal(r[, 2], c(4, 4))
  expect_equal(r[, 1], 3 * sqrt(100 / c(104, 109)) * exp(-25 / (2 * c(104, 109))))
})

test_that("species without variance cannot start away from their optimum, however little", {
  sites <- c("s1", "s2")
  species <- c("a", "b")
  pool <- matrix(c(40, 40, 60, 60), 2, dimnames = list(sites, species))
  given <- pool
  given[1, "b"] <- 60.5
  start <- function(given, pool, fixed) {
    initial_means(list(initial_mean = given), pool, sites, species, fixed)
  }
  expect_error(start(given, pool, c(FALSE, TRUE)), "keep their optimum")
  expect_equal(start(given, pool, c(TRUE, FALSE)), given)
  # with several traits, a change in any of them counts
  deep <- function(x, y) array(c(x, y), c(2, 2, 2), dimnames = list(sites, species, NULL))
  expect_error(start(deep(pool, given), deep(pool, pool), c(FALSE, TRUE)), "keep their optimum")
  expect_equal(start(deep(pool, given), deep(pool, pool), c(TRUE, FALSE)), deep(pool, given))
})
