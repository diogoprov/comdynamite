local_ad <- function(...) {
  op <- options(comdynamite.cite = FALSE)
  on.exit(options(op))
  adaptive_dynamics(...)
}

test_that("adaptive_dynamics() classifies the four kinds of singular strategy", {
  css <- local_ad(function(y, x) (y - x) * (0.43 - x) - (y - x)^2)
  expect_s3_class(css, "adaptive_dynamics")
  expect_equal(css$singular$x, 0.43, tolerance = 1e-4)
  expect_identical(css$singular$type, "CSS")
  expect_true(css$singular$es && css$singular$cs)
  expect_identical(local_ad(function(y, x) (y - x) * (0.43 - x) + (y - x)^2)$singular$type,
                   "branching point")
  expect_identical(local_ad(function(y, x) (y - x) * (x - 0.43) - (y - x)^2)$singular$type,
                   "Garden of Eden")
  expect_identical(local_ad(function(y, x) (y - x) * (x - 0.43) + (y - x)^2)$singular$type,
                   "repeller")
  expect_true(is.na(css$direction))
  expect_named(css$pip, c("resident", "invader", "fitness"))
  expect_equal(nrow(css$pip), 101^2)
  expect_named(css$gradient, c("resident", "gradient"))
})

test_that("a singular strategy on a grid point is found once", {
  ad <- local_ad(function(y, x) (y - x) * (0.5 - x) - (y - x)^2)
  expect_equal(nrow(ad$singular), 1)
  expect_equal(ad$singular$x, 0.5)
})

test_that("without a singular strategy the direction of selection is reported", {
  up <- local_ad(function(y, x) y - x)
  expect_equal(nrow(up$singular), 0)
  expect_identical(up$direction, "upper")
  expect_identical(local_ad(function(y, x) x - y)$direction, "lower")
  flat <- local_ad(function(y, x) 0)
  expect_true(is.na(flat$direction))
  expect_output(print(up), "upper limit")
  expect_output(print(flat), "no interior singular strategy")
})

test_that("residents that cannot persist give NA and are drawn apart", {
  ad <- local_ad(function(y, x) if (x < 0.2) NA else (y - x) * (0.6 - x) - (y - x)^2)
  expect_true(any(is.na(ad$pip$fitness)))
  expect_equal(ad$singular$x, 0.6, tolerance = 1e-4)
  skip_if_not_installed("ggplot2", "3.5.0")
  p <- plot(ad)
  expect_s3_class(p, "ggplot")
  expect_true("resident absent" %in% levels(p$data$invades))
})

test_that("print() and plot() show the singular strategies", {
  ad <- local_ad(function(y, x) (y - x) * (0.43 - x) - (y - x)^2, range = c(0, 2), n = 21)
  expect_output(print(ad), "x\\* = 0.43: CSS")
  expect_output(expect_invisible(print(ad)))
  skip_if_not_installed("ggplot2", "3.5.0")
  p <- plot(ad)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$subtitle, "CSS")
  expect_null(plot(local_ad(function(y, x) y - x))$labels$subtitle)
})

test_that("the model of Guariento et al. (2026) gives their singular strategies", {
  p <- list(dN = 0.3, dP = 0.2, f = 4, g = 5, eN = 0.1, eP = 0.1, lambda = 1)
  fit <- function(K, a) function(invader, resident) with(p, {
    N <- dP / (eP * f * resident^a)
    R <- K - g * resident * N / lambda
    P <- (eN * g * resident * R - dN) / (f * resident^a)
    if (R <= 0 || P <= 0) {
      R <- dN / (eN * g * resident)
      P <- 0
    }
    eN * g * invader * R - f * invader^a * P - dN
  })
  x <- vapply(c(5, 10, 20, 50), function(K) {
    local_ad(fit(K, 2), range = c(0.01, 1), n = 101)$singular$x
  }, numeric(1))
  expect_equal(x, c(0.739, 0.370, 0.1845, 0.074), tolerance = 0.01)
  type <- vapply(c(5, 10, 20, 50), function(K) {
    local_ad(fit(K, 2), range = c(0.01, 1), n = 101)$singular$type
  }, character(1))
  expect_identical(type, rep("CSS", 4))
  expect_identical(local_ad(fit(10, 1), range = c(0.01, 1))$direction, "upper")
})

test_that("a zero of the gradient on the first or last inner grid value is found", {
  # the default grid has inner values 0.01, ..., 0.99
  first <- local_ad(function(y, x) (y - x) * (0.01 - x) - (y - x)^2)
  expect_equal(first$singular$x, 0.01)
  expect_identical(first$singular$type, "CSS")
  last <- local_ad(function(y, x) (y - x) * (0.99 - x) - (y - x)^2)
  expect_equal(last$singular$x, 0.99)
  expect_identical(last$singular$type, "CSS")
  # two singular strategies, one on the grid and one off it, come out in order
  two <- local_ad(function(y, x) (y - x) * (0.01 - x) * (x - 0.505))
  expect_equal(two$singular$x, c(0.01, 0.505), tolerance = 1e-6)
})

test_that("a zero of the gradient on the grid without a change of sign is not singular", {
  # D(x) = -(x - 0.5)^2 touches zero at 0.5
  touch <- local_ad(function(y, x) -(y - x) * (x - 0.5)^2)
  expect_equal(nrow(touch$singular), 0)
  expect_true(is.na(touch$direction))
  # next to residents that cannot persist the sign to one side is unknown
  gap <- local_ad(function(y, x) if (x < 0.5) NA else (y - x) * (0.5 - x))
  expect_equal(nrow(gap$singular), 0)
})

test_that("zero second derivatives give a degenerate strategy, not a branching point", {
  # d2W/dy2 = 0 exactly, dD/dx = -1
  flat <- local_ad(function(y, x) (y - x) * (0.43 - x))
  expect_equal(flat$singular$x, 0.43, tolerance = 1e-6)
  expect_true(is.na(flat$singular$es))
  expect_true(flat$singular$cs)
  expect_identical(flat$singular$type, "degenerate")
  expect_output(print(flat), "degenerate \\(ES NA, CS TRUE\\)")
  # dD/dx = 0 with D changing sign: D(x) = -(x - 0.43)^3, d2W/dy2 = -2
  cubic <- local_ad(function(y, x) -(y - x) * (x - 0.43)^3 - (y - x)^2)
  expect_true(cubic$singular$es)
  expect_true(is.na(cubic$singular$cs))
  expect_identical(cubic$singular$type, "degenerate")
  # the tolerance is relative to the largest second derivative: 1e-8 against 1 is zero with
  # the default and has a sign with tol = 0
  near <- function(y, x) (y - x) * (0.43 - x) - 1e-8 * (y - x)^2
  expect_identical(local_ad(near)$singular$type, "degenerate")
  expect_identical(local_ad(near, tol = 0)$singular$type, "CSS")
  # and it does not depend on the units of fitness
  expect_identical(local_ad(function(y, x) 1e6 * ((y - x) * (0.43 - x) - (y - x)^2))$singular$type,
                   "CSS")
  expect_named(flat$singular, c("x", "es", "cs", "type", "curvature", "convergence"))
  expect_equal(flat$singular$convergence, -1, tolerance = 1e-6)
  expect_equal(cubic$singular$curvature, -2, tolerance = 1e-6)
})

test_that("Gaussian competition and carrying capacity branch iff sigma_alpha < sigma_K", {
  # logistic Lotka-Volterra competition, dN_i/dt = N_i (1 - sum_j alpha(x_i - x_j) N_j / K(x_i)):
  # a resident x sits at K(x), so a rare mutant y grows at 1 - alpha(y - x) K(x) / K(y). With
  # Gaussian alpha (sd sa) and K (sd sk), D(x) = -x / sk^2, so x* = 0 with dD/dx = -1 / sk^2,
  # and d2W/dy2 = 1 / sa^2 - 1 / sk^2 there
  gauss <- function(sa, sk = 1) {
    function(y, x) {
      1 - exp(-(y - x)^2 / (2 * sa^2)) * exp(-x^2 / (2 * sk^2)) / exp(-y^2 / (2 * sk^2))
    }
  }
  run <- function(sa) local_ad(gauss(sa), range = c(-1, 1.1), n = 22)$singular
  br <- run(0.5)
  expect_equal(br$x, 0, tolerance = 1e-6)
  expect_identical(br$type, "branching point")
  expect_equal(br$curvature, 1 / 0.5^2 - 1, tolerance = 1e-5)
  expect_equal(br$convergence, -1, tolerance = 1e-5)
  css <- run(2)
  expect_equal(css$x, 0, tolerance = 1e-6)
  expect_identical(css$type, "CSS")
  expect_equal(css$curvature, 1 / 2^2 - 1, tolerance = 1e-5)
  # at the threshold the curvature is zero
  edge <- run(1)
  expect_true(is.na(edge$es))
  expect_true(edge$cs)
  expect_identical(edge$type, "degenerate")
})

test_that("a fitness that is not zero for a mutant equal to the resident gives a warning", {
  expect_warning(local_ad(function(y, x) (y - x) * (0.43 - x) - (y - x)^2 + 0.01),
                 "not zero when the invader equals the resident")
  # within the tolerance, and with residents that persist nowhere, there is none
  expect_no_warning(local_ad(function(y, x) (y - x) * (0.43 - x) - (y - x)^2 + 1e-9))
  none <- expect_no_warning(local_ad(function(y, x) NA))
  expect_equal(nrow(none$singular), 0)
  expect_true(is.na(none$direction))
})

test_that("adaptive_dynamics() checks its arguments", {
  f <- function(y, x) y - x
  expect_error(local_ad("f"), "must be a function")
  expect_error(local_ad(function(y) y), "must take two arguments")
  expect_error(local_ad(function(y, x, z) y - x), "must take two arguments")
  expect_error(local_ad(function() 0), "must take two arguments")
  expect_identical(local_ad(function(y, x, z = 0) y - x + z)$direction, "upper")
  expect_identical(local_ad(function(...) ..1 - ..2)$direction, "upper")
  expect_identical(local_ad(`-`)$direction, "upper")
  expect_error(local_ad(f, range = c(1, 0)), "two finite, increasing numbers")
  expect_error(local_ad(f, range = 1), "two finite, increasing numbers")
  expect_error(local_ad(f, range = c(0, NA)), "two finite, increasing numbers")
  expect_error(local_ad(f, range = c(0, Inf)), "two finite, increasing numbers")
  expect_error(local_ad(f, range = c("0", "1")), "two finite, increasing numbers")
  expect_error(local_ad(f, n = 3), "whole number of at least 5")
  expect_error(local_ad(f, n = NA), "whole number of at least 5")
  expect_error(local_ad(f, n = NA_real_), "whole number of at least 5")
  expect_error(local_ad(f, n = Inf), "whole number of at least 5")
  expect_error(local_ad(f, n = 10.5), "whole number of at least 5")
  expect_error(local_ad(f, n = c(10, 20)), "whole number of at least 5")
  expect_error(local_ad(f, h = 0.5), "above 0 and below 0.1")
  expect_error(local_ad(f, h = 0), "above 0 and below 0.1")
  expect_error(local_ad(f, h = NA), "above 0 and below 0.1")
  expect_error(local_ad(f, h = NA_real_), "above 0 and below 0.1")
  expect_error(local_ad(f, h = 0.01), "below 1 / \\(2 \\* \\(n - 1\\)\\)")
  expect_error(local_ad(f, tol = -1), "`tol` must be")
  expect_error(local_ad(f, tol = 1), "`tol` must be")
  expect_error(local_ad(f, tol = NA_real_), "`tol` must be")
  expect_error(local_ad(f, tol = "a"), "`tol` must be")
  expect_error(local_ad(function(y, x) c(y, x)), "one number")
  expect_error(local_ad(function(y, x) "a"), "one number")
})
