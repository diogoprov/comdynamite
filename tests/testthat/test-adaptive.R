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
  skip_if_not_installed("ggplot2")
  p <- plot(ad)
  expect_s3_class(p, "ggplot")
  expect_true("resident absent" %in% levels(p$data$invades))
})

test_that("print() and plot() show the singular strategies", {
  ad <- local_ad(function(y, x) (y - x) * (0.43 - x) - (y - x)^2, range = c(0, 2), n = 21)
  expect_output(print(ad), "x\\* = 0.43: CSS")
  expect_output(expect_invisible(print(ad)))
  skip_if_not_installed("ggplot2")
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
  expect_identical(local_ad(fit(10, 1), range = c(0.01, 1))$direction, "upper")
})

test_that("adaptive_dynamics() checks its arguments", {
  f <- function(y, x) y - x
  expect_error(local_ad("f"), "must be a function")
  expect_error(local_ad(f, range = c(1, 0)), "two increasing numbers")
  expect_error(local_ad(f, range = 1), "two increasing numbers")
  expect_error(local_ad(f, n = 3), "at least 5")
  expect_error(local_ad(f, h = 0.5), "small positive")
  expect_error(local_ad(function(y, x) c(y, x)), "one number")
  expect_error(local_ad(function(y, x) "a"), "one number")
})
