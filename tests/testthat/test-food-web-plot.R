# rOpenSci statistical standards tested in this file (see the srr tags in R/)
#' @srrstats {G4.0} Tested in this file, as described in R/srr-stats-general.R.
NULL

fw <- function() {
  food_web_dynamics(seq(0, 600, by = 20), init = c(R = 50, N = 0.1, P = 0.1),
                    traits = c(R = 10, N = 4, P = 6), introductions = c(P = 300), dt = 0.5)
}

test_that("plot.food_web draws the panels and frames", {
  x <- fw()
  skip_if_not_installed("ggplot2", "3.5.0")
  expect_ggplot(plot(x))
  frame <- expect_ggplot(plot(x, panels = "trait", time = 200, log_abundance = TRUE))
  expect_true(all(frame$data$time <= 200))
  expect_ggplot(plot(x, panels = c("abundance", "rate"), log_abundance = TRUE,
                     legend = FALSE))
  expect_warning(plot(x, col = c("red", "blue", "green")), "`col` is deprecated")
  # a level absent during the whole run is left out
  y <- food_web_dynamics(seq(0, 100, by = 20), dt = 0.5)
  expect_ggplot(plot(y))
  expect_error(plot(x, time = c(1, 2)), "`time`")
  expect_error(plot(x, colours = "red"), "three colours")
  expect_error(plot(x, panels = "abundances"), "should be one of")
  z <- x
  z[c("R", "N", "P")] <- 0
  expect_error(plot(z), "every level is absent")
  expect_error(plot.food_web(as.data.frame(x)), "result of `food_web_dynamics")
})

test_that("animate_food_web writes a GIF", {
  skip_on_cran() # slow
  skip_if_not_installed("gifski")
  x <- fw()
  file <- tempfile(fileext = ".gif")
  expect_identical(animate_food_web(x, file, frames = 4, width = 200, height = 200), file)
  expect_gt(file.size(file), 0)
  bare <- tempfile()
  expect_identical(animate_food_web(x, bare, frames = 2, width = 100, height = 100),
                   paste0(bare, ".gif"))
  expect_true(file.exists(paste0(bare, ".gif")))
  expect_error(animate_food_web(x, file, frames = 1000), "`frames`")
  expect_error(animate_food_web(x, file, frames = 4, delay = 0), "`delay`")
})

test_that("animate_food_web asks for gifski when it is missing", {
  local_mocked_bindings(has_gifski = function() FALSE)
  expect_error(animate_food_web(fw(), tempfile()), "gifski")
})
