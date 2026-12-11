# draw_trait_means() (#274): one draw per species from its mean and standard error

test_that("draws have the mean and the standard error of each species, on both scales", {
  set.seed(1)
  mean <- c(a = 10, b = 40)
  se <- c(2, 5)
  for (scale in c("identity", "log")) {
    draws <- replicate(20000, draw_trait_means(mean, se, scale = scale))
    expect_equal(rowMeans(draws), mean, tolerance = 0.01)
    expect_equal(apply(draws, 1, stats::sd), c(a = 2, b = 5), tolerance = 0.03)
  }
  expect_true(all(draw_trait_means(c(a = 0.5), 5, scale = "log") > 0))
})

test_that("a zero standard error keeps the mean, and missing ones need se_missing", {
  mean <- c(a = 10, b = 40, c = 3)
  expect_identical(unname(draw_trait_means(mean, c(0, 0, 0))), c(10, 40, 3), ignore_attr = TRUE)
  expect_identical(names(draw_trait_means(mean, c(1, 1, 1))), c("a", "b", "c"))
  expect_error(draw_trait_means(mean, c(1, NA, 1)), "NA for b")
  kept <- draw_trait_means(mean, c(1, NA, 1), se_missing = 0)
  expect_identical(kept[["b"]], 40)
  expect_identical(attr(kept, "se_missing"), "b")
  expect_identical(attr(draw_trait_means(mean, c(1, 1, 1)), "se_missing"), character(0))
  # named se in another order
  set.seed(2)
  one <- draw_trait_means(mean, c(c = 0, a = 0, b = 2))
  expect_identical(one[c("a", "c")], c(a = 10, c = 3), ignore_attr = TRUE)
  expect_false(one[["b"]] == 40)
})

test_that("draw_trait_means() checks its input", {
  expect_error(draw_trait_means(c(10, 20), c(1, 1)), "named by species")
  expect_error(draw_trait_means(c(a = 10, b = NA), c(1, 1)), "finite")
  expect_error(draw_trait_means(c(a = 10, b = 20), c(1, 1, 1)), "one value per species")
  expect_error(draw_trait_means(c(a = 10, b = 20), c(a = 1, z = 1)), "species of `mean`")
  expect_error(draw_trait_means(c(a = 10), -1), "0 or more")
  expect_error(draw_trait_means(c(a = 0), 1, scale = "log"), "above 0")
  expect_error(draw_trait_means(c(a = 1), NA, se_missing = -1), "se_missing")
  expect_error(draw_trait_means(c(a = 1), "x"), "numeric")
})
