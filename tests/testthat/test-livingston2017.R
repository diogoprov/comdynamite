test_that("livingston2017 has the structure of the experiment", {
  d <- livingston2017
  expect_identical(dim(d), c(3900L, 10L))
  expect_identical(levels(d$disturbance), c("none", "intermediate", "high"))
  expect_true(all(is.na(d$didinium[d$week == 2])))
  expect_false(anyNA(d$didinium[d$week > 2]))
  # one landscape of 100 patches per replicate, disturbance and week
  cells <- table(d$replicate, d$disturbance, d$week)
  expect_true(all(cells %in% c(0, 100)))
  expect_identical(sum(cells == 100), 39L)
  # the layout of seeded patches is fixed within a replicate
  layout <- tapply(paste(d$patch, d$seeded), d$replicate, function(v) length(unique(v)))
  expect_true(all(layout == 100))
  expect_true(all(d$x %in% 1:10) && all(d$y %in% 1:10))
})
