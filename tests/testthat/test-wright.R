wr_data <- function() {
  set.seed(1)
  coords <- cbind(x = c(0, 0.5, 3, 6), y = 0)
  rownames(coords) <- c("A", "B", "C", "D")
  means <- c(10, 10.2, 12, 10)
  x <- unlist(lapply(means, function(m) stats::rnorm(15, m)))
  list(x = x, group = rep(rownames(coords), each = 15), dist = stats::dist(coords))
}

test_that("the wright matches a hand calculation", {
  x <- c(1, 2, 3, 5, 6, 7)
  g <- rep(c("a", "b"), each = 3)
  d <- matrix(c(0, 4, 4, 0), 2, dimnames = list(c("a", "b"), c("a", "b")))
  out <- wright(x, g, d, sigma = 1)
  expect_equal(out$s_p, 1)
  expect_equal(out$difference, 4)
  expect_equal(out$d, 2)
  expect_equal(out$w, 2)
  expect_equal(out$p, stats::t.test(1:3, 5:7)$p.value)
  expect_false(out$microgeographic)
  near <- wright(x, g, d / 8, sigma = 1)
  expect_equal(near$d, 0.25)
  expect_true(near$microgeographic)
  # a leptokurtic kernel has a smaller neighbourhood
  expect_equal(wright(x, g, d, sigma = 1, k = 1)$d, 4)
})

test_that("w is zero for equal means and linear in sigma", {
  x <- c(1, 2, 3, 1, 2, 3)
  g <- rep(c("a", "b"), each = 3)
  d <- stats::dist(cbind(c(a = 0, b = 1), 0))
  attr(d, "Labels") <- c("a", "b")
  expect_identical(wright(x, g, d, sigma = 1)$w, 0)
  s <- wr_data()
  out <- wright(s$x, s$group, s$dist, sigma = c(0.5, 1, 2))
  w <- split(out$w, out$sigma)
  expect_equal(w[["1"]], 2 * w[["0.5"]])
  expect_equal(w[["2"]], 2 * w[["1"]])
  expect_identical(nrow(out), 3L * 6L)
  # d < 1 only for pairs less than 2 sigma apart
  expect_identical(out$d < 1, out$distance < 2 * out$sigma)
  expect_true(all(!out$microgeographic | (out$d < 1 & out$p_adjusted < 0.05)))
})

test_that("pooling, test and adjustment options work", {
  s <- wr_data()
  all <- wright(s$x, s$group, s$dist, sigma = 1, pooling = "all", test = "none")
  expect_true(all(is.na(all$p)))
  expect_false(any(all$microgeographic))
  expect_length(unique(all$s_p), 1)
  v <- split(s$x, s$group)
  pooled <- sqrt(sum(vapply(v, function(a) sum((a - mean(a))^2), 1)) / (length(s$x) - 4))
  expect_equal(all$s_p[1], pooled)
  pair <- wright(s$x, s$group, s$dist, sigma = 1, p_adjust = "none")
  expect_equal(pair$p, pair$p_adjusted)
  expect_equal(pair$s_p[1], sqrt((sum((v$A - mean(v$A))^2) + sum((v$B - mean(v$B))^2)) / 28))
  # a population of one individual has no test
  one <- wright(c(s$x[1:15], 20), c(s$group[1:15], "B"), s$dist, sigma = 1)
  expect_true(is.na(one$p))
  same <- wright(c(1, 1, 1, 1), c("A", "A", "B", "B"), s$dist, sigma = 1)
  expect_true(is.na(same$p))
})

test_that("inputs are checked", {
  s <- wr_data()
  expect_error(wright(c(s$x[-1], NA), s$group, s$dist, 1), "`x` must be numeric")
  expect_error(wright(s$x, s$group[-1], s$dist, 1), "`group` needs one population")
  expect_error(wright(s$x, s$group, s$dist, 0), "`sigma`")
  expect_error(wright(s$x, s$group, s$dist, 1, p_adjust = "x"), "`p_adjust`")
  expect_error(wright(s$x, s$group, unname(as.matrix(s$dist)), 1), "`dist` must be")
  expect_error(wright(s$x, rep("A", length(s$x)), s$dist, 1), "two or more")
  expect_error(wright(s$x, replace(s$group, 1, "Z"), s$dist, 1), "lacks populations")
  bad <- as.matrix(s$dist)
  bad[1, 2] <- -1
  expect_error(wright(s$x, s$group, bad, 1), "negative")
})

test_that("kernel_sigma recovers the sigma of continuous kernels", {
  skip_on_cran() # slow
  grid <- expand.grid(x = seq(-12, 12, by = 0.4), y = seq(-12, 12, by = 0.4))
  d <- as.matrix(stats::dist(grid))
  centre <- which(abs(grid$x) < 1e-9 & abs(grid$y) < 1e-9)
  expo <- kernel_sigma(dispersal_kernel(d, scale = 1), d)
  expect_equal(unname(expo[centre]), sqrt(3), tolerance = 0.03)
  gauss <- kernel_sigma(dispersal_kernel(d, scale = 1, shape = "gaussian"), stats::dist(grid))
  expect_equal(unname(gauss[centre]), 1, tolerance = 0.03)
  # an edge truncates dispersal
  expect_lt(min(expo), expo[centre])
  line <- as.matrix(stats::dist(seq(-25, 25, by = 0.05)))
  mid <- (nrow(line) + 1) / 2
  # the double exponential exp(-|r|/a) has standard deviation sqrt(2) a
  expect_equal(unname(kernel_sigma(dispersal_kernel(line, 1), line, dimensions = 1)[mid]),
               sqrt(2), tolerance = 0.02)
})

test_that("kernel_sigma checks inputs", {
  d <- as.matrix(stats::dist(1:3))
  k <- dispersal_kernel(d, 1)
  expect_error(kernel_sigma(k[, 1:2], d), "square")
  expect_error(kernel_sigma(k, d, dimensions = 3), "1 or 2")
  neg <- k
  neg[1, 2] <- -1
  expect_error(kernel_sigma(neg, d), "negative")
  zero <- k
  zero[1, ] <- 0
  expect_error(kernel_sigma(zero, d), "positive probability")
  expect_named(kernel_sigma(provide_names <- `dimnames<-`(k, list(letters[1:3], letters[1:3])), d),
               letters[1:3])
})

test_that("without selection or divergence the wright of a simulation is small", {
  set.seed(2)
  ls <- landscape_grid(4)
  traits <- data.frame(optimum = 50, sigma = 1e3, r_max = 3, row.names = "sp1")
  sim <- simulate_metacommunity(ls, traits, matrix(0.01), n_steps = 40, dispersal = 0.2)
  ind <- sample_individuals(sim, n = 20)
  coords <- ls$coords
  rownames(coords) <- rownames(sim$abundance)
  out <- wright(ind$trait, ind$site, stats::dist(coords), sigma = 1)
  expect_lt(stats::median(out$difference_sd), 0.5)
  expect_lt(mean(out$p_adjusted < 0.05), 0.1)
})
