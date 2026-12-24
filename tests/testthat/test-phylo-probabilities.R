test_that("phylo_probabilities has the requested mean and spread", {
  set.seed(1)
  tree <- ape::rcoal(30)
  for (m in c(0.05, 0.3, 0.9)) {
    p <- phylo_probabilities(tree, mean = m, sd = 2)
    expect_named(p, tree$tip.label)
    expect_equal(mean(p), m, tolerance = 1e-9)
    expect_true(all(p > 0 & p < 1))
    expect_equal(stats::sd(stats::qlogis(p)), 2, tolerance = 1e-9)
    expect_equal(stats::qlogis(as.numeric(p)),
                 attr(p, "intercept") + 2 * as.numeric(attr(p, "latent")), tolerance = 1e-9)
  }
})

test_that("phylo_probabilities gives the mean to every species without spread", {
  set.seed(2)
  tree <- ape::rcoal(6)
  p <- phylo_probabilities(tree, mean = 0.2, sd = 0)
  expect_equal(unname(as.numeric(p)), rep(0.2, 6))
  flat <- stats::setNames(rep(1, 6), tree$tip.label)
  expect_equal(unname(as.numeric(phylo_probabilities(tree, 0.2, latent = flat))), rep(0.2, 6))
})

test_that("phylo_probabilities has more signal with lambda 1 than with lambda 0", {
  set.seed(3)
  tree <- ape::rcoal(32)
  dist <- stats::as.dist(ape::cophenetic.phylo(tree))
  signal <- function(lambda) {
    mean(replicate(40, {
      z <- stats::qlogis(phylo_probabilities(tree, 0.3, sd = 1, lambda = lambda))
      gap <- stats::as.dist(abs(outer(z, z, "-"))[tree$tip.label, tree$tip.label])
      stats::cor(gap, dist)
    }))
  }
  bm <- signal(1)
  none <- signal(0)
  expect_gt(bm, 0.2)
  expect_lt(abs(none), 0.1)
})

test_that("phylo_probabilities uses a given latent trait and the same draws as trait_bm", {
  set.seed(4)
  tree <- ape::rcoal(12)
  set.seed(5)
  p <- phylo_probabilities(tree, 0.4, sd = 1.5, lambda = 0.7)
  set.seed(5)
  z <- trait_bm(tree, 0.7)
  expect_equal(p, phylo_probabilities(tree, 0.4, sd = 1.5, latent = z))
  ou <- trait_ou(tree, alpha = 1)
  expect_equal(phylo_probabilities(tree, 0.4, latent = ou),
               phylo_probabilities(tree, 0.4, latent = stats::setNames(ou[, 1], rownames(ou))))
  # only the ranks and spacing of the latent trait matter
  expect_equal(phylo_probabilities(tree, 0.4, latent = z),
               phylo_probabilities(tree, 0.4, latent = 10 + 3 * z))
})

test_that("observe_detection takes phylo_probabilities as one draw per species", {
  set.seed(6)
  tree <- ape::rcoal(5)
  comm <- matrix(rpois(4 * 5, 6), 4, dimnames = list(NULL, tree$tip.label))
  data <- mc_data(comm)
  p <- phylo_probabilities(tree, 0.3, sd = 2)
  by_hand <- stats::setNames(as.numeric(p), names(p))[rev(names(p))]
  set.seed(7)
  a <- observe_detection(data, detection = p, visits = 3)
  set.seed(7)
  b <- observe_detection(data, detection = by_hand, visits = 3)
  expect_identical(a$comm, b$comm)
})

test_that("phylo_probabilities checks its input", {
  tree <- ape::rcoal(4)
  expect_error(phylo_probabilities(tree, 0), "mean")
  expect_error(phylo_probabilities(tree, 1), "mean")
  expect_error(phylo_probabilities(tree, 0.5, sd = -1), "sd")
  expect_error(phylo_probabilities(tree, 0.5, lambda = 2), "lambda")
  expect_error(phylo_probabilities(tree, 0.5, latent = c(a = 1)), "every tip")
  expect_error(phylo_probabilities(tree, 0.5, latent = matrix(1, 4, 2)), "one column")
  bad <- stats::setNames(c(1, NA, 2, 3), tree$tip.label)
  expect_error(phylo_probabilities(tree, 0.5, latent = bad), "finite")
})
