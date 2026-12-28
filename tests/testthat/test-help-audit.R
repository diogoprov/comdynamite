# defects found by reading the help pages against the code (lane 7 of dev/estrategia-bugs.md)

flex_data <- function() {
  set.seed(1)
  ind <- data.frame(site = rep(paste0("s", 1:6), each = 20),
                    species = sample(c("a", "b", "c"), 120, replace = TRUE), n = 5)
  ind$trait <- c(a = 10, b = 20, c = 30)[ind$species] + rep(1:6, each = 20) + rnorm(120)
  ind
}

test_that("trait_flex() refuses rows without site or species and unusable abundances", {
  ind <- flex_data()
  for (column in c("site", "species")) {
    bad <- ind
    bad[[column]][1] <- NA
    expect_error(trait_flex(bad), paste0("column `", column, "` has missing values"))
  }
  bad <- transform(ind, n = -5)
  expect_error(trait_flex(bad, abundance = "n"), "non-negative")
  bad <- transform(ind, n = "5")
  expect_error(trait_flex(bad, abundance = "n"), "non-negative")
  bad <- transform(ind, n = ifelse(site == "s2", 0, 5))
  expect_error(trait_flex(bad, abundance = "n"), "every population of site s2")
})

test_that("nested_variance() leaves out rows with a missing factor, in both engines", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("nlme")
  set.seed(2)
  d <- expand.grid(ind = 1:4, species = paste0("sp", 1:6), site = paste0("s", 1:8))
  d$y <- rnorm(6, 0, 2)[d$species] + rnorm(8)[d$site] + rnorm(nrow(d))
  d$species[c(5, 40, 77, 120, 150, 190)] <- NA
  whole <- d[!is.na(d$species), ]
  crossed <- function(x) {
    suppressWarnings(nested_variance(x, "y", "site", crossed = "species"))$y
  }
  expect_message(got <- crossed(d), "6 rows with missing values")
  expect_equal(got, crossed(whole))
  nested <- function(x) suppressWarnings(nested_variance(x, "y", c("site", "species")))$y
  expect_message(got <- nested(d), "6 rows with missing values")
  expect_equal(got, nested(whole))
  expect_error(nested_variance(transform(d, y = "a"), "y", "site"), "`y` must be numeric")
})

shifts_data_audit <- function() {
  set.seed(3)
  p <- data.frame(site = rep(paste0("s", 1:4), each = 12),
                  species = rep(rep(c("a", "b", "c"), each = 4), 4))
  p$env <- rep(1:4, each = 12)
  p$abundance <- 10
  p$trait <- c(a = 0, b = 2, c = 4)[p$species] + 0.5 * p$env + rnorm(48, 0, 0.3)
  p
}

test_that("population_shifts() checks the abundance and the environment of each site", {
  p <- shifts_data_audit()
  bad <- transform(p, abundance = ifelse(site == "s1", 0, 10))
  expect_error(population_shifts(bad, width = 1), "every population of site s1")
  expect_error(population_shifts(transform(p, abundance = -1), width = 1), "non-negative")
  bad <- p
  bad$env[1] <- 9
  expect_error(population_shifts(bad, width = 1), "`env` must be the same .* of a site")
  bad <- p
  bad$abundance[1] <- 9
  expect_error(population_shifts(bad, width = 1), "`abundance` must be the same .* population")
})

test_that("population_shifts() warns about a constant environment and still bootstraps", {
  p <- transform(shifts_data_audit(), env = 1)
  expect_warning(fit <- population_shifts(p, width = 1, n_boot = 3), "does not vary")
  expect_true(is.na(fit$local_adaptation))
  expect_true(is.finite(fit$displacement_corrected))
  expect_true(is.na(fit$local_adaptation_low))
})

test_that("summary() of trait_change() has no rows when no site is occupied twice", {
  d <- data.frame(site = c("a", "b"), species = "x", step = 1:2, abundance = 1, trait = 1:2,
                  genetic = 1:2, cross = 1:2)
  res <- summary(trait_change(d, genetic = "genetic", cross = "cross"))
  expect_identical(nrow(res$community), 0L)
  expect_identical(nrow(res$reaction_norm), 0L)
  expect_true(all(c("from", "to", "sites", "total") %in% names(res$community)))
  # one pair with no such site, one with: only the second has a row
  d <- rbind(d, data.frame(site = "b", species = "x", step = 3, abundance = 1, trait = 3,
                           genetic = 3, cross = 3))
  res <- summary(trait_change(d, genetic = "genetic"))
  expect_equal(res$community$from, 2)
})

test_that("trait_change() refuses a missing lineage", {
  d <- data.frame(site = "a", species = "x", lineage = rep(c("l1", NA), 2),
                  step = rep(1:2, each = 2), abundance = 1, trait = 1:4, genetic = 1:4)
  expect_error(trait_change(d, genetic = "genetic", lineage = "lineage"),
               "column `lineage` has missing values")
})

test_that("the starting rates of damocles_fit() go by name when they have names", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  expect_identical(damocles_starts(tree, c(mu = 5, gamma = 0.1)),
                   damocles_starts(tree, c(gamma = 0.1, mu = 5)))
  expect_identical(unname(damocles_starts(tree, c(0.1, 5))[1, ]), c(0.1, 5))
  expect_error(damocles_starts(tree, c(a = 1, b = 2)), "names of `start`")
})

test_that("clade_regimes() and random_regimes() need a rooted tree", {
  tree <- ape::unroot(ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);"))
  expect_error(clade_regimes(tree, list(A = c("a", "b"))), "must be rooted")
  expect_error(random_regimes(tree, rep(1:2, length.out = nrow(tree$edge))), "must be rooted")
})
