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

test_that("summary_stats() keeps the shape of an array with a single site", {
  set.seed(3)
  one <- array(rpois(15, 2) + 1, c(1, 5, 3), list("s1", paste0("sp", 1:5), NULL))
  res <- summary_stats(one)
  expect_equal(res[["alpha"]], 5)
  expect_equal(res[["gamma"]], 5)
  expect_equal(res[["abundance"]], sum(one[1, , 3]))
  species <- array(1:12, c(4, 1, 3), list(paste0("s", 1:4), "sp1", NULL))
  expect_equal(summary_stats(species)[["abundance"]], mean(species[, 1, 3]))
})

test_that("run_scenarios() aligns the statistics of the cells by name", {
  scenarios <- data.frame(a = 1:3)
  one <- function(s, shared) s$a
  turned <- function(sim, shared) if (sim == 1) c(x = 1, y = 2) else c(y = 2, x = 1)
  res <- run_scenarios(scenarios, one, summarise = turned)
  expect_equal(res$x, c(1, 1, 1))
  expect_equal(res$y, c(2, 2, 2))
  uneven <- function(sim, shared) if (sim == 1) c(x = 1, y = 2) else c(x = 1)
  expect_error(run_scenarios(scenarios, one, summarise = uneven), "the same statistics")
  other <- function(sim, shared) if (sim == 1) c(x = 1) else c(z = 1)
  expect_error(run_scenarios(scenarios, one, summarise = other), "the same statistics")
  expect_error(run_scenarios(scenarios, one, summarise = function(sim, shared) c(a = 1)),
               "name of a column of `scenarios`: a")
  expect_error(run_scenarios(data.frame(replicate = 1), one), "column `replicate`")
})

test_that("spatial_folds() takes one block per site and refuses more blocks than places", {
  coords <- cbind(x = c(3, 1, 2, 4), y = 0)
  expect_identical(spatial_folds(coords, k = 4), c(3L, 1L, 2L, 4L))
  same <- cbind(x = c(1, 1, 2, 2), y = 0)
  expect_error(spatial_folds(same, k = 3), "different positions in `coords` \\(2\\)")
  expect_identical(spatial_folds(same, k = 2), c(1L, 1L, 2L, 2L))
})

test_that("abc_table() keeps the names of the prior as given", {
  res <- abc_table(list(`log d` = c(0, 1)), function(s, shared) s[["log d"]], n = 3,
                   summarise = function(sim, shared) c(s1 = sim))
  expect_identical(names(res), c("log d", "s1"))
  expect_identical(attr(res, "statistics"), "s1")
  previous <- data.frame(`log d` = c(0.2, 0.4), `w_log d` = 0.5, check.names = FALSE)
  set.seed(1)
  expect_named(sequential_proposal(previous, list(`log d` = c(0, 1)), 3), "log d")
})

test_that("the eigenvectors of phylo_vector() have the names of the species", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,((c:1,d:1):0.5,e:1.5):0.5);")
  set.seed(1)
  comm <- matrix(rpois(50, 2) + 1, 10, 5, dimnames = list(NULL, c("e", "b", "d", "a", "c")))
  vectors <- phylo_vector(comm, tree, runif(10), n_perm = 9, n_sim = 5)$eigenvectors
  expect_setequal(rownames(vectors), colnames(comm))
  # squared distances among rows are proportional to the path lengths, by name (Appendix B)
  path <- ape::cophenetic.phylo(tree)[rownames(vectors), rownames(vectors)]
  ratio <- as.matrix(dist(vectors))^2 / path
  expect_equal(range(ratio[upper.tri(ratio)]), rep(ratio[1, 2], 2))
})

test_that("wright() needs symmetric distances", {
  d <- matrix(c(0, 1, 9, 0), 2, dimnames = list(c("A", "B"), c("A", "B")))
  expect_error(wright(rnorm(8), rep(c("A", "B"), each = 4), d, sigma = 1), "symmetric")
})
