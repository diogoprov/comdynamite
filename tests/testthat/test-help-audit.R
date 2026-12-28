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

# four sites, two species whose names and values are given in the reverse order below
audit_land <- function() {
  kernel <- matrix(c(0, 3, 1, 0, 1, 0, 2, 1, 0, 1, 0, 3, 2, 2, 1, 0), 4, byrow = TRUE)
  landscape_matrix(kernel, env = c(38, 44, 57, 63))
}
audit_traits <- data.frame(optimum = c(40, 60), sigma = c(15, 25), r_max = c(4, 3),
                           row.names = c("a", "b"))
audit_alpha <- matrix(c(.02, .01, .01, .02), 2, dimnames = list(c("a", "b"), c("a", "b")))
audit_initial <- cbind(a = c(300, 300, 0, 0), b = c(0, 0, 300, 300))

test_that("by_reference() follows names, keeps other labels and stops at a partial match", {
  expect_identical(by_reference(c(b = 2, a = 1), c("a", "b"), "x"), c(a = 1, b = 2))
  expect_identical(by_reference(c(u = 2, v = 1), c("a", "b"), "x"), c(u = 2, v = 1))
  expect_identical(by_reference(c(2, 1), c("a", "b"), "x"), c(2, 1))
  expect_identical(by_reference(c(b = 2), c("a", "b"), "x"), c(b = 2))
  expect_error(by_reference(c(a = 2, w = 1), c("a", "b"), "x"), "names of `x` must be the species")
  m <- matrix(1:4, 2, dimnames = list(c("b", "a"), NULL))
  expect_identical(by_reference(m, c("a", "b"), "x"), m[2:1, ])
  deep <- array(1:8, c(2, 2, 2), dimnames = list(c("b", "a"), NULL, NULL))
  expect_identical(by_reference(deep, c("a", "b"), "x"), deep[2:1, , ])
  # a list of matrices, one per axis, is matched one by one, and a long reference is cut
  expect_identical(env_time_by_site(list(x = m, y = m + 1L), c("a", "b")),
                   list(x = m[2:1, ], y = m[2:1, ] + 1L))
  expect_error(by_reference(stats::setNames(1:6, c(letters[1:5], "z")), letters[1:6], "x"),
               "a, b, c, d, e, ...", fixed = TRUE)
})

test_that("simulate_metacommunity() matches per-species and per-site arguments by name", {
  run <- function(...) {
    set.seed(11)
    simulate_metacommunity(audit_land(), audit_traits, audit_alpha, n_steps = 6,
                           initial = audit_initial, record_steps = 1:6, ...)
  }
  sites <- paste0("site", 1:4)
  steps <- matrix(seq(0, 0.6, length.out = 24), 4, 6, dimnames = list(sites, NULL))
  env <- matrix(c(38, 44, 57, 63) + rep(0:5, each = 4), 4, 6, dimnames = list(sites, NULL))
  forward <- list(
    dispersal = c(a = 0, b = 0.3), extirpation = c(a = 0, b = 0.5), seed_mean = c(a = 0, b = 9),
    disturbance = steps, dispersal_site = 1 + steps, env_time = env,
    disperser_survival = c(a = 0.2, b = 1),
    dispersal_time = matrix(c(0, 0.4), 6, 2, byrow = TRUE, dimnames = list(NULL, c("a", "b"))),
    evolution = c(a = 0, b = 9))
  turned <- lapply(forward, function(x) {
    if (!is.matrix(x)) rev(x) else if (is.null(rownames(x))) x[, 2:1] else x[4:1, ]
  })
  other <- list(disperser_survival = list(dispersal = 0.4),
                dispersal_site = list(dispersal = 0.4), seed_mean = list(seed_steps = 1:6))
  for (name in names(forward)) {
    one <- function(x) {
      if (name == "evolution") x <- evolution_control(genetic_var = x)
      out <- do.call(run, c(stats::setNames(list(x), name), other[[name]]))
      list(out$history, out$evolution$history)
    }
    expect_identical(one(turned[[name]]), one(forward[[name]]), info = name)
    expect_false(identical(one(unname(turned[[name]])), one(forward[[name]])), info = name)
  }
  expect_error(run(dispersal = c(a = 0.1, z = 0.2)), "names of `dispersal`")
})

test_that("simulate_individuals() matches per-species and per-site arguments by name", {
  run <- function(evolution = NULL, dispersal = 0.1, microsites = 300, omega = NULL) {
    set.seed(12)
    simulate_individuals(audit_land(), audit_traits, audit_initial, n_steps = 3,
                         record_steps = 3, dispersal = dispersal, evolution = evolution,
                         control = individual_control(selection = "fecundity",
                                                      microsites = microsites, omega = omega,
                                                      snapshots = TRUE))$individuals
  }
  loci <- function(mutation) list(n = 4, effect = 10, mutation = mutation)
  expect_identical(run(evolution_control(c(b = 0, a = 9), env_var = c(b = 1, a = 2))),
                   run(evolution_control(c(0 + 9, 0), env_var = c(2, 1))))
  expect_identical(run(evolution_control(loci = loci(c(b = 0, a = 0.3)))),
                   run(evolution_control(loci = loci(c(0.3, 0)))))
  expect_identical(run(dispersal = c(b = 0, a = 0.5)), run(dispersal = c(0.5, 0)))
  expect_identical(run(omega = c(b = 3, a = 9)), run(omega = c(9, 3)))
  expect_identical(run(microsites = c(site4 = 301, site3 = 302, site2 = 303, site1 = 304)),
                   run(microsites = 304:301))
})

test_that("steps to record are whole numbers and `env_time` has no missing values", {
  control <- individual_control(microsites = 300)
  expect_error(simulate_individuals(audit_land(), audit_traits, audit_initial, n_steps = 3,
                                    record_steps = c(2.5, 3), control = control), "whole")
  expect_error(simulate_metacommunity(audit_land(), audit_traits, audit_alpha, n_steps = 3,
                                      record_steps = 2.5), "whole")
  env <- matrix(50, 4, 3)
  env[2, 2] <- NA
  expect_error(simulate_individuals(audit_land(), audit_traits, audit_initial, n_steps = 3,
                                    env_time = env, control = control), "finite")
  expect_error(simulate_metacommunity(audit_land(), audit_traits, audit_alpha, n_steps = 3,
                                      env_time = env), "finite")
})

test_that("disturbed sites count as extinctions after the last individual is gone", {
  hit <- cbind(0, matrix(1, 4, 3))
  sim <- simulate_individuals(audit_land(), audit_traits, audit_initial / 10, n_steps = 4,
                              record_steps = 1:4, disturbance = hit,
                              control = individual_control(selection = "fecundity",
                                                           microsites = 30))
  expect_equal(unname(sim$demography[, "extinctions"]), c(0, 4, 4, 4))
})

test_that("loci_effects_for_G() gives one number for one trait, as a number or a matrix", {
  expect_identical(loci_effects_for_G(matrix(3, 1, 1), 4, 0.2), loci_effects_for_G(3, 4, 0.2))
})
