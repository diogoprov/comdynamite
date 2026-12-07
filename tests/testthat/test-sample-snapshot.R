# sample_individuals(source = "snapshot") (#232): individuals drawn from the snapshots of
# simulate_individuals(), with a sample size for each site. The other sources against the
# code before the option, bit for bit (P0); the numbers per site and the shortfall (P1);
# no individual twice (P2); the whole snapshot (P3); unbiased draws, at a small size (P4);
# several steps (P5); the errors (P6). The validation, with the criteria fixed before
# implementing, is in data-raw/validation_sample_snapshots.R.

# six sites of unequal size with one species, one or two traits, snapshots at steps 4 and 8
snap_sizes <- c(8, 15, 30, 45, 60, 80)
snap_sim <- function(two = FALSE, seed = 1) {
  ls <- landscape_implicit(6)
  ls$env <- rep(50, 6)
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  control <- individual_control(selection = "fecundity", microsites = snap_sizes,
                                snapshots = TRUE)
  set.seed(seed)
  if (!two) {
    return(simulate_individuals(ls, tr, cbind(sp1 = snap_sizes), dispersal = 0.05,
                                n_steps = 8, record_steps = c(4, 8),
                                evolution = evolution_control(genetic_var = 4, env_var = 2,
                                                              plasticity = 0.3),
                                control = control))
  }
  axis2 <- data.frame(optimum = 0, sigma = 5, r_max = 1, row.names = "sp1")
  simulate_individuals(ls, list(axis1 = tr, axis2 = axis2), cbind(sp1 = snap_sizes),
                       dispersal = 0.05, n_steps = 8, record_steps = c(4, 8),
                       env = data.frame(axis1 = ls$env, axis2 = 0),
                       evolution = evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 2), 2),
                                                     env_var = diag(c(2, 1))),
                       control = control)
}
snap_rows <- function(ind, sites) as.vector(table(factor(ind$site, sites)))

test_that("P0: the sources \"traits\" and \"evolution\" give what they gave before", {
  old <- readRDS(test_path("fixtures", "sample_pre_snapshot.rds"))
  cases <- sample_pre_snapshot_cases()
  expect_setequal(names(cases), names(old))
  # the fixtures were made on macOS; elsewhere results of floating-point functions can differ
  # in the last bits, so the comparison allows that (data-raw/validation_sample_snapshots.R
  # compares with identical() on the machine that wrote them)
  for (case in names(cases)) {
    expect_equal(cases[[case]](), old[[case]], tolerance = 1e-10, info = case)
  }
})

test_that("P1: each site gives its number of individuals, or all it has", {
  sim <- snap_sim()
  sites <- rownames(sim$abundance)
  n <- c(10, 10, 20, 50, 40, 30)
  expected <- pmin(n, snap_sizes)
  expect_warning(ind <- sample_individuals(sim, n = n, source = "snapshot"),
                 "2 population\\(s\\) had fewer individuals")
  expect_named(ind, c("site", "species", "individual", "abundance", "trait"))
  expect_identical(snap_rows(ind, sites), as.integer(expected))
  expect_identical(unique(ind$abundance[ind$site == "site3"]), 30L)
  short <- attr(ind, "shortfall")
  expect_named(short, c("step", "site", "species", "asked", "got"))
  expect_identical(short$site, sites[c(1, 4)])
  expect_equal(short$asked, c(10, 50))
  expect_equal(short$got, c(8, 45))
  expect_equal(short$step, c(8, 8))
  # named with the sites, in another order
  named <- stats::setNames(n, sites)[c(4, 1, 6, 2, 5, 3)]
  ind2 <- suppressWarnings(sample_individuals(sim, n = named, source = "snapshot"))
  expect_identical(snap_rows(ind2, sites), as.integer(expected))
  expect_identical(attr(ind2, "shortfall")$site, sites[c(1, 4)])
  # one number for every site; nothing lacking gives no warning and an empty table
  expect_no_warning(ind3 <- sample_individuals(sim, n = 5, source = "snapshot"))
  expect_identical(snap_rows(ind3, sites), rep(5L, 6))
  expect_identical(nrow(attr(ind3, "shortfall")), 0L)
  # the default step is the last recorded one
  expect_true(all(ind3$individual %in% sim$individuals$step8$id))
})

test_that("P1: `fraction` and `min_n` work as for the other sources", {
  sim <- snap_sim()
  sites <- rownames(sim$abundance)
  set.seed(3)
  expect_no_warning(ind <- sample_individuals(sim, fraction = 0.5, source = "snapshot"))
  rows <- snap_rows(ind, sites)
  expect_true(all(rows <= snap_sizes))
  expect_false(identical(rows, as.integer(pmin(10, snap_sizes))))
  expect_identical(nrow(attr(ind, "shortfall")), 0L)
  # populations with fewer individuals measured than `min_n` are left out
  few <- suppressWarnings(sample_individuals(sim, n = 12, min_n = 10, source = "snapshot"))
  expect_identical(snap_rows(few, sites), c(0L, rep(12L, 5)))
  expect_equal(attr(few, "shortfall")$got, 0)
  # with no population reaching `min_n` the sample is empty, with the columns of the others
  none <- suppressWarnings(sample_individuals(sim, n = 12, min_n = 1000, source = "snapshot"))
  expect_identical(nrow(none), 0L)
  expect_identical(names(none), names(few))
})

test_that("P2: no individual is drawn twice in a site, step and visit", {
  sim <- snap_sim()
  set.seed(4)
  for (i in 1:20) {
    ind <- suppressWarnings(sample_individuals(sim, n = 12, step = c(4, 8), visits = 3,
                                               source = "snapshot"))
    expect_identical(anyDuplicated(ind[c("step", "visit", "site", "individual")]), 0L)
  }
  expect_named(ind, c("step", "visit", "site", "species", "individual", "abundance",
                      "trait"))
  # each visit draws its own sample: an individual can be in two of them
  expect_gt(anyDuplicated(ind[c("step", "site", "individual")]), 0L)
  expect_identical(sort(unique(ind$visit)), 1:3)
})

test_that("P3: with n of the size of the populations or more, the sample is the snapshot", {
  for (two in c(FALSE, TRUE)) {
    sim <- snap_sim(two)
    snap <- sim$individuals$step8
    snap <- snap[order(snap$id), ]
    traits <- if (two) c("axis1", "axis2") else "trait"
    columns <- if (two) c("phenotype_axis1", "phenotype_axis2") else "phenotype"
    for (n in list(snap_sizes, Inf)) {
      expect_no_warning(ind <- sample_individuals(sim, n = n, source = "snapshot"))
      ind <- ind[order(ind$individual), ]
      expect_identical(ind$individual, snap$id)
      expect_identical(ind$site, snap$site)
      expect_identical(unname(as.list(ind[traits])), unname(as.list(snap[columns])))
    }
    expect_identical(attr(ind, "traits"), if (two) traits)
  }
})

test_that("P4: every individual of a population is as likely to be drawn", {
  sim <- snap_sim()
  snap <- sim$individuals$step8
  snap <- snap[snap$site == "site6", ]
  set.seed(5)
  counts <- integer(nrow(snap))
  variances <- numeric(400)
  for (i in seq_along(variances)) {
    ind <- suppressWarnings(sample_individuals(sim, n = 20, source = "snapshot"))
    ind <- ind[ind$site == "site6", ]
    at <- match(ind$individual, snap$id)
    counts[at] <- counts[at] + 1L
    variances[i] <- stats::var(ind$trait)
  }
  expect_identical(sum(counts), 400L * 20L)
  expect_gt(stats::chisq.test(counts)$p.value, 0.001)
  # the sample variance is unbiased for the variance of the snapshot (divisor N - 1)
  expect_equal(mean(variances), stats::var(snap$phenotype), tolerance = 0.05)
})

test_that("P5: with several steps every row comes from the snapshot of its step", {
  sim <- snap_sim()
  sites <- rownames(sim$abundance)
  set.seed(6)
  expect_warning(ind <- sample_individuals(sim, n = 20, step = c(4, 8), source = "snapshot"),
                 "4 population")
  expect_identical(names(ind)[1], "step")
  for (step in c(4, 8)) {
    snap <- sim$individuals[[paste0("step", step)]]
    d <- ind[ind$step == step, ]
    at <- match(d$individual, snap$id)
    expect_false(anyNA(at))
    expect_identical(d$trait, snap$phenotype[at])
    expect_identical(d$site, snap$site[at])
    expect_identical(snap_rows(d, sites), as.integer(pmin(20, snap_sizes)))
  }
  expect_equal(attr(ind, "shortfall")$step, c(4, 4, 8, 8))
  # one step asked by its number
  one <- suppressWarnings(sample_individuals(sim, n = 20, step = 4, source = "snapshot"))
  expect_false("step" %in% names(one))
  expect_true(all(one$individual %in% sim$individuals$step4$id))
})

test_that("`oracle = TRUE` adds the columns of the snapshot that the field does not see", {
  sim <- snap_sim()
  set.seed(7)
  ind <- sample_individuals(sim, n = 5, source = "snapshot", oracle = TRUE)
  expect_named(ind, c("site", "species", "individual", "abundance", "trait",
                      "oracle_breeding_value", "oracle_microsite_env", "oracle_plastic",
                      "oracle_offspring", "oracle_recruits", "oracle_natal_site",
                      "true_trait"))
  snap <- sim$individuals$step8
  at <- match(ind$individual, snap$id)
  expect_identical(ind$oracle_breeding_value, snap$breeding_value[at])
  expect_identical(ind$oracle_plastic, snap$plastic[at])
  expect_identical(ind$oracle_natal_site, snap$natal_site[at])
  # any other column of the snapshot is carried as it is
  sim$individuals$step8$natal_site <- rev(snap$site)
  ind <- sample_individuals(sim, n = 5, source = "snapshot", oracle = TRUE)
  at <- match(ind$individual, snap$id)
  expect_identical(ind$oracle_natal_site, rev(snap$site)[at])
  expect_false(any(grepl("oracle|natal", names(sample_individuals(sim, n = 5,
                                                                  source = "snapshot")))))
  # several traits: one column per trait
  two <- snap_sim(TRUE)
  ind2 <- sample_individuals(two, n = 5, source = "snapshot", oracle = TRUE)
  expect_true(all(c("axis1", "axis2", "oracle_breeding_value_axis1",
                    "oracle_breeding_value_axis2", "oracle_microsite_env_axis2") %in%
                    names(ind2)))
  expect_error(sample_individuals(sim, oracle = TRUE), "needs `source = \"snapshot\"`")
  expect_error(sample_individuals(sim, source = "snapshot", oracle = NA), "TRUE or FALSE")
})

test_that("errors of measurement and of the session are added to the phenotypes", {
  sim <- snap_sim()
  snap <- sim$individuals$step8
  set.seed(8)
  noisy <- sample_individuals(sim, n = Inf, source = "snapshot", intraspecific_sd = 2)
  error <- noisy$trait - snap$phenotype[match(noisy$individual, snap$id)]
  expect_equal(stats::sd(error), 2, tolerance = 0.15)
  # one session for the step: a constant; one per visit to a site with `session = "visit"`
  shifted <- sample_individuals(sim, n = Inf, source = "snapshot", session_sd = 3)
  shift <- shifted$trait - snap$phenotype[match(shifted$individual, snap$id)]
  expect_equal(shift, rep(shift[1], length(shift)))
  expect_gt(abs(shift[1]), 0)
  visits <- sample_individuals(sim, n = Inf, source = "snapshot", session_sd = 3,
                               visits = 2, session = "visit")
  shift <- visits$trait - snap$phenotype[match(visits$individual, snap$id)]
  per_session <- tapply(shift, paste(visits$site, visits$visit),
                        function(v) diff(range(v)))
  expect_lt(max(per_session), 1e-10)
  expect_identical(length(unique(round(shift, 8))), 12L)
  # several traits: one error per trait
  two <- snap_sim(TRUE)
  snap2 <- two$individuals$step8
  noisy2 <- sample_individuals(two, n = Inf, source = "snapshot", intraspecific_sd = c(0, 1))
  at <- match(noisy2$individual, snap2$id)
  expect_identical(noisy2$axis1, snap2$phenotype_axis1[at])
  expect_false(identical(noisy2$axis2, snap2$phenotype_axis2[at]))
  expect_error(sample_individuals(two, source = "snapshot", intraspecific_sd = c(1, 2, 3)),
               "one per trait")
  expect_error(sample_individuals(sim, source = "snapshot", intraspecific_sd = -1),
               "not negative")
})

test_that("P6: errors of `source = \"snapshot\"`", {
  sim <- snap_sim()
  sites <- rownames(sim$abundance)
  ls <- landscape_implicit(6)
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  set.seed(9)
  plain <- simulate_individuals(ls, tr, cbind(sp1 = rep(10, 6)), n_steps = 4,
                                record_steps = 4,
                                evolution = evolution_control(genetic_var = 4, env_var = 2),
                                control = individual_control(selection = "fecundity",
                                                             microsites = 10))
  expect_error(sample_individuals(plain, source = "snapshot"), "no snapshots")
  other <- simulate_metacommunity(ls, tr, matrix(0.01, dimnames = list("sp1", "sp1")),
                                  n_steps = 4)
  expect_error(sample_individuals(other, source = "snapshot"), "simulate_individuals\\(\\)")
  snap <- function(...) sample_individuals(sim, ..., source = "snapshot")
  expect_error(snap(step = 6), "no snapshot at step 6")
  expect_error(snap(step = c(4, 5, 6)), "no snapshot at step 5, 6")
  expect_error(snap(step = c(4, 4)), "repeated steps")
  expect_error(snap(n = c(5, 6)), "one per site \\(6\\), not 2")
  expect_error(snap(n = stats::setNames(rep(5, 6), c(sites[-1], "pond"))),
               "not sites of `x`: pond")
  expect_error(snap(n = stats::setNames(rep(5, 3), sites[1:3])), "for each site")
  expect_error(snap(n = stats::setNames(rep(5, 6), sites[c(1, 1:5)])), "for each site")
  expect_error(snap(n = c(5, 0, 5, 5, 5, 5)), "whole numbers, 1 or more")
  expect_error(snap(n = 2.5), "whole numbers")
  expect_error(snap(n = "a"), "whole numbers")
  expect_error(snap(fraction = 2), "fraction")
  expect_error(snap(visits = 0), "visits")
  for (argument in list(list(local_adaptation = 0.5), list(population_sd = 1),
                        list(displacement = 1), list(displacement_width = 2),
                        list(env = rep(50, 6)), list(cover = 0.8), list(founder_sd = 1),
                        list(monopolization = 0.1), list(gene_flow = 0.5))) {
    expect_error(do.call(snap, argument), "must keep their defaults", info = names(argument))
  }
  # the other sources still take one number only
  expect_error(sample_individuals(sim, n = c(5, 6, 5, 5, 5, 5)), "one whole number")
})
