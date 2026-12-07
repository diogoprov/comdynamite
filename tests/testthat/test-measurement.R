# Measurement error and measurement sessions by groups of sites in sample_individuals()
# (#233): the defaults against the code before the option (M0); the error variance (M1);
# the repeatability and the replicates (M2); the sessions of groups of sites (M3); the
# errors (M4). The validation, with the criteria fixed before implementing, is in
# data-raw/validation_measurement.R; here the sizes are small.

measurement_sims <- function() {
  runs <- individuals_pre_natal_cases()
  list(one = runs$lottery_developmental_one(), two = runs$survival_developmental_two(),
       snap = measurement_snapshot_sim(), snap_two = measurement_snapshot_sim(two = TRUE))
}

test_that("M0: the defaults give what the three sources gave before", {
  old <- readRDS(test_path("fixtures", "sample_pre_measurement.rds"))
  cases <- sample_pre_measurement_cases()
  expect_setequal(names(cases), names(old))
  # the fixtures were made on macOS; elsewhere results of floating-point functions can differ
  # in the last bits, so the comparison allows that (data-raw/validation_measurement.R
  # compares with identical() on the machine that wrote them)
  for (case in names(cases)) {
    expect_equal(cases[[case]](), old[[case]], tolerance = 1e-10, info = case)
  }
})

test_that("M0: the new arguments at their defaults draw nothing", {
  s <- measurement_sims()
  set.seed(1)
  a <- sample_individuals(s$one, n = 4, step = c(6, 12), visits = 2, session_sd = 0.5)
  after_a <- stats::runif(1)
  set.seed(1)
  b <- sample_individuals(s$one, n = 4, step = c(6, 12), visits = 2, session_sd = 0.5,
                          session = "step", measurement_var = 0, replicates = 1,
                          true_trait = FALSE)
  expect_identical(a, b)
  expect_identical(after_a, stats::runif(1))
  # the default of `session` written out is "step"
  set.seed(1)
  expect_identical(sample_individuals(s$one, n = 4, step = c(6, 12), visits = 2,
                                      session_sd = 0.5, session = c("step", "visit")), a)
  # the true traits are returned without drawing anything, and the measurements are the same
  set.seed(1)
  d <- sample_individuals(s$one, n = 4, step = c(6, 12), visits = 2, session_sd = 0.5,
                          true_trait = TRUE)
  expect_identical(after_a, stats::runif(1))
  for (column in names(a)) expect_identical(d[[column]], a[[column]], info = column)
  expect_named(d, c(names(a), "true_trait"))
})

test_that("M1: the error is added to the true trait, with its variance, in every source", {
  s <- measurement_sims()
  set.seed(2)
  ind <- sample_individuals(s$snap, n = Inf, step = c(4, 8), visits = 3,
                            measurement_var = 0.5, true_trait = TRUE, source = "snapshot")
  expect_named(ind, c("step", "visit", "site", "species", "individual", "abundance", "trait",
                      "true_trait"))
  expect_identical(nrow(attr(ind, "shortfall")), 0L)
  # the true trait is the phenotype of the snapshot
  snap <- s$snap$individuals$step8
  last <- ind[ind$step == 8, ]
  expect_identical(last$true_trait, snap$phenotype[match(last$individual, snap$id)])
  error <- ind$trait - ind$true_trait
  expect_gt(nrow(ind), 500)
  expect_lt(abs(stats::var(error) / 0.5 - 1), 0.2)
  expect_lt(abs(mean(error)), 0.1)
  # two traits, one variance each; a variance of 0 leaves the trait as it was
  set.seed(3)
  two <- sample_individuals(s$snap_two, n = Inf, step = c(4, 8), visits = 3,
                            measurement_var = c(0, 2), oracle = TRUE, source = "snapshot")
  expect_identical(attr(two, "traits"), c("axis1", "axis2"))
  expect_true(all(c("true_axis1", "true_axis2", "oracle_breeding_value_axis1") %in%
                    names(two)))
  expect_identical(two$axis1, two$true_axis1)
  expect_lt(abs(stats::var(two$axis2 - two$true_axis2) / 2 - 1), 0.2)
  # the other sources
  set.seed(4)
  tr <- sample_individuals(s$one, n = 50, step = c(6, 12), visits = 2, measurement_var = 0.5,
                           true_trait = TRUE)
  expect_identical(names(tr)[ncol(tr) - 1:0], c("trait", "true_trait"))
  expect_lt(abs(stats::var(tr$trait - tr$true_trait) / 0.5 - 1), 0.25)
  set.seed(5)
  ev <- sample_individuals(s$two, n = 50, step = c(6, 12), visits = 2, source = "evolution",
                           measurement_var = c(0.5, 2), true_trait = TRUE)
  axes <- attr(ev, "traits")
  expect_length(axes, 2)
  expect_true(all(paste0("true_", axes) %in% names(ev)))
  expect_lt(abs(stats::var(ev[[axes[1]]] - ev[[paste0("true_", axes[1])]]) / 0.5 - 1), 0.25)
  expect_lt(abs(stats::var(ev[[axes[2]]] - ev[[paste0("true_", axes[2])]]) / 2 - 1), 0.25)
  # one step and one visit
  set.seed(6)
  single <- sample_individuals(s$one, n = 50, measurement_var = 4, true_trait = TRUE)
  expect_false(any(c("step", "visit", "replicate") %in% names(single)))
  expect_lt(abs(stats::var(single$trait - single$true_trait) / 4 - 1), 0.4)
})

test_that("M2: replicates share the true trait and the session, with their own errors", {
  s <- measurement_sims()
  set.seed(7)
  ind <- sample_individuals(s$snap, n = 6, step = c(4, 8), visits = 2, replicates = 3,
                            session_sd = 1, session = "visit", measurement_var = 0.5,
                            true_trait = TRUE, source = "snapshot")
  expect_identical(names(ind)[1:6],
                   c("step", "visit", "site", "species", "individual", "replicate"))
  expect_identical(nrow(ind), 2L * 2L * 4L * 6L * 3L)
  expect_identical(ind$replicate, rep(1:3, nrow(ind) / 3))
  id <- paste(ind$step, ind$visit, ind$site, ind$individual)
  # consecutive rows of an individual, with one true trait
  expect_identical(id, rep(unique(id), each = 3))
  expect_true(all(tapply(ind$true_trait, id, function(z) length(unique(z))) == 1))
  expect_true(all(tapply(ind$trait, id, function(z) length(unique(z))) == 3))
  expect_s3_class(attr(ind, "shortfall"), "data.frame")
  # without measurement error the replicates are equal, shifted by their session
  set.seed(8)
  same <- sample_individuals(s$two, n = 3, step = c(6, 12), replicates = 2, session_sd = 1,
                             source = "evolution")
  axes <- attr(same, "traits")
  expect_identical(same[same$replicate == 1, axes], same[same$replicate == 2, axes],
                   ignore_attr = TRUE)
  # the same individuals and sessions as without replicates
  set.seed(8)
  plain <- sample_individuals(s$two, n = 3, step = c(6, 12), session_sd = 1,
                              source = "evolution")
  expect_identical(same[same$replicate == 1, names(plain)], plain, ignore_attr = TRUE)
})

test_that("M2: `measurement_icc` gives the variance of its repeatability", {
  s <- measurement_sims()
  pooled <- function(z, g) {
    sum((z - stats::ave(z, g))^2) / (length(z) - length(unique(g)))
  }
  set.seed(9)
  ind <- sample_individuals(s$snap, n = Inf, step = c(4, 8), visits = 2, replicates = 2,
                            measurement_icc = 0.8, session_sd = 1, true_trait = TRUE,
                            source = "snapshot")
  one <- ind[ind$replicate == 1, ]
  p <- pooled(one$true_trait, paste(one$step, one$site, one$species))
  expect_equal(attr(ind, "measurement_var"), c(trait = p * 0.2 / 0.8))
  # the difference between the two replicates has twice the error variance
  d <- ind$trait[ind$replicate == 1] - ind$trait[ind$replicate == 2]
  expect_lt(abs(mean(d^2) / (2 * p * 0.25) - 1), 0.25)
  # one value per trait; a repeatability of 1 is no error
  set.seed(10)
  ev <- sample_individuals(s$two, n = 20, step = c(6, 12), source = "evolution",
                           measurement_icc = c(1, 0.5), true_trait = TRUE)
  axes <- attr(ev, "traits")
  g <- paste(ev$step, ev$site, ev$species)
  expect_equal(attr(ev, "measurement_var"),
               stats::setNames(c(0, pooled(ev[[paste0("true_", axes[2])]], g)), axes))
  expect_identical(ev[[axes[1]]], ev[[paste0("true_", axes[1])]])
  expect_null(attr(sample_individuals(s$one, measurement_var = 1), "measurement_var"))
  expect_error(sample_individuals(s$snap, n = 1, measurement_icc = 0.8, source = "snapshot"),
               "2 or more individuals")
})

test_that("M3: sites with the same session label share one shift per date and trait", {
  s <- measurement_sims()
  sites <- rownames(s$snap$abundance)
  groups <- c("ana", "bia", "ana", "bia")
  shifts <- function(ind) {
    d <- unique(data.frame(step = ind$step, site = ind$site,
                           shift = round(ind$trait - ind$true_trait, 10)))
    expect_identical(nrow(d), 8L)
    matrix(d$shift[order(d$step, d$site)], 4, dimnames = list(sites, NULL))
  }
  set.seed(11)
  ind <- sample_individuals(s$snap, n = 5, step = c(4, 8), visits = 2, session = groups,
                            session_sd = 1, true_trait = TRUE, source = "snapshot")
  sh <- shifts(ind)
  expect_identical(sh[1, ], sh[3, ])
  expect_identical(sh[2, ], sh[4, ])
  # another shift for the other group, and at the other date
  expect_length(unique(as.vector(sh[1:2, ])), 4)
  # named in another order, the same sessions
  set.seed(11)
  named <- sample_individuals(s$snap, n = 5, step = c(4, 8), visits = 2,
                              session = stats::setNames(groups, sites)[c(3, 1, 4, 2)],
                              session_sd = 1, true_trait = TRUE, source = "snapshot")
  expect_identical(named, ind)
  # labels can be numbers or a factor
  set.seed(11)
  expect_identical(sample_individuals(s$snap, n = 5, step = c(4, 8), visits = 2,
                                      session = factor(groups), session_sd = 1,
                                      true_trait = TRUE, source = "snapshot"), ind)
  # one label for all the sites is session = "step"; one per site and one visit, "visit"
  for (source in c("traits", "evolution")) {
    set.seed(12)
    by_step <- sample_individuals(s$one, n = 3, step = c(6, 12), session_sd = 1,
                                  source = source)
    set.seed(12)
    expect_identical(sample_individuals(s$one, n = 3, step = c(6, 12), session_sd = 1,
                                        session = rep(1, nrow(s$one$abundance)),
                                        source = source), by_step)
    set.seed(13)
    by_visit <- sample_individuals(s$one, n = 3, session_sd = 1, session = "visit",
                                   source = source)
    set.seed(13)
    expect_identical(sample_individuals(s$one, n = 3, session_sd = 1,
                                        session = rownames(s$one$abundance),
                                        source = source), by_visit)
  }
  # several traits: one shift per session and trait
  set.seed(14)
  two <- sample_individuals(s$snap_two, n = 5, session = groups, session_sd = 1,
                            true_trait = TRUE, source = "snapshot")
  d <- unique(data.frame(site = two$site, a = round(two$axis1 - two$true_axis1, 10),
                         b = round(two$axis2 - two$true_axis2, 10)))
  expect_identical(nrow(d), 4L)
  expect_identical(d$a[1:2], d$a[3:4])
  expect_identical(d$b[1:2], d$b[3:4])
  expect_false(any(d$a == d$b))
})

test_that("M4: the arguments of the measurement are checked", {
  s <- measurement_sims()
  sites <- rownames(s$snap$abundance)
  snap <- function(...) sample_individuals(s$snap, ..., source = "snapshot")
  expect_error(snap(measurement_var = 0.5, measurement_icc = 0.8), "not both")
  expect_error(snap(measurement_icc = 0), "greater than 0 and up to 1")
  expect_error(snap(measurement_icc = 1.2), "greater than 0 and up to 1")
  expect_error(snap(measurement_icc = NA_real_), "greater than 0 and up to 1")
  expect_error(snap(measurement_icc = "high"), "greater than 0 and up to 1")
  expect_error(snap(measurement_var = -1), "finite and not negative")
  expect_error(snap(measurement_var = NA_real_), "finite and not negative")
  expect_error(snap(measurement_var = Inf), "finite and not negative")
  expect_error(snap(measurement_var = NULL), "finite and not negative")
  expect_error(snap(measurement_var = c(0.5, 2)), "one value or one per trait \\(1\\)")
  expect_error(snap(measurement_icc = c(0.5, 0.8)), "one value or one per trait \\(1\\)")
  expect_error(sample_individuals(s$two, source = "evolution",
                                  measurement_var = c(1, 2, 3)),
               "one value or one per trait \\(2\\)")
  expect_error(sample_individuals(s$one, measurement_var = c(1, 2)), "one per trait \\(1\\)")
  expect_error(snap(session = c("a", "b")), "one label per site \\(4\\), not 2")
  expect_error(snap(session = stats::setNames(1:4, c(sites[-1], "pond"))),
               "not sites of `x`: pond")
  expect_error(snap(session = stats::setNames(1:2, sites[1:2])), "for each site")
  expect_error(snap(session = c("a", NA, "b", "b")), "session labels")
  expect_error(snap(session = "pond"), "should be one of")
  expect_error(snap(replicates = 0), "`replicates` must be one whole number")
  expect_error(snap(replicates = 1.5), "`replicates` must be one whole number")
  expect_error(snap(true_trait = NA), "TRUE or FALSE")
})
