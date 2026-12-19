test_that("observe_detection keeps everything with detection 1 and nothing with 0", {
  comm <- matrix(c(5, 0, 2, 10, 1, 0), 2, dimnames = list(c("s1", "s2"), c("a", "b", "c")))
  data <- mc_data(comm, series = array(c(comm, comm * 2), c(2, 3, 2),
                                       dimnames = c(dimnames(comm), list(NULL))))
  all_seen <- observe_detection(data, 1, visits = 2)
  expect_identical(all_seen$comm, comm)
  expect_equal(all_seen$series, data$series, ignore_attr = TRUE)
  expect_true(all(observe_detection(data, 0)$comm == 0))
  presence <- observe_detection(data, 1, record = "presence")
  expect_identical(presence$comm, (comm > 0) * 1)
  expect_identical(attr(presence, "detection")$record, "presence")
})

test_that("observe_detection loses rare species and more visits recover them", {
  set.seed(2)
  comm <- matrix(rep(c(1, 50), each = 2000), 2000, dimnames = list(NULL, c("rare", "common")))
  comm <- cbind(comm[, 1], comm[, 2])
  colnames(comm) <- c("rare", "common")
  data <- mc_data(comm)
  one <- observe_detection(data, 0.2, visits = 1, record = "presence")
  three <- observe_detection(data, 0.2, visits = 3, record = "presence")
  expect_equal(mean(one$comm[, "rare"]), 0.2, tolerance = 0.1)
  expect_equal(mean(three$comm[, "rare"]), 1 - 0.8^3, tolerance = 0.1)
  expect_gt(mean(one$comm[, "common"]), 0.99)
  counts <- observe_detection(data, 0.2, visits = 1)
  expect_equal(mean(counts$comm[, "common"]), 10, tolerance = 0.05)
  by_species <- observe_detection(data, c(common = 0, rare = 1), visits = 1)
  expect_equal(unname(colSums(by_species$comm)), c(2000, 0))
})

test_that("observe_detection works on simulations and checks its input", {
  skip_if_not_installed("treeshapesim")
  set.seed(3)
  tree <- treeshapesim::sim_tree_shape(8)
  sim <- simulate_metacommunity(landscape_grid(side = 3), species_traits(tree, 0.5),
                                competition_matrix(tree, "none"), dispersal = 0.05,
                                n_steps = 30, record_steps = c(20, 30))
  seen <- observe_detection(sim, 0.3)
  expect_s3_class(seen, "mc_data")
  expect_true(all(seen$comm <= sim$abundance))
  expect_true(all(seen$series <= sim$history))
  expect_type(summary_stats(seen, n_null = 9), "double")
  data <- as_mc_data(sim)
  expect_error(observe_detection(data, 2))
  expect_error(observe_detection(data, c(t1 = 0.5)), "one value per species")
  data$comm[1, 1] <- 0.5
  expect_error(observe_detection(data, 0.5), "counts")
})

test_that("availability 1 is the run without it, and availability 0 records nothing", {
  # A0 and A3 of data-raw/validation_detection_availability.R (#270)
  comm <- matrix(c(5, 0, 2, 10, 1, 0, 30, 4), 2,
                 dimnames = list(c("s1", "s2"), c("a", "b", "c", "d")))
  data <- mc_data(comm, series = array(c(comm, comm * 2, comm + 1), c(2, 4, 3),
                                       dimnames = c(dimnames(comm), list(NULL))))
  for (record in c("counts", "presence")) {
    set.seed(11)
    plain <- observe_detection(data, 0.3, visits = 2, record = record)
    set.seed(11)
    one <- observe_detection(data, 0.3, visits = 2, record = record, availability = 1)
    expect_identical(one$comm, plain$comm)
    expect_identical(one$series, plain$series)
  }
  expect_identical(attr(plain, "detection")$availability, c(a = 1, b = 1, c = 1, d = 1))
  expect_true(all(observe_detection(data, 1, availability = 0)$comm == 0))
  # by species: the species always available keeps all its individuals
  seen <- observe_detection(data, 1, visits = 2,
                            availability = c(a = 0, b = 1, c = 0, d = 1))
  expect_identical(unname(seen$comm[, c("a", "c")]), matrix(0, 2, 2))
  expect_identical(seen$comm[, c("b", "d")], comm[, c("b", "d")])
})

test_that("availability sets the share of visits in which a species can be recorded", {
  set.seed(27)
  comm <- matrix(50, 20000, 1, dimnames = list(NULL, "sp"))
  data <- mc_data(comm)
  # with detection 1 a species is recorded whenever it is available in some visit
  one <- observe_detection(data, 1, visits = 1, record = "presence", availability = 0.3)
  three <- observe_detection(data, 1, visits = 3, record = "presence", availability = 0.3)
  expect_equal(mean(one$comm), 0.3, tolerance = 0.05)
  expect_equal(mean(three$comm), 1 - 0.7^3, tolerance = 0.05)
  counts <- observe_detection(data, 0.2, visits = 1, availability = 0.5)
  expect_equal(mean(counts$comm), 0.5 * 50 * 0.2, tolerance = 0.05)
})

test_that("availability is checked", {
  data <- mc_data(matrix(c(1, 2), 1, dimnames = list(NULL, c("a", "b"))))
  expect_error(observe_detection(data, 0.5, availability = 1.5), "between 0 and 1")
  expect_error(observe_detection(data, 0.5, availability = NA_real_), "between 0 and 1")
  expect_error(observe_detection(data, 0.5, availability = c(a = 0.5)),
               "`availability` needs one value per species")
})

test_that("visits by step or by site and step: equal visits give the run of one number", {
  # B0 of data-raw/validation_detection_visits.R (#271)
  comm <- matrix(c(5, 0, 2, 10, 1, 0, 30, 4), 2,
                 dimnames = list(c("s1", "s2"), c("a", "b", "c", "d")))
  data <- mc_data(comm, series = array(c(comm, comm * 2, comm + 1), c(2, 4, 3),
                                       dimnames = c(dimnames(comm), list(NULL))))
  for (a in c(1, 0.5)) {
    set.seed(3)
    one <- observe_detection(data, 0.3, visits = 2, availability = a)
    set.seed(3)
    by_step <- observe_detection(data, 0.3, visits = c(2, 2, 2), availability = a)
    set.seed(3)
    by_site <- observe_detection(data, 0.3, visits = matrix(2, 2, 3), availability = a)
    expect_identical(by_step$comm, one$comm)
    expect_identical(by_step$series, one$series)
    expect_identical(by_site$series, one$series)
  }
  expect_identical(attr(by_step, "detection")$visits, c(2, 2, 2))
})

test_that("each step and site is surveyed with its own visits", {
  set.seed(4)
  n <- 20000
  comm <- matrix(5, n, 1, dimnames = list(NULL, "sp"))
  data <- mc_data(comm, series = array(5, c(n, 1, 3), dimnames = list(NULL, "sp", NULL)))
  seen <- observe_detection(data, 1, visits = c(1, 3, 2), record = "presence",
                            availability = 0.3)
  expected <- 1 - 0.7^c(1, 3, 2)
  expect_equal(colMeans(seen$series[, 1, ]), expected, tolerance = 0.05)
  # comm follows the visits of the last step
  expect_equal(mean(seen$comm), expected[3], tolerance = 0.05)
  # by site: half the sites with 1 visit, half with 4
  visits <- cbind(rep(c(1, 4), each = n / 2), 1, 1)
  seen <- observe_detection(data, 1, visits = visits, record = "presence", availability = 0.3)
  expect_equal(mean(seen$series[1:(n / 2), 1, 1]), 0.3, tolerance = 0.05)
  expect_equal(mean(seen$series[(n / 2 + 1):n, 1, 1]), 1 - 0.7^4, tolerance = 0.05)
})

test_that("visits are checked", {
  comm <- matrix(c(1, 2, 3, 4), 2, dimnames = list(NULL, c("a", "b")))
  data <- mc_data(comm, series = array(c(comm, comm), c(2, 2, 2),
                                       dimnames = list(NULL, c("a", "b"), NULL)))
  expect_error(observe_detection(data, 0.5, visits = c(1, 2, 3)), "one value per recorded step")
  expect_error(observe_detection(data, 0.5, visits = matrix(1, 3, 2)), "one row per site")
  for (bad in list(0, 1.5, NA_real_, c(1, 0), "2")) {
    expect_error(observe_detection(data, 0.5, visits = bad), "whole numbers, 1 or more")
  }
  expect_error(observe_detection(mc_data(comm), 0.5, visits = c(1, 2)),
               "one value per recorded step")
})

test_that("step_availability is shared by the visits of a step and checked", {
  comm <- matrix(c(50, 50, 0, 50), 2, dimnames = list(c("s1", "s2"), c("a", "b")))
  data <- mc_data(comm, series = array(c(comm, comm), c(2, 2, 2),
                                       dimnames = c(dimnames(comm), list(NULL))))
  set.seed(1)
  default <- observe_detection(data, 0.4, visits = 2)
  set.seed(1)
  one <- observe_detection(data, 0.4, visits = 2, step_availability = 1)
  expect_identical(one$comm, default$comm)
  expect_identical(one$series, default$series)
  none <- observe_detection(data, 1, visits = 4, step_availability = c(a = 0, b = 1))
  expect_true(all(none$comm[, "a"] == 0) && all(none$series[, "a", ] == 0))
  expect_identical(unname(none$comm[, "b"]), c(0, 50))
  by_site <- matrix(c(1, 0, 1, 1), 2, dimnames = list(NULL, c("b", "a")))
  seen <- observe_detection(data, 1, visits = 1, step_availability = by_site)
  expect_identical(unname(seen$comm), matrix(c(50, 50, 0, 0), 2))
  expect_identical(attr(seen, "detection")$step_availability,
                   matrix(c(1, 1, 1, 0), 2, dimnames = dimnames(comm)))
  unnamed <- observe_detection(data, 1, visits = 1, step_availability = unname(by_site))
  expect_identical(unname(unnamed$comm), matrix(c(50, 0, 0, 50), 2))
  expect_identical(data$comm, comm)
  expect_error(observe_detection(data, 0.5, step_availability = 2), "between 0 and 1")
  expect_error(observe_detection(data, 0.5, step_availability = NA_real_), "between 0 and 1")
  expect_error(observe_detection(data, 0.5, step_availability = c(a = 0.5)), "named by species")
  expect_error(observe_detection(data, 0.5, step_availability = matrix(0.5, 3, 2)), "2 x 2")
  expect_error(observe_detection(data, 0.5, step_availability = matrix(0.5, 2, 2,
                                 dimnames = list(NULL, c("a", "z")))), "named by the species")
})

test_that("record = 'visits' keeps the count of each visit", {
  comm <- matrix(c(30, 0, 12, 5), 2, dimnames = list(c("s1", "s2"), c("a", "b")))
  data <- mc_data(comm, series = array(c(comm, comm * 2, comm), c(2, 2, 3),
                                       dimnames = c(dimnames(comm), list(NULL))))
  set.seed(3)
  counts <- observe_detection(data, 0.3, visits = c(2, 4, 3), availability = 0.7,
                              step_availability = 0.6)
  set.seed(3)
  seen <- observe_detection(data, 0.3, visits = c(2, 4, 3), availability = 0.7,
                            step_availability = 0.6, record = "visits")
  # the same draws as "counts", so comm and series do not change for a seed
  expect_identical(seen$comm, counts$comm)
  expect_identical(seen$series, counts$series)
  expect_null(counts$comm_visits)
  expect_identical(dim(seen$comm_visits), c(2L, 2L, 4L))
  expect_identical(dim(seen$series_visits), c(2L, 2L, 3L, 4L))
  expect_identical(dimnames(seen$comm_visits)[1:2], dimnames(comm))
  # NA beyond the visits of the step, and the largest count over the others
  expect_true(all(is.na(seen$series_visits[, , 1, 3:4])))
  expect_false(anyNA(seen$series_visits[, , 2, ]))
  expect_true(all(is.na(seen$comm_visits[, , 4])))
  largest <- function(x) apply(x, 1:2, max, na.rm = TRUE)
  expect_equal(largest(seen$comm_visits), seen$comm, ignore_attr = TRUE)
  for (t in 1:3) {
    expect_equal(largest(seen$series_visits[, , t, ]), seen$series[, , t], ignore_attr = TRUE)
  }
  expect_true(all(seen$series_visits <= c(data$series), na.rm = TRUE))
  expect_identical(attr(seen, "detection")$record, "visits")
  # subsetting keeps the visits of the sites and species kept
  sub <- seen["s2", ]
  expect_identical(sub$comm_visits, seen$comm_visits["s2", , , drop = FALSE])
  expect_identical(sub$series_visits, seen$series_visits["s2", , , , drop = FALSE])
  expect_output(print(seen), "visits: up to 4 per site")
  # unequal visits by site: NA only for the sites with fewer
  by_site <- observe_detection(data, 0.5, visits = cbind(c(1, 3), 3, 2), record = "visits")
  expect_true(all(is.na(by_site$series_visits["s1", , 1, 2:3])))
  expect_false(anyNA(by_site$series_visits["s2", , 1, ]))
  # without series, only comm_visits
  alone <- observe_detection(mc_data(comm), 0.5, visits = 2, record = "visits")
  expect_identical(dim(alone$comm_visits), c(2L, 2L, 2L))
  expect_null(alone$series_visits)
})

test_that("with record = 'visits', step_availability is shared by the visits of a step", {
  set.seed(7)
  n <- 4000
  comm <- matrix(20, n, 1, dimnames = list(NULL, "sp"))
  data <- mc_data(comm, series = array(20, c(n, 1, 2), dimnames = list(NULL, "sp", NULL)))
  seen <- observe_detection(data, 1, visits = 3, record = "visits", step_availability = 0.4)
  steps <- seen$series_visits[, 1, , ]
  # with detection 1, a population counts 20 in every visit or 0 in every visit
  agree <- apply(steps, 1:2, function(v) all(v == v[1]))
  expect_true(all(agree))
  expect_equal(mean(steps[, , 1] > 0), 0.4, tolerance = 0.05)
  # per-visit availability is drawn in each visit
  seen <- observe_detection(data, 1, visits = 3, record = "visits", availability = 0.5)
  found <- apply(seen$series_visits[, 1, , ] > 0, 1:2, mean)
  expect_equal(mean(found), 0.5, tolerance = 0.03)
  expect_false(all(found %in% c(0, 1)))
})
