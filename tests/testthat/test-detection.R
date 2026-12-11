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
