ts_web <- function() {
  sp <- c("R1", "R2", "N", "P", "O", "L1", "L2")
  a <- matrix(0, 7, 7, dimnames = list(sp, sp))
  a["N", c("R1", "R2")] <- 0.1
  a["P", "N"] <- 0.1
  a["O", c("R1", "P")] <- 0.1
  a["L1", "L2"] <- 0.1
  a["L2", "L1"] <- 0.1
  a
}

test_that("levels follow the shortest chain to a basal species", {
  a <- ts_web()
  expected <- c(R1 = 1L, R2 = 1L, N = 2L, P = 3L, O = 2L, L1 = NA, L2 = NA)
  expect_identical(trophic_levels(a), expected)
  expect_identical(trophic_levels(trophic_control(a)), expected)
  arr <- array(0, c(7, 7, 2), dimnames = list(rownames(a), rownames(a), NULL))
  arr[, , 1] <- a
  arr["P", "N", 1] <- 0
  arr["P", "N", 2] <- 0.1
  expect_identical(trophic_levels(arr), expected)
  expect_error(trophic_levels(matrix(0, 2, 3)), "square")
  expect_error(trophic_levels(matrix(0, 2, 2)), "name the same species")
  b <- a
  b[1, 1] <- NA
  expect_error(trophic_levels(b), "missing")
  sim <- list(trophic = NULL)
  class(sim) <- "mc_sim"
  expect_error(trophic_levels(sim), "without `trophic`")
})

test_that("statistics by level match summary_stats on each level", {
  set.seed(3)
  sp <- c("R1", "R2", "R3", "C")
  traits <- data.frame(optimum = c(30, 50, 70, 50), sigma = 20, r_max = c(3, 3, 3, 1),
                       row.names = sp)
  a <- matrix(0, 4, 4, dimnames = list(sp, sp))
  a["C", c("R1", "R2", "R3")] <- 0.05
  sim <- simulate_metacommunity(landscape_grid(4), traits, diag(0.05, 4), n_steps = 80,
                                dispersal = c(0.05, 0.05, 0.05, 0.2), extirpation = c(0, 0, 0, 0.01),
                                trophic = trophic_control(a, efficiency = 0.5, mortality = 0.5),
                                record_steps = seq(40, 80, by = 10))
  out <- trophic_stats(sim)
  expect_identical(out$level, 1:2)
  expect_identical(out$species, c(3L, 1L))
  expect_identical(trophic_levels(sim), c(R1 = 1L, R2 = 1L, R3 = 1L, C = 2L))
  one <- trophic_stats(sim$history[, 4, , drop = FALSE], c(C = 2))
  expect_equal(unlist(one[1, -1]), unlist(out[2, -1]))
  basal <- summary_stats(sim$history[, 1:3, ])
  common <- intersect(names(out), names(basal))
  expect_equal(unlist(out[1, common]), basal[common])
  consumer <- summary_stats(sim$history[, 4, , drop = FALSE])
  expect_equal(unlist(out[2, common]), consumer[common])
  # labels, a matrix and an array give the same
  lab <- c(R1 = "basal", R2 = "basal", R3 = "basal", C = "consumer")
  expect_identical(trophic_stats(sim, lab)$level, c("basal", "consumer"))
  expect_equal(trophic_stats(sim$history, sim$trophic)[, -1], out[, -1])
  flat <- trophic_stats(sim$abundance, lab)
  expect_true(all(is.na(flat$turnover)))
  expect_equal(flat$alpha, out$alpha)
})

test_that("inputs are checked", {
  comm <- matrix(c(1, 0, 2, 3), 2, dimnames = list(NULL, c("a", "b")))
  expect_error(trophic_stats(comm), "`levels` is needed")
  expect_error(trophic_stats(comm, c(a = 1)), "lacks species")
  expect_error(trophic_stats(unname(comm), c(a = 1, b = 2)), "name the species")
  arr <- array(1, c(2, 2, 3), dimnames = list(NULL, c("a", "b"), NULL))
  out <- trophic_stats(arr, c(a = 1, b = NA))
  expect_identical(nrow(out), 1L)
  expect_identical(out$persisting, 1)
  empty <- trophic_stats(matrix(0, 2, 1, dimnames = list(NULL, "a")), c(a = 1))
  expect_identical(empty$gamma, 0)
  odd <- array(1, c(2, 2, 3))
  sim <- list(abundance = comm, history = odd, trophic = NULL)
  class(sim) <- "mc_sim"
  expect_identical(trophic_stats(sim, c(a = 1, b = 2))$species, c(1L, 1L))
  sim$history <- array(1, c(2, 3, 3))
  expect_error(trophic_stats(sim, c(a = 1, b = 2)), "steps of `x`")
})

test_that("levels disperse along their own routes with consumers", {
  set.seed(4)
  ls <- landscape_grid(4)
  sp <- c("R", "C")
  traits <- data.frame(optimum = 50, sigma = 30, r_max = c(3, 1), row.names = sp)
  a <- matrix(c(0, 0.05, 0, 0), 2, dimnames = list(sp, sp))
  near <- dispersal_kernel(as.matrix(stats::dist(ls$coords)), scale = 0.5)
  far <- dispersal_kernel(as.matrix(stats::dist(ls$coords)), scale = 5)
  steps <- matrix(c("near", "far"), 60, 2, byrow = TRUE, dimnames = list(NULL, c("g1", "g2")))
  sim <- simulate_metacommunity(ls, traits, diag(0.05, 2), n_steps = 60,
                                dispersal = c(0.1, 0.3), extirpation = c(0, 0.02),
                                kernels = list(near = near, far = far), kernel_step = steps,
                                kernel_group = c("g1", "g2"),
                                trophic = trophic_control(a, efficiency = 0.5, mortality = 0.5))
  expect_s3_class(sim, "mc_sim")
  expect_identical(trophic_stats(sim)$species, c(1L, 1L))
})
