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

test_that("attack rates given directly are checked like those of trophic_control()", {
  a <- ts_web()
  neg <- a
  neg["N", "R1"] <- -0.1
  expect_error(trophic_levels(neg), "finite numbers, 0 or more")
  inf <- a
  inf["N", "R1"] <- Inf
  expect_error(trophic_levels(inf), "finite numbers, 0 or more")
  self <- a
  self["N", "N"] <- 0.1
  expect_error(trophic_levels(self), "cannot eat itself")
  expect_error(trophic_control(self), "cannot eat itself")
  arr <- array(0, c(7, 7, 2), dimnames = list(rownames(a), rownames(a), NULL))
  arr["O", "O", 2] <- 0.1
  expect_error(trophic_levels(arr), "cannot eat itself")
  dup <- a
  dimnames(dup) <- list(c("R1", "R1", rownames(a)[3:7]), c("R1", "R1", rownames(a)[3:7]))
  expect_error(trophic_levels(dup), "repeated species names: R1")
  expect_error(trophic_levels(matrix("a", 2, 2)), "square matrix")
  expect_error(trophic_levels(list(1)), "square matrix")
  expect_error(trophic_levels(array(0, c(2, 2, 2, 2))), "square matrix")
  # a species without links is basal, and a web without links is all basal
  none <- matrix(0, 3, 3, dimnames = list(letters[1:3], letters[1:3]))
  expect_identical(trophic_levels(none), c(a = 1L, b = 1L, c = 1L))
  one <- matrix(0, 1, 1, dimnames = list("a", "a"))
  expect_identical(trophic_levels(one), c(a = 1L))
})

test_that("levels and abundances given to trophic_stats() are checked", {
  comm <- matrix(c(1, 0, 2, 3), 2, dimnames = list(NULL, c("a", "b")))
  lev <- c(a = 1, b = 2)
  expect_error(trophic_stats(comm, list(a = 1, b = 2)), "vector of finite numbers")
  expect_error(trophic_stats(comm, c(a = 1, b = Inf)), "vector of finite numbers")
  expect_error(trophic_stats(comm, c(a = 1, b = NaN)), "vector of finite numbers")
  expect_error(trophic_stats(comm, c(a = TRUE, b = FALSE)), "vector of finite numbers")
  expect_error(trophic_stats(comm, factor(c(a = "x", b = "y"))), "vector of finite numbers")
  expect_error(trophic_stats(comm, matrix(1:2, 1, dimnames = list(NULL, c("a", "b")))),
               "vector of finite numbers")
  expect_error(trophic_stats(comm, c(a = 1, b = 2, a = 3)), "each species once")
  twice <- comm
  colnames(twice) <- c("a", "a")
  expect_error(trophic_stats(twice, c(a = 1)), "each species once")
  # no species with a level is an error, with NA of any type
  expect_error(trophic_stats(comm, c(a = NA, b = NA)), "no species of `x` has a trophic level")
  expect_error(trophic_stats(comm, c(a = NA_real_, b = NA_real_)), "no species of `x`")
  loop <- matrix(c(0, 1, 1, 0), 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(trophic_stats(comm, trophic_control(loop)), "no species of `x`")
  # the errors of the abundances
  bad <- comm
  bad[1, 1] <- NA
  expect_error(trophic_stats(bad, lev), "missing values")
  bad[1, 1] <- Inf
  expect_error(trophic_stats(bad, lev), "infinite values")
  bad[1, 1] <- -1
  expect_error(trophic_stats(bad, lev), "negative values")
  expect_error(trophic_stats(data.frame(a = c("x", "y"), b = 1:2), lev), "not numeric")
  arr <- array(1, c(2, 2, 3), dimnames = list(NULL, c("a", "b"), NULL))
  for (value in c(NA, Inf, -1)) {
    bad <- arr
    bad[1, 1, 1] <- value
    expect_error(trophic_stats(bad, lev), "steps of `x` must hold numbers")
  }
  sim <- structure(list(abundance = comm, history = array("a", c(2, 2, 3)), trophic = NULL),
                   class = "mc_sim")
  expect_error(trophic_stats(sim, lev), "steps of `x` must hold numbers")
  # a data frame and levels with more species than `x`, in another order
  out <- trophic_stats(as.data.frame(comm), c(z = 3, b = 2, a = 1))
  expect_equal(out, trophic_stats(comm, lev))
  expect_identical(out$level, c(1, 2))
  # an array with one species keeps its sites
  single <- trophic_stats(arr[, "a", , drop = FALSE], c(a = 1))
  expect_identical(single$species, 1L)
  expect_identical(single$abundance, 1)
})

test_that("mc_data is taken and the other objects are refused with a reason", {
  comm <- matrix(c(1, 0, 2, 3, 0, 4), 2, dimnames = list(c("s1", "s2"), c("a", "b", "c")))
  series <- array(c(comm, comm * 2, comm), c(2, 3, 3), dimnames = list(NULL, colnames(comm), NULL))
  lev <- c(a = 1, b = 1, c = 2)
  flat <- trophic_stats(mc_data(comm), lev)
  expect_equal(flat, trophic_stats(comm, lev))
  timed <- trophic_stats(mc_data(comm, series = series), lev)
  expect_equal(timed, trophic_stats(series, lev))
  expect_false(anyNA(timed$turnover))
  expect_error(trophic_stats(mc_data(comm)), "`levels` is needed")
  # mc_dynamics() returns a list without settings
  sp <- c("R", "C")
  a <- matrix(c(0, 0.05, 0, 0), 2, dimnames = list(sp, sp))
  troph <- trophic_control(a, efficiency = 0.5, mortality = 0.5)
  set.seed(8)
  out <- mc_dynamics(matrix(c(3, 1), 4, 2, byrow = TRUE), diag(0.05, 2), dispersal = 0.1,
                     n_steps = 30, species = sp, trophic = troph, record_steps = 28:30)
  expect_error(trophic_stats(out, troph), "mc_dynamics\\(\\), give `history`")
  expect_error(trophic_levels(out), "square matrix")
  history <- out$history
  dimnames(history)[[2]] <- sp
  expect_identical(trophic_stats(history, troph)$species, c(1L, 1L))
  # a food chain in one site has nothing to summarise within a level
  fw <- structure(data.frame(time = 0:1, R = 1, N = 1, P = 1), class = c("food_web", "data.frame"))
  expect_error(trophic_stats(fw, c(R = 1, N = 2, P = 3)), "food_web_dynamics\\(\\)")
})

test_that("levels of a simulation with evolving attack rates are those of the base rates", {
  sp <- c("R", "N", "P")
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["N", "R"] <- 0.05
  a["P", "N"] <- 0.05
  troph <- trophic_control(a, efficiency = 0.5, mortality = c(R = 0, N = 0.2, P = 0.2),
                           trait_attack = list(N = list(consumption = function(x) x / 50,
                                                        vulnerability = function(x) (x / 50)^2,
                                                        range = c(10, 90))))
  traits <- data.frame(optimum = c(50, 50, 50), sigma = 30, r_max = c(3, 1, 1), row.names = sp)
  set.seed(9)
  sim <- simulate_metacommunity(landscape_grid(4), traits, diag(c(0.02, 0, 0)), n_steps = 40,
                                dispersal = 0.1, trophic = troph,
                                evolution = evolution_control(genetic_var = c(0, 4, 0)),
                                record_steps = 30:40)
  expect_identical(trophic_levels(sim), c(R = 1L, N = 2L, P = 3L))
  expect_identical(trophic_levels(sim), trophic_levels(a))
  out <- trophic_stats(sim)
  expect_identical(out$level, 1:3)
  expect_identical(out$species, c(1L, 1L, 1L))
  expect_equal(out, trophic_stats(sim$history, c(R = 1L, N = 2L, P = 3L)))
  expect_equal(out$persisting, as.numeric(colSums(sim$abundance) > 0))
})

test_that("attack rates per site give the levels of the links present in any site", {
  ls <- landscape_grid(2)
  sp <- c("R", "N", "P")
  arr <- array(0, c(3, 3, 4), dimnames = list(sp, sp, NULL))
  arr["N", "R", ] <- 0.05
  arr["P", "N", 1:2] <- 0.05 # the predator feeds in two of the four sites
  troph <- trophic_control(arr, efficiency = 0.5, mortality = 0.2)
  expect_identical(trophic_levels(troph), c(R = 1L, N = 2L, P = 3L))
  expect_identical(trophic_levels(arr[, , 3]), c(R = 1L, N = 2L, P = 1L))
  traits <- data.frame(optimum = 50, sigma = 30, r_max = c(3, 1, 1), row.names = sp)
  set.seed(10)
  sim <- simulate_metacommunity(ls, traits, diag(c(0.02, 0, 0)), n_steps = 40, dispersal = 0.1,
                                trophic = troph, record_steps = 30:40)
  out <- trophic_stats(sim)
  expect_identical(out$level, 1:3)
  common <- intersect(names(out), names(summary_stats(sim$history[, "P", , drop = FALSE])))
  expect_equal(unlist(out[3, common]), summary_stats(sim$history[, "P", , drop = FALSE])[common])
})

test_that("levels agree with the shortest paths of igraph on random food webs", {
  skip_if_not_installed("igraph")
  # an edge goes from the consumer (row) to its prey (column), so that a path along the
  # edges (mode = "out") descends the food chain: in R <- N <- P the predator is 2 links
  # from the resource
  sp <- c("R", "N", "P")
  chain <- matrix(0, 3, 3, dimnames = list(sp, sp))
  chain["N", "R"] <- 1
  chain["P", "N"] <- 1
  g <- igraph::graph_from_adjacency_matrix(chain, mode = "directed")
  expect_identical(unname(igraph::distances(g, "P", "R", mode = "out")[1, 1]), 2)
  expect_identical(unname(igraph::distances(g, "R", "P", mode = "out")[1, 1]), Inf)
  from_igraph <- function(a) {
    g <- igraph::graph_from_adjacency_matrix((a > 0) * 1, mode = "directed")
    basal <- rownames(a)[rowSums(a > 0) == 0]
    if (!length(basal)) return(stats::setNames(rep(NA_integer_, nrow(a)), rownames(a)))
    path <- igraph::distances(g, to = basal, mode = "out")
    shortest <- apply(path, 1, min)
    stats::setNames(as.integer(ifelse(is.finite(shortest), shortest + 1, NA)), rownames(a))
  }
  expect_identical(from_igraph(ts_web()), trophic_levels(ts_web()))
  set.seed(11)
  with_na <- 0
  deepest <- 0
  for (i in 1:200) {
    n <- sample(2:15, 1)
    a <- matrix(stats::rbinom(n * n, 1, stats::runif(1, 0.02, 0.4)) * stats::runif(n * n), n, n,
                dimnames = list(paste0("s", 1:n), paste0("s", 1:n)))
    diag(a) <- 0
    level <- trophic_levels(a)
    expect_identical(level, from_igraph(a))
    with_na <- with_na + anyNA(level)
    deepest <- max(deepest, level, na.rm = TRUE)
  }
  # the random webs include loops without a basal species and chains of several levels
  expect_gt(with_na, 10)
  expect_gte(deepest, 4)
})
