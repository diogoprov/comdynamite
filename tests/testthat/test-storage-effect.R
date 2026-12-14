# storage_effect(): the per capita rates are those of the engine, the components are exactly 0
# without a buffer, and the runs it cannot measure are refused. The full validation is in
# data-raw/validation_storage_effect_helper.R.

se_setup <- function() {
  sp <- c("A", "B")
  list(sp = sp,
       traits = data.frame(optimum = c(35, 65), sigma = 15, r_max = 20, row.names = sp),
       alpha = matrix(0.01, 2, 2, dimnames = list(sp, sp)),
       land = landscape_implicit(n_sites = 2, env_range = c(20, 80)),
       det = trophic_control(matrix(0, 2, 2, dimnames = list(sp, sp)), deterministic = TRUE,
                             threshold = 1e-300))
}

se_run <- function(env_time, initial, dormancy, ...) {
  x <- se_setup()
  simulate_metacommunity(x$land, x$traits, x$alpha, dispersal = 0, n_steps = ncol(env_time),
                         env_time = env_time, seed_steps = numeric(0), initial = initial,
                         record_steps = seq_len(ncol(env_time)), dormancy = dormancy,
                         trophic = x$det, ...)
}

se_env <- function(n, seed = 1) {
  set.seed(seed)
  matrix(stats::runif(2 * n, 20, 80), 2, n)
}

test_that("the per capita rates of storage_effect() are those of the engine", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  env <- se_env(60)
  initial <- matrix(10, 2, 2, dimnames = list(NULL, c("A", "B")))
  sim <- se_run(env, initial, dormancy_control(0.5, 0.5, env_cue = TRUE,
                                               germination_min = 0.02))
  se <- storage_effect(sim, env, n_perm = 2)
  total <- sim$history + sim$bank_history
  ratio <- total[, , 2:59] / total[, , 1:58]
  rho <- exp(attr(se, "series")$log_rho[, , 1:58])
  expect_lt(max(abs(rho - ratio) / ratio), 1e-10)
  expect_s3_class(se, "storage_effect")
  expect_identical(rownames(se), c("A", "B"))
  expect_output(print(se), "storage-effect components over 59 steps")
})

test_that("without a buffer or without fluctuations the components are 0", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  env <- se_env(120)
  initial <- matrix(c(10, 10, 0, 0), 2, 2, dimnames = list(NULL, c("A", "B")))
  cue <- function(s) dormancy_control(0.5, s, env_cue = TRUE, germination_min = 0.02)
  set.seed(2)
  s0 <- storage_effect(se_run(env, initial, cue(0)), env, steps = 21:120, n_perm = 20)
  set.seed(2)
  none <- storage_effect(se_run(env, initial, NULL), env, steps = 21:120, n_perm = 20)
  const_env <- matrix(50, 2, 120)
  set.seed(2)
  flat <- storage_effect(se_run(const_env, initial, cue(0.9)), const_env, steps = 21:120,
                         n_perm = 20)
  expect_lt(max(abs(c(s0$component, none$component, flat$component))), 1e-10)
  expect_lt(max(abs(flat$cov_ec)), 1e-10)
  expect_true(all(is.na(flat$cor_ec)))
  # with a bank and fluctuations the absent species gains from the covariance
  set.seed(2)
  buffered <- storage_effect(se_run(env, initial, cue(0.9)), env, steps = 21:120, n_perm = 20)
  expect_gt(buffered["B", "component"] - buffered["A", "component"], 0)
  expect_gt(buffered["A", "cov_ec"], buffered["B", "cov_ec"])
})

test_that("the inputs of storage_effect() are checked", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  x <- se_setup()
  env <- se_env(30)
  initial <- matrix(10, 2, 2, dimnames = list(NULL, x$sp))
  cue <- dormancy_control(0.5, 0.9, env_cue = TRUE, germination_min = 0.02)
  sim <- se_run(env, initial, cue)
  expect_error(storage_effect(list()), "must be an `mc_sim`")
  expect_error(storage_effect(sim, env, steps = 1:5), "between 2 and 30")
  expect_error(storage_effect(sim, env, steps = 5), "at least 2 whole steps")
  expect_error(storage_effect(sim, env[, 1:10]), "env_time")
  gaps <- simulate_metacommunity(x$land, x$traits, x$alpha, dispersal = 0, n_steps = 30,
                                 env_time = env, seed_steps = numeric(0), initial = initial,
                                 record_steps = c(1:10, 20:30), dormancy = cue,
                                 trophic = x$det)
  expect_error(storage_effect(gaps, env), "not consecutive")
  expect_error(storage_effect(gaps, env, steps = 5:15), "does not record the steps before")
  expect_identical(nrow(storage_effect(gaps, env, steps = 21:30, n_perm = 2)), 2L)
  lottery <- simulate_metacommunity(x$land, x$traits, x$alpha, dispersal = 0, n_steps = 5,
                                    seed_steps = numeric(0), initial = initial,
                                    record_steps = 1:5, recruitment = "lottery",
                                    microsites = 50)
  expect_error(storage_effect(lottery), "Beverton-Holt recruitment")
  evo <- sim
  evo$evolution <- list()
  expect_error(storage_effect(evo, env), "`evolution`")
  dist <- sim
  dist$disturbance <- 0.1
  expect_error(storage_effect(dist, env), "`disturbance`")
  eaten <- sim
  eaten$trophic$attack["A", "B"] <- 0.1
  expect_error(storage_effect(eaten, env), "trophic interactions")
  lost <- sim
  lost$dormancy$bank_disturbance <- 0.5
  expect_error(storage_effect(lost, env), "`bank_disturbance`")
  expect_error(storage_effect(sim, env, n_perm = 0), "n_perm")
})

test_that("storage_effect() handles named settings, empty records and a zero response", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  x <- se_setup()
  env <- se_env(30)
  initial <- matrix(10, 2, 2, dimnames = list(NULL, x$sp))
  # settings named by species give the same result as unnamed ones in the same order
  named <- dormancy_control(c(B = 0.4, A = 0.5), c(B = 0.8, A = 0.9))
  plain <- dormancy_control(c(0.5, 0.4), c(0.9, 0.8))
  set.seed(4)
  a <- storage_effect(se_run(env, initial, named), env, n_perm = 3)
  set.seed(4)
  b <- storage_effect(se_run(env, initial, plain), env, n_perm = 3)
  expect_equal(a$component, b$component, tolerance = 1e-12)
  # without recorded steps
  bare <- simulate_metacommunity(x$land, x$traits, x$alpha, dispersal = 0, n_steps = 5,
                                 env_time = env[, 1:5], seed_steps = numeric(0),
                                 initial = initial, trophic = x$det)
  expect_error(storage_effect(bare, env[, 1:5]), "no recorded steps")
  # germination cued by food is refused
  food <- se_run(env, initial, named)
  food$dormancy$cue_half <- 1
  expect_error(storage_effect(food, env), "cued by food")
  # a niche response of 0 gives E = -Inf and no covariance
  narrow <- x$traits
  narrow$sigma <- 0.5
  far <- matrix(c(rep(20, 15), rep(80, 15)), 2, 30, byrow = TRUE)
  zero <- simulate_metacommunity(x$land, narrow, x$alpha, dispersal = 0, n_steps = 30,
                                 env_time = far, seed_steps = numeric(0), initial = initial,
                                 record_steps = 1:30, trophic = x$det,
                                 dormancy = dormancy_control(0.5, 0.9))
  se <- storage_effect(zero, far, n_perm = 2)
  expect_true(all(is.na(se$cov_ec)))
  expect_true(any(is.infinite(attr(se, "series")$E)))
})

test_that("storage_effect() works in a constant environment with several niche axes", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  land <- landscape_grid(side = 3)
  set.seed(6)
  tr <- list(temperature = species_traits(3), rain = species_traits(3))
  sp <- rownames(tr$temperature)
  env <- cbind(temperature = land$env, rain = rev(land$env))
  det <- trophic_control(matrix(0, 3, 3, dimnames = list(sp, sp)), deterministic = TRUE,
                         threshold = 1e-300)
  sim <- simulate_metacommunity(land, tr, alpha = matrix(0.05, 3, 3), env = env,
                                dispersal = 0, n_steps = 20, seed_steps = numeric(0),
                                initial = matrix(10, 9, 3, dimnames = list(NULL, sp)),
                                record_steps = 1:20, trophic = det,
                                dormancy = dormancy_control(0.5, 0.9, env_cue = TRUE))
  se <- storage_effect(sim, n_perm = 2)
  total <- sim$history + sim$bank_history
  ratio <- total[, , 2:19] / total[, , 1:18]
  rho <- exp(attr(se, "series")$log_rho[, , 1:18])
  expect_lt(max(abs(rho - ratio) / ratio), 1e-10)
  # a constant environment: no covariance to break, so the components are 0
  expect_lt(max(abs(se$component)), 1e-10)
})
