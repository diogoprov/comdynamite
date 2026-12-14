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
