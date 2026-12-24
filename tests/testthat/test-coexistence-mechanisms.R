# coexistence_mechanisms(): the components add up to the growth rates of the engine, the
# storage term agrees with storage_effect(), the terms that need a buffer or fluctuations are
# 0 without them, and with `evolution` the recorded rates are those of the engine.

cm_setup <- function(n_sites = 2) {
  sp <- c("A", "B")
  list(sp = sp,
       traits = data.frame(optimum = c(35, 65), sigma = 15, r_max = 20, row.names = sp),
       alpha = matrix(0.01, 2, 2, dimnames = list(sp, sp)),
       land = landscape_implicit(n_sites = n_sites, env_range = c(20, 80)),
       det = trophic_control(matrix(0, 2, 2, dimnames = list(sp, sp)), deterministic = TRUE,
                             threshold = 1e-300))
}

cm_run <- function(env_time, initial, dormancy = NULL, dispersal = 0, ...) {
  x <- cm_setup(nrow(env_time))
  simulate_metacommunity(x$land, x$traits, x$alpha, dispersal = dispersal,
                         n_steps = ncol(env_time), env_time = env_time,
                         seed_steps = numeric(0), initial = initial,
                         record_steps = seq_len(ncol(env_time)), dormancy = dormancy,
                         trophic = x$det, ...)
}

cm_env <- function(n, sites = 2, seed = 1) {
  set.seed(seed)
  matrix(stats::runif(sites * n, 20, 80), sites, n)
}

cm_cue <- function(s) dormancy_control(0.5, s, env_cue = TRUE, germination_min = 0.02)

cm_parts <- c("baseline", "environment", "competition", "interaction", "storage")

test_that("the temporal components add up to rbar and agree with storage_effect()", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  env <- cm_env(200)
  initial <- matrix(c(10, 10, 0, 0), 2, 2, dimnames = list(NULL, c("A", "B")))
  sim <- cm_run(env, initial, cm_cue(0.9))
  cm <- coexistence_mechanisms(sim, env, steps = 51:200)
  expect_s3_class(cm, "coexistence_mechanisms")
  expect_equal(cm$rbar, unname(rowSums(cm[, cm_parts])), tolerance = 1e-12)
  set.seed(3)
  se <- storage_effect(sim, env, steps = 51:200, n_perm = 1000)
  expect_equal(cm$rbar, se$rbar, tolerance = 1e-12)
  # storage_effect() estimates the same expectation by random permutations
  expect_equal(cm$storage, se$component, tolerance = 2e-3)
  expect_gt(cm["B", "storage"] - cm["A", "storage"], 0)
  expect_output(print(cm), "Coexistence mechanisms \\(temporal\\) over 150 steps")
})

test_that("the terms that need a buffer or fluctuations are 0 without them", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  env <- cm_env(120)
  initial <- matrix(c(10, 10, 0, 0), 2, 2, dimnames = list(NULL, c("A", "B")))
  # without a bank, log rho is additive in E and C
  none <- coexistence_mechanisms(cm_run(env, initial), env, steps = 21:120)
  expect_lt(max(abs(c(none$interaction, none$storage))), 1e-12)
  # in a constant environment, nothing comes from the environment
  flat_env <- matrix(50, 2, 120)
  flat <- coexistence_mechanisms(cm_run(flat_env, initial, cm_cue(0.9)), flat_env,
                                 steps = 21:120)
  expect_lt(max(abs(c(flat$environment, flat$interaction, flat$storage))), 1e-12)
})

test_that("the spatial components add up to the growth of the whole population", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  env <- cm_env(150, sites = 4)
  initial <- matrix(c(10, 10, 10, 10, 0, 0, 0, 0), 4, 2,
                    dimnames = list(NULL, c("A", "B")))
  sim <- cm_run(env, initial, cm_cue(0.8))
  cm <- coexistence_mechanisms(sim, env, steps = 51:150, scale = "spatial")
  parts <- c(cm_parts, "density_covariance")
  expect_equal(cm$growth, unname(rowSums(cm[, parts], na.rm = TRUE)), tolerance = 1e-12)
  total <- sim$history + sim$bank_history
  ratio <- apply(total[, , 51:150], c(2, 3), sum) / apply(total[, , 50:149], c(2, 3), sum)
  expect_equal(cm["A", "growth"], mean(ratio["A", ] - 1), tolerance = 1e-10)
  # the absent species has no density covariance
  expect_true(is.na(cm["B", "density_covariance"]))
  expect_false(cm["B", "present"])
  expect_identical(attr(cm, "scale"), "spatial")
})

test_that("with evolution the rates are those the run recorded", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  env <- cm_env(120, sites = 4)
  initial <- matrix(c(10, 10, 10, 10, 0, 0, 0, 0), 4, 2,
                    dimnames = list(NULL, c("A", "B")))
  set.seed(5)
  fixed <- cm_run(env, initial, dispersal = 0.05)
  set.seed(5)
  zero <- cm_run(env, initial, dispersal = 0.05, evolution = evolution_control(0))
  # without genetic variance, the recorded rates are those of the niche
  x <- cm_setup(4)
  inp <- mc_sim_inputs(fixed$landscape, fixed$traits, fixed$alpha, fixed$env, env, NULL, 120)
  expect_equal(zero$evolution$growth_history[, "A", 60], inp$r(60)[, 1], tolerance = 1e-12)
  a <- coexistence_mechanisms(fixed, env, steps = 21:120)
  b <- coexistence_mechanisms(zero, env, steps = 21:120)
  expect_equal(unlist(a["A", c(cm_parts, "rbar")]), unlist(b["A", c(cm_parts, "rbar")]),
               tolerance = 1e-12)
  # a species that never took part has no recorded rate
  expect_true(all(is.na(b["B", cm_parts])))
  # with genetic variance, the spatial growth is still the realised growth
  set.seed(5)
  evo <- cm_run(env, initial, dispersal = 0.05, evolution = evolution_control(4))
  cm <- coexistence_mechanisms(evo, env, steps = 21:120, scale = "spatial")
  total <- evo$history
  ratio <- apply(total[, , 21:120], c(2, 3), sum) / apply(total[, , 20:119], c(2, 3), sum)
  expect_equal(cm["A", "growth"], mean(ratio["A", ] - 1), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(cm["A", "baseline"],
                                coexistence_mechanisms(fixed, env, steps = 21:120,
                                                       scale = "spatial")["A", "baseline"])))
})

test_that("the inputs of coexistence_mechanisms() are checked", {
  old <- options(comdynamite.cite = FALSE)
  on.exit(options(old))
  env <- cm_env(30)
  initial <- matrix(10, 2, 2, dimnames = list(NULL, c("A", "B")))
  sim <- cm_run(env, initial, cm_cue(0.9))
  expect_error(coexistence_mechanisms(list()), "must be an `mc_sim`")
  expect_error(coexistence_mechanisms(sim, env, scale = "other"), "should be one of")
  expect_error(coexistence_mechanisms(sim, env, steps = 1:5), "between 2 and 30")
  evo <- cm_run(env, initial, cm_cue(0.9), evolution = evolution_control(1))
  expect_error(coexistence_mechanisms(evo, env), "`evolution` and `dormancy`")
  plain <- cm_run(env, initial, evolution = evolution_control(1))
  expect_error(storage_effect(plain, env), "use `coexistence_mechanisms\\(\\)`")
  x <- cm_setup(2)
  sparse <- simulate_metacommunity(x$land, x$traits, x$alpha, dispersal = 0, n_steps = 30,
                                   env_time = env, seed_steps = numeric(0),
                                   initial = initial, record_steps = c(9, 19, 29),
                                   trophic = x$det, evolution = evolution_control(1))
  expect_error(coexistence_mechanisms(sparse, env, steps = c(10, 20, 30)),
               "must also record the steps")
  # a run from a version without the recorded growth rates
  old_run <- plain
  old_run$evolution$growth_history <- NULL
  expect_error(coexistence_mechanisms(old_run, env), "no `growth_history`")
})
