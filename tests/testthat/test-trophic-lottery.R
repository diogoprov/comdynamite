# trophic_control() with `recruitment = "lottery"`: the microsites limit basal species only
# and consumers stay outside them (criteria T1, T6 and T7 of
# data-raw/validation_trophic_e3.R, in short runs). The web is that of T6: two basal prey and
# one predator.
tl_species <- c("B1", "B2", "C")
tl_attack <- c(0.002, 0.001)
tl_start <- c(B1 = 50, B2 = 50, C = 10)

tl_web <- function(attack = tl_attack, deterministic = TRUE, ...) {
  a <- matrix(0, 3, 3, dimnames = list(tl_species, tl_species))
  a["C", c("B1", "B2")] <- attack
  trophic_control(a, efficiency = 0.5, mortality = 0.1, deterministic = deterministic,
                  threshold = 0, ...)
}

tl_args <- function(trophic = tl_web(), n_steps = 40, start = tl_start, m = 1, dispersal = 0,
                    microsites = 100, mortality = 0.5, ...) {
  list(matrix(c(2, 1.5, 1), m, 3, byrow = TRUE), matrix(0, 3, 3), dispersal, n_steps = n_steps,
       seed_steps = numeric(0), species = tl_species, trophic = trophic,
       initial = matrix(start, m, 3, byrow = TRUE, dimnames = list(NULL, tl_species)),
       recruitment = "lottery", microsites = microsites, mortality = mortality, ...)
}

tl_run <- function(..., n_steps = 40) {
  do.call(mc_dynamics, c(tl_args(..., n_steps = n_steps), list(record_steps = seq_len(n_steps))))
}

# one step of the mean-field lottery, written apart: survivors `s`, offspring `o` and
# recruits of the two prey, with growth rates `r` and vulnerability multipliers `v`
tl_step <- function(n, r = c(2, 1.5), v = c(1, 1), microsites = 100, mortality = 0.5) {
  p <- tl_attack * v * n[[3]]
  s <- n[1:2] * (1 - mortality) * exp(-p)
  o <- r * n[1:2] * exp(-p)
  recruits <- o * min(1, max(microsites - sum(s), 0) / sum(o))
  list(n = c(s + recruits, n[[3]] * exp(0.5 * sum(tl_attack * v * n[1:2]) - 0.1)), s = s,
       recruits = recruits)
}

tl_niche <- function(optimum = c(0.5, 0.5, 0.5)) {
  data.frame(optimum = optimum, sigma = 1, r_max = c(2, 1.5, 1), row.names = tl_species)
}

test_that("with a lottery, trophic settings that are off change nothing (T1)", {
  set.seed(21)
  land <- landscape_grid(side = 3)
  traits <- species_traits(4)
  sp <- rownames(traits)
  run <- function(evolution, trophic) {
    set.seed(22)
    simulate_metacommunity(land, traits, alpha = matrix(0.05, 4, 4), n_steps = 30,
                           extirpation = 0.02, record_steps = c(10, 20, 30),
                           evolution = evolution, trophic = trophic, recruitment = "lottery",
                           microsites = 60, mortality = 0.5)
  }
  zero <- matrix(0, 4, 4, dimnames = list(sp, sp))
  links <- zero
  links[sp[1], sp[2:3]] <- 0.05
  wide <- c(-1e3, 1e3)
  flat <- function(x) rep(1, length(x))
  by_trait <- stats::setNames(list(list(consumption = function(x) abs(x) / 100, range = wide)),
                              sp[1])
  constant <- stats::setNames(list(list(consumption = flat, range = wide),
                                   list(vulnerability = flat, range = wide)), sp[1:2])
  # without evolution
  none <- run(NULL, NULL)
  off <- run(NULL, trophic_control(zero))
  expect_identical(off[c("abundance", "history")], none[c("abundance", "history")])
  fed <- run(NULL, trophic_control(links, efficiency = 0.5, mortality = 0.5))
  expect_false(identical(fed$abundance, none$abundance))
  # the basal species fit in the microsites; the consumer is not counted
  expect_true(all(apply(fed$history[, sp[-1], ], c(1, 3), sum) <= 60))
  # with one evolving trait
  evo <- evolution_control(genetic_var = 4)
  none <- run(evo, NULL)
  off <- run(evo, trophic_control(zero, trait_attack = by_trait))
  expect_identical(off$abundance, none$abundance)
  expect_identical(off$history, none$history)
  expect_identical(off$evolution, none$evolution)
  fed <- run(evo, trophic_control(links, efficiency = 0.5, mortality = 0.5))
  fed_flat <- run(evo, trophic_control(links, efficiency = 0.5, mortality = 0.5,
                                       trait_attack = constant))
  expect_identical(fed_flat$abundance, fed$abundance)
  expect_identical(fed_flat$history, fed$history)
  expect_equal(fed_flat$evolution$genetic, fed$evolution$genetic, tolerance = 1e-12)
  expect_false(identical(fed$abundance, none$abundance))
})

test_that("the mean-field lottery follows its recursion (T6 a)", {
  out <- tl_run()
  n <- tl_start
  for (t in 1:40) {
    n <- tl_step(n)$n
    expect_equal(unname(out$history[1, , t]), unname(n), tolerance = 1e-10)
  }
  expect_equal(sum(out$abundance[1, 1:2]), 100)
  # without consumers, the mean field is the lottery alone: the faster species takes over
  alone <- tl_run(tl_web(attack = 0), start = c(50, 50, 0))
  expect_equal(sum(alone$abundance), 100)
  expect_gt(alone$abundance[1, "B1"], out$history[1, "B1", 1])
})

test_that("survivors and offspring take the trophic response (T6 b)", {
  env <- 0.3
  g <- 0.01
  evo <- evolution_control(genetic_var = c(g, 0, 0), ne_ratio = Inf, founder = FALSE, env = env,
                           traits = tl_niche(c(0.5, env, 0)))
  web <- tl_web(trait_attack = list(B1 = list(vulnerability = function(x) x^2)))
  st <- do.call(mc_state, tl_args(web, evolution = evo))
  n <- tl_start
  x <- 0.5
  for (t in 1:40) {
    assign("step", t, envir = st)
    mc_step_seeds(st)
    mc_step_prune(st)
    mc_step_dormancy(st)
    mc_step_growth(st)
    mc_step_reproduce(st)
    d <- env - x
    beta <- -2 * x * tl_attack[1] * n[[3]]
    expect_equal(st$z_surv[[1, 1]], x + g * beta, tolerance = 1e-10)
    mc_step_select(st)
    expect_equal(st$za[[1, 1]], x + g / (g + 1) * d + g * beta, tolerance = 1e-10)
    mc_step_emigrate(st)
    mc_step_recruit(st)
    mc_step_losses(st)
    mc_step_store(st)
    mc_step_colonisation(st)
    mc_step_record(st)
    one <- tl_step(n, r = c(2 * sqrt(1 / (g + 1)) * exp(-d^2 / (2 * (g + 1))), 1.5),
                   v = c(x^2, 1))
    x <- (one$s[[1]] * (x + g * beta) +
            one$recruits[[1]] * (x + g / (g + 1) * d + g * beta)) /
      (one$s[[1]] + one$recruits[[1]])
    n <- one$n
    expect_equal(unname(st$n[1, ]), unname(n), tolerance = 1e-10)
    expect_equal(st$z[[1, 1]], x, tolerance = 1e-10)
  }
  expect_lt(x, 0.5)
})

test_that("with random draws, only basal species are held by the microsites (T6 c)", {
  set.seed(23)
  out <- tl_run(tl_web(deterministic = FALSE), start = c(50, 50, 80))
  basal <- colSums(out$history[1, 1:2, ])
  expect_true(all(basal <= 100))
  expect_true(any(basal + out$history[1, "C", ] > 100))
  # `initial` must fit in the microsites, counting basal species only
  expect_error(tl_run(tl_web(deterministic = FALSE), start = c(60, 50, 10)),
               "more individuals than `microsites`.*basal species")
  # seeds take the microsites among basal species only
  set.seed(24)
  seeded <- do.call(mc_dynamics, utils::modifyList(
    tl_args(tl_web(deterministic = FALSE), n_steps = 3, microsites = 20),
    list(seed_steps = 1:3, seed_mean = 30, initial = NULL, record_steps = 1:3)))
  expect_true(all(colSums(seeded$history[1, 1:2, ]) <= 20))
  expect_gt(max(seeded$history[1, "C", ]), 20)
})

test_that("in the mean field, immigrants recruit in their proportion among the offspring", {
  st <- do.call(mc_state, tl_args(m = 2, dispersal = 0.2, n_steps = 2))
  assign("step", 1, envir = st)
  mc_step_seeds(st)
  mc_step_prune(st)
  mc_step_dormancy(st)
  mc_step_growth(st)
  mc_step_reproduce(st)
  mc_step_select(st)
  mc_step_emigrate(st)
  mc_step_immigrate(st)
  st$n <- st$n - st$em + st$imm
  offspring <- st$n
  arrived <- st$imm
  mc_step_recruit(st)
  # every consumer recruits; the basal offspring share the vacant microsites
  expect_equal(st$rec[, 3], offspring[, 3])
  expect_equal(rowSums(st$rec[, 1:2]), 100 - rowSums(st$surv))
  expect_equal(unname(st$imm), unname(arrived * st$rec / offspring))
  expect_true(all(st$surv[, 3] == 0))
  out <- tl_run(m = 2, dispersal = 0.2, n_steps = 5)
  expect_true(all(out$immigrants > 0))
})

test_that("a Ricker basal growth and a bank are refused with a lottery (T6 e)", {
  expect_error(tl_run(tl_web(basal = "ricker"), n_steps = 1),
               "`basal = \"ricker\"` of `trophic` does not work with `recruitment = \"lottery\"`")
  expect_error(tl_run(n_steps = 1, dormancy = dormancy_control(germination = 0.7,
                                                               survival = 0.9)),
               "`dormancy` does not work with `recruitment = \"lottery\"`")
})

test_that("the lottery runs with trophic and each option of evolution (T7)", {
  line <- landscape_points(cbind(0:1, 0), env = c(0.4, 0.6), disp_scale = 1)
  axes <- c("a", "b")
  rates <- list(B1 = list(vulnerability = function(x) x^2),
                C = list(consumption = function(x) 0.5 + x))
  options <- list(
    one_trait = evolution_control(genetic_var = 0.05, ne_ratio = 1, env = line$env,
                                  traits = tl_niche()),
    two_traits = evolution_control(
      genetic_var = matrix(c(0.05, 0.02, 0.02, 0.04), 2), ne_ratio = 1,
      env = matrix(line$env, 2, 2, dimnames = list(NULL, axes)),
      traits = stats::setNames(list(tl_niche(), transform(tl_niche(), r_max = 1)), axes)),
    loci = evolution_control(loci = list(n = 10, effect = 0.05, mutation = 1e-3,
                                         frequency = 0.5),
                             ne_ratio = 1, env = line$env, traits = tl_niche()),
    two_class = evolution_control(genetic_var = 0.05, ne_ratio = 1, env = line$env,
                                  traits = tl_niche(), immigrant_selection = "two_class"),
    clonal = evolution_control(genetic_var = 0.05, ne_ratio = 1, env = line$env,
                               traits = tl_niche(), mutation_var = 1e-4,
                               variance_selection = TRUE),
    sexual = evolution_control(genetic_var = 0.05, ne_ratio = 1, env = line$env,
                               traits = tl_niche(), mutation_var = 1e-4,
                               variance_selection = "sexual"))
  for (name in names(options)) {
    several <- name == "two_traits"
    trait_attack <- rates
    if (several) trait_attack$B1$trait <- "b"
    set.seed(25)
    out <- tl_run(tl_web(deterministic = FALSE, trait_attack = trait_attack), n_steps = 20,
                  m = 2, dispersal = 0.1, disp_matrix = line$dispersal,
                  evolution = options[[name]])
    here <- if (several) rep(out$abundance > 0, 2) else out$abundance > 0
    expect_true(all(is.finite(out$evolution$genetic[here])), info = name)
    expect_true(all(is.finite(out$abundance)), info = name)
    expect_true(all(apply(out$history[, 1:2, ], c(1, 3), sum) <= 100), info = name)
    expect_gt(sum(out$abundance[, "C"]), 0)
    # the traits moved from the start
    expect_false(isTRUE(all.equal(c(out$evolution$genetic)[c(here)], rep(0.5, sum(here)))),
                 info = name)
  }
})
