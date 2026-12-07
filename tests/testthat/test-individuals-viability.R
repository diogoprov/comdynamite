# simulate_individuals() with viability selection at recruitment
# (`individual_control(selection = "fecundity", recruitment = "viability")`): the default
# against an explicit lottery, the settings, the cases without variance, whose answers are
# exact, and the distribution of the recruits of one generation against the Gaussian
# expectation, with loose tolerances. The statistical validation (V0 to V3, with the
# tolerances fixed before implementing) is in data-raw/validation_viability.R.

via_species <- function(sigma = 2, r_max = 5, optimum = 0) {
  data.frame(optimum = optimum, sigma = sigma, r_max = r_max, row.names = "sp1")
}
via_demes <- function(demes, env) {
  ls <- landscape_implicit(demes)
  ls$env <- rep_len(env, demes)
  ls
}
via_start <- function(demes, n) matrix(n, demes, 1, dimnames = list(NULL, "sp1"))
via_ctl <- function(n, ...) {
  individual_control(selection = "fecundity", microsites = n, recruitment = "viability", ...)
}
# two species on a 3 x 3 torus, each in its kind of site
via_case <- function(n = 20) {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  list(ls = ls, traits = traits,
       initial = cbind(sp1 = (ls$env == 40) * n, sp2 = (ls$env == 60) * n),
       niche = list(axis1 = traits, axis2 = axis2),
       env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)))
}

test_that("`recruitment` of individual_control() is checked and printed", {
  expect_identical(individual_control()$recruitment, "lottery")
  expect_identical(individual_control(selection = "fecundity")$recruitment, "lottery")
  ctl <- individual_control(selection = "fecundity", recruitment = "viability")
  expect_identical(ctl$recruitment, "viability")
  expect_output(print(ctl), "viability selection at recruitment")
  expect_false(any(grepl("viability", capture.output(
    print(individual_control(selection = "fecundity"))))))
  expect_error(individual_control(recruitment = "viability"),
               "needs `selection = \"fecundity\"`")
  expect_error(individual_control(selection = "survival", recruitment = "viability"),
               "needs `selection = \"fecundity\"`")
  expect_error(individual_control(selection = "fecundity", recruitment = "weighted"),
               "should be one of")
})

test_that("the default is the lottery: the same run as an explicit `recruitment`", {
  cs <- via_case()
  run <- function(traits, env = NULL, ev, ...) {
    set.seed(5)
    simulate_individuals(cs$ls, traits, cs$initial, dispersal = 0.1, n_steps = 12,
                         record_steps = c(6, 12), env = env, evolution = ev,
                         control = individual_control(selection = "fecundity",
                                                      microsites = 24, snapshots = TRUE, ...))
  }
  ev <- evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.2)
  one <- run(cs$traits, ev = ev)
  expect_identical(one, run(cs$traits, ev = ev, recruitment = "lottery"))
  expect_identical(one$recruitment, "lottery")
  ev2 <- evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2), env_var = 1)
  expect_identical(run(cs$niche, cs$env, ev2),
                   run(cs$niche, cs$env, ev2, recruitment = "lottery"))
  # a control made before `recruitment` existed has no such element: the lottery
  old <- individual_control(selection = "fecundity", microsites = 24, snapshots = TRUE)
  old$recruitment <- NULL
  set.seed(5)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.1, n_steps = 12,
                              record_steps = c(6, 12), evolution = ev, control = old)
  expect_identical(sim[names(sim) != "control"], one[names(one) != "control"])
})

test_that("viability runs with one trait, dispersal by species, pool_from and disturbance", {
  cs <- via_case()
  pool_from <- matrix(1, 9, 2, dimnames = list(NULL, c("sp1", "sp2")))
  pool_from[cs$ls$env == 60, "sp1"] <- 6
  for (inheritance in c("sexual", "clonal")) {
    set.seed(21)
    sim <- simulate_individuals(
      cs$ls, cs$traits, cs$initial, dispersal = c(0.05, 0.2), n_steps = 12,
      record_steps = c(5, 6, 12), disturbance = 0.05, pool_from = pool_from,
      evolution = evolution_control(genetic_var = 4, env_var = 4, mutation_var = 0.1),
      control = via_ctl(24, inheritance = inheritance, snapshots = TRUE))
    expect_s3_class(sim, "mc_sim")
    expect_identical(sim$recruitment, "viability")
    expect_identical(sim$control$recruitment, "viability")
    expect_true(all(rowSums(sim$abundance) <= 24))
    # sp1 is absent from the sites not yet open to it
    expect_true(all(sim$history[cs$ls$env == 60, "sp1", "step5"] == 0))
    flow <- sim$demography
    expect_true(all(flow[, "recruits"] <= flow[, "offspring"]))
    expect_true(all(flow[, "immigrants"] <= flow[, "recruits"]))
    expect_gt(sum(flow[, "immigrants"]), 0)
    # realised fitness: the recruits of an individual are among its offspring, and those
    # of a snapshot sum to the recruits of the next step
    s5 <- sim$individuals$step5
    expect_true(all(s5$recruits <= s5$offspring))
    expect_identical(sum(s5$recruits), as.integer(flow["step6", "recruits"]))
    expect_identical(sum(s5$offspring), as.integer(flow["step6", "offspring"]))
    expect_true(all(is.na(sim$individuals$step12$recruits)))
    expect_false(anyDuplicated(unlist(lapply(sim$individuals, `[[`, "id"))) > 0)
  }
})

test_that("without variance, survival is the fitness of the species in the site", {
  # sites at the optimum: every offspring survives, and the sites fill
  set.seed(31)
  sim <- simulate_individuals(via_demes(4, 0), via_species(1, 5), via_start(4, 30),
                              dispersal = 0, n_steps = 3, record_steps = 1:3,
                              control = via_ctl(30, snapshots = TRUE))
  expect_true(all(sim$history == 30L))
  expect_true(all(sim$individuals$step3$phenotype == 0))
  # sites far from the optimum (f = exp(-200)): no offspring survives, whatever their number
  set.seed(32)
  far <- simulate_individuals(via_demes(4, c(0, 20)), via_species(1, 5), via_start(4, 30),
                              dispersal = 0, n_steps = 2, record_steps = 1:2,
                              control = via_ctl(30))
  expect_identical(unname(far$history[, "sp1", "step1"]), c(30L, 0L, 30L, 0L))
  expect_gt(far$demography["step1", "offspring"], far$demography["step1", "recruits"])
  # a whole step without survivors leaves an empty metacommunity
  set.seed(33)
  gone <- simulate_individuals(via_demes(2, 20), via_species(1, 5), via_start(2, 30),
                               dispersal = 0, n_steps = 2, record_steps = 1:2,
                               control = via_ctl(30, snapshots = TRUE))
  expect_identical(sum(gone$abundance), 0L)
  expect_identical(nrow(gone$individuals$step1), 0L)
  # the lottery recruits in the same sites, since the founders reproduce there once
  # (neutral fecundity is what the viability mode changes): r_max f(z, E) is not 0 only
  # in the sites at the optimum in both modes
  set.seed(32)
  lot <- simulate_individuals(via_demes(4, c(0, 20)), via_species(1, 5), via_start(4, 30),
                              dispersal = 0, n_steps = 2, record_steps = 1:2,
                              control = individual_control(selection = "fecundity",
                                                           microsites = 30))
  expect_identical(unname(lot$history[, "sp1", "step2"]), c(30L, 0L, 30L, 0L))
})

test_that("the recruits keep the phenotype that was selected, plastic part included", {
  # a narrow fitness function and a wide environmental variance: a recruit whose deviation
  # was drawn again after selection would be far from the optimum (SD 1 against 0.05)
  ev <- evolution_control(genetic_var = 0, env_var = 1, plasticity = 0.5)
  for (plasticity in c("developmental", "labile")) {
    set.seed(41)
    sim <- simulate_individuals(
      via_demes(4, c(-1, 1)), via_species(0.05, 20), via_start(4, 200), dispersal = 0.1,
      n_steps = 3, record_steps = 1:3, evolution = ev,
      control = via_ctl(200, snapshots = TRUE, plasticity = plasticity))
    for (snap in sim$individuals) {
      expect_gt(nrow(snap), 100)
      expect_true(all(abs(snap$phenotype - snap$microsite_env) < 0.5))
      # the plastic part is that of the site reached (E0 = 0)
      expect_equal(snap$plastic, 0.5 * snap$microsite_env)
    }
  }
  # two traits, selection on both axes
  cs <- via_case(n = 24)
  niche <- cs$niche
  niche$axis1$sigma <- 0.5
  niche$axis2$sigma <- 0.05
  niche$axis2$optimum <- c(0, 0)
  niche$axis1$r_max <- 200
  set.seed(42)
  sim <- simulate_individuals(
    cs$ls, niche, cs$initial, dispersal = 0, n_steps = 1, record_steps = 1,
    env = data.frame(axis1 = cs$ls$env, axis2 = 0),
    evolution = evolution_control(genetic_var = 0, env_var = diag(c(25, 1))),
    control = via_ctl(24, snapshots = TRUE))
  snap <- sim$individuals$step1
  expect_gt(nrow(snap), 100)
  expect_true(all(abs(snap$phenotype_axis1 - snap$microsite_env_axis1) < 5))
  expect_true(all(abs(snap$phenotype_axis2 - snap$microsite_env_axis2) < 0.5))
})

test_that("viability runs with loci: the breeding values are those of the genotypes kept", {
  cs <- via_case()
  for (inheritance in c("sexual", "clonal")) {
    set.seed(51)
    sim <- simulate_individuals(
      cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 10, record_steps = 10,
      evolution = evolution_control(
        env_var = 4, loci = list(n = 10, effect = 5, mutation = 1e-2, frequency = 0.5)),
      control = via_ctl(24, inheritance = inheritance))
    freq <- sim$evolution$allele_frequency
    expect_true(all(freq >= 0 & freq <= 1, na.rm = TRUE))
    # mean breeding value of a population = origin + effect x mean number of copies
    expect_equal(sim$evolution$genetic, 5 * 2 * apply(freq, 1:2, sum), ignore_attr = TRUE)
  }
  # several traits with pleiotropic loci
  effect <- cbind(rep(c(1, -1), 5), rep(c(0.2, 0.1), each = 5))
  set.seed(52)
  sim <- simulate_individuals(
    cs$ls, cs$niche, cs$initial, dispersal = 0.05, n_steps = 8, record_steps = c(4, 8),
    env = cs$env,
    evolution = evolution_control(
      env_var = diag(2), plasticity = c(0.2, 0),
      loci = list(n = 10, effect = effect, mutation = 1e-3, frequency = 0.5)),
    control = via_ctl(24, snapshots = TRUE, plasticity = "labile"))
  expect_identical(dim(sim$evolution$genetic), c(9L, 2L, 2L))
  # species x traits: the optima less the expected effects of the founders (frequency 0.5)
  origin <- sweep(vapply(cs$niche, function(t) t$optimum, numeric(2)), 2, colSums(effect))
  freq <- sim$evolution$allele_frequency
  for (j in 1:2) {
    copies <- 2 * apply(freq[, j, , drop = FALSE], 1, function(p) p %*% effect)
    expect_equal(unname(sim$evolution$genetic[, j, ]),
                 unname(sweep(t(copies), 2, origin[j, ], "+")))
  }
  snap <- sim$individuals$step8
  expect_equal(snap$phenotype_axis1 - snap$breeding_value_axis1 - snap$plastic_axis1,
               snap$phenotype_axis1 - snap$breeding_value_axis1 -
                 0.2 * (snap$microsite_env_axis1 - mean(cs$ls$env)))
})

test_that("the recruits of one generation follow the Gaussian expectation", {
  # clonal founders with breeding values N(0, G) and neutral fecundity: the candidates have
  # z ~ N(0, P), P = G + E, and the survivors in an environment e with width w have mean
  # P e / (P + w^2) and variance P w^2 / (P + w^2), whether the lottery binds or not
  G <- 1
  E <- 1
  P <- G + E
  w2 <- 2
  e <- 1
  one <- function(microsites, recruitment = "viability", seed) {
    set.seed(seed)
    sim <- simulate_individuals(
      via_demes(20, e), via_species(sqrt(w2), 10), via_start(20, 500), dispersal = 0,
      n_steps = 1, record_steps = 1,
      evolution = evolution_control(genetic_var = G, env_var = E),
      control = individual_control(selection = "fecundity", microsites = microsites,
                                   inheritance = "clonal", recruitment = recruitment,
                                   snapshots = TRUE))
    sim$individuals[[1]]
  }
  expected_var <- P * w2 / (P + w2)
  expected_mean <- P * e / (P + w2)
  # all survivors recruit
  free <- one(5000, seed = 61)
  expect_gt(nrow(free), 30000)
  expect_lt(abs(stats::var(free$phenotype) / expected_var - 1), 0.06)
  expect_lt(abs(mean(free$phenotype) - expected_mean), 0.04)
  # fewer microsites than survivors: the lottery binds and every site fills
  capped <- one(500, seed = 62)
  expect_identical(as.vector(table(capped$site)), rep(500L, 20))
  expect_lt(abs(stats::var(capped$phenotype) / expected_var - 1), 0.08)
  expect_lt(abs(mean(capped$phenotype) - expected_mean), 0.05)
  # in the lottery the founders are selected through their fecundity and their clonal
  # offspring are not: the breeding values have variance G - G^2 / (P + w^2) and mean
  # G e / (P + w^2), and a new environmental deviation is added, so that the variance of
  # the recruits stays well above that of the survivors
  lot <- one(500, "lottery", seed = 63)
  expect_lt(abs(stats::var(lot$phenotype) / (G - G^2 / (P + w2) + E) - 1), 0.08)
  expect_lt(abs(mean(lot$phenotype) - G * e / (P + w2)), 0.05)
})
