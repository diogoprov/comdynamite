# rOpenSci statistical standards tested in this file (see the srr tags in R/)
#' @srrstats {G5.4a, G5.5} Tested in this file, as described in R/srr-stats-general.R.
NULL

# simulate_individuals(): the individual-based engine, with selection on survival (the
# demography of Leibold et al. 2019) or on fecundity (a lottery), against cases with known
# answers and against the population engine

# two species on a small torus with two kinds of sites, each filled by its adapted species
ind_case <- function(side = 4, n = 40) {
  ls <- landscape_grid(side = side, disp_scale = 0.5)
  ls$env <- rep(c(40, 60), length.out = side^2)
  sp <- c("sp1", "sp2")
  list(ls = ls, env = ls$env,
       traits = data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp),
       initial = cbind(sp1 = (ls$env == 40) * n, sp2 = (ls$env == 60) * n))
}
ind_loci <- list(n = 10, effect = 5, mutation = 1e-3)
small <- function(...) individual_control(microsites = 60, capacity = 40, ...)
lottery <- function(...) individual_control(selection = "fecundity", microsites = 40, ...)

test_that("individual_control() checks its settings", {
  ctl <- individual_control()
  expect_s3_class(ctl, "individual_control")
  expect_identical(ctl$selection, "survival")
  expect_identical(ctl$inheritance, "sexual")
  expect_identical(ctl$microsites, 600L)
  expect_output(print(ctl), "selection on survival")
  expect_output(print(individual_control(selection = "fecundity")), "selection on fecundity")
  expect_error(individual_control(selection = "growth"), "should be one of")
  expect_error(individual_control(inheritance = "asexual"), "should be one of")
  expect_error(individual_control(microsites = 0), "`microsites` must be one whole number")
  expect_error(individual_control(microsites = 2.5), "`microsites` must be one whole number")
  expect_error(individual_control(capacity = 0), "`capacity` must be one number")
  expect_identical(individual_control(capacity = Inf)$capacity, Inf)
  expect_error(individual_control(birth = -1), "`birth` must be one finite number")
  expect_error(individual_control(mortality = 1), "`mortality` must be one finite number")
  expect_error(individual_control(mortality = NA_real_), "`mortality`")
  expect_error(individual_control(microsite_sd = -1), "`microsite_sd`")
  expect_error(individual_control(snapshots = "yes"), "`snapshots` must be TRUE or FALSE")
  expect_null(ctl$omega)
  expect_identical(individual_control(omega = c(a = 5, b = 10))$omega, c(5, 10))
  expect_output(print(individual_control(omega = 20)), "omega = 20")
  for (bad in list(0, -1, NA_real_, Inf, "20", numeric(0))) {
    expect_error(individual_control(omega = bad), "`omega` must be `NULL` or finite numbers")
  }
})

test_that("omega replaces the niche breadth of the traits, in both life cycles", {
  cs <- ind_case()
  ev <- evolution_control(genetic_var = 4, env_var = 4)
  narrow <- cs$traits
  narrow$sigma <- 5
  for (mode in c("survival", "fecundity")) {
    base <- if (mode == "survival") small else lottery
    run <- function(traits, ...) {
      set.seed(11)
      simulate_individuals(cs$ls, traits, cs$initial, dispersal = 0.05, n_steps = 20,
                           record_steps = 20, evolution = ev, control = base(...))
    }
    with_omega <- run(cs$traits, omega = 5)
    same <- run(narrow)
    expect_identical(with_omega$control$omega, 5)
    with_omega$control <- same$control
    expect_identical(with_omega, same)
    expect_equal(unname(with_omega$traits$sigma), c(5, 5))
    expect_false(identical(with_omega$history, run(cs$traits)$history))
    per_species <- run(cs$traits, omega = c(5, 30))
    expect_equal(unname(per_species$traits$sigma), c(5, 30))
  }
  expect_error(simulate_individuals(cs$ls, cs$traits, cs$initial, n_steps = 2,
                                    control = small(omega = c(1, 2, 3))),
               "`omega` of `control` needs one value or one per species \\(2\\)")
})

test_that("simulate_individuals() checks its inputs", {
  cs <- ind_case()
  run <- function(landscape = cs$ls, traits = cs$traits, initial = cs$initial, ...) {
    simulate_individuals(landscape, traits, initial, n_steps = 2, control = small(), ...)
  }
  expect_error(run(landscape = cs$env), "`landscape` must be an `mc_landscape` object")
  expect_error(run(traits = list(cs$traits, cs$traits)), "a list of traits needs `env`")
  expect_error(run(traits = cs$traits[c("optimum", "sigma")]), "missing: r_max")
  bad <- cs$traits
  bad$sigma <- 0
  expect_error(run(traits = bad), "`sigma` greater than 0")
  expect_error(simulate_individuals(cs$ls, cs$traits, n_steps = 2), "`initial` is needed")
  expect_error(run(initial = cs$initial[-1, ]), "rows")
  expect_error(run(initial = unname(cs$initial)), "species names")
  expect_error(run(initial = cs$initial + 0.5), "whole numbers")
  expect_error(run(initial = cs$initial * 2), "more individuals in a site")
  expect_error(run(initial = cs$initial * 0), "no individuals")
  expect_error(run(dispersal = 1.5), "`dispersal` must be")
  expect_error(run(dispersal = c(0.1, 0.1, 0.1)), "one value or one per species \\(2\\)")
  expect_error(run(dispersal = NA_real_), "`dispersal` must be")
  closed <- cs$initial * 0 + 1
  closed[1, "sp1"] <- 5
  expect_error(run(pool_from = closed), "`initial` has individuals where `pool_from` opens")
  expect_error(run(pool_from = unname(closed)), "`pool_from` needs species names")
  expect_error(run(disturbance = 2), "`disturbance` must be")
  expect_error(run(record_steps = NA_real_), "`record_steps`")
  expect_error(simulate_individuals(cs$ls, cs$traits, cs$initial, n_steps = 0),
               "`n_steps` must be one whole number")
  expect_error(simulate_individuals(cs$ls, cs$traits, cs$initial, n_steps = 2,
                                    control = list(microsites = 60)),
               "`control` must come from `individual_control\\(\\)`")
  expect_error(run(evolution = list(genetic_var = 1)), "`evolution` must be `NULL` or come")
})

test_that("settings of evolution_control() for population means are refused", {
  cs <- ind_case()
  run <- function(evolution, control = small()) {
    simulate_individuals(cs$ls, cs$traits, cs$initial, n_steps = 2, evolution = evolution,
                         control = control)
  }
  expect_error(run(evolution_control(genetic_var = 1, ne_ratio = 0.5)), "`ne_ratio`")
  expect_error(run(evolution_control(genetic_var = 1, steps_per_generation = 2)),
               "`steps_per_generation`")
  expect_error(run(evolution_control(genetic_var = 1, founder = FALSE)), "`founder`")
  expect_error(run(evolution_control(genetic_var = 1, mutation_var = 0.1,
                                     variance_selection = TRUE)), "`variance_selection`")
  expect_error(run(evolution_control(genetic_var = diag(2))), "niche of several axes")
  expect_error(run(evolution_control(genetic_var = c(1, 2, 3))), "one value or one per species")
  expect_error(run(evolution_control(loci = list(n = 2, effect = 5, mutation = 0))),
               "optimum of every species")
})

test_that("the output is an mc_sim with populations, evolution and demography", {
  cs <- ind_case()
  set.seed(1)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.02, n_steps = 60,
                              record_steps = c(30, 60, 90),
                              evolution = evolution_control(genetic_var = 4, env_var = 4),
                              control = small(microsite_sd = 2, snapshots = TRUE))
  expect_s3_class(sim, "mc_sim")
  labels <- list(paste0("site", 1:16), c("sp1", "sp2"))
  expect_identical(dimnames(sim$abundance), labels)
  expect_type(sim$abundance, "integer")
  expect_identical(sim$record_steps, c(30, 60))
  expect_identical(dimnames(sim$history), c(labels, list(c("step30", "step60"))))
  expect_identical(sim$history[, , "step60"], sim$abundance)
  expect_true(all(rowSums(sim$abundance) <= 60))
  e <- sim$evolution
  expect_identical(e$history[, , "step60"], e$genetic)
  expect_identical(e$variance_history[, , "step60"], e$genetic_variance)
  expect_identical(is.na(e$genetic), sim$abundance == 0)
  expect_identical(is.na(e$phenotype), sim$abundance == 0)
  expect_true(all(e$plastic == 0, na.rm = TRUE))
  expect_identical(dim(e$environment_history), c(16L, 2L))
  expect_s3_class(e$settings, "mc_evolution")
  # snapshots hold the individuals of the recorded populations
  snap <- sim$individuals$step60
  expect_named(snap, c("id", "site", "species", "breeding_value", "phenotype",
                       "microsite_env", "survived", "offspring"))
  expect_identical(nrow(snap), sum(sim$abundance))
  means <- tapply(snap$breeding_value, list(snap$site, snap$species), mean)
  expect_equal(unname(means[labels[[1]], "sp1"]), unname(e$genetic[, "sp1"]))
  # the demography adds up: individuals at the end of a step are survivors plus recruits
  d <- sim$demography
  expect_identical(rownames(d), c("step30", "step60"))
  expect_true(all(d[, "steps"] == 30))
  expect_equal(d[, "individuals"], d[, "adults"] + d[, "recruits"])
  expect_true(all(d[, "immigrants"] <= d[, "recruits"]))
  expect_output(print(sim), "<mc_sim> 16 sites x 2 species")
  expect_identical(nrow(maladaptation(sim, step = 30)), sum(sim$history[, , "step30"] > 0))
  expect_gt(nrow(sample_individuals(sim, 3, step = 30)), 0)
})

test_that("functions for mc_sim objects take the output unchanged", {
  cs <- ind_case()
  set.seed(2)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 60,
                              record_steps = c(20, 40, 60),
                              evolution = evolution_control(env_var = 4, loci = ind_loci),
                              control = small())
  expect_true(all(c("alpha", "gamma", "beta") %in% names(summary_stats(sim))))
  expect_s3_class(persistence(sim), "data.frame")
  load <- maladaptation(sim)
  expect_identical(nrow(load), sum(sim$abundance > 0))
  expect_true(all(load$load >= 0 & load$load <= 1))
  # with loci, the population functions keep the variances of the last step only
  expect_error(maladaptation(sim, step = 20), "last step only")
  expect_s3_class(trait_change(sim), "trait_change")
  ind <- sample_individuals(sim, 5)
  expect_true(all(c("site", "species", "trait") %in% names(ind)))
  expect_s3_class(as_mc_data(sim), "mc_data")
})

test_that("a seed reproduces a run, in both life cycles", {
  cs <- ind_case()
  ev <- evolution_control(genetic_var = 4, env_var = 4)
  for (control in list(small(microsite_sd = 1), lottery())) {
    run <- function(seed) {
      set.seed(seed)
      simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 30,
                           record_steps = c(15, 30), disturbance = 0.02, evolution = ev,
                           control = control)
    }
    expect_identical(run(3), run(3))
    expect_false(identical(run(3)$evolution$genetic, run(4)$evolution$genetic))
  }
})

test_that("without variance there is no evolution, and without records no history", {
  cs <- ind_case()
  for (control in list(small(), lottery(), lottery(inheritance = "clonal"))) {
    set.seed(5)
    sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 25,
                                control = control)
    optimum <- matrix(c(40, 60), 16, 2, byrow = TRUE)
    present <- sim$abundance > 0
    expect_identical(unname(sim$evolution$genetic[present]), optimum[present])
    expect_identical(unname(sim$evolution$phenotype[present]), optimum[present])
    expect_null(sim$history)
    expect_null(sim$evolution$history)
    expect_null(sim$demography)
    expect_null(sim$individuals)
    expect_s3_class(maladaptation(sim), "data.frame")
  }
})

test_that("survival without selection keeps sites near the logistic equilibrium", {
  # one species, a very wide niche, no dispersal: births b N (1 - N / K) balance deaths d N
  # at N* = K (1 - d / b) after the survival draws, that is, K (1 - d / b) / (1 - d) at the
  # end of a step
  ls <- landscape_implicit(6)
  traits <- data.frame(optimum = 50, sigma = 1e6, r_max = 1, row.names = "sp1")
  initial <- matrix(100, 6, 1, dimnames = list(NULL, "sp1"))
  set.seed(6)
  sim <- simulate_individuals(ls, traits, initial, dispersal = 0, n_steps = 400,
                              record_steps = c(200, 400),
                              control = individual_control(microsites = 600, capacity = 400,
                                                           birth = 2, mortality = 0.1))
  d <- sim$demography["step400", ]
  expect_equal(d[["adults"]] / (6 * 200), 400 * (1 - 0.1 / 2), tolerance = 0.02)
  expect_equal(d[["deaths"]] / (d[["deaths"]] + d[["adults"]]), 0.1, tolerance = 0.02)
  expect_identical(d[["immigrants"]], 0)
  expect_true(all(sim$abundance > 0))
})

test_that("with dispersal 0 species stay in their sites, and immigrants need dispersal", {
  cs <- ind_case()
  for (control in list(small(), lottery())) {
    set.seed(7)
    closed <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0, n_steps = 30,
                                   record_steps = 30, control = control)
    expect_identical(unname(closed$abundance > 0), unname(cs$initial > 0))
    expect_identical(closed$demography[["step30", "immigrants"]], 0)
    open <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.2, n_steps = 30,
                                 record_steps = 30, control = control)
    expect_gt(open$demography[["step30", "immigrants"]], 0)
  }
})

test_that("the lottery without evolution agrees with the population engine", {
  # the cheap version of the validation V1 of data-raw/ibm_validation.R: the same model in
  # both engines, so the share of individuals outside the sites of their species agrees
  xy <- expand.grid(x = 0:3, y = 0:3)
  env <- rep(c(40, 60), 8)
  ls <- landscape_points(xy, env, disp_scale = 0.5)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (env == 40) * 100L, sp2 = (env == 60) * 100L)
  alpha <- matrix(0.01, 2, 2, dimnames = list(sp, sp))
  away <- function(sim) {
    n <- sim$history[, , "step40"]
    c(away = sum(n[initial == 0]) / sum(n), total = sum(n))
  }
  set.seed(8)
  ind <- vapply(1:12, function(i) {
    away(simulate_individuals(ls, traits, initial, dispersal = 0.1, n_steps = 40,
                              record_steps = 40,
                              control = individual_control(selection = "fecundity",
                                                           inheritance = "clonal",
                                                           microsites = 100)))
  }, numeric(2))
  pop <- vapply(1:12, function(i) {
    away(simulate_metacommunity(ls, traits, alpha, dispersal = 0.1, n_steps = 40,
                                seed_steps = integer(0), initial = initial,
                                record_steps = 40, recruitment = "lottery",
                                microsites = 100, mortality = 1))
  }, numeric(2))
  expect_identical(unname(ind["total", ]), rep(1600, 12))
  expect_identical(unname(pop["total", ]), rep(1600, 12))
  se <- sqrt(stats::var(ind["away", ]) / 12 + stats::var(pop["away", ]) / 12)
  expect_gt(mean(ind["away", ]), 0.02)
  expect_lt(abs(mean(ind["away", ]) - mean(pop["away", ])), 3 * se)
})

test_that("the response to selection follows the breeder's equation in the lottery", {
  # one site far from the optimum of the species, a large population: the mean breeding
  # value moves by G / (sigma^2 + P) x (E - mean) per generation (Lande 1976), with the
  # variances realised in the run
  ls <- landscape_points(cbind(c(0, 1), c(0, 0)), c(60, 60), disp_scale = 0.5)
  traits <- data.frame(optimum = 40, sigma = 20, r_max = 5, row.names = "sp1")
  initial <- matrix(c(3000, 0), 2, 1, dimnames = list(NULL, "sp1"))
  set.seed(9)
  sim <- simulate_individuals(ls, traits, initial, dispersal = 0, n_steps = 10,
                              record_steps = 1:10,
                              evolution = evolution_control(genetic_var = 16, env_var = 4),
                              control = individual_control(selection = "fecundity",
                                                           microsites = 3000))
  z <- sim$evolution$history["site1", "sp1", ]
  g <- mean(sim$evolution$variance_history["site1", "sp1", ])
  expected <- 40
  for (t in 1:10) expected <- expected + g / (400 + g + 4) * (60 - expected)
  expect_gt(z[[10]], 44)
  expect_equal(z[[10]], expected, tolerance = 0.02)
})

test_that("clonal and sexual inheritance differ as expected", {
  cs <- ind_case()
  ev <- evolution_control(genetic_var = 9)
  run <- function(inheritance, evolution = ev) {
    set.seed(10)
    simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0, n_steps = 40,
                         record_steps = 40, evolution = evolution,
                         control = lottery(inheritance = inheritance))
  }
  sexual <- run("sexual")
  clonal <- run("clonal")
  # segregation restores the variance each generation; clones only lose it
  expect_gt(mean(sexual$evolution$genetic_variance, na.rm = TRUE),
            2 * mean(clonal$evolution$genetic_variance, na.rm = TRUE))
  # mutation feeds the variance of clones
  mutated <- run("clonal", evolution_control(genetic_var = 9, mutation_var = 1))
  expect_gt(mean(mutated$evolution$genetic_variance, na.rm = TRUE),
            mean(clonal$evolution$genetic_variance, na.rm = TRUE))
})

test_that("loci give allele frequencies between 0 and 1 and no variance without mutation", {
  cs <- ind_case()
  for (control in list(small(), lottery())) {
    set.seed(11)
    sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 40,
                                record_steps = 40,
                                evolution = evolution_control(env_var = 4, loci = ind_loci),
                                control = control)
    p <- sim$evolution$allele_frequency
    absent <- sim$abundance == 0
    expect_identical(dim(p), c(16L, 2L, 10L))
    expect_true(all(is.na(p[rep(absent, 10)])))
    expect_false(anyNA(p[rep(!absent, 10)]))
    expect_true(all(p >= 0 & p <= 1, na.rm = TRUE))
    # the mean breeding value follows from the frequencies
    expect_equal(sim$evolution$genetic, 2 * 5 * apply(p, 1:2, sum))
    expect_identical(sim$evolution$settings$loci$n, 10)
  }
  # without mutation or dispersal, founders are homozygous and nothing changes
  fixed <- evolution_control(loci = list(n = 10, effect = 5, mutation = 0, origin = 0))
  set.seed(12)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0, n_steps = 20,
                              record_steps = 20, evolution = fixed, control = small())
  present <- sim$abundance > 0
  expect_true(all(sim$evolution$allele_frequency %in% c(0, 1, NA)))
  expect_identical(unname(sim$evolution$genetic[present]),
                   matrix(c(40, 60), 16, 2, byrow = TRUE)[present])
  # an optimum between two genotypes starts with one polymorphic locus
  odd <- cs$traits
  odd$optimum <- c(45, 60)
  set.seed(13)
  sim <- simulate_individuals(cs$ls, odd, cs$initial, dispersal = 0, n_steps = 1,
                              record_steps = 1, evolution = fixed,
                              control = lottery())
  expect_equal(mean(sim$evolution$genetic[, "sp1"], na.rm = TRUE), 45, tolerance = 0.03)
  expect_gt(mean(sim$evolution$genetic_variance[, "sp1"], na.rm = TRUE), 0)
})

test_that("clones with loci copy the genotype of the mother, with mutation of each gene", {
  cs <- ind_case()
  run <- function(loci, control, steps = c(1, 15)) {
    simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0, n_steps = max(steps),
                         record_steps = steps, evolution = evolution_control(loci = loci),
                         control = control)
  }
  for (base in list(small, lottery)) {
    ctl <- base(inheritance = "clonal", snapshots = TRUE)
    # without mutation no genotype is new: no segregation of the standing variation
    set.seed(31)
    sim <- run(list(n = 10, effect = 5, mutation = 0, frequency = 0.5), ctl)
    first <- sim$individuals[[1]]
    last <- sim$individuals[[2]]
    expect_gt(length(unique(first$breeding_value)), 5)
    expect_true(all(paste(last$site, last$breeding_value) %in%
                      paste(first$site, first$breeding_value)))
    expect_true(all(sim$evolution$allele_frequency >= 0 & sim$evolution$allele_frequency <= 1,
                    na.rm = TRUE))
    # founders fixed at their optimum stay there
    set.seed(32)
    fixed <- run(list(n = 10, effect = 5, mutation = 0), ctl, steps = 5)
    present <- fixed$abundance > 0
    expect_identical(unname(fixed$evolution$genetic[present]),
                     matrix(c(40, 60), 16, 2, byrow = TRUE)[present])
  }
  # a mutation probability of one half per gene randomises the genotypes in one generation
  set.seed(33)
  mixed <- run(list(n = 10, effect = 5, mutation = 0.5), lottery(inheritance = "clonal"),
               steps = 1)
  expect_equal(mean(mixed$evolution$allele_frequency, na.rm = TRUE), 0.5, tolerance = 0.03)
  expect_equal(mean(mixed$evolution$genetic, na.rm = TRUE), 50, tolerance = 0.03)
})

test_that("`frequency` of the loci gives the standing variation of the founders", {
  cs <- ind_case()
  flat <- cs$traits
  flat$sigma <- 1e6
  run <- function(frequency, traits = flat) {
    loci <- list(n = 10, effect = 5, mutation = 0, frequency = frequency)
    simulate_individuals(cs$ls, traits, cs$initial, dispersal = 0, n_steps = 1,
                         record_steps = 1, evolution = evolution_control(loci = loci),
                         control = small(mortality = 0, snapshots = TRUE))
  }
  # one value: each gene is allele 1 with that probability, whatever the optimum of the species
  set.seed(41)
  sim <- run(0.4)
  a <- sim$individuals[[1]]$breeding_value
  expect_equal(mean(a), 40, tolerance = 0.02)
  expect_equal(var(a), 20 * 25 * 0.4 * 0.6, tolerance = 0.15)
  expect_equal(mean(sim$evolution$genetic[, "sp2"], na.rm = TRUE), 40, tolerance = 0.03)
  expect_identical(sim$evolution$settings$loci$frequency, 0.4)
  # one value per locus, and a matrix of species x loci
  per_locus <- run(c(1, rep(0, 9)))
  expect_true(all(per_locus$individuals[[1]]$breeding_value == 10))
  by_species <- run(rbind(rep(1, 10), rep(0, 10)))
  expect_identical(unname(by_species$evolution$genetic[1:2, ]),
                   matrix(c(100, NA, NA, 0), 2, 2))
  # the optima are not used: they may lie outside the range of the loci
  far <- flat
  far$optimum <- c(-50, 500)
  expect_equal(unname(run(1, far)$evolution$genetic[1, 1]), 100)
  expect_error(run(matrix(0.5, 3, 10)), "`loci\\$frequency` has 3 rows and there are 2 species")
  expect_error(run(c(0.2, 0.4)), "`loci\\$frequency` must hold numbers between 0 and 1")
  expect_error(run(1.2), "`loci\\$frequency` must hold numbers between 0 and 1")
})

test_that("the mutation probability of the loci can differ among species", {
  cs <- ind_case()
  for (ctl in list(small(inheritance = "clonal"), lottery(), lottery(inheritance = "clonal"))) {
    set.seed(71)
    sim <- simulate_individuals(
      cs$ls, cs$traits, cs$initial, dispersal = 0, n_steps = 3, record_steps = 3,
      evolution = evolution_control(loci = list(n = 10, effect = 5, mutation = c(0.5, 0))),
      control = ctl)
    here <- sim$abundance > 0
    # the species without mutation keeps its fixed genotype; the other one, which starts
    # with 0.4 of allele 1, moves towards one half
    expect_true(all(sim$evolution$genetic[, "sp2"][here[, "sp2"]] == 60))
    expect_true(all(sim$evolution$allele_frequency[, "sp2", ] %in% c(0, 1, NA)))
    expect_gt(mean(sim$evolution$allele_frequency[, "sp1", ], na.rm = TRUE), 0.41)
    expect_gt(mean(sim$evolution$genetic_variance[, "sp1"], na.rm = TRUE), 0)
  }
  expect_error(simulate_individuals(
    cs$ls, cs$traits, cs$initial, n_steps = 1, control = small(),
    evolution = evolution_control(loci = list(n = 10, effect = 5, mutation = c(0, 0, 0)))),
    "`loci\\$mutation` needs one value or one per species \\(2\\)")
})

test_that("with `capacity = Inf` the birth rate is constant", {
  ls <- landscape_matrix(matrix(1, 2, 2), env = c(50, 50))
  traits <- data.frame(optimum = 50, sigma = 1e6, r_max = 1, row.names = "sp1")
  initial <- cbind(sp1 = c(100L, 0L))
  sim <- simulate_individuals(ls, traits, initial, dispersal = 0, n_steps = 3,
                              record_steps = 1:3,
                              control = individual_control(microsites = 1000, capacity = Inf,
                                                           birth = 0.5, mortality = 0))
  # 100 -> 150 -> 225 -> 338 (337.5 rounded), and no logistic term
  expect_identical(unname(sim$history[1, 1, ]), c(150L, 225L, 338L))
  expect_identical(unname(sim$history[2, 1, ]), c(0L, 0L, 0L))
  expect_output(print(sim$control), "capacity = Inf")
})

test_that("dispersal can differ among species, in both life cycles", {
  cs <- ind_case()
  for (base in list(small, lottery)) {
    run <- function(dispersal, seed = 51) {
      set.seed(seed)
      simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = dispersal, n_steps = 15,
                           record_steps = 15, control = base(inheritance = "clonal"))
    }
    sim <- run(c(0, 0.3))
    expect_identical(sim$dispersal, c(0, 0.3))
    # the species without dispersal stays where it started; the other one spreads
    expect_true(all(sim$abundance[cs$env == 60, "sp1"] == 0))
    expect_gt(sum(sim$abundance[cs$env == 40, "sp2"]), 0)
    expect_gt(sim$demography[1, "immigrants"], 0)
    expect_identical(names(summary_stats(sim)), names(summary_stats(run(0.1))))
    # equal values are one value: the same run
    same <- run(c(0.1, 0.1))
    one <- run(0.1)
    same$dispersal <- one$dispersal
    expect_identical(same, one)
  }
})

test_that("`pool_from` opens a site to each species at its step, in both life cycles", {
  ls <- landscape_matrix(matrix(1, 3, 3), env = c(40, 40, 60))
  expect_equal(ls$dispersal, (1 - diag(3)) / 2)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 40), sigma = 50, r_max = 3, row.names = sp)
  initial <- cbind(sp1 = c(50L, 0L, 0L), sp2 = c(0L, 50L, 0L))
  # each species stays out of the site of the other, and the third site opens at 6 and at 12
  never <- 1000
  pool_from <- cbind(sp1 = c(1, never, 6), sp2 = c(never, 1, 12))
  for (ctl in list(individual_control(microsites = 50, capacity = Inf, birth = 0.5,
                                      inheritance = "clonal"),
                   individual_control(selection = "fecundity", microsites = 50,
                                      inheritance = "clonal"))) {
    set.seed(61)
    sim <- simulate_individuals(ls, traits, initial, dispersal = 0.3, n_steps = 30,
                                record_steps = c(5, 11, 30), control = ctl,
                                pool_from = pool_from)
    h <- sim$history
    expect_true(all(h[3, , 1] == 0))
    expect_gt(h[3, "sp1", 2], 0)
    expect_identical(h[3, "sp2", 2], 0L)
    expect_gt(h[3, "sp2", 3], 0)
    expect_true(all(h[2, "sp1", ] == 0) && all(h[1, "sp2", ] == 0))
    # the offspring that would go to a closed site stay: no immigrants before it opens
    expect_identical(unname(sim$demography[1, "immigrants"]), 0)
    expect_gt(sim$demography[3, "immigrants"], 0)
  }
  # sites open from the start change how the mother is drawn but not the number of births
  cs <- ind_case()
  open <- cs$initial * 0 + 1
  one_step <- function(pool_from) {
    set.seed(62)
    simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.2, n_steps = 1,
                         control = small(), pool_from = pool_from)
  }
  expect_identical(rowSums(one_step(open)$abundance), rowSums(one_step(NULL)$abundance))
})

test_that("selection on survival and on fecundity both adapt a displaced population", {
  ls <- landscape_points(cbind(c(0, 1), c(0, 0)), c(60, 60), disp_scale = 0.5)
  traits <- data.frame(optimum = 40, sigma = 20, r_max = 5, row.names = "sp1")
  initial <- matrix(c(300, 0), 2, 1, dimnames = list(NULL, "sp1"))
  ev <- evolution_control(genetic_var = 16, env_var = 4)
  set.seed(14)
  fec <- simulate_individuals(ls, traits, initial, dispersal = 0, n_steps = 30,
                              record_steps = 30, evolution = ev,
                              control = individual_control(selection = "fecundity",
                                                           microsites = 300))
  sur <- simulate_individuals(ls, traits, initial, dispersal = 0, n_steps = 300,
                              record_steps = 300, evolution = ev,
                              control = individual_control(microsites = 450, capacity = 300))
  expect_gt(fec$evolution$genetic["site1", "sp1"], 45)
  expect_gt(sur$evolution$genetic["site1", "sp1"], 45)
  expect_identical(fec$mortality, 1)
  expect_identical(sur$mortality, 0.1)
  expect_true("deaths" %in% colnames(sur$demography))
  expect_true("offspring" %in% colnames(fec$demography))
  expect_identical(unname(fec$abundance[2, 1]), 0L)
})

test_that("disturbance empties sites, by one probability or by site and step", {
  cs <- ind_case()
  for (control in list(small(), lottery())) {
    set.seed(15)
    gone <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 3,
                                 record_steps = 3, disturbance = 1, control = control)
    expect_identical(sum(gone$abundance), 0L)
    expect_true(all(is.na(gone$evolution$genetic)))
    # only the first four sites are disturbed, at the last step
    floods <- matrix(0, 16, 3)
    floods[1:4, 3] <- 1
    some <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0, n_steps = 3,
                                 record_steps = 3, disturbance = floods, control = control)
    expect_identical(some$demography[["step3", "extinctions"]], 4)
    expect_true(all(rowSums(some$abundance)[5:16] > 0))
  }
  # with the lottery the disturbance comes last, so the disturbed sites are recorded empty
  expect_identical(sum(some$abundance[1:4, ]), 0L)
  expect_error(simulate_individuals(cs$ls, cs$traits, cs$initial, n_steps = 3,
                                    disturbance = matrix(0, 3, 3), control = small()),
               "`disturbance` must be")
})

test_that("the citation of the method is registered", {
  expect_match(method_references("simulate_individuals"), "Leibold, M. A., Urban, M. C.")
})

test_that("the lottery with loci survives disturbance and a step without offspring", {
  cs <- ind_case()
  ev <- evolution_control(env_var = 4, loci = list(n = 4, effect = 10, mutation = 0.01))
  set.seed(5)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 10,
                              record_steps = 10, disturbance = 0.3, evolution = ev,
                              control = lottery())
  freq <- sim$evolution$allele_frequency
  expect_true(all(freq[!is.na(freq)] >= 0 & freq[!is.na(freq)] <= 1))
  sterile <- cs$traits
  sterile$r_max <- 0
  set.seed(5)
  gone <- simulate_individuals(cs$ls, sterile, cs$initial, n_steps = 3, record_steps = 3,
                               evolution = ev, control = lottery())
  expect_equal(sum(gone$abundance), 0)
})

test_that("too many microsites for the genotype matrix are refused", {
  cs <- ind_case()
  expect_error(simulate_individuals(cs$ls, cs$traits, cs$initial, n_steps = 1,
                                    control = individual_control(microsites = 2e8)),
               "too many microsites")
})

test_that("a source drawn at the rounded end of the weights is moved to a class with weight", {
  weight <- rbind(c(0.5, 0.5, 0), c(0, 0.2, 0.8))
  size <- c(3L, 2L, 0L)
  # the third class is empty: offspring bound for site 1 go to class 2, the last with weight
  expect_identical(individuals_nonempty_source(c(1L, 3L), size, weight, c(1L, 1L)), c(1L, 2L))
  # sources that name non-empty classes are kept
  expect_identical(individuals_nonempty_source(c(1L, 2L), size, weight, c(1L, 2L)), c(1L, 2L))
})

test_that("snapshots carry identifiers and the realised fitness over the next step", {
  cs <- ind_case()
  evo <- evolution_control(genetic_var = 4, env_var = 4)
  # selection on survival: the survivors of a snapshot keep their identifier in the next one,
  # and the offspring of the mothers add up to the recruits of that step
  set.seed(2)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.02, n_steps = 41,
                              record_steps = c(40, 41), evolution = evo,
                              control = small(microsite_sd = 2, snapshots = TRUE))
  s40 <- sim$individuals$step40
  s41 <- sim$individuals$step41
  expect_false(anyDuplicated(s40$id) > 0)
  expect_type(s40$survived, "logical")
  expect_identical(sort(s40$id[s40$survived]), sort(intersect(s40$id, s41$id)))
  expect_equal(sum(s40$offspring), sim$demography["step41", "recruits"])
  expect_true(all(s40$offspring[!s40$survived] == 0))
  expect_true(all(is.na(s41$survived)) && all(is.na(s41$offspring)))
  expect_true(all(s40$microsite_env != cs$ls$env[match(s40$site, paste0("site", 1:16))]))
  # the columns change neither the populations nor the random numbers
  set.seed(2)
  plain <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.02, n_steps = 41,
                                record_steps = c(40, 41), evolution = evo,
                                control = small(microsite_sd = 2))
  expect_identical(plain$abundance, sim$abundance)
  expect_identical(plain$evolution$genetic, sim$evolution$genetic)
  # selection on fecundity: the next generation is all new, the offspring of a snapshot add
  # up to the offspring of the step, and its recruits to the recruits
  set.seed(3)
  fec <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.02, n_steps = 21,
                              record_steps = c(20, 21), evolution = evo,
                              control = lottery(snapshots = TRUE))
  f20 <- fec$individuals$step20
  f21 <- fec$individuals$step21
  expect_named(f20, c("id", "site", "species", "breeding_value", "phenotype",
                      "microsite_env", "offspring", "recruits"))
  expect_length(intersect(f20$id, f21$id), 0)
  expect_equal(sum(f20$offspring), fec$demography["step21", "offspring"])
  expect_equal(sum(f20$recruits), fec$demography["step21", "recruits"])
  expect_true(all(f20$recruits <= f20$offspring))
  expect_identical(f20$microsite_env, cs$ls$env[match(f20$site, paste0("site", 1:16))])
  # with disturbance the identifiers follow the survivors, and an empty landscape records none
  floods <- matrix(0, 16, 3)
  floods[1:4, 2] <- 1
  set.seed(4)
  dist <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.02, n_steps = 3,
                               record_steps = 2:3, disturbance = floods, evolution = evo,
                               control = lottery(snapshots = TRUE))
  d2 <- dist$individuals$step2
  expect_false(any(d2$site %in% paste0("site", 1:4)))
  expect_false(anyDuplicated(d2$id) > 0)
  set.seed(4)
  gone <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.02, n_steps = 3,
                               record_steps = 1:3, disturbance = 1, evolution = evo,
                               control = lottery(snapshots = TRUE))
  expect_identical(nrow(gone$individuals$step3), 0L)
})

test_that("a kernel whose cumulative sums pass 1 by rounding still draws destinations", {
  # one site holds almost all of the first row, and its cumulative sum passes 1 before the
  # last column (a bug found with clustered ponds and a small dispersal scale)
  set.seed(20)
  xy <- cbind(x = stats::runif(8, 0, 3), y = stats::runif(8, 0, 3))
  env <- rep(c(40, 60), length.out = 8)
  ls <- landscape_points(xy, env = env, disp_scale = 0.05)
  expect_true(any(cumsum(ls$dispersal[1, ])[-8] > 1))
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (env == 40) * 20, sp2 = (env == 60) * 20)
  set.seed(2)
  sim <- simulate_individuals(ls, traits, initial, dispersal = 0.5, n_steps = 5,
                              control = lottery())
  expect_identical(dim(sim$abundance), c(8L, 2L))
})
