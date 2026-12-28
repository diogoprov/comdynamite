# simulate_individuals() with `capacity` by site and step (selection on survival) and with
# soft viability selection at recruitment (`recruitment = "soft_viability"`, selection on
# fecundity): the paths that must not change (CP0), a constant capacity against one number
# (CP1), the count of recruits of the soft draw (SV1) and the settings. The statistical
# validation (CP2, CP3, SV2 to SV4, with the criteria fixed before implementing) is in
# data-raw/validation_individuals_capacity_soft.R.

# two species on a 3 x 3 torus, each in its kind of site
cps_case <- function() {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  list(ls = ls, traits = traits,
       initial = cbind(sp1 = (ls$env == 40) * 20, sp2 = (ls$env == 60) * 20),
       niche = list(axis1 = traits, axis2 = axis2),
       env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)))
}
cps_run <- function(control, dispersal = 0.1, seed = 11) {
  cs <- cps_case()
  set.seed(seed)
  simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = dispersal, n_steps = 20,
                       record_steps = c(10, 20),
                       evolution = evolution_control(genetic_var = 4, env_var = 2),
                       control = control)
}
# what a run is compared by: the abundances, the demography, two sums of the evolutionary
# state and the next random number, which shows that the same draws were made
cps_digest <- function(sim) {
  list(abundance = as.numeric(sim$abundance), demography = as.vector(sim$demography),
       genetic = sum(sim$evolution$genetic, na.rm = TRUE),
       variance = sum(sim$evolution$genetic_variance, na.rm = TRUE), draw = stats::runif(1))
}
cps_soft <- function(n, ...) {
  individual_control(selection = "fecundity", microsites = n, recruitment = "soft_viability",
                     ...)
}
cps_species <- function(sigma = 1, r_max = 3) {
  data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
}
cps_start <- function(demes, n) matrix(n, demes, 1, dimnames = list(NULL, "sp1"))
# the elements of a run but the settings that differ between two ways of giving `capacity`
cps_same <- function(sim) sim[setdiff(names(sim), c("control", "capacity"))]
# offspring and recruits of each site at the steps 2 to the last, from the snapshots of a
# run without dispersal: the offspring of the individuals of a site are those of the site
cps_counts <- function(sim) {
  sites <- sim$landscape$n_sites
  if (is.null(sites)) sites <- nrow(sim$abundance)
  labels <- paste0("site", seq_len(sites))
  snaps <- sim$individuals
  lapply(seq_len(length(snaps) - 1L), function(i) {
    now <- snaps[[i]]
    site <- factor(now$site, labels)
    list(offspring = as.vector(tapply(now$offspring, site, sum, default = 0)),
         credited = as.vector(tapply(now$recruits, site, sum, default = 0)),
         recruits = tabulate(factor(snaps[[i + 1L]]$site, labels), sites))
  })
}

test_that("CP0: a scalar `capacity`, the lottery and hard viability are those of before", {
  # values of the package before `capacity` by site and "soft_viability" (commit f42b7d06)
  got <- cps_digest(cps_run(individual_control(microsites = 40, capacity = 30,
                                               microsite_sd = 2)))
  expect_identical(got$abundance,
                   c(33, 1, 31, 32, 0, 33, 31, 2, 31, 0, 32, 1, 0, 32, 0, 0, 31, 0))
  expect_identical(got$demography, c(10, 10, 2858, 2854, 90, 90, 2436, 2525, 90, 90, 313,
                                     328, 422, 329, 41, 39, 0, 0))
  expect_equal(got$genetic, 554.2557198855053, tolerance = 1e-10)
  expect_equal(got$variance, 34.877720554307629, tolerance = 1e-10)
  expect_equal(got$draw, 0.70566680817864835, tolerance = 1e-10)

  # one dispersal per species: the sources of the offspring are drawn by class
  got <- cps_digest(cps_run(individual_control(microsites = 40, capacity = 30),
                            dispersal = c(0.05, 0.2)))
  expect_identical(got$abundance,
                   c(29, 0, 33, 29, 0, 34, 30, 0, 32, 2, 30, 0, 1, 32, 0, 3, 31, 1))
  expect_identical(got$demography, c(10, 10, 2860, 2850, 90, 90, 2440, 2528, 90, 90, 314,
                                     321, 420, 322, 40, 37, 0, 0))
  expect_equal(got$genetic, 651.31219993324862, tolerance = 1e-10)
  expect_equal(got$variance, 49.046026079623907, tolerance = 1e-10)
  expect_equal(got$draw, 0.90385683672502637, tolerance = 1e-10)

  lottery <- cps_run(individual_control(selection = "fecundity", microsites = 25))
  expect_identical(lottery$recruitment, "lottery")
  got <- cps_digest(lottery)
  expect_identical(got$abundance,
                   c(24, 8, 24, 24, 1, 23, 25, 8, 22, 1, 17, 1, 1, 24, 2, 0, 17, 3))
  expect_identical(got$demography, c(10, 10, 2250, 2250, 90, 90, 2205, 2250, 10761, 10503,
                                     2250, 2250, 226, 240, 0, 0))
  expect_equal(got$genetic, 837.06526342897405, tolerance = 1e-10)
  expect_equal(got$variance, 62.416964443390725, tolerance = 1e-10)
  expect_equal(got$draw, 0.61353342840448022, tolerance = 1e-10)

  hard <- cps_run(individual_control(selection = "fecundity", microsites = 25,
                                     recruitment = "viability"))
  expect_identical(hard$recruitment, "viability")
  got <- cps_digest(hard)
  expect_identical(got$abundance,
                   c(21, 4, 22, 20, 5, 25, 14, 6, 25, 4, 21, 3, 5, 20, 0, 11, 19, 0))
  expect_identical(got$demography, c(10, 10, 2250, 2250, 90, 90, 2205, 2250, 11012, 11366,
                                     2250, 2250, 208, 218, 0, 0))
  expect_equal(got$genetic, 778.96746098522647, tolerance = 1e-10)
  expect_equal(got$variance, 87.7391719365406, tolerance = 1e-10)
  expect_equal(got$draw, 0.11709233978763223, tolerance = 1e-10)
})

test_that("a run with a scalar `capacity` has the elements it had", {
  sim <- cps_run(individual_control(microsites = 40, capacity = 30))
  expect_null(sim$capacity)
  expect_identical(sim$control$capacity, 30)
  expect_false("capacity" %in% names(sim))
  # with selection on fecundity `capacity` is not used, and not kept by site
  fec <- cps_run(individual_control(selection = "fecundity", microsites = 25,
                                    capacity = rep(30, 9)))
  expect_false("capacity" %in% names(fec))
})

test_that("CP1: a constant vector or matrix of `capacity` is the run of the one number", {
  for (dispersal in list(0.1, c(0.05, 0.2))) {
    one <- cps_run(individual_control(microsites = 40, capacity = 30, microsite_sd = 2),
                   dispersal = dispersal)
    by_site <- cps_run(individual_control(microsites = 40, capacity = rep(30, 9),
                                          microsite_sd = 2), dispersal = dispersal)
    by_step <- cps_run(individual_control(microsites = 40, capacity = matrix(30, 9, 20),
                                          microsite_sd = 2), dispersal = dispersal)
    expect_identical(cps_same(by_site), cps_same(one))
    expect_identical(cps_same(by_step), cps_same(one))
    expect_identical(by_site$capacity, rep(30, 9))
    expect_identical(by_step$capacity, matrix(30, 9, 20))
  }
  # more columns than steps are allowed, as for `microsites`; `Inf` too
  wide <- cps_run(individual_control(microsites = 40, capacity = matrix(30, 9, 25)))
  expect_identical(cps_same(wide),
                   cps_same(cps_run(individual_control(microsites = 40, capacity = 30))))
  expect_identical(
    cps_same(cps_run(individual_control(microsites = 40, capacity = rep(Inf, 9)))),
    cps_same(cps_run(individual_control(microsites = 40, capacity = Inf))))
})

test_that("`capacity` by site and by step limits the births of each site", {
  run <- function(capacity, n_steps = 60) {
    set.seed(3)
    simulate_individuals(
      landscape_implicit(6), cps_species(Inf, 1), cps_start(6, 20), dispersal = 0,
      n_steps = n_steps, record_steps = n_steps, env = rep(0, 6),
      evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
      control = individual_control(microsites = 300, capacity = capacity))
  }
  # isolated sites without selection: the abundance follows the capacity of the site (at
  # equilibrium about 1.05 K with these rates: the survivors 0.9 N have 2 (1 - 0.9 N / K)
  # offspring each)
  n <- as.vector(run(rep(c(40, 160), each = 3))$abundance)
  expect_true(all(n[1:3] > 30 & n[1:3] < 55))
  expect_true(all(n[4:6] > 140 & n[4:6] < 195))
  # births stop above the capacity of the step: a capacity that falls to 1 empties the sites
  falls <- cbind(matrix(160, 6, 20), matrix(1, 6, 40))
  expect_true(all(run(falls)$abundance < 20))
  expect_identical(run(falls)$capacity, falls)
})

test_that("`capacity` is checked and printed", {
  expect_error(individual_control(capacity = c(100, 0)), "greater than 0")
  expect_error(individual_control(capacity = c(100, -5)), "greater than 0")
  expect_error(individual_control(capacity = c(100, NA)), "greater than 0")
  expect_error(individual_control(capacity = matrix(c(100, -1), 1)), "greater than 0")
  expect_error(individual_control(capacity = 0), "capacity")
  expect_error(individual_control(capacity = "a"), "capacity")
  expect_error(individual_control(capacity = c("a", "b")), "capacity")
  expect_error(individual_control(capacity = array(100, c(2, 2, 2))),
               "one value, a vector with one per site or a matrix")
  expect_identical(individual_control(capacity = c(a = 100, b = 200))$capacity, c(a = 100, b = 200))
  expect_output(print(individual_control(capacity = c(100, 400, 200))),
                "capacity = 100 to 400")
  expect_output(print(individual_control(capacity = 250)), "capacity = 250 \\|")
  cs <- cps_case()
  run <- function(capacity) {
    simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.1, n_steps = 5,
                         control = individual_control(microsites = 40, capacity = capacity))
  }
  expect_error(run(c(30, 40)), "`capacity` needs one value, one per site \\(9\\)")
  expect_error(run(matrix(30, 8, 5)), "a matrix of `capacity` needs one row per site \\(9\\)")
  expect_error(run(matrix(30, 9, 4)), "at least `n_steps` \\(5\\) columns")
})

test_that("`recruitment = \"soft_viability\"` is checked, printed and reported", {
  ctl <- individual_control(selection = "fecundity", recruitment = "soft_viability")
  expect_identical(ctl$recruitment, "soft_viability")
  expect_output(print(ctl), "soft viability selection at recruitment")
  expect_false(any(grepl("soft", capture.output(
    print(individual_control(selection = "fecundity", recruitment = "viability"))))))
  expect_error(individual_control(recruitment = "soft_viability"),
               "`recruitment = \"soft_viability\"` needs `selection = \"fecundity\"`")
  expect_error(individual_control(selection = "fecundity", recruitment = "weighted"),
               "should be one of")
  expect_false(individuals_viability(ctl))
  expect_true(individuals_soft_viability(ctl))
  # a control made before `recruitment` existed means the lottery
  expect_false(individuals_soft_viability(ctl[names(ctl) != "recruitment"]))
  sim <- cps_run(cps_soft(25))
  expect_identical(sim$recruitment, "soft_viability")
  expect_identical(sim$control$recruitment, "soft_viability")
})

test_that("SV1: soft viability recruits the smaller of the offspring and the microsites", {
  demes <- 40
  n <- 12
  for (inheritance in c("sexual", "clonal")) {
    set.seed(21)
    sim <- simulate_individuals(
      landscape_implicit(demes), cps_species(sigma = 0.5, r_max = 1.1), cps_start(demes, 6),
      dispersal = 0, n_steps = 8, record_steps = 1:8, env = rep(1, demes),
      evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
      control = cps_soft(n, snapshots = TRUE, inheritance = inheritance))
    counts <- cps_counts(sim)
    for (step in counts) {
      expect_identical(step$recruits, as.integer(pmin(step$offspring, n)))
      expect_identical(as.integer(step$credited), step$recruits)
    }
    # both regimes occur: sites with fewer offspring than microsites and sites with more
    offspring <- unlist(lapply(counts, `[[`, "offspring"))
    expect_true(any(offspring < n & offspring > 0) && any(offspring > n))
    # the totals of the demography are those of the snapshots
    expect_identical(unname(sim$demography[-1, "recruits"]),
                     vapply(counts, function(step) as.numeric(sum(step$recruits)), 0))
    expect_identical(unname(sim$demography[-1, "offspring"]),
                     vapply(counts, function(step) as.numeric(sum(step$offspring)), 0))
  }
})

test_that("SV1 with microsites by site: each site fills its own", {
  demes <- 12
  micro <- rep(c(4L, 10L, 30L), 4)
  set.seed(22)
  sim <- simulate_individuals(
    landscape_implicit(demes), cps_species(sigma = 0.5, r_max = 2), cps_start(demes, 4),
    dispersal = 0, n_steps = 6, record_steps = 1:6, env = rep(1, demes),
    evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
    control = cps_soft(micro, snapshots = TRUE))
  for (step in cps_counts(sim)) {
    expect_identical(step$recruits, pmin(as.integer(step$offspring), micro))
  }
})

test_that("soft viability fills the sites where hard viability does not", {
  # an environment far from the optimum: few offspring survive hard selection
  run <- function(recruitment, env = 3) {
    set.seed(23)
    simulate_individuals(
      landscape_implicit(30), cps_species(sigma = 1, r_max = 3), cps_start(30, 20),
      dispersal = 0.1, n_steps = 3, record_steps = 3, env = rep(env, 30),
      evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
      control = individual_control(selection = "fecundity", microsites = 20,
                                   recruitment = recruitment))
  }
  soft <- run("soft_viability")
  hard <- run("viability")
  expect_identical(as.vector(soft$abundance), rep(20L, 30))
  expect_lt(sum(hard$abundance), sum(soft$abundance))
  # a fitness of 0 for every offspring (f underflows): the microsites are filled all the same
  none <- run("soft_viability", env = 1e4)
  expect_identical(as.vector(none$abundance), rep(20L, 30))
  expect_identical(sum(run("viability", env = 1e4)$abundance), 0L)
})

test_that("soft viability selects: the recruits are nearer the optimum than the offspring", {
  # many offspring per microsite: the recruits are the offspring weighted by f, with mean
  # P E / (sigma^2 + P) = 0.5 and variance P sigma^2 / (sigma^2 + P) = 0.5 (loose bounds;
  # SV2 and SV3 of the validation have the tolerances)
  run <- function(recruitment) {
    set.seed(24)
    sim <- simulate_individuals(
      landscape_implicit(150), cps_species(sigma = 1, r_max = 40), cps_start(150, 10),
      dispersal = 0, n_steps = 1, record_steps = 1, env = rep(1, 150),
      evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
      control = individual_control(selection = "fecundity", microsites = 10,
                                   snapshots = TRUE, recruitment = recruitment))
    sim$individuals[[1]]$phenotype
  }
  soft <- run("soft_viability")
  expect_length(soft, 1500)
  expect_gt(mean(soft), 0.4)
  expect_lt(mean(soft), 0.6)
  expect_lt(stats::var(soft), 0.7)
  # an infinite width: equal weights, the plain lottery in distribution
  set.seed(25)
  flat <- simulate_individuals(
    landscape_implicit(150), cps_species(sigma = Inf, r_max = 40), cps_start(150, 10),
    dispersal = 0, n_steps = 1, record_steps = 1, env = rep(1, 150),
    evolution = evolution_control(genetic_var = 0.5, env_var = 0.5),
    control = cps_soft(10, snapshots = TRUE))
  expect_lt(abs(mean(flat$individuals[[1]]$phenotype)), 0.15)
})

test_that("soft viability runs with several traits, loci, plasticity and the factors", {
  cs <- cps_case()
  run <- function(traits, env = NULL, ev, ..., ctl = list()) {
    set.seed(26)
    simulate_individuals(cs$ls, traits, cs$initial, dispersal = 0.1, n_steps = 6,
                         record_steps = 1:6, env = env, evolution = ev, ...,
                         control = do.call(cps_soft, c(list(n = 24, snapshots = TRUE), ctl)))
  }
  full <- function(sim) {
    expect_s3_class(sim, "mc_sim")
    expect_identical(sim$recruitment, "soft_viability")
    # r_max = 5 and 20 founders per site: every site has more offspring than microsites
    expect_true(all(sim$demography[, "recruits"] == 9 * 24))
    expect_true(all(sim$demography[, "offspring"] > sim$demography[, "recruits"]))
    expect_identical(sum(sim$abundance), 9L * 24L)
  }
  # several traits: the same run twice, and every site full
  ev2 <- evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2), env_var = 1)
  mv <- run(cs$niche, cs$env, ev2)
  full(mv)
  expect_identical(mv, run(cs$niche, cs$env, ev2))
  # several traits with canalization and a factor on the widths
  full(run(cs$niche, cs$env, ev2, omega_scale = matrix(0.5, 9, 6),
           canalization = matrix(0.3, 9, 6)))
  # one trait: loci, clonal inheritance, the three kinds of plasticity, the factors
  ev <- evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.2)
  for (plasticity in c("developmental", "labile", "natal")) {
    full(run(cs$traits, ev = ev, ctl = list(plasticity = plasticity)))
    full(run(cs$traits, ev = ev, ctl = list(plasticity = plasticity),
             canalization = matrix(0.3, 9, 6), env_var_scale = matrix(2, 9, 6),
             omega_scale = matrix(0.5, 9, 6)))
  }
  full(run(cs$traits, ev = evolution_control(
    env_var = 2, loci = list(n = 6, effect = 5, mutation = 1e-3))))
  full(run(cs$traits, ev = ev, ctl = list(inheritance = "clonal")))
  # a constant factor on the width is the run of sigma times the factor, to the last bit
  half <- cs$traits
  half$sigma <- half$sigma * 0.5
  scaled <- run(cs$traits, ev = ev, omega_scale = matrix(0.5, 9, 6))
  plain <- run(half, ev = ev)
  expect_identical(scaled$abundance, plain$abundance)
  expect_identical(scaled$individuals, plain$individuals)
})
