# simulate_individuals() with kernels by stage (`stage_kernels`), a fixed number of
# offspring (`fecundity_draw = "fixed"`) and survival after recruitment (`recruit_survival`,
# `recruit_mortality`), the stages of the cycle of Durães et al. (2016): the checks of
# the inputs, the runs that must not change (SK0), kernels whose result is known exactly,
# the counts of the fixed fecundity and of the survival, and the settings that the stages
# must leave working.

# two species on a 3 x 3 torus, each in its kind of site
sk_case <- function() {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  list(ls = ls, traits = traits,
       initial = cbind(sp1 = (ls$env == 40) * 20, sp2 = (ls$env == 60) * 20))
}
sk_run <- function(control, seed = 7,
                   evolution = evolution_control(genetic_var = 4, env_var = 2), ...) {
  cs <- sk_case()
  set.seed(seed)
  simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.1, n_steps = 15,
                       record_steps = c(5, 15), evolution = evolution, control = control, ...)
}
# what a run is compared by: the abundances, the demography, sums of the evolutionary state
# and of a snapshot, and the next random number, which shows that the same draws were made
sk_digest <- function(sim) {
  snap <- sim$individuals
  list(abundance = as.numeric(sim$abundance), demography = as.vector(sim$demography),
       genetic = sum(sim$evolution$genetic, na.rm = TRUE),
       variance = sum(sim$evolution$genetic_variance, na.rm = TRUE),
       snapshot = if (!is.null(snap)) sum(snap[[1]]$phenotype) + sum(snap[[1]]$recruits),
       draw = stats::runif(1))
}
sk_fec <- function(...) individual_control(selection = "fecundity", microsites = 25, ...)
# one species without selection (an infinite niche breadth) or variance in `m` sites
sk_flat <- function(r_max = 2) {
  data.frame(optimum = 0, sigma = Inf, r_max = r_max, row.names = "sp1")
}
sk_start <- function(n) matrix(n, length(n), 1, dimnames = list(NULL, "sp1"))
# every site sends to the next one, the last to the first
sk_cycle <- function(m) diag(m)[c(2:m, 1), ]

test_that("`stage_kernels` is checked", {
  cs <- sk_case()
  run <- function(stage_kernels, control = sk_fec()) {
    simulate_individuals(cs$ls, cs$traits, cs$initial, n_steps = 2, control = control,
                         stage_kernels = stage_kernels)
  }
  id <- diag(9)
  expect_error(run(id), "`stage_kernels` must be `NULL` or a list")
  expect_error(run(list(id)), "`stage_kernels` must be `NULL` or a list")
  expect_error(run(list(larva = id)), "`stage_kernels` must be `NULL` or a list")
  expect_error(run(list(adult = id, adult = id)), "`stage_kernels` must be `NULL` or a list")
  expect_error(run(list()), "`stage_kernels` must be `NULL` or a list")
  expect_error(run(list(adult = diag(4))), "stage_kernels\\$adult` must be a numeric matrix")
  expect_error(run(list(offspring = rep(1 / 9, 9))),
               "stage_kernels\\$offspring` must be a numeric matrix of sites x sites \\(9 x 9\\)")
  expect_error(run(list(adult = matrix("a", 9, 9))), "must be a numeric matrix")
  bad <- id
  bad[1, 1:2] <- c(1.5, -0.5)
  expect_error(run(list(adult = bad)), "must be finite and without negative values")
  bad[1, 1:2] <- c(NA, 1)
  expect_error(run(list(adult = bad)), "must be finite and without negative values")
  bad[1, 1:2] <- c(Inf, 0)
  expect_error(run(list(offspring = bad)), "must be finite and without negative values")
  bad[1, 1:2] <- c(0.5, 0.4)
  expect_error(run(list(offspring = bad)), "rows that sum to 1.*row 1 sums to 0.9")
  # the kernel of a landscape, whose rows sum to 1, is one; so is one off by rounding
  near <- id
  near[1, 1:2] <- c(1 - 1e-10, 0)
  expect_no_error(run(list(adult = cs$ls$dispersal, offspring = near)))
  # with selection on survival there are no stages
  expect_error(run(list(adult = id), individual_control(microsites = 50, capacity = 30)),
               "`stage_kernels` needs `selection = \"fecundity\"`")
  # an element left as NULL is no kernel
  sim <- run(list(adult = NULL, offspring = id))
  expect_named(sim$stage_kernels, "offspring")
  expect_null(run(list(adult = NULL))$stage_kernels)
})

test_that("the settings of the stages are checked in individual_control()", {
  expect_error(individual_control(recruit_survival = TRUE),
               "`recruit_survival = TRUE` needs `selection = \"fecundity\"`")
  expect_error(individual_control(recruit_mortality = 0.2),
               "`recruit_mortality` above 0 needs `selection = \"fecundity\"`")
  expect_error(individual_control(fecundity_draw = "fixed"),
               "`fecundity_draw = \"fixed\"` needs `selection = \"fecundity\"`")
  expect_error(sk_fec(recruit_survival = NA), "`recruit_survival` must be TRUE or FALSE")
  expect_error(sk_fec(recruit_survival = "yes"), "`recruit_survival` must be TRUE or FALSE")
  expect_error(sk_fec(recruit_mortality = 1), "`recruit_mortality` must be")
  expect_error(sk_fec(recruit_mortality = -0.1), "`recruit_mortality` must be")
  expect_error(sk_fec(recruit_mortality = c(0.1, 0.2)), "`recruit_mortality` must be")
  expect_error(sk_fec(fecundity_draw = "binomial"), "should be one of")
  # the defaults, and the settings in the object and in its print
  ctl <- individual_control()
  expect_false(ctl$recruit_survival)
  expect_identical(ctl$recruit_mortality, 0)
  expect_identical(ctl$fecundity_draw, "poisson")
  ctl <- sk_fec(recruit_survival = TRUE, recruit_mortality = 0.8, fecundity_draw = "fixed")
  expect_true(ctl$recruit_survival)
  expect_identical(ctl$recruit_mortality, 0.8)
  expect_identical(ctl$fecundity_draw, "fixed")
  expect_output(print(ctl), "fixed fecundity")
  expect_output(print(ctl), "survival after recruitment: fitness of the recruit x \\(1 - 0.8\\)")
  expect_output(print(sk_fec(recruit_mortality = 0.5)),
                "survival after recruitment: 1 x \\(1 - 0.5\\)")
  shown <- utils::capture.output(print(sk_fec()))
  expect_false(any(grepl("fixed fecundity|after recruitment", shown)))
})

test_that("SK0: without the stages, the three recruitments are those of before", {
  # values of the package before the stages existed (commit 3bd97d1e)
  got <- sk_digest(sk_run(sk_fec(snapshots = TRUE)))
  expect_identical(got$abundance,
                   c(25, 5, 19, 24, 9, 25, 21, 5, 20, 0, 20, 6, 1, 16, 0, 4, 20, 5))
  expect_identical(got$demography, c(5, 10, 1125, 2250, 45, 90, 1080, 2250, 5282, 10615,
                                     1125, 2250, 103, 244, 0, 0))
  expect_equal(got$genetic, 781.82834454616545, tolerance = 1e-10)
  expect_equal(got$variance, 50.024728099647689, tolerance = 1e-10)
  expect_equal(got$snapshot, 10835.872265896251, tolerance = 1e-10)
  expect_equal(got$draw, 0.91816233587451279, tolerance = 1e-10)

  got <- sk_digest(sk_run(sk_fec(recruitment = "viability", inheritance = "clonal")))
  expect_identical(got$abundance,
                   c(25, 1, 25, 24, 2, 24, 25, 2, 25, 0, 24, 0, 1, 23, 1, 0, 23, 0))
  expect_identical(got$demography, c(5, 10, 1125, 2250, 45, 90, 1080, 2250, 5420, 11321,
                                     1125, 2250, 85, 188, 0, 0))
  expect_equal(got$genetic, 659.81762554971124, tolerance = 1e-10)
  expect_equal(got$variance, 14.173052855812534, tolerance = 1e-10)
  expect_equal(got$draw, 0.36949471896514297, tolerance = 1e-10)

  loci <- evolution_control(env_var = 2, plasticity = 0.3,
                            loci = list(n = 10, effect = 5, mutation = 1e-3))
  got <- sk_digest(sk_run(sk_fec(recruitment = "soft_viability", plasticity = "labile"),
                          evolution = loci))
  expect_identical(got$abundance,
                   c(21, 5, 21, 24, 0, 25, 20, 7, 24, 4, 20, 4, 1, 25, 0, 5, 18, 1))
  expect_identical(got$demography, c(5, 10, 1125, 2250, 45, 90, 1080, 2250, 5440, 11014,
                                     1125, 2250, 102, 204, 0, 0))
  expect_equal(got$genetic, 800.11111111111109, tolerance = 1e-10)
  expect_equal(got$variance, 81.800062282731304, tolerance = 1e-10)
  expect_equal(got$draw, 0.21740595367737114, tolerance = 1e-10)
})

test_that("SK0: the defaults given by name are the run without them, bit for bit", {
  for (recruitment in c("lottery", "viability", "soft_viability")) {
    base <- sk_run(sk_fec(snapshots = TRUE, recruitment = recruitment))
    draw <- stats::runif(1)
    named <- sk_run(sk_fec(snapshots = TRUE, recruitment = recruitment,
                           recruit_survival = FALSE, recruit_mortality = 0,
                           fecundity_draw = "poisson"), stage_kernels = NULL)
    expect_identical(named, base, info = recruitment)
    expect_identical(stats::runif(1), draw, info = recruitment)
    expect_null(base$stage_kernels)
    expect_identical(colnames(base$demography),
                     c("steps", "individuals", "occupied", "adults", "offspring",
                       "recruits", "immigrants", "extinctions"))
  }
  # a control saved before the settings existed runs as the defaults
  old <- sk_fec(snapshots = TRUE)
  old <- structure(unclass(old)[setdiff(names(old), c("recruit_survival", "recruit_mortality",
                                                       "fecundity_draw"))],
                   class = "individual_control")
  base <- sk_run(sk_fec(snapshots = TRUE))
  expect_identical(sk_digest(sk_run(old)), sk_digest(sk_run(sk_fec(snapshots = TRUE))))
  expect_identical(sk_run(old)$individuals, base$individuals)
  expect_output(print(old), "selection on fecundity")
})

test_that("`microsite_draw` is checked and kept, and its default is the run of before", {
  expect_error(sk_fec(microsite_draw = "with_replacement"),
               "`microsite_draw = \"with_replacement\"` needs `recruitment = \"soft_viability\"`")
  expect_error(sk_fec(recruitment = "soft_viability", microsite_draw = "both"),
               "should be one of")
  expect_identical(individual_control()$microsite_draw, "without_replacement")
  ctl <- sk_fec(recruitment = "soft_viability", microsite_draw = "with_replacement")
  expect_identical(ctl$microsite_draw, "with_replacement")
  expect_output(print(ctl), "weighted by the fitness of the offspring, with replacement")
  shown <- utils::capture.output(print(sk_fec(recruitment = "soft_viability")))
  expect_false(any(grepl("with replacement", shown)))
  # the default given by name, and a control saved before the setting existed
  base <- sk_run(sk_fec(snapshots = TRUE, recruitment = "soft_viability"))
  named <- sk_run(sk_fec(snapshots = TRUE, recruitment = "soft_viability",
                         microsite_draw = "without_replacement"))
  expect_identical(named, base)
  old <- sk_fec(snapshots = TRUE, recruitment = "soft_viability")
  old <- structure(unclass(old)[setdiff(names(old), "microsite_draw")],
                   class = "individual_control")
  expect_identical(sk_digest(sk_run(old)),
                   sk_digest(sk_run(sk_fec(snapshots = TRUE, recruitment = "soft_viability"))))
})

test_that("the draw with replacement gives the multinomial of the species", {
  # one site, two neutral species with fitness 1 and 0.25 there: 30 and 10 adults leave
  # 300 and 100 offspring for 100 microsites, so that the recruits of sp1 are binomial with
  # p = 300 / (300 + 0.25 x 100) = 12 / 13 with replacement, and the site is full
  ls <- landscape_implicit(2, env_range = c(0, 1))
  ls$env <- c(0, 0)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(0, 1), sigma = c(Inf, 1 / sqrt(2 * log(4))),
                       r_max = 10, row.names = sp)
  init <- rbind(c(30, 10), c(0, 0))
  colnames(init) <- sp
  stay <- diag(2)
  run <- function(draw) {
    ctl <- individual_control(selection = "fecundity", inheritance = "clonal",
                              microsites = 100, recruitment = "soft_viability",
                              fecundity_draw = "fixed", microsite_draw = draw)
    vapply(seq_len(400), function(i) {
      sim <- simulate_individuals(ls, traits, init, n_steps = 1, control = ctl,
                                  stage_kernels = list(adult = stay, offspring = stay))
      sim$abundance[1, ]
    }, numeric(2))
  }
  set.seed(11)
  got <- run("with_replacement")
  expect_true(all(colSums(got) == 100))
  p <- 12 / 13
  expect_lt(abs(mean(got[1, ]) - 100 * p), 4 * sqrt(100 * p * (1 - p) / 400))
  # binomial variance with replacement; without replacement it is smaller
  expect_gt(stats::var(got[1, ]), 0.6 * 100 * p * (1 - p))
  set.seed(11)
  without <- run("without_replacement")
  expect_lt(stats::var(without[1, ]), stats::var(got[1, ]))
  # a site with no more offspring than microsites keeps them all
  set.seed(3)
  small <- simulate_individuals(ls, traits, `colnames<-`(rbind(c(3, 2), c(0, 0)), sp), n_steps = 1,
                                stage_kernels = list(adult = stay, offspring = stay),
                                control = individual_control(
                                  selection = "fecundity", inheritance = "clonal",
                                  microsites = 100, recruitment = "soft_viability",
                                  fecundity_draw = "fixed",
                                  microsite_draw = "with_replacement"))
  expect_identical(as.numeric(small$abundance[1, ]), c(30, 20))
  # fitness that underflows to 0 for every offspring of the site: equal weights, site full
  far <- data.frame(optimum = c(1e3, 2e3), sigma = 1e-3, r_max = 10, row.names = sp)
  set.seed(5)
  zero <- simulate_individuals(ls, far, init, n_steps = 1,
                               stage_kernels = list(adult = stay, offspring = stay),
                               control = individual_control(
                                 selection = "fecundity", inheritance = "clonal",
                                 microsites = 100, recruitment = "soft_viability",
                                 fecundity_draw = "fixed",
                                 microsite_draw = "with_replacement"))
  expect_equal(sum(zero$abundance[1, ]), 100)
  expect_true(all(zero$abundance[1, ] > 0))
})

test_that("identity kernels keep every adult and every offspring at home", {
  cs <- sk_case()
  # each species starts in its sites only, and no kernel takes it elsewhere
  set.seed(3)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.5, n_steps = 10,
                              record_steps = c(5, 10),
                              evolution = evolution_control(genetic_var = 4, env_var = 2),
                              control = sk_fec(snapshots = TRUE),
                              stage_kernels = list(adult = diag(9), offspring = diag(9)))
  expect_true(all(sim$history[cs$initial == 0] == 0))
  expect_true(all(sim$abundance[cs$initial > 0] > 0))
  expect_identical(unname(sim$demography[, "immigrants"]), c(0, 0))
  expect_identical(unname(sim$demography[, "adults_moved"]), c(0, 0))
  expect_true(all(sim$individuals[[2]]$natal_site == sim$individuals[[2]]$site))
  # the kernels are in the object, named with the sites
  expect_named(sim$stage_kernels, c("adult", "offspring"))
  expect_identical(unname(sim$stage_kernels$adult), diag(9))
  expect_identical(dimnames(sim$stage_kernels$offspring),
                   list(paste0("site", 1:9), paste0("site", 1:9)))
  # the offspring kernel replaces `dispersal`: with the identity, `dispersal = 0.5` moves
  # none, while the adult kernel alone leaves `dispersal` to the offspring
  set.seed(3)
  sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.5, n_steps = 10,
                              record_steps = 10, control = sk_fec(),
                              stage_kernels = list(adult = diag(9)))
  expect_gt(sim$demography[, "immigrants"], 0)
  expect_identical(unname(sim$demography[, "adults_moved"]), 0)
})

test_that("a kernel that sends every site to the next gives the known abundances", {
  m <- 4
  step <- sk_cycle(m)
  # the same kernel as the dispersal of a landscape, which has no diagonal
  ls <- landscape_matrix(step, env = rep(0, m))
  expect_identical(ls$dispersal, step)
  start <- sk_start(c(3, 0, 0, 0))
  ctl <- individual_control(selection = "fecundity", inheritance = "clonal",
                            microsites = 1000, recruitment = "soft_viability",
                            fecundity_draw = "fixed")
  run <- function(...) {
    set.seed(1)
    simulate_individuals(ls, sk_flat(2), start, n_steps = 6, record_steps = 1:6,
                         control = ctl, ...)
  }
  # every adult leaves 2 offspring, all of which go one site on and recruit: 3 x 2^t
  # individuals in the site t steps after the first, around the cycle
  expected <- function(shift) {
    out <- matrix(0L, m, 6)
    out[cbind((seq_len(6) * shift) %% m + 1, seq_len(6))] <- as.integer(3 * 2^seq_len(6))
    out
  }
  by_dispersal <- run(dispersal = 1)
  by_offspring <- run(dispersal = 0, stage_kernels = list(offspring = step))
  expect_identical(unname(by_dispersal$history[, 1, ]), expected(1))
  expect_identical(by_offspring$history, by_dispersal$history)
  expect_identical(by_offspring$demography[, c("offspring", "recruits", "immigrants")],
                   by_dispersal$demography[, c("offspring", "recruits", "immigrants")])
  # adults that move one site on and offspring that stay: the same abundances, without
  # immigrants, since the mothers reproduce where their offspring recruit
  by_adult <- run(dispersal = 0, stage_kernels = list(adult = step))
  expect_identical(by_adult$history, by_dispersal$history)
  expect_identical(unname(by_adult$demography[, "immigrants"]), rep(0, 6))
  expect_identical(unname(by_adult$demography[, "adults_moved"]), c(3, 3 * 2^(1:5)))
  # both: two sites on at each step
  both <- run(stage_kernels = list(adult = step, offspring = step))
  expect_identical(unname(both$history[, 1, ]), expected(2))
})

test_that("with sexual inheritance, the offspring are born where their mother moved", {
  # two sites that exchange all their adults at each step: mothers and fathers are those
  # of the site reached, in which all the offspring are born and recruit
  swap <- sk_cycle(2)
  ls <- landscape_matrix(1 - diag(2), env = c(0, 0))
  set.seed(5)
  sim <- simulate_individuals(
    ls, sk_flat(4), sk_start(c(30, 30)), dispersal = 0, n_steps = 5, record_steps = 1:5,
    evolution = evolution_control(genetic_var = 9),
    control = individual_control(selection = "fecundity", microsites = 30, snapshots = TRUE),
    stage_kernels = list(adult = swap))
  expect_identical(unname(sim$demography[, "adults_moved"]), rep(60, 5))
  expect_identical(unname(sim$demography[, "immigrants"]), rep(0, 5))
  # every recruit was born in the site in which it is: that of its mother after her move
  for (snap in sim$individuals) expect_identical(snap$natal_site, snap$site)
  expect_identical(unname(sim$abundance[, 1]), c(30L, 30L))
})

test_that("fixed fecundity gives the exact number of offspring", {
  ls <- landscape_implicit(3)
  ls$env <- rep(0, 3)
  run <- function(r_max, recruitment, seed = 2) {
    set.seed(seed)
    simulate_individuals(
      ls, sk_flat(r_max), sk_start(c(40, 40, 40)), dispersal = 0.1, n_steps = 4,
      record_steps = 1:4,
      control = individual_control(selection = "fecundity", inheritance = "clonal",
                                   microsites = 40, snapshots = TRUE,
                                   recruitment = recruitment, fecundity_draw = "fixed"))
  }
  for (recruitment in c("lottery", "viability", "soft_viability")) {
    # a whole expectation: every adult leaves exactly that number
    sim <- run(10, recruitment)
    for (i in 1:3) {
      expect_identical(sim$individuals[[i]]$offspring, rep(10L, 120), info = recruitment)
    }
    expect_identical(unname(sim$demography[, "offspring"]), rep(1200, 4),
                     info = recruitment)
    # 2.25: 2 or 3, one in four being 3
    sim <- run(2.25, recruitment)
    born <- unlist(lapply(sim$individuals[1:3], function(s) s$offspring))
    expect_true(all(born %in% 2:3), info = recruitment)
    expect_gt(mean(born == 3), 0.15)
    expect_lt(mean(born == 3), 0.35)
  }
  # an expectation below 1: none or one
  sim <- run(0.5, "soft_viability")
  expect_true(all(sim$individuals[[1]]$offspring %in% 0:1))
  # with the lottery the expectation is `r_max` times the fitness of each adult
  set.seed(4)
  traits <- data.frame(optimum = 0, sigma = 1, r_max = 6, row.names = "sp1")
  ls1 <- landscape_implicit(2)
  ls1$env <- c(0, 1)
  sim <- simulate_individuals(
    ls1, traits, sk_start(c(50, 50)), dispersal = 0, n_steps = 2, record_steps = 1:2,
    control = individual_control(selection = "fecundity", inheritance = "clonal",
                                 microsites = 50, snapshots = TRUE,
                                 fecundity_draw = "fixed"))
  first <- sim$individuals[[1]]
  expect_identical(first$offspring[first$site == "site1"], rep(6L, 50))
  # 6 exp(-1 / 2) = 3.64
  expect_true(all(first$offspring[first$site == "site2"] %in% 3:4))
})

test_that("`recruit_mortality` kills the recruits whatever their phenotype", {
  ls <- landscape_implicit(2)
  ls$env <- c(0, 0)
  run <- function(mortality, n_steps = 1, seed = 8) {
    set.seed(seed)
    simulate_individuals(
      ls, sk_flat(4), sk_start(c(1000, 1000)), dispersal = 0.1, n_steps = n_steps,
      record_steps = seq_len(n_steps),
      control = individual_control(selection = "fecundity", inheritance = "clonal",
                                   microsites = 1000, snapshots = TRUE,
                                   recruit_mortality = mortality))
  }
  # nearly all die: 2000 microsites filled, and none of the recruits is left
  sim <- run(1 - 1e-9)
  expect_identical(sum(sim$abundance), 0L)
  expect_identical(unname(sim$demography[, "recruit_deaths"]), 2000)
  expect_identical(unname(sim$demography[, "recruits"]), 0)
  # half die: the survivors of 2000 are binomial (mean 1000, standard deviation 22)
  sim <- run(0.5, n_steps = 3)
  d <- sim$demography
  expect_gt(d[1, "recruits"], 880)
  expect_lt(d[1, "recruits"], 1120)
  expect_identical(d[1, "recruits"] + d[1, "recruit_deaths"], 2000)
  # the survivors are the individuals of the step and the adults of the next
  expect_identical(d[, "individuals"], d[, "recruits"])
  expect_identical(unname(d[2:3, "adults"]), unname(d[1:2, "individuals"]))
  expect_identical(vapply(sim$individuals, nrow, 1L), stats::setNames(as.integer(d[, "recruits"]),
                                                                      rownames(d)))
  # the recruits credited to the individuals of a snapshot are those that survived
  expect_identical(sum(sim$individuals[[1]]$recruits), nrow(sim$individuals[[2]]))
  expect_identical(sum(sim$individuals[[2]]$recruits), nrow(sim$individuals[[3]]))
  # the microsites of the dead stay empty: about half of each site
  expect_true(all(sim$history[, 1, 1] < 600))
})

test_that("`recruit_survival` filters the recruits by their fitness in their site", {
  # one species of optimum 0 and niche breadth 1 in sites of environment 0, 1 and 2,
  # without variance: a recruit survives with exp(-E^2 / 2)
  ls <- landscape_implicit(3)
  ls$env <- c(0, 1, 2)
  traits <- data.frame(optimum = 0, sigma = 1, r_max = 3, row.names = "sp1")
  run <- function(recruitment, mortality = 0, seed = 9) {
    set.seed(seed)
    simulate_individuals(
      ls, traits, sk_start(rep(2000, 3)), dispersal = 0, n_steps = 1, record_steps = 1,
      control = individual_control(selection = "fecundity", inheritance = "clonal",
                                   microsites = 2000, recruitment = recruitment,
                                   fecundity_draw = "fixed", recruit_survival = TRUE,
                                   recruit_mortality = mortality))
  }
  within <- function(n, size, p) {
    expect_lt(abs(n - size * p), 5 * sqrt(size * p * (1 - p)) + 1e-9)
  }
  f <- exp(-c(0, 1, 2)^2 / 2)
  # soft viability: the sites are filled whatever the fitness (3 offspring per adult), and
  # the filter then leaves the share f of each
  n <- run("soft_viability")$abundance[, 1]
  expect_identical(unname(n[1]), 2000L)
  within(n[2], 2000, f[2])
  within(n[3], 2000, f[3])
  # with a mortality of 0.5, the share f / 2
  sim <- run("soft_viability", mortality = 0.5)
  n <- sim$abundance[, 1]
  for (i in 1:3) within(n[i], 2000, f[i] / 2)
  expect_identical(unname(sim$demography[, "recruits"] + sim$demography[, "recruit_deaths"]),
                   6000)
  # hard viability: an offspring is selected twice, 3 f offspring surviving the first
  # time (all the microsites in the site of environment 1, where 3 f is above 1)
  n <- run("viability")$abundance[, 1]
  within(n[2], 2000, f[2])
  within(n[3], 6000, f[3]^2)
})

test_that("the stages leave the other settings working", {
  cs <- sk_case()
  m <- 9
  # adults tend to stay and offspring to leave, with kernels that are not symmetric
  set.seed(12)
  adult <- matrix(stats::runif(m * m), m) + 3 * diag(m)
  adult <- adult / rowSums(adult)
  offspring <- matrix(stats::runif(m * m), m)
  offspring <- offspring / rowSums(offspring)
  kernels <- list(adult = adult, offspring = offspring)
  stages <- function(...) {
    individual_control(selection = "fecundity", snapshots = TRUE, recruit_survival = TRUE,
                       recruit_mortality = 0.2, ...)
  }
  consistent <- function(sim, info) {
    d <- sim$demography
    expect_identical(unname(apply(sim$history, 3, sum)), vapply(sim$individuals, nrow, 1L,
                                                               USE.NAMES = FALSE), info = info)
    expect_true(all(c("adults_moved", "recruit_deaths") %in% colnames(d)), info = info)
    expect_true(all(d[, "adults_moved"] > 0 & d[, "recruit_deaths"] > 0), info = info)
    expect_true(all(d[, "adults_moved"] <= d[, "adults"]), info = info)
    last <- sim$individuals[[length(sim$individuals)]]
    expect_identical(tabulate(factor(last$site, rownames(sim$abundance)), nrow(sim$abundance)),
                     as.integer(rowSums(sim$abundance)), info = info)
    expect_false(anyNA(last$phenotype), info = info)
    expect_identical(sum(last$natal_site != last$site) > 0, TRUE, info = info)
  }
  run <- function(control, evolution, traits = cs$traits, ...) {
    set.seed(21)
    simulate_individuals(cs$ls, traits, cs$initial, dispersal = 0.1, n_steps = 8,
                         record_steps = c(4, 7, 8), evolution = evolution, control = control,
                         stage_kernels = kernels, ...)
  }
  quant <- evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.3)
  loci <- evolution_control(env_var = 2, loci = list(n = 10, effect = 5, mutation = 1e-3))
  kappa <- matrix(0.3, m, 8)
  for (recruitment in c("lottery", "viability", "soft_viability")) {
    for (plasticity in c("developmental", "labile", "natal")) {
      sim <- run(stages(microsites = c(rep(20, 4), rep(30, 5)), recruitment = recruitment,
                        plasticity = plasticity, fecundity_draw = "fixed"),
                 quant, canalization = kappa)
      consistent(sim, paste(recruitment, plasticity))
      expect_true(all(rowSums(sim$abundance) <= c(rep(20, 4), rep(30, 5))))
    }
    sim <- run(stages(microsites = 25, recruitment = recruitment, inheritance = "clonal"),
               loci)
    consistent(sim, paste(recruitment, "loci"))
    expect_identical(dim(sim$evolution$allele_frequency), c(9L, 2L, 10L))
  }
  # the credited recruits of a snapshot are the individuals of the next step
  expect_identical(sum(sim$individuals[[2]]$recruits), nrow(sim$individuals[[3]]))
  # several traits
  niche <- list(axis1 = cs$traits,
                axis2 = data.frame(optimum = c(0, 1), sigma = 3, r_max = 1,
                                   row.names = c("sp1", "sp2")))
  env <- data.frame(axis1 = cs$ls$env, axis2 = rep(c(0, 1, 2), 3))
  for (recruitment in c("lottery", "soft_viability")) {
    sim <- run(stages(microsites = 25, recruitment = recruitment),
               evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2), env_var = 1),
               traits = niche, env = env)
    expect_identical(unname(apply(sim$history, 3, sum)),
                     vapply(sim$individuals, nrow, 1L, USE.NAMES = FALSE))
    expect_true(all(sim$demography[, "recruit_deaths"] > 0))
  }
})

test_that("`pool_from` closes the sites to the adults and offspring of the kernels", {
  ls <- landscape_matrix(matrix(1, 3, 3), env = c(40, 40, 60))
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 40), sigma = 50, r_max = 3, row.names = sp)
  initial <- cbind(sp1 = c(50L, 0L, 0L), sp2 = c(0L, 50L, 0L))
  never <- 1000
  pool_from <- cbind(sp1 = c(1, never, 6), sp2 = c(never, 1, 12))
  even <- matrix(1 / 3, 3, 3)
  for (kernels in list(list(adult = even), list(offspring = even),
                       list(adult = even, offspring = even))) {
    set.seed(61)
    sim <- simulate_individuals(
      ls, traits, initial, dispersal = 0, n_steps = 30, record_steps = c(5, 11, 30),
      control = individual_control(selection = "fecundity", microsites = 50,
                                   inheritance = "clonal"),
      pool_from = pool_from, stage_kernels = kernels)
    h <- sim$history
    info <- toString(names(kernels))
    expect_true(all(h[3, , 1] == 0), info = info)
    expect_gt(h[3, "sp1", 2], 0)
    expect_identical(h[3, "sp2", 2], 0L, info = info)
    expect_gt(h[3, "sp2", 3], 0)
    expect_true(all(h[2, "sp1", ] == 0) && all(h[1, "sp2", ] == 0), info = info)
    # those drawn to a closed site stay: none moves before the third site opens
    expect_identical(unname(sim$demography[1, "immigrants"]), 0, info = info)
    if (!is.null(kernels$adult)) {
      expect_identical(unname(sim$demography[1, "adults_moved"]), 0, info = info)
      expect_gt(sim$demography[3, "adults_moved"], 0)
    }
  }
})
