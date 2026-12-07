# simulate_individuals() with a selection width (`omega_scale`), an environmental variance
# (`env_var_scale`) and microsites that depend on the site and step: the defaults and the
# neutral values against the run without them, bit for bit (S0), the fitness and the
# deviations against their exact expressions, the checks of the inputs and, on survival,
# the removal of the residents in excess when the microsites of a site fall. The
# statistical validation (S1 to S3, with the tolerances fixed before implementing) is in
# data-raw/validation_site_scales.R.

# two species on a 3 x 3 torus, each in its kind of site; a second axis for several traits
sc_case <- function(n = 20) {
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
sc_steps <- 12
# the controls of the two life cycles and of the two kinds of recruitment, by microsites
sc_modes <- list(
  survival = function(microsites = 30, ...) {
    individual_control(microsites = microsites, capacity = 24, microsite_sd = 1, ...)
  },
  lottery = function(microsites = 30, ...) {
    individual_control(selection = "fecundity", microsites = microsites, ...)
  },
  viability = function(microsites = 30, ...) {
    individual_control(selection = "fecundity", recruitment = "viability",
                       microsites = microsites, ...)
  })
sc_run <- function(cs, control, traits = cs$traits, env = NULL, seed = 7,
                   ev = evolution_control(genetic_var = 4, env_var = 2), ...) {
  set.seed(seed)
  simulate_individuals(cs$ls, traits, cs$initial, dispersal = 0.1, n_steps = sc_steps,
                       record_steps = c(6, 12), env = env, evolution = ev,
                       control = control, ...)
}
# a run without the settings that differ between two ways of asking for the same thing
sc_strip <- function(sim, drop = NULL) {
  sim <- unclass(sim)
  sim[setdiff(names(sim), c("control", "microsites", "omega_scale", "env_var_scale", drop))]
}
sc_ev2 <- evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                            env_var = matrix(c(2, -0.5, -0.5, 1), 2))

test_that("S0: factors of 1 and the same microsites in every form give the run without them", {
  cs <- sc_case()
  ones <- matrix(1, 9, sc_steps)
  for (mode in names(sc_modes)) {
    ctl <- sc_modes[[mode]]
    base <- sc_run(cs, ctl(snapshots = TRUE))
    expect_null(base$omega_scale, info = mode)
    expect_null(base$env_var_scale, info = mode)
    expect_identical(sc_strip(sc_run(cs, ctl(snapshots = TRUE), omega_scale = ones)),
                     sc_strip(base), info = mode)
    expect_identical(sc_strip(sc_run(cs, ctl(snapshots = TRUE), env_var_scale = ones)),
                     sc_strip(base), info = mode)
    expect_identical(sc_strip(sc_run(cs, ctl(rep(30, 9), snapshots = TRUE))),
                     sc_strip(base), info = mode)
    expect_identical(sc_strip(sc_run(cs, ctl(matrix(30, 9, sc_steps), snapshots = TRUE))),
                     sc_strip(base), info = mode)
    # several traits: one matrix for every axis, and a list with one per axis
    base2 <- sc_run(cs, ctl(), cs$niche, cs$env, ev = sc_ev2)
    for (om in list(ones, list(axis2 = ones, axis1 = ones), array(1, c(9, sc_steps, 2)))) {
      expect_identical(sc_strip(sc_run(cs, ctl(), cs$niche, cs$env, ev = sc_ev2,
                                       omega_scale = om, env_var_scale = ones)),
                       sc_strip(base2), info = mode)
    }
  }
})

test_that("S0: a constant `omega_scale` gives the run of `sigma` times it in `traits`", {
  cs <- sc_case()
  half <- matrix(0.5, 9, sc_steps)
  narrow <- cs$traits
  narrow$sigma <- cs$traits$sigma * 0.5
  # several traits, with a correlated niche: one factor per axis
  cor <- matrix(c(1, 0.4, 0.4, 1), 2)
  by_axis <- list(axis1 = half, axis2 = matrix(1.5, 9, sc_steps))
  narrow2 <- cs$niche
  narrow2$axis1$sigma <- cs$niche$axis1$sigma * 0.5
  narrow2$axis2$sigma <- cs$niche$axis2$sigma * 1.5
  for (mode in names(sc_modes)) {
    ctl <- sc_modes[[mode]]
    scaled <- sc_run(cs, ctl(), omega_scale = half)
    expect_identical(scaled$omega_scale, half, info = mode)
    expect_identical(sc_strip(scaled, "traits"), sc_strip(sc_run(cs, ctl(), narrow), "traits"),
                     info = mode)
    expect_false(identical(sc_strip(scaled), sc_strip(sc_run(cs, ctl()))), info = mode)
    for (with_cor in c(FALSE, TRUE)) {
      wide <- if (with_cor) niche_correlation(cs$niche, cor) else cs$niche
      thin <- if (with_cor) niche_correlation(narrow2, cor) else narrow2
      expect_identical(
        sc_strip(sc_run(cs, ctl(), wide, cs$env, ev = sc_ev2, omega_scale = by_axis), "traits"),
        sc_strip(sc_run(cs, ctl(), thin, cs$env, ev = sc_ev2), "traits"),
        info = paste(mode, with_cor))
    }
  }
})

test_that("`omega_scale` multiplies the width of the site, axis by axis", {
  cs <- sc_case()
  s <- c(0.5, 1, 2, 0.5, 1, 2, 3, 3, 0.25)
  patch <- c(1:9, 9:1)
  z <- seq(30, 70, length.out = 18)
  e <- cs$ls$env[patch]
  niche <- individuals_niche(cs$ls, cs$traits, NULL, NULL, 5, FALSE)
  gen <- individuals_genetics(evolution_control(genetic_var = 1), sc_modes$lottery(),
                              niche$traits, niche)
  for (j in 1:2) {
    expect_equal(gen$fit(z, e, rep(j, 18), s, patch),
                 exp(-(z - e)^2 / (2 * (20 * s[patch])^2)))
  }
  # several traits: each axis has its factor, and an axis without selection stays so
  flat <- cs$niche
  flat$axis2$sigma <- Inf
  s2 <- cbind(s, rev(s))
  z2 <- cbind(z, seq(-2, 3, length.out = 18))
  e2 <- as.matrix(cs$env)[patch, ]
  for (tr in list(cs$niche, flat)) {
    niche <- individuals_niche(cs$ls, tr, cs$env, NULL, 5, TRUE)
    gen <- individuals_genetics(evolution_control(genetic_var = diag(2)), sc_modes$lottery(),
                                niche$traits, niche)
    for (j in 1:2) {
      d2 <- (z2 - e2)^2 / (2 * (cbind(20 * s2[patch, 1], tr$axis2$sigma[j] * s2[patch, 2]))^2)
      expect_equal(gen$fit(z2, e2, rep(j, 18), s2, patch), exp(-rowSums(d2)))
    }
  }
  expect_identical(individuals_row_groups(cbind(c(1, 2, 1, 2, 1), c(3, 3, 3, 4, 3))),
                   c(1L, 2L, 1L, 3L, 1L))
})

test_that("`omega_scale` in time: a narrow width from a step on lowers the variance", {
  ls <- landscape_implicit(2)
  ls$env <- c(0, 0)
  traits <- data.frame(optimum = 0, sigma = 3, r_max = 5, row.names = "sp1")
  initial <- matrix(400, 2, 1, dimnames = list(NULL, "sp1"))
  # site 1 keeps its width; site 2 has a tenth of it from step 4 on
  om <- cbind(matrix(1, 2, 3), matrix(c(1, 0.1), 2, 5))
  set.seed(3)
  sim <- simulate_individuals(
    ls, traits, initial, dispersal = 0, n_steps = 8, record_steps = c(3, 8),
    evolution = evolution_control(genetic_var = 1, env_var = 1), omega_scale = om,
    control = individual_control(selection = "fecundity", recruitment = "viability",
                                 microsites = 400, snapshots = TRUE))
  v <- vapply(sim$individuals, function(d) tapply(d$phenotype, d$site, stats::var),
              numeric(2))
  expect_gt(v["site2", "step3"], 1.2)
  expect_gt(v["site1", "step8"], 1.2)
  expect_lt(v["site2", "step8"], 0.3)
})

test_that("`omega_scale` in time on survival: the survival follows the width of each step", {
  ls <- landscape_implicit(2)
  ls$env <- c(0, 0)
  traits <- data.frame(optimum = 0, sigma = 3, r_max = 5, row.names = "sp1")
  initial <- matrix(300, 2, 1, dimnames = list(NULL, "sp1"))
  # site 2 has a tenth of the width from step 6 on: survival culls the extreme phenotypes
  om <- cbind(matrix(1, 2, 5), matrix(c(1, 0.1), 2, 15))
  run <- function(omega_scale) {
    set.seed(4)
    simulate_individuals(
      ls, traits, initial, dispersal = 0, n_steps = 20, record_steps = c(5, 20),
      evolution = evolution_control(genetic_var = 1, env_var = 1), omega_scale = omega_scale,
      control = individual_control(microsites = 400, capacity = 300, mortality = 0.3,
                                   snapshots = TRUE))
  }
  sim <- run(om)
  v <- vapply(sim$individuals, function(d) tapply(d$phenotype, d$site, stats::var),
              numeric(2))
  expect_gt(v["site2", "step5"], 1.2)
  expect_gt(v["site1", "step20"], 1.2)
  expect_lt(v["site2", "step20"], 0.3)
})

test_that("`env_var_scale` multiplies the deviations and leaves the breeding values", {
  cs <- sc_case()
  s <- c(0.5, 1, 1.5, 2, 0.5, 1, 1.5, 2, 3)
  # the factors change at step 7: the individuals keep the deviation of their settlement
  ev_scale <- cbind(matrix(s, 9, 6), matrix(rev(s), 9, 6))
  flat <- cs$traits
  flat$sigma <- Inf
  flat2 <- cs$niche
  flat2$axis1$sigma <- flat2$axis2$sigma <- Inf
  for (mode in names(sc_modes)) {
    ctl <- sc_modes[[mode]]
    base <- sc_run(cs, ctl(snapshots = TRUE), flat)
    scaled <- sc_run(cs, ctl(snapshots = TRUE), flat, env_var_scale = ev_scale)
    expect_identical(scaled$env_var_scale, ev_scale, info = mode)
    for (at in c("step6", "step12")) {
      b <- base$individuals[[at]]
      d <- scaled$individuals[[at]]
      # the same draws: the same individuals, with the same breeding values
      expect_identical(d[c("id", "site", "species", "breeding_value")],
                       b[c("id", "site", "species", "breeding_value")], info = mode)
      if (mode != "survival") {
        # generations do not overlap: every individual settled at the step of the snapshot
        f <- ev_scale[, if (at == "step6") 6 else 12][match(d$site, paste0("site", 1:9))]
        expect_equal(d$phenotype - d$breeding_value, f * (b$phenotype - b$breeding_value),
                     info = mode)
      }
    }
    # on survival the founders that are left keep the deviation of step 1
    if (mode == "survival") {
      b <- base$individuals$step6
      d <- scaled$individuals$step6
      old <- which(b$id <= sum(cs$initial))
      expect_gt(length(old), 20)
      expect_equal((d$phenotype - d$breeding_value)[old],
                   (s[match(d$site, paste0("site", 1:9))] *
                      (b$phenotype - b$breeding_value))[old])
    }
    # several traits: the whole deviation is multiplied
    base2 <- sc_run(cs, ctl(snapshots = TRUE), flat2, cs$env, ev = sc_ev2)
    scaled2 <- sc_run(cs, ctl(snapshots = TRUE), flat2, cs$env, ev = sc_ev2,
                      env_var_scale = matrix(s, 9, sc_steps))
    b <- base2$individuals$step12
    d <- scaled2$individuals$step12
    f <- s[match(d$site, paste0("site", 1:9))]
    for (axis in c("axis1", "axis2")) {
      a <- paste0("breeding_value_", axis)
      p <- paste0("phenotype_", axis)
      expect_identical(d[[a]], b[[a]], info = mode)
      expect_equal(d[[p]] - d[[a]], f * (b[[p]] - b[[a]]), info = mode)
    }
  }
})

test_that("microsites per site and in time limit the recruits of the lottery", {
  cs <- sc_case(n = 5)
  flat <- cs$traits
  flat$sigma <- Inf
  per_site <- c(5, 10, 15, 20, 25, 30, 35, 40, 45)
  in_time <- cbind(matrix(per_site, 9, 6), matrix(rev(per_site), 9, 6))
  for (mode in c("lottery", "viability")) {
    ctl <- sc_modes[[mode]]
    sim <- sc_run(cs, ctl(per_site), flat)
    expect_identical(sim$microsites, as.integer(per_site))
    # five offspring per adult and no selection: every site is full
    expect_identical(unname(rowSums(sim$history[, , "step6"])), per_site)
    expect_identical(unname(rowSums(sim$abundance)), per_site)
    sim <- sc_run(cs, ctl(in_time), flat)
    expect_identical(dim(sim$microsites), c(9L, 12L))
    expect_identical(unname(rowSums(sim$history[, , "step6"])), per_site)
    expect_identical(unname(rowSums(sim$abundance)), rev(per_site))
  }
  expect_output(print(individual_control(microsites = per_site)), "5 to 45 microsites")
  expect_output(print(individual_control(microsites = 60)), "| 60 microsites")
})

test_that("on survival, residents in excess of the microsites are removed at random", {
  ls <- landscape_implicit(4)
  ls$env <- rep(0, 4)
  traits <- data.frame(optimum = 0, sigma = Inf, r_max = 1, row.names = "sp1")
  initial <- matrix(c(30, 30, 30, 1), 4, 1, dimnames = list(NULL, "sp1"))
  # sites 1 and 4 fall to 10 microsites at step 4 and return to 30 at step 8; site 3 has 40
  # from step 6. Without mortality or selection, the only deaths are the residents removed
  microsites <- matrix(30, 4, 12)
  microsites[c(1, 4), 4:7] <- 10
  microsites[3, 6:12] <- 40
  run <- function(microsite_sd = 0, snapshots = FALSE) {
    set.seed(11)
    simulate_individuals(
      ls, traits, initial, dispersal = 0, n_steps = 12, record_steps = 1:12,
      evolution = evolution_control(genetic_var = 1, env_var = 1),
      control = individual_control(microsites = microsites, capacity = Inf, birth = 1,
                                   mortality = 0, microsite_sd = microsite_sd,
                                   snapshots = snapshots))
  }
  sim <- run()
  n <- sim$history[, 1, ]
  # no site ever holds more individuals than its microsites
  expect_true(all(n <= microsites))
  expect_identical(unname(n[, "step3"]), c(30L, 30L, 30L, 8L))
  expect_identical(unname(n[, "step4"]), c(10L, 30L, 30L, 10L))
  # the 20 residents in excess in site 1 are the deaths of step 4; site 4, with 8, loses none
  expect_identical(unname(sim$demography[, "deaths"]), c(0, 0, 0, 20, rep(0, 8)))
  # the sites fill again when their microsites return, and site 3 takes its new ones
  expect_identical(unname(n[, "step12"]), c(30L, 30L, 40L, 30L))
  expect_identical(unname(n[3, c("step5", "step6")]), c(30L, 40L))
  # with an environment of the microsites and snapshots: the removed did not survive, and
  # they are a random sample of the residents
  sim <- run(microsite_sd = 1, snapshots = TRUE)
  expect_true(all(sim$history[, 1, ] <= microsites))
  before <- sim$individuals$step3
  at_one <- before$site == "site1"
  expect_identical(sum(!before$survived[at_one]), 20L)
  expect_true(all(before$survived[!at_one]))
  expect_true(all(sim$individuals$step4$id[sim$individuals$step4$site == "site1"] %in%
                    before$id[at_one & before$survived]))
  # the same number per site at every step is no change: no draws are added
  set.seed(11)
  steady <- simulate_individuals(
    ls, traits, initial, dispersal = 0.1, n_steps = 12, record_steps = 12,
    control = individual_control(microsites = c(30, 30, 30, 30), mortality = 0.3))
  set.seed(11)
  one <- simulate_individuals(
    ls, traits, initial, dispersal = 0.1, n_steps = 12, record_steps = 12,
    control = individual_control(microsites = 30, mortality = 0.3))
  expect_identical(sc_strip(steady), sc_strip(one))
})

test_that("individuals_resize() removes the excess and keeps the microsites of each site", {
  slot_patch <- rep(1:3, c(6, 6, 4))
  sp <- c(1, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0, 0)
  active <- c(rep(TRUE, 6), rep(TRUE, 6), TRUE, TRUE, FALSE, FALSE)
  set.seed(2)
  out <- individuals_resize(as.integer(sp), active, slot_patch, cap = c(6L, 6L, 2L),
                            cap_new = c(3L, 2L, 4L), m = 3L)
  expect_identical(out$removed, 2L)
  expect_identical(as.vector(tapply(out$sp > 0L, slot_patch, sum)), c(3L, 1L, 2L))
  expect_identical(as.vector(tapply(out$active, slot_patch, sum)), c(3L, 2L, 4L))
  # every resident is in a microsite
  expect_true(all(out$active[out$sp > 0L]))
})

test_that("the factors of the sites and the microsites are checked", {
  cs <- sc_case()
  ones <- matrix(1, 9, sc_steps)
  run <- function(..., traits = cs$traits, env = NULL, control = sc_modes$lottery()) {
    simulate_individuals(cs$ls, traits, cs$initial, n_steps = sc_steps, env = env,
                         control = control, ...)
  }
  for (name in c("omega_scale", "env_var_scale")) {
    bad <- function(x) do.call(run, stats::setNames(list(x), name))
    expect_error(bad(matrix(1, 8, sc_steps)), paste0("`", name, "` needs numeric matrices"))
    expect_error(bad(matrix(1, 9, sc_steps - 1)), "at least `n_steps`")
    expect_error(bad(matrix("a", 9, sc_steps)), "needs numeric matrices")
    expect_error(bad(replace(ones, 3, NA)), "finite factors greater than 0")
    expect_error(bad(replace(ones, 3, -1)), "finite factors greater than 0")
    expect_error(bad(replace(ones, 3, 0)), "finite factors greater than 0")
    expect_error(bad(replace(ones, 3, Inf)), "finite factors greater than 0")
  }
  expect_error(run(omega_scale = 2), "`omega_scale` must be `NULL`, a matrix")
  expect_error(run(env_var_scale = 2), "needs numeric matrices")
  expect_error(run(env_var_scale = list(ones)), "needs numeric matrices")
  expect_error(run(omega_scale = list(ones, ones)), "one such matrix per axis")
  # one axis: a list of one matrix is taken as that matrix
  expect_s3_class(run(omega_scale = list(ones)), "mc_sim")
  several <- function(om) run(omega_scale = om, traits = cs$niche, env = cs$env)
  expect_error(several(list(ones, ones)), "named with the axes of the niche: axis1, axis2")
  expect_error(several(list(axis1 = ones, other = ones)), "named with the axes")
  expect_error(several(list(axis1 = ones)), "one such matrix per axis")
  expect_error(several(list(axis1 = ones, axis2 = ones[-1, ])), "needs numeric matrices")
  expect_error(several(array(1, c(9, sc_steps, 3))), "one such matrix per axis")
  expect_error(several(array(1, c(9, sc_steps, 2), list(NULL, NULL, c("a", "b")))),
               "named with the axes")
  # microsites: whole numbers of 1 or more, one, one per site or sites x steps
  expect_error(individual_control(microsites = c(10, 0)), "whole numbers of 1 or more")
  expect_error(individual_control(microsites = c(10, 2.5)), "whole numbers of 1 or more")
  expect_error(individual_control(microsites = c(10, NA)), "whole numbers of 1 or more")
  expect_error(individual_control(microsites = matrix(c(5, -1), 1)), "whole numbers")
  expect_error(individual_control(microsites = "many"), "whole numbers of 1 or more")
  expect_error(individual_control(microsites = array(5, c(2, 2, 2))), "a matrix of sites x")
  for (mode in names(sc_modes)) {
    ctl <- sc_modes[[mode]]
    expect_error(run(control = ctl(rep(30, 8))), "one value, one per site \\(9\\)")
    expect_error(run(control = ctl(matrix(30, 8, sc_steps))), "one row per site \\(9\\)")
    expect_error(run(control = ctl(matrix(30, 9, sc_steps - 1))), "at least `n_steps`")
    # `initial` against the microsites of the first step
    expect_error(run(control = ctl(replace(rep(30, 9), 2, 19))),
                 "more individuals in a site than its `microsites` \\(site2: 19 at step 1\\)")
    later <- matrix(30, 9, sc_steps)
    later[2, 1] <- 19
    expect_error(run(control = ctl(later)), "site2: 19 at step 1")
    later[2, ] <- c(20, rep(5, sc_steps - 1))
    expect_s3_class(run(control = ctl(later)), "mc_sim")
    expect_error(run(control = ctl(10)), "than its `microsites` \\(10\\)")
  }
  # the rows of the genotypes: the most microsites of each site over the run
  big <- matrix(30, 9, sc_steps)
  big[1, 5] <- 2e8
  expect_error(run(control = sc_modes$survival(big),
                   evolution = evolution_control(loci = list(n = 10, effect = 5, mutation = 0))),
               "too many microsites")
})
