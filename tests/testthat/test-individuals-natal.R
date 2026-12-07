# simulate_individuals() with natal plasticity (`individual_control(plasticity = "natal")`,
# #229): the plastic part of an individual is that of the site (microsite, on survival) of
# its mother at the step of its birth. The existing options against the engine before the
# option, bit for bit (N0); natal against developmental without dispersal (N1); the exact
# carry-over of the plastic part of the natal site with dispersal 1 (N2) and with some
# dispersal (N3 a and c, at a small size). The validation, with the criteria fixed before
# implementing, is in data-raw/validation_natal_plasticity.R.

# two species on a 3 x 3 torus, each in its kind of site; a second axis for several traits
nat_case <- function(n = 20) {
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
# the controls of the two life cycles and of the two kinds of recruitment
nat_modes <- list(
  survival = function(microsites = 30, capacity = 24, ...) {
    individual_control(microsites = microsites, capacity = capacity, snapshots = TRUE, ...)
  },
  lottery = function(microsites = 30, capacity = NULL, ...) {
    individual_control(selection = "fecundity", microsites = microsites, snapshots = TRUE,
                       ...)
  },
  viability = function(microsites = 30, capacity = NULL, ...) {
    individual_control(selection = "fecundity", recruitment = "viability",
                       microsites = microsites, snapshots = TRUE, ...)
  })
# a run without `control`, which holds the setting compared
nat_strip <- function(sim) {
  sim <- unclass(sim)
  sim[setdiff(names(sim), "control")]
}
# two sites with environments 0 and 10 (E0 = 5), one species without variance or selection
nat_pair <- function(mode, plasticity, dispersal, n_steps = 10, n = 20, record = 2:n_steps,
                     seed = 3, ...) {
  ls <- landscape_implicit(2)
  ls$env <- c(0, 10)
  set.seed(seed)
  simulate_individuals(
    ls, data.frame(optimum = 3, sigma = Inf, r_max = 3, row.names = "sp1"),
    matrix(n, 2, 1, dimnames = list(NULL, "sp1")), dispersal = dispersal, n_steps = n_steps,
    record_steps = record,
    evolution = evolution_control(genetic_var = 0, env_var = 0, plasticity = 0.5),
    control = nat_modes[[mode]](microsites = if (mode == "survival") 2 * n else n,
                                capacity = 1.5 * n, plasticity = plasticity), ...)
}

test_that("`plasticity` of individual_control() takes \"natal\" and stops at other values", {
  expect_identical(individual_control()$plasticity, "developmental")
  expect_identical(individual_control(plasticity = "natal")$plasticity, "natal")
  expect_identical(
    individual_control(selection = "fecundity", recruitment = "viability",
                       plasticity = "natal")$plasticity, "natal")
  expect_error(individual_control(plasticity = "maternal"), "should be one of")
  expect_error(individual_control(plasticity = c("natal", "labile")), "length 1")
  expect_error(individual_control(plasticity = 1), "must be")
})

test_that("N0: developmental and labile plasticity give the runs of the engine before natal", {
  old <- readRDS(test_path("fixtures", "individuals_pre_natal.rds"))
  cases <- individuals_pre_natal_cases()
  expect_setequal(names(cases), names(old))
  # the fixture was written on macOS: other platforms (libm) can differ in the last digit of
  # the plastic parts and phenotypes, so the comparison allows 1e-10; the run is the same
  for (case in names(cases)) {
    expect_equal(individuals_v0_strip(cases[[case]]()), old[[case]], tolerance = 1e-10,
                 info = case)
  }
})

test_that("\"natal\" without plasticity in evolution_control() runs as no plasticity", {
  cs <- nat_case()
  for (mode in names(nat_modes)) {
    run <- function(...) {
      set.seed(11)
      simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.2, n_steps = 8,
                           record_steps = c(4, 8),
                           evolution = evolution_control(genetic_var = 4, env_var = 2),
                           control = nat_modes[[mode]](microsite_sd = 1, ...))
    }
    natal <- run(plasticity = "natal")
    expect_identical(nat_strip(natal), nat_strip(run()), info = mode)
    expect_true(all(natal$evolution$plastic == 0, na.rm = TRUE), info = mode)
    expect_null(natal$evolution$plastic_history, info = mode)
  }
})

test_that("N1: without dispersal and microsite deviations, natal is developmental", {
  cs <- nat_case()
  steps <- 10
  drift <- outer(rep(1, 9), seq(0, 5, length.out = steps))
  ev1 <- evolution_control(genetic_var = 4, env_var = 2, plasticity = c(0.4, 0.2))
  ev2 <- evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                           env_var = matrix(c(2, -0.5, -0.5, 1), 2),
                           plasticity = c(0.4, 0.2))
  for (mode in names(nat_modes)) {
    run <- function(plasticity, traits, ev, dispersal = 0, ...) {
      set.seed(21)
      simulate_individuals(cs$ls, traits, cs$initial, dispersal = dispersal,
                           n_steps = steps, record_steps = c(5, 10), evolution = ev,
                           control = nat_modes[[mode]](plasticity = plasticity), ...)
    }
    # one trait
    natal <- run("natal", cs$traits, ev1)
    expect_identical(natal$control$plasticity, "natal", info = mode)
    expect_identical(nat_strip(natal), nat_strip(run("developmental", cs$traits, ev1)),
                     info = mode)
    expect_true(any(natal$evolution$plastic != 0, na.rm = TRUE), info = mode)
    # two traits
    expect_identical(nat_strip(run("natal", cs$niche, ev2, env = cs$env)),
                     nat_strip(run("developmental", cs$niche, ev2, env = cs$env)),
                     info = mode)
    # an environment, a selection width and an environmental variance that change in time
    more <- list(env_time = cs$ls$env + drift,
                 omega_scale = matrix(seq(0.6, 1.4, length.out = 9), 9, steps),
                 env_var_scale = matrix(c(0.5, 1, 2), 9, steps))
    expect_identical(
      nat_strip(do.call(run, c(list("natal", cs$traits, ev1), more))),
      nat_strip(do.call(run, c(list("developmental", cs$traits, ev1), more))), info = mode)
    # with dispersal the two differ, with the same individuals (the same random draws
    # when nothing is selected)
    neutral <- cs$traits
    neutral$sigma <- Inf
    moved_n <- run("natal", neutral, ev1, dispersal = 0.3)
    moved_d <- run("developmental", neutral, ev1, dispersal = 0.3)
    expect_false(identical(nat_strip(moved_n), nat_strip(moved_d)), info = mode)
    columns <- c("id", "site", "species", "breeding_value")
    expect_identical(moved_n$individuals[[2]][columns], moved_d$individuals[[2]][columns],
                     info = mode)
    expect_identical(moved_n$demography, moved_d$demography, info = mode)
  }
})

test_that("N2: with dispersal 1, natal gives the plastic part of the other site", {
  optimum <- 3
  b <- 0.5
  env <- c(site1 = 0, site2 = 10)
  ref <- mean(env)
  other <- c(site1 = "site2", site2 = "site1")
  for (mode in names(nat_modes)) {
    natal <- nat_pair(mode, "natal", 1)
    developmental <- nat_pair(mode, "developmental", 1)
    expect_length(natal$individuals, 9)
    for (snapshot in names(natal$individuals)) {
      for (kind in c("natal", "developmental")) {
        ind <- if (kind == "natal") natal$individuals[[snapshot]] else {
          developmental$individuals[[snapshot]]
        }
        # on survival, the founders (the first 40 identifiers) keep their own plastic part
        ind <- ind[ind$id > 40, ]
        expect_gt(nrow(ind), 0)
        from <- if (kind == "natal") other[ind$site] else ind$site
        expect_identical(ind$phenotype, optimum + b * (unname(env[from]) - ref),
                         info = paste(mode, kind, snapshot))
        expect_identical(ind$plastic, b * (unname(env[from]) - ref),
                         info = paste(mode, kind, snapshot))
      }
    }
    # every recruit was an immigrant
    expect_identical(natal$demography[, "immigrants"], natal$demography[, "recruits"],
                     info = mode)
  }
})

test_that("with an environment in time, natal uses that of the mother at the step of birth", {
  steps <- 6
  env_time <- rbind(seq(0, 5, length.out = steps), seq(10, 20, length.out = steps))
  b <- 0.5
  ref <- mean(env_time[, 1])
  for (mode in c("lottery", "viability")) {
    sim <- nat_pair(mode, "natal", 1, n_steps = steps, env_time = env_time)
    for (step in 2:steps) {
      ind <- sim$individuals[[paste0("step", step)]]
      site <- match(ind$site, c("site1", "site2"))
      expect_identical(ind$plastic, b * (env_time[3 - site, step] - ref),
                       info = paste(mode, step))
    }
  }
  # on survival the individuals of a snapshot were born at several steps: every plastic
  # part of an individual born in the run is that of the other site at one of the steps
  sim <- nat_pair("survival", "natal", 1, n_steps = steps, env_time = env_time)
  for (step in 2:steps) {
    ind <- sim$individuals[[paste0("step", step)]]
    ind <- ind[ind$id > 40, ]
    site <- match(ind$site, c("site1", "site2"))
    possible <- b * (env_time[, seq_len(step), drop = FALSE] - ref)
    ok <- vapply(seq_len(nrow(ind)), function(i) {
      ind$plastic[i] %in% possible[3 - site[i], ]
    }, logical(1))
    expect_true(all(ok), info = paste("survival", step))
    # and some were born at this step, in the environment of this step
    expect_true(any(ind$plastic == possible[cbind(3 - site, step)]), info = step)
  }
})

test_that("with two traits, natal carries the plastic part of the natal site on each axis", {
  ls <- landscape_implicit(2)
  env <- data.frame(axis1 = c(0, 10), axis2 = c(4, -2))
  one <- data.frame(optimum = 3, sigma = Inf, r_max = 3, row.names = "sp1")
  b <- c(0.5, -0.25)
  for (mode in names(nat_modes)) {
    set.seed(5)
    sim <- simulate_individuals(
      ls, list(axis1 = one, axis2 = one), matrix(20, 2, 1, dimnames = list(NULL, "sp1")),
      dispersal = 1, n_steps = 5, record_steps = 2:5, env = env,
      evolution = evolution_control(genetic_var = diag(0, 2), env_var = diag(0, 2),
                                    plasticity = b),
      control = nat_modes[[mode]](microsites = if (mode == "survival") 40 else 20,
                                  capacity = 30, plasticity = "natal"))
    ind <- sim$individuals[["step5"]]
    ind <- ind[ind$id > 40, ]
    from <- 3 - match(ind$site, c("site1", "site2"))
    expect_gt(nrow(ind), 0)
    expect_identical(ind$plastic_axis1, b[1] * (env$axis1[from] - mean(env$axis1)),
                     info = mode)
    expect_identical(ind$plastic_axis2, b[2] * (env$axis2[from] - mean(env$axis2)),
                     info = mode)
  }
})

test_that("N3: the recruits with the plastic part of the other site are the immigrants", {
  b <- 0.5
  part <- c(site1 = b * (0 - 5), site2 = b * (10 - 5))
  for (mode in c("lottery", "viability")) {
    natal <- nat_pair(mode, "natal", 0.3, n_steps = 8, n = 50, record = 1:8)
    developmental <- nat_pair(mode, "developmental", 0.3, n_steps = 8, n = 50, record = 1:8)
    for (step in 2:8) {
      ind <- natal$individuals[[step]]
      expect_true(all(ind$plastic %in% part), info = paste(mode, step))
      expect_identical(sum(ind$plastic != part[ind$site]),
                       as.integer(natal$demography[step, "immigrants"]),
                       info = paste(mode, step))
      own <- developmental$individuals[[step]]
      expect_identical(own$plastic, unname(part[own$site]), info = paste(mode, step))
    }
    expect_gt(sum(natal$demography[, "immigrants"]), 0)
    # the mean plastic part of a site is diluted by its immigrants, and only by them
    last <- natal$individuals[[8]]
    share <- as.vector(tapply(last$plastic != part[last$site], last$site, mean))
    expect_equal(as.vector(natal$evolution$plastic[, 1]),
                 unname((1 - share) * part + share * rev(part)))
  }
})
