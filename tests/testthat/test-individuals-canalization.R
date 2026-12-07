# simulate_individuals() with canalizing plasticity (`canalization`, #231): the default and a
# matrix of zeros against the run without it, bit for bit (K0), the phenotype against its
# exact expression in the three cycles and with the three timings of `plasticity` (K1), the
# phenotype that selection sees, and the checks of the input. The fixtures of the engine
# before it (v0, pre-natal) are compared in test-individuals-mv.R and
# test-individuals-natal.R. The statistical validation (K2 and K3, with the tolerances fixed
# before implementing) is in data-raw/validation_canalization.R.

cz_modes <- list(
  survival = function(n = 30, ...) {
    individual_control(microsites = 2 * n, capacity = 1.5 * n, snapshots = TRUE, ...)
  },
  lottery = function(n = 30, ...) {
    individual_control(selection = "fecundity", microsites = n, snapshots = TRUE, ...)
  },
  viability = function(n = 30, ...) {
    individual_control(selection = "fecundity", recruitment = "viability", microsites = n,
                       snapshots = TRUE, ...)
  })
cz_steps <- 8
# two species on a 3 x 3 torus with selection, one or two traits
cz_torus <- function(mode, two = FALSE, seed = 11, ...) {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * 20, sp2 = (ls$env == 60) * 20)
  set.seed(seed)
  if (!two) {
    return(simulate_individuals(
      ls, traits, initial, dispersal = 0.1, n_steps = cz_steps, record_steps = c(4, 8),
      evolution = evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.3),
      control = cz_modes[[mode]](), ...))
  }
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  simulate_individuals(
    ls, list(axis1 = traits, axis2 = axis2), initial, dispersal = 0.1, n_steps = cz_steps,
    record_steps = c(4, 8), env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)),
    evolution = evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                                  env_var = matrix(c(2, -0.5, -0.5, 1), 2),
                                  plasticity = c(0.3, 0.1)),
    control = cz_modes[[mode]](), ...)
}
# without what only a run with `canalization` has: the matrix itself and the offset and
# share of the variance of each population in `evolution` (test-canalization-means.R)
cz_strip <- function(sim) {
  sim <- unclass(sim)
  sim$evolution <- sim$evolution[!startsWith(names(sim$evolution), "canalized")]
  sim[setdiff(names(sim), "canalization")]
}
# isolated or connected demes without selection or variance: every breeding value is the
# optimum, so that the phenotype is known exactly from the site and step of development
cz_flat <- function(mode, plasticity, dispersal, kappa, env_time, seed = 3, b = 0.5) {
  m <- nrow(env_time)
  ls <- landscape_implicit(m)
  ls$env <- env_time[, 1]
  traits <- data.frame(optimum = 1, sigma = Inf, r_max = 3, row.names = "sp1")
  set.seed(seed)
  simulate_individuals(
    ls, traits, matrix(20, m, 1, dimnames = list(NULL, "sp1")), dispersal = dispersal,
    n_steps = ncol(env_time), record_steps = seq_len(ncol(env_time)), env_time = env_time,
    evolution = evolution_control(genetic_var = 0, plasticity = b),
    control = cz_modes[[mode]](20, plasticity = plasticity), canalization = kappa)
}

test_that("K0: NULL and zeros give the run without canalization, bit for bit", {
  zeros <- matrix(0, 9, cz_steps)
  for (mode in names(cz_modes)) {
    base <- cz_torus(mode)
    expect_null(base$canalization, info = mode)
    expect_identical(cz_strip(cz_torus(mode, canalization = NULL)), cz_strip(base), info = mode)
    with_zeros <- cz_torus(mode, canalization = zeros)
    expect_identical(with_zeros$canalization, zeros, info = mode)
    expect_identical(cz_strip(with_zeros), cz_strip(base), info = mode)
    base2 <- cz_torus(mode, two = TRUE)
    for (kappa in list(zeros, list(axis2 = zeros, axis1 = zeros),
                       array(0, c(9, cz_steps, 2)))) {
      expect_identical(cz_strip(cz_torus(mode, two = TRUE, canalization = kappa)),
                       cz_strip(base2), info = mode)
    }
    # and a canalization that is not zero changes the run
    expect_false(identical(cz_strip(cz_torus(mode, canalization = zeros + 0.5)),
                           cz_strip(base)), info = mode)
  }
})

test_that("K1: without selection, z = theta + (1 - kappa) (z0 - theta), same breeding values", {
  env <- c(-2, 0, 2, 4)
  kappa <- c(0, 0.2, 0.5, 0.8)
  ls <- landscape_implicit(4)
  ls$env <- env
  traits <- data.frame(optimum = 0, sigma = Inf, r_max = 5, row.names = "sp1")
  run <- function(mode, ...) {
    set.seed(21)
    simulate_individuals(
      ls, traits, matrix(60, 4, 1, dimnames = list(NULL, "sp1")), dispersal = 0,
      n_steps = 6, record_steps = 1:6,
      evolution = evolution_control(genetic_var = 1, env_var = 1, plasticity = 0.5),
      control = cz_modes[[mode]](60), ...)
  }
  for (mode in names(cz_modes)) {
    plain <- run(mode)
    canalized <- run(mode, canalization = matrix(kappa, 4, 6))
    for (step in names(plain$individuals)) {
      z0 <- plain$individuals[[step]]
      z1 <- canalized$individuals[[step]]
      site <- match(z1$site, rownames(plain$abundance))
      expect_identical(z1$breeding_value, z0$breeding_value, info = paste(mode, step))
      expect_identical(z1$plastic, z0$plastic, info = paste(mode, step))
      expect_equal(z1$phenotype, env[site] + (1 - kappa[site]) * (z0$phenotype - env[site]),
                   tolerance = 1e-12, info = paste(mode, step))
    }
    # the mean phenotype of the populations at the end is the canalized one
    last <- canalized$individuals[[6]]
    expect_equal(unname(canalized$evolution$phenotype[, "sp1"]),
                 as.vector(tapply(last$phenotype, last$site, mean)), info = mode)
    expect_identical(canalized$evolution$genetic, plain$evolution$genetic, info = mode)
  }
})

test_that("K1 with two traits: each axis has its kappa and its target", {
  env <- cbind(axis1 = c(-2, 0, 2), axis2 = c(5, 5, 8))
  k1 <- matrix(c(0, 0.3, 0.6), 3, 4)
  k2 <- matrix(c(0.9, 0.5, 0), 3, 4)
  ls <- landscape_implicit(3)
  sp <- data.frame(optimum = 0, sigma = Inf, r_max = 5, row.names = "sp1")
  run <- function(mode, ...) {
    set.seed(22)
    simulate_individuals(
      ls, list(axis1 = sp, axis2 = sp), matrix(40, 3, 1, dimnames = list(NULL, "sp1")),
      dispersal = 0, n_steps = 4, record_steps = 4, env = as.data.frame(env),
      evolution = evolution_control(genetic_var = diag(2), env_var = diag(2),
                                    plasticity = c(0.5, 0.2)),
      control = cz_modes[[mode]](40), ...)
  }
  for (mode in names(cz_modes)) {
    z0 <- run(mode)$individuals[[1]]
    site <- match(z0$site, paste0("site", 1:3))
    expected1 <- env[site, 1] + (1 - k1[site, 1]) * (z0$phenotype_axis1 - env[site, 1])
    expected2 <- env[site, 2] + (1 - k2[site, 1]) * (z0$phenotype_axis2 - env[site, 2])
    for (kappa in list(list(axis2 = k2, axis1 = k1), array(c(k1, k2), c(3, 4, 2)))) {
      z1 <- run(mode, canalization = kappa)$individuals[[1]]
      expect_identical(z1$breeding_value_axis1, z0$breeding_value_axis1, info = mode)
      expect_identical(z1$breeding_value_axis2, z0$breeding_value_axis2, info = mode)
      expect_equal(z1$phenotype_axis1, unname(expected1), tolerance = 1e-12, info = mode)
      expect_equal(z1$phenotype_axis2, unname(expected2), tolerance = 1e-12, info = mode)
    }
    # one matrix: the same kappa on every axis
    z1 <- run(mode, canalization = k1)$individuals[[1]]
    expect_equal(z1$phenotype_axis2,
                 unname(env[site, 2] + (1 - k1[site, 1]) * (z0$phenotype_axis2 - env[site, 2])),
                 tolerance = 1e-12, info = mode)
  }
})

test_that("theta and kappa are those of the site and step of development", {
  steps <- 8
  # an environment and a canalization that change in time, by site
  env_time <- c(0, 2, 4) + matrix(c(0, 0, 0, 1, 1, 1, 3, 3), 3, steps, byrow = TRUE)
  kappa <- outer(c(0.1, 0.4, 0.7), seq_len(steps), function(k, t) k + 0.02 * t)
  ref <- mean(env_time[, 1])
  b <- 0.5
  sites <- paste0("site", 1:3)
  # the phenotype of an individual with the breeding value 1 that developed in the site
  # `where` at the step `when`
  expected <- function(where, when) {
    at <- cbind(where, when)
    (1 - kappa[at]) * (1 + b * (env_time[at] - ref)) + kappa[at] * env_time[at]
  }
  # with selection on fecundity the individuals of a snapshot developed at its step: in
  # their site or, with natal plasticity, in that of their mother
  for (mode in c("lottery", "viability")) {
    for (plasticity in c("developmental", "labile", "natal")) {
      sim <- cz_flat(mode, plasticity, 0.3, kappa, env_time)
      expect_gt(sum(sim$demography[, "immigrants"]), 0)
      for (step in seq_len(steps)) {
        ind <- sim$individuals[[step]]
        where <- match(if (plasticity == "natal") ind$natal_site else ind$site, sites)
        expect_equal(ind$phenotype, expected(where, step), tolerance = 1e-12,
                     info = paste(mode, plasticity, step))
      }
    }
  }
  # with selection on survival the individuals of a snapshot settled at several steps
  born <- function(sim) {
    ids <- lapply(sim$individuals, function(ind) ind$id)
    first <- rep(seq_along(ids), lengths(ids))[!duplicated(unlist(ids))]
    stats::setNames(first, unique(unlist(ids)))
  }
  for (plasticity in c("developmental", "labile", "natal")) {
    sim <- cz_flat("survival", plasticity, 0.3, kappa, env_time)
    expect_gt(sum(sim$demography[, "immigrants"]), 0)
    when_born <- born(sim)
    for (step in seq_len(steps)) {
      ind <- sim$individuals[[step]]
      # the founders (60 identifiers) developed at step 1, in their site
      when <- ifelse(ind$id <= 60, 1L, when_born[as.character(ind$id)])
      where <- match(if (plasticity == "natal") ind$natal_site else ind$site, sites)
      if (plasticity == "labile") when <- rep(step, nrow(ind))
      expect_equal(ind$phenotype, unname(expected(where, when)), tolerance = 1e-12,
                   info = paste("survival", plasticity, step))
    }
    expect_gt(sum(sim$individuals[[steps]]$id > 60), 0)
  }
  # without plasticity the timing is the developmental one: residents keep the target and
  # kappa of the step in which they settled
  sim <- cz_flat("survival", "labile", 0, kappa, env_time, b = 0)
  when_born <- born(sim)
  ind <- sim$individuals[[steps]]
  when <- ifelse(ind$id <= 60, 1L, when_born[as.character(ind$id)])
  at <- cbind(match(ind$site, sites), when)
  expect_gt(length(unique(when)), 1)
  expect_equal(ind$phenotype, unname((1 - kappa[at]) + kappa[at] * env_time[at]),
               tolerance = 1e-12)
})

test_that("selection sees the canalized phenotype", {
  # a species far from the optimum of its sites (10 widths): without canalization nobody
  # survives or reproduces; canalized almost to the target, almost everybody does
  ls <- landscape_implicit(2)
  ls$env <- c(10, 10)
  traits <- data.frame(optimum = 0, sigma = 1, r_max = 3, row.names = "sp1")
  run <- function(mode, ...) {
    set.seed(31)
    simulate_individuals(
      ls, traits, matrix(50, 2, 1, dimnames = list(NULL, "sp1")), dispersal = 0, n_steps = 2,
      record_steps = 1:2, evolution = evolution_control(genetic_var = 0.01, env_var = 0.01),
      control = cz_modes[[mode]](50), ...)
  }
  strong <- matrix(0.999, 2, 2)
  for (mode in names(cz_modes)) {
    expect_identical(sum(run(mode)$abundance), 0L, info = mode)
    expect_gt(sum(run(mode, canalization = strong)$abundance), 80)
  }
  # stabilizing selection around the target removes less when the variance is canalized:
  # with viability, the offspring that survive are a larger share
  ls$env <- c(0, 0)
  share <- function(...) {
    set.seed(32)
    sim <- simulate_individuals(
      ls, traits, matrix(300, 2, 1, dimnames = list(NULL, "sp1")), dispersal = 0, n_steps = 1,
      record_steps = 1, evolution = evolution_control(genetic_var = 2, env_var = 2),
      control = cz_modes$viability(300), ...)
    ind <- sim$individuals[[1]]
    c(var = stats::var(ind$phenotype), var_a = stats::var(ind$breeding_value))
  }
  plain <- share()
  buffered <- share(canalization = matrix(0.8, 2, 1))
  # survivors: P w^2 / (P + w^2) with P = 4 against (0.2)^2 4 = 0.16 before selection
  expect_lt(buffered[["var"]], 0.25)
  expect_gt(plain[["var"]], 0.5)
  # and selection removes less genetic variance when less of it is expressed
  expect_gt(buffered[["var_a"]], plain[["var_a"]])
})

test_that("canalization that changes in time acts on a labile phenotype at once", {
  # no canalization until step 3, strong from step 4: with labile plasticity the residents
  # are pulled to the target at step 4; developmental residents keep kappa = 0
  env_time <- matrix(c(5, 8), 2, 6)
  kappa <- cbind(matrix(0, 2, 3), matrix(0.9, 2, 3))
  for (plasticity in c("labile", "developmental")) {
    sim <- cz_flat("survival", plasticity, 0, kappa, env_time)
    ind <- sim$individuals[[4]]
    old <- ind[ind$id %in% sim$individuals[[3]]$id, ]
    e <- env_time[match(old$site, c("site1", "site2")), 1]
    u <- 1 + 0.5 * (e - mean(env_time[, 1]))
    expect_gt(nrow(old), 0)
    expect_equal(old$phenotype, if (plasticity == "labile") 0.1 * u + 0.9 * e else u,
                 tolerance = 1e-12, info = plasticity)
  }
})

test_that("canalization runs through the disturbance and extinction of every site", {
  # with selection on fecundity every site loses its recruits at the end of the first
  # generation, so later generations have no offspring
  m <- 2
  ls <- landscape_implicit(m)
  ls$env <- c(5, 8)
  traits <- data.frame(optimum = 1, sigma = Inf, r_max = 3, row.names = "sp1")
  for (mode in c("lottery", "viability")) {
    set.seed(5)
    sim <- simulate_individuals(
      ls, traits, matrix(20, m, 1, dimnames = list(NULL, "sp1")), dispersal = 0,
      n_steps = 3, record_steps = 1:3, disturbance = 1,
      evolution = evolution_control(genetic_var = 0, plasticity = 0.5),
      control = cz_modes[[mode]](20), canalization = matrix(0.5, m, 3))
    expect_identical(nrow(sim$individuals[[3]]), 0L, info = mode)
  }
})

test_that("canalization is checked", {
  run <- function(...) cz_torus("lottery", ...)
  several <- function(...) cz_torus("lottery", two = TRUE, ...)
  half <- matrix(0.5, 9, cz_steps)
  expect_error(run(canalization = replace(half, 3, 1)), "from 0 and less than 1")
  expect_error(run(canalization = replace(half, 3, 1.5)), "from 0 and less than 1")
  expect_error(run(canalization = replace(half, 3, -0.1)), "from 0 and less than 1")
  expect_error(run(canalization = replace(half, 3, NA)), "from 0 and less than 1")
  expect_error(run(canalization = replace(half, 3, NaN)), "from 0 and less than 1")
  expect_error(run(canalization = half[-1, ]), "`canalization` needs numeric matrices")
  expect_error(run(canalization = half[, -1]), "at least `n_steps`")
  expect_error(run(canalization = matrix("a", 9, cz_steps)), "needs numeric matrices")
  expect_error(run(canalization = 0.5), "`canalization` must be `NULL`, a matrix")
  expect_error(run(canalization = list(half, half)), "one such matrix per axis")
  expect_error(several(canalization = list(half, half)),
               "matrices of `canalization` must be named with the axes of the niche")
  expect_error(several(canalization = list(axis1 = half, other = half)), "named with the axes")
  expect_error(several(canalization = list(axis1 = half)), "one such matrix per axis")
  expect_error(several(canalization = array(0.5, c(9, cz_steps, 3))),
               "one such matrix per axis")
  expect_error(several(canalization = array(0.5, c(9, cz_steps, 2),
                                            list(NULL, NULL, c("a", "b")))),
               "named with the axes")
  expect_error(several(canalization = list(axis1 = half, axis2 = replace(half, 1, 1))),
               "from 0 and less than 1")
  # more columns than steps are accepted, as for `env_time`
  expect_s3_class(run(canalization = cbind(half, half)), "mc_sim")
})
