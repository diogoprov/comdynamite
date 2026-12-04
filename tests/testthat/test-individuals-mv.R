# simulate_individuals() with an environment that varies in time, plasticity and several
# traits: the defaults against the engine before them (V0), an environment constant in
# `env_time` against none (V1), the phenotypes without variance against the reaction norm
# (V2), and the settings, shapes and readers of the output. The statistical validation
# (V3 to V8) is in data-raw/validation_individuals_mv.R.

# two species, one per kind of site, on a 3 x 3 torus; the environment steps up at step 6
mv_case <- function(n = 20) {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * n, sp2 = (ls$env == 60) * n)
  step_up <- cbind(matrix(ls$env, 9, 5), matrix(ls$env + 10, 9, 7))
  # a second axis that exerts no selection
  axis2 <- data.frame(optimum = c(0, 1), sigma = Inf, r_max = 1, row.names = sp)
  env2 <- c(0, 1, 2, 0, 1, 2, 0, 1, 2)
  list(ls = ls, traits = traits, initial = initial, step_up = step_up,
       niche = list(axis1 = traits, axis2 = axis2),
       env = data.frame(axis1 = ls$env, axis2 = env2),
       env_time = list(axis1 = step_up, axis2 = matrix(env2, 9, 12)))
}
mv_surv <- function(...) individual_control(microsites = 30, capacity = 24, ...)
mv_fec <- function(...) individual_control(selection = "fecundity", microsites = 24, ...)
mv_modes <- list(survival = mv_surv, fecundity = mv_fec)
mv_G <- matrix(c(4, 2, 2, 3), 2)
mv_E <- matrix(c(1, -0.5, -0.5, 2), 2)

test_that("V0: the defaults give the runs of the engine before these settings, bit for bit", {
  old <- readRDS(test_path("fixtures", "individuals_v0.rds"))
  cases <- individuals_v0_cases()
  expect_setequal(names(cases), names(old))
  # the fixtures were made on macOS; elsewhere the kernel of the landscape and other results
  # of floating-point functions can differ in the last bits, so the comparison allows that
  same_platform <- Sys.info()[["sysname"]] == "Darwin"
  for (case in names(cases)) {
    new <- individuals_v0_strip(cases[[case]]())
    if (same_platform) {
      expect_identical(new, old[[case]], info = case)
    } else {
      expect_equal(new, old[[case]], tolerance = 1e-10, info = case)
    }
  }
})

test_that("V1: an environment constant in `env_time` gives the run without it", {
  cs <- mv_case()
  ev <- evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.3)
  for (mode in names(mv_modes)) {
    for (when in c("developmental", "labile")) {
      run <- function(...) {
        set.seed(21)
        simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 12,
                             record_steps = c(6, 12), evolution = ev, disturbance = 0.05,
                             control = mv_modes[[mode]](snapshots = TRUE, plasticity = when,
                                                        microsite_sd = 1), ...)
      }
      fixed <- run()
      expect_identical(run(env_time = matrix(cs$ls$env, 9, 12)), fixed, info = mode)
      # `env` with one column: the same run, and `env` is kept in the output
      with_env <- run(env = data.frame(e = cs$ls$env),
                      env_time = list(e = matrix(cs$ls$env, 9, 12)))
      expect_identical(with_env$env[[1]], cs$ls$env)
      with_env$env <- NULL
      fixed$env <- NULL
      expect_identical(with_env, fixed, info = mode)
      as_vector <- run(env = cs$ls$env)
      as_vector$env <- NULL
      expect_identical(as_vector, fixed, info = mode)
    }
  }
  # in an environment constant in time, the two kinds of plasticity are the same run
  both <- lapply(c("developmental", "labile"), function(when) {
    set.seed(22)
    individuals_v0_strip(simulate_individuals(
      cs$ls, cs$traits, cs$initial, n_steps = 8, record_steps = 8, evolution = ev,
      control = mv_surv(plasticity = when)))
  })
  expect_identical(both[[1]], both[[2]])
  # several traits
  ev2 <- evolution_control(genetic_var = mv_G, env_var = mv_E, plasticity = c(0.3, 0))
  for (mode in names(mv_modes)) {
    run <- function(...) {
      set.seed(23)
      simulate_individuals(cs$ls, cs$niche, cs$initial, dispersal = 0.05, n_steps = 12,
                           record_steps = c(6, 12), evolution = ev2, env = cs$env,
                           control = mv_modes[[mode]](snapshots = TRUE, microsite_sd = 1), ...)
    }
    constant <- lapply(cs$env, function(e) matrix(e, 9, 12))
    expect_identical(run(env_time = constant), run(), info = mode)
    # an array of sites x steps x axes is the list of its matrices
    expect_identical(run(env_time = array(unlist(constant), c(9, 12, 2))), run(), info = mode)
  }
})

test_that("V2: without variance, the phenotypes are the reaction norm exactly", {
  cs <- mv_case()
  b <- c(0.5, 0.2)
  ev <- evolution_control(genetic_var = 0, plasticity = b)
  e0 <- mean(cs$ls$env)
  run <- function(mode, when, sd = 0) {
    set.seed(31)
    simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.1, n_steps = 12,
                         record_steps = 1:12, evolution = ev, env_time = cs$step_up,
                         control = mv_modes[[mode]](snapshots = TRUE, plasticity = when,
                                                    microsite_sd = sd))
  }
  norm <- function(snap) {
    j <- match(snap$species, c("sp1", "sp2"))
    cs$traits$optimum[j] + b[j] * (snap$microsite_env - e0)
  }
  # labile: the environment of the step, in both life cycles
  for (mode in names(mv_modes)) {
    sim <- run(mode, "labile", sd = if (mode == "survival") 2 else 0)
    expect_identical(sim$evolution$reference, e0)
    for (snap in sim$individuals) {
      expect_identical(snap$phenotype, norm(snap))
      expect_identical(snap$phenotype, snap$breeding_value + snap$plastic)
    }
    # the environment of the output follows `env_time`
    expect_identical(unname(sim$evolution$environment_history[, "step5"]), cs$ls$env)
    expect_identical(unname(sim$evolution$environment_history[, "step6"]), cs$ls$env + 10)
    expect_identical(sim$evolution$environment, cs$ls$env + 10)
    expect_identical(unname(sim$evolution$since_change$end), rep(6L, 9))
    expect_identical(unname(sim$evolution$since_change$history[, "step6"]), rep(0L, 9))
    # the means of the populations: genetic + plastic = phenotype, at the end and in time
    evo <- sim$evolution
    expect_equal(evo$genetic + evo$plastic, evo$phenotype)
    expect_equal(evo$plastic, evo$plastic_history[, , "step12"])
    # maladaptation() and trait_change() read the plastic part that was recorded
    mal <- maladaptation(sim, 8)
    cell <- cbind(mal$site, mal$species)
    expect_equal(mal$phenotype,
                 (evo$history[, , "step8"] + evo$plastic_history[, , "step8"])[cell])
    expect_equal(change_sim_state(sim, "trait")$at(8)$plastic,
                 evo$plastic_history[, , "step8"])
    expect_s3_class(trait_change(sim, steps = c(5, 6)), "trait_change")
  }
  # developmental, on survival: the plastic part is that of the step in which the individual
  # settled, so that those alive before the change of step 6 keep theirs
  sim <- run("survival", "developmental", sd = 2)
  before <- sim$individuals$step5
  after <- sim$individuals$step6
  expect_identical(before$phenotype, norm(before))
  old <- match(before$id, after$id)
  expect_gt(sum(!is.na(old)), 50)
  expect_identical(after$plastic[old[!is.na(old)]], before$plastic[!is.na(old)])
  expect_equal(after$microsite_env[old[!is.na(old)]], before$microsite_env[!is.na(old)] + 10)
  born <- !after$id %in% before$id
  expect_gt(sum(born), 5)
  expect_identical(after$phenotype[born], norm(after)[born])
  expect_false(isTRUE(all.equal(after$phenotype[!born], norm(after)[!born])))
  # on fecundity: a recruit has the plastic part of the environment of its lottery
  dev <- run("fecundity", "developmental")
  for (snap in dev$individuals) expect_identical(snap$phenotype, norm(snap))
  # and reproduces with it in the next step, so that the two kinds differ from the change on
  lab <- run("fecundity", "labile")
  expect_identical(dev$history[, , "step5"], lab$history[, , "step5"])
  expect_false(identical(dev$history, lab$history))
})

test_that("V2 with several traits: the reaction norm of every axis", {
  cs <- mv_case()
  b <- rbind(c(0.5, 0.1), c(0.2, 0))
  ev <- evolution_control(genetic_var = matrix(0, 2, 2), plasticity = b)
  e0 <- colMeans(cs$env)
  for (mode in names(mv_modes)) {
    set.seed(32)
    sim <- simulate_individuals(cs$ls, cs$niche, cs$initial, dispersal = 0.1, n_steps = 12,
                                record_steps = c(5, 6, 12), evolution = ev, env = cs$env,
                                env_time = cs$env_time,
                                control = mv_modes[[mode]](snapshots = TRUE,
                                                           plasticity = "labile"))
    for (snap in sim$individuals) {
      j <- match(snap$species, c("sp1", "sp2"))
      for (a in 1:2) {
        axis <- paste0("axis", a)
        opt <- cs$niche[[a]]$optimum[j]
        expect_identical(snap[[paste0("phenotype_", axis)]],
                         opt + b[j, a] * (snap[[paste0("microsite_env_", axis)]] - e0[[a]]))
        expect_identical(snap[[paste0("breeding_value_", axis)]], opt)
      }
    }
    evo <- sim$evolution
    expect_identical(dim(evo$genetic), c(9L, 2L, 2L))
    expect_identical(dimnames(evo$history)[[3]], c("axis1", "axis2"))
    expect_identical(dim(evo$plastic_history), c(9L, 2L, 2L, 3L))
    expect_identical(evo$reference, e0)
    expect_identical(unname(evo$environment_history[, "axis1", "step6"]), cs$ls$env + 10)
    expect_identical(evo$plasticity, matrix(b, 2, dimnames = list(c("sp1", "sp2"),
                                                                 c("axis1", "axis2"))))
    expect_equal(evo$genetic + evo$plastic, evo$phenotype)
    # the readers take the recorded plastic part, at the end and at a recorded step
    for (step in list(NULL, 6)) {
      mal <- maladaptation(sim, step)
      z <- if (is.null(step)) evo$genetic + evo$plastic else {
        evo$history[, , , "step6"] + evo$plastic_history[, , , "step6"]
      }
      expect_equal(mal$phenotype_axis1, z[, , "axis1"][cbind(mal$site, mal$species)])
      expect_equal(mal$phenotype_axis2, z[, , "axis2"][cbind(mal$site, mal$species)])
    }
    expect_equal(change_sim_state(sim, "axis2")$at(6)$plastic,
                 evo$plastic_history[, , "axis2", "step6"])
    expect_s3_class(trait_change(sim, steps = c(5, 6), trait = "axis1"), "trait_change")
    ind <- sample_individuals(sim, n = 3, source = "evolution")
    expect_true(all(c("axis1", "axis2") %in% names(ind)))
  }
})

test_that("several traits: shapes, inheritance and selection on the finite axes", {
  cs <- mv_case()
  ev <- evolution_control(genetic_var = mv_G, env_var = mv_E, plasticity = c(0.2, 0))
  for (mode in names(mv_modes)) {
    for (inh in c("sexual", "clonal")) {
      set.seed(41)
      sim <- simulate_individuals(cs$ls, cs$niche, cs$initial, dispersal = 0.05, n_steps = 10,
                                  record_steps = c(5, 10), evolution = ev, env = cs$env,
                                  env_time = cs$env_time, disturbance = 0.1,
                                  control = mv_modes[[mode]](inheritance = inh,
                                                             snapshots = TRUE,
                                                             microsite_sd = 1))
      expect_s3_class(sim, "mc_sim")
      evo <- sim$evolution
      expect_identical(dim(evo$variance_history), c(9L, 2L, 2L, 2L))
      expect_identical(dim(evo$genetic_covariance), c(9L, 2L, 2L, 2L))
      expect_identical(evo$genetic_var, list(sp1 = mv_G, sp2 = mv_G))
      expect_identical(evo$env_var, list(sp1 = mv_E, sp2 = mv_E))
      expect_identical(names(sim$traits), c("axis1", "axis2"))
      expect_identical(sim$env, data.frame(cs$env, row.names = paste0("site", 1:9)))
      # the covariance matrix of the breeding values of a population, from the snapshot
      snap <- sim$individuals$step10
      site <- rownames(sim$abundance)[which.max(sim$abundance[, "sp1"])]
      pop <- snap[snap$site == site & snap$species == "sp1", ]
      expect_gt(nrow(pop), 2)
      bv <- as.matrix(pop[c("breeding_value_axis1", "breeding_value_axis2")])
      expect_equal(evo$genetic_covariance[site, "sp1", , ], stats::cov(bv),
                   ignore_attr = TRUE)
      expect_equal(evo$genetic_variance[site, "sp1", ], diag(stats::cov(bv)),
                   ignore_attr = TRUE)
      expect_equal(evo$genetic[site, "sp1", ], colMeans(bv), ignore_attr = TRUE)
      expect_identical(evo$variance_history[, , , "step10"], evo$genetic_variance)
      expect_true(all(c("plastic_axis1", "phenotype_axis2", "microsite_env_axis2") %in%
                        names(snap)))
      expect_true(all(is.na(evo$genetic[sim$abundance == 0])))
    }
  }
  # clonal inheritance without environmental variance: offspring carry the values of founders
  set.seed(42)
  sim <- simulate_individuals(cs$ls, cs$niche, cs$initial, n_steps = 6, record_steps = c(1, 6),
                              evolution = evolution_control(genetic_var = mv_G), env = cs$env,
                              control = mv_fec(inheritance = "clonal", snapshots = TRUE))
  first <- sim$individuals$step1
  last <- sim$individuals$step6
  expect_true(all(last$breeding_value_axis2 %in% first$breeding_value_axis2))
  expect_identical(last$phenotype_axis1, last$breeding_value_axis1)
  expect_null(sim$evolution$plastic_history)
  expect_true(all(sim$evolution$plastic == 0, na.rm = TRUE))
  # one covariance matrix per species: a species without variance keeps its optima
  set.seed(43)
  sim <- simulate_individuals(
    cs$ls, cs$niche, cs$initial, n_steps = 6, env = cs$env,
    evolution = evolution_control(genetic_var = list(sp2 = mv_G, sp1 = matrix(0, 2, 2))),
    control = mv_surv())
  held <- sim$evolution$genetic[, "sp1", ]
  expect_identical(unique(held[!is.na(held[, 1]), 1]), 40)
  expect_identical(unique(held[!is.na(held[, 2]), 2]), 0)
  expect_gt(stats::var(sim$evolution$genetic[, "sp2", 2], na.rm = TRUE), 0)
  expect_true(all(sim$evolution$genetic_variance[, "sp1", ] == 0, na.rm = TRUE))
})

test_that("several traits: selection acts on the finite axes, with correlated niches too", {
  cs <- mv_case()
  # every site at 50 on the first axis: sp1 (optimum 40) is pulled up, and the second trait
  # follows through the genetic covariance alone
  env <- data.frame(axis1 = rep(50, 9), axis2 = cs$env$axis2)
  initial <- cbind(sp1 = rep(24, 9), sp2 = 0)
  narrow <- cs$niche
  narrow$axis1$sigma <- 5
  set.seed(51)
  sim <- simulate_individuals(cs$ls, narrow, initial, dispersal = 0, n_steps = 8, env = env,
                              evolution = evolution_control(genetic_var = mv_G),
                              control = mv_fec())
  z <- apply(sim$evolution$genetic[, "sp1", ], 2, mean)
  expect_gt(z[["axis1"]], 43)
  expect_gt(z[["axis2"]], 1)
  # the fitness is the Gaussian of growth_rates(), with the correlation of the niche
  both <- cs$niche
  both$axis2$sigma <- c(2, 3)
  cor <- matrix(c(1, 0.6, 0.6, 1), 2)
  for (tr in list(both, niche_correlation(both, cor),
                  niche_correlation(cs$niche, list(sp1 = cor, sp2 = diag(2))))) {
    niche <- individuals_niche(cs$ls, tr, cs$env, NULL, 5, TRUE)
    gen <- individuals_genetics(evolution_control(genetic_var = diag(2)), mv_fec(),
                                niche$traits, niche)
    for (j in 1:2) {
      z <- matrix(c(45, 0.5), 9, 2, byrow = TRUE)
      phen <- stats::setNames(as.data.frame(z), names(tr))
      own <- lapply(tr, function(t) {
        t$optimum <- 0
        t$r_max <- 1
        t[j, , drop = FALSE]
      })
      attributes(own) <- attributes(tr)
      # the response of a species with optimum 0 to the departure e - z
      expect_equal(gen$fit(z, as.matrix(cs$env), rep(j, 9)),
                   as.vector(growth_rates(cs$env - phen, own)))
    }
  }
})

test_that("loci with effects on several traits: founders, values and inheritance", {
  cs <- mv_case()
  effect <- cbind(rep(1, 8), rep(c(0.5, -0.5), 4))
  loci <- list(n = 8, effect = effect, mutation = 1e-3, frequency = c(rep(0.5, 4), rep(0.2, 4)))
  ev <- evolution_control(env_var = mv_E, loci = loci)
  expect_output(print(ev), "8 of effect 8 x 2 matrix")
  for (mode in names(mv_modes)) {
    for (inh in c("sexual", "clonal")) {
      set.seed(61)
      sim <- simulate_individuals(cs$ls, cs$niche, cs$initial, dispersal = 0.05, n_steps = 8,
                                  record_steps = c(1, 8), evolution = ev, env = cs$env,
                                  control = mv_modes[[mode]](inheritance = inh,
                                                             snapshots = TRUE))
      evo <- sim$evolution
      expect_identical(dim(evo$allele_frequency), c(9L, 2L, 8L))
      # G of the founders: 2 sum p (1 - p) e e'
      p <- loci$frequency
      expect_equal(evo$genetic_var$sp1, 2 * t(effect) %*% (effect * p * (1 - p)))
      # the breeding values are the origin plus the effects of the copies of allele 1
      pf <- evo$allele_frequency["site2", "sp2", ]
      origin <- c(60, 1) - 2 * colSums(effect * p)
      expect_equal(evo$genetic["site2", "sp2", ], origin + 2 * colSums(effect * pf),
                   ignore_attr = TRUE)
    }
  }
  # the expected breeding values of the founders are the optima of their species
  gen <- individuals_genetics(ev, mv_fec(), cs$traits,
                              individuals_niche(cs$ls, cs$niche, cs$env, NULL, 1, TRUE))
  set.seed(63)
  f <- individuals_founders(gen, rep(1:2, each = 4000), gen$optimum)
  expect_equal(colMeans(f$a[1:4000, ]), c(40, 0), tolerance = 0.02)
  expect_equal(colMeans(f$a[4001:8000, ]), c(60, 1), tolerance = 0.02)
  expect_equal(stats::cov(f$a[1:4000, ]), gen$G$sp1, tolerance = 0.1)
  expect_equal(loci_covariance(c(0.5, 0), rbind(c(1, 2), c(3, 4))),
               2 * 0.25 * tcrossprod(c(1, 2)))
})

test_that("the settings of the environment, of plasticity and of several traits are checked", {
  cs <- mv_case()
  run <- function(traits = cs$traits, ..., control = mv_surv()) {
    simulate_individuals(cs$ls, traits, cs$initial, n_steps = 5, control = control, ...)
  }
  expect_identical(individual_control()$plasticity, "developmental")
  expect_identical(individual_control(plasticity = "labile")$plasticity, "labile")
  expect_error(individual_control(plasticity = "fixed"), "should be one of")
  expect_error(run(traits = 1:3), "a data frame from `species_traits\\(\\)` or")
  expect_error(run(env_time = matrix(0, 9, 3)), "`env_time` must be a numeric matrix")
  expect_error(run(env = data.frame(a = 1:9, b = 1)), "simulate_individuals\\(\\): `env` needs")
  expect_error(run(env = data.frame(a = c(NA, 2:9))), "`env` must hold numbers")
  expect_error(run(cs$niche), "simulate_individuals\\(\\): a list of traits needs `env`")
  expect_error(run(cs$niche, env = cs$env, env_time = cs$step_up),
               "`env_time` needs one matrix")
  expect_error(run(cs$niche, env = cs$env, control = mv_surv(omega = 5)),
               "`omega` of `control` is for a niche of one axis")
  other <- cs$niche
  rownames(other$axis2) <- c("sp1", "sp3")
  expect_error(run(other, env = cs$env), "must name the same species")
  short <- cs$niche
  short$axis2 <- short$axis2[1, ]
  expect_error(run(short, env = cs$env), "one row per species")
  # the species of every axis in the order of the first
  swapped <- cs$niche
  swapped$axis2 <- swapped$axis2[2:1, ]
  set.seed(71)
  a <- run(swapped, env = cs$env, evolution = evolution_control(genetic_var = mv_G))
  set.seed(71)
  b <- run(cs$niche, env = cs$env, evolution = evolution_control(genetic_var = mv_G))
  expect_identical(a$evolution, b$evolution)
  # covariance matrices and matrices of effects need several axes, and the reverse
  expect_error(run(evolution = evolution_control(genetic_var = mv_G)),
               "need a niche of several axes")
  effect <- cbind(rep(1, 4), 0.5)
  mv_loci <- list(n = 4, effect = effect, mutation = 0, frequency = 0.5)
  expect_error(run(evolution = evolution_control(loci = mv_loci)),
               "need a niche of several axes")
  expect_error(run(cs$niche, env = cs$env,
                   evolution = evolution_control(loci = list(n = 4, effect = 1,
                                                             mutation = 0))),
               "`effect` of `loci` must be a matrix of loci x traits \\(4 x 2\\)")
  expect_error(run(cs$niche, env = cs$env, evolution = evolution_control(
    loci = list(n = 4, effect = cbind(effect, 1), mutation = 0, frequency = 0.5))),
    "must be a matrix of loci x traits")
  expect_error(run(cs$niche, env = cs$env, evolution = evolution_control(
    loci = list(n = 4, effect = effect, mutation = 0))), "`loci` needs `frequency`")
  expect_error(run(cs$niche, env = cs$env,
                   evolution = evolution_control(genetic_var = mv_G, mutation_var = 0.1)),
               "`mutation_var` is not yet available with several traits")
  expect_error(run(cs$niche, env = cs$env,
                   evolution = evolution_control(genetic_var = mv_G, plasticity = 1:3)),
               "`plasticity` needs one value, one per trait")
  expect_error(run(evolution = evolution_control(genetic_var = 1, plasticity = 1:3)),
               "`plasticity` of `evolution` must be one value or one per species")
  # evolution_control(): a matrix of effects, which the population engine does not take
  expect_error(evolution_control(loci = list(n = 3, effect = effect, mutation = 0)),
               "`loci\\$effect` as a matrix needs one row per locus \\(3\\)")
  expect_error(evolution_control(loci = list(n = 4, effect = 1, mutation = 0),
                                 env_var = mv_E), "`loci` with one `effect` are for one trait")
  expect_s3_class(evolution_control(loci = mv_loci, env_var = mv_E), "mc_evolution")
  expect_error(simulate_metacommunity(cs$ls, cs$traits, diag(2), n_steps = 2,
                                      evolution = evolution_control(loci = mv_loci)),
               "are for `simulate_individuals\\(\\)` with several traits")
})

test_that("plasticity with one trait: records, extinction and disturbance", {
  cs <- mv_case()
  ev <- evolution_control(genetic_var = 2, env_var = 1, plasticity = 0.4)
  for (mode in names(mv_modes)) {
    set.seed(81)
    sim <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.1, n_steps = 12,
                                record_steps = c(5, 12), evolution = ev,
                                env_time = cs$step_up, disturbance = 0.03,
                                control = mv_modes[[mode]](snapshots = TRUE))
    evo <- sim$evolution
    expect_identical(dim(evo$plastic_history), c(9L, 2L, 2L))
    snap <- sim$individuals$step12
    expect_gt(nrow(snap), 50)
    for (part in c("plastic", "phenotype")) {
      means <- tapply(snap[[part]], list(snap$site, snap$species), mean)
      expect_equal(evo[[part]][rownames(means), colnames(means)], means, ignore_attr = TRUE)
    }
    expect_equal(nrow(maladaptation(sim, 5)), sum(sim$history[, , "step5"] > 0))
    # without recorded steps, the plastic part of the last step is still kept
    set.seed(81)
    bare <- simulate_individuals(cs$ls, cs$traits, cs$initial, dispersal = 0.1, n_steps = 12,
                                 evolution = ev, env_time = cs$step_up, disturbance = 0.03,
                                 control = mv_modes[[mode]]())
    expect_identical(bare$evolution$plastic, evo$plastic)
    expect_true("plastic_history" %in% names(bare$evolution))
    expect_null(bare$evolution$plastic_history)
  }
  # a species that cannot reproduce: no individuals are left, with one trait and with several
  none <- cs$traits
  none$r_max <- 0
  sim <- simulate_individuals(cs$ls, none, cs$initial, n_steps = 3, evolution = ev,
                              control = mv_fec())
  expect_identical(sum(sim$abundance), 0L)
  expect_true(all(is.na(sim$evolution$plastic)))
  niche <- cs$niche
  niche$axis1$r_max <- 0
  sim <- simulate_individuals(cs$ls, niche, cs$initial, n_steps = 3, env = cs$env,
                              record_steps = 3,
                              evolution = evolution_control(genetic_var = mv_G,
                                                            plasticity = 0.1),
                              control = mv_fec(snapshots = TRUE))
  expect_identical(sum(sim$abundance), 0L)
  expect_true(all(is.na(sim$evolution$genetic)))
  expect_true(all(is.na(sim$evolution$genetic_covariance)))
  expect_identical(nrow(sim$individuals$step3), 0L)
})
