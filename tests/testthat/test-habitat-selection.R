test_that("mortality can change in time", {
  sp <- c("R", "C")
  a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  # sites x species at each step, with the species in another order than in `attack`
  mort <- function(step) {
    matrix(c(0.2, 0.6, 9, 9) * step, 2, dimnames = list(c("s1", "s2"), c("C", "R")))
  }
  troph <- trophic_control(a, efficiency = 0.1, mortality = mort, deterministic = TRUE,
                           threshold = 0)
  expect_true(is.function(troph$mortality))
  run <- function(troph, n_steps = 2, ...) {
    mc_dynamics(matrix(1, 2, 2), matrix(0, 2, 2), dispersal = 0, n_steps = n_steps,
                seed_steps = numeric(0), sites = c("s1", "s2"), species = sp, trophic = troph,
                initial = matrix(c(3, 3, 2, 2), 2, dimnames = list(NULL, sp)), ...)
  }
  out <- run(troph, n_steps = 1)
  expect_equal(unname(out$abundance[, "C"]), 2 * exp(0.1 * 0.5 * 3 - c(0.2, 0.6)))
  # the second step uses the mortality of step 2; the resource was eaten in the first
  res <- unname(out$abundance[, "R"])
  out2 <- run(troph)
  expect_equal(unname(out2$abundance[, "C"]),
               unname(out$abundance[, "C"]) * exp(0.1 * 0.5 * res - 2 * c(0.2, 0.6)))
  # a function that returns the same matrix at every step is that matrix
  fixed <- trophic_control(a, efficiency = 0.1, mortality = function(step) mort(1),
                           deterministic = TRUE, threshold = 0)
  expect_identical(run(fixed)$abundance,
                   run(trophic_control(a, efficiency = 0.1, mortality = mort(1),
                                       deterministic = TRUE, threshold = 0))$abundance)
  expect_error(trophic_control(a, mortality = function(step) c(0, 0.2)),
               "function `mortality` must return a matrix")
  expect_error(trophic_control(a, mortality = function(step) matrix(-1, 2, 2)),
               "matrix `mortality`")
  # checked at every step
  late <- function(step) if (step == 1) mort(1) else matrix(-1, 2, 2)
  expect_error(run(trophic_control(a, mortality = late, deterministic = TRUE)),
               "matrix `mortality`")
})

test_that("habitat selection compares the sites with the mortality of the next step", {
  sp <- c("R", "C")
  a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  # equal sites in the first step; in the second, the consumer dies more in the first site
  mort <- function(step) cbind(R = 0, C = if (step == 1) c(0.2, 0.2) else c(0.9, 0.1))
  troph <- trophic_control(a, efficiency = 0.1, mortality = mort, basal = "ricker",
                           deterministic = TRUE, threshold = 0)
  run <- function(n_steps) {
    mc_dynamics(matrix(c(exp(1), exp(1), 1, 1), 2), matrix(c(0.2, 0, 0, 0), 2),
                dispersal = c(0, 0.5), n_steps = n_steps, seed_steps = numeric(0),
                disp_matrix = 1 - diag(2), species = sp, trophic = troph,
                initial = matrix(c(3, 3, 2, 2), 2, dimnames = list(NULL, sp)),
                dispersal_rule = "habitat_selection", record_steps = 1)$history[, "C", 1]
  }
  grown <- 2 * exp(0.1 * 0.5 * 3 - 0.2)
  # in the last step of a run the emigrants see the mortality of that step: the sites are
  # equal and all return
  expect_equal(unname(run(1)), c(grown, grown))
  # with a step to follow they see its mortality: those of the first site settle in the
  # second, and those of the second return
  expect_equal(unname(run(2)), c(0.5 * grown, 1.5 * grown))
})

# a resource and its consumer in three patches, the last one poor for the resource, as in the
# modules of McPeek et al. (2024)
hs_model <- function() {
  sp <- c("R", "N")
  a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  list(sp = sp, attack = a, alpha = matrix(c(0.2, 0, 0, 0), 2, dimnames = list(sp, sp)),
       r = cbind(R = exp(c(2, 1.6, 1)), N = 1),
       start = matrix(c(3, 2, 1, 1.5, 1, 0.5), 3, dimnames = list(NULL, sp)))
}

hs_run <- function(mod, lin = NULL, dispersal = 0.2, n_steps = 1, ...) {
  x <- if (is.null(lin)) mod else lin
  troph <- trophic_control(x$attack, efficiency = 0.1, mortality = 0.2, basal = "ricker",
                           deterministic = TRUE, threshold = 0)
  mc_dynamics(x$r, x$alpha, dispersal = if (is.null(lin)) dispersal else lin$dispersal,
              n_steps = n_steps, seed_steps = numeric(0),
              initial = if (is.null(lin)) mod$start else lin$initial,
              species = if (is.null(lin)) mod$sp else lin$species, trophic = troph, ...)
}

test_that("Ricker growth of basal species matches a hand calculation", {
  sp <- c("R", "C")
  a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  troph <- trophic_control(a, efficiency = 0.1, mortality = 0.2, basal = "ricker",
                           deterministic = TRUE)
  expect_output(print(troph), "Basal growth: Ricker")
  out <- mc_dynamics(matrix(c(exp(2), 1), 1), matrix(c(0.2, 0, 0, 0), 2), dispersal = 0,
                     n_steps = 1, seed_steps = numeric(0),
                     initial = matrix(c(3, 2), 1, dimnames = list(NULL, sp)), species = sp,
                     trophic = troph)
  # the fitnesses of McPeek et al. (2024): exp(c - d R - a N) and exp(b a R - f)
  expect_equal(out$abundance[1, "R"], 3 * exp(2 - 0.2 * 3 - 0.5 * 2))
  expect_equal(out$abundance[1, "C"], 2 * exp(0.1 * 0.5 * 3 - 0.2))
  expect_null(trophic_control(a)$basal)
})

test_that("Ricker growth works without consumers and with random draws", {
  zero <- matrix(0, 1, 1, dimnames = list("a", "a"))
  set.seed(1)
  out <- mc_dynamics(matrix(exp(1), 30, 1), matrix(0.01), dispersal = 0, n_steps = 60,
                     species = "a", trophic = trophic_control(zero, basal = "ricker"))
  # equilibrium of N exp(1 - 0.01 N) at 100
  expect_gt(mean(out$abundance), 70)
  expect_lt(mean(out$abundance), 130)
})

test_that("mortality can differ among sites", {
  sp <- c("R", "C")
  a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  mort <- matrix(c(9, 9, 0.2, 0.6), 2, dimnames = list(c("s2", "s1"), c("R", "C")))
  troph <- trophic_control(a, efficiency = 0.1, mortality = mort[, 2:1], deterministic = TRUE)
  expect_identical(colnames(troph$mortality), sp)
  run <- function(troph, sites = c("s1", "s2")) {
    mc_dynamics(matrix(1, 2, 2), matrix(0, 2, 2), dispersal = 0, n_steps = 1,
                seed_steps = numeric(0), sites = sites, species = sp, trophic = troph,
                initial = matrix(c(3, 3, 2, 2), 2, dimnames = list(NULL, sp)))
  }
  out <- run(troph)
  # rows are matched to the sites by name
  expect_equal(unname(out$abundance[, "C"]), 2 * exp(0.1 * 0.5 * 3 - c(0.6, 0.2)))
  # and taken in their order without names
  out <- run(trophic_control(a, efficiency = 0.1, mortality = unname(mort),
                             deterministic = TRUE))
  expect_equal(unname(out$abundance[, "C"]), 2 * exp(0.1 * 0.5 * 3 - c(0.2, 0.6)))
  expect_error(run(troph, sites = c("s1", "other")), "sites of `mortality`")
  expect_error(run(trophic_control(a, mortality = rbind(mort, s3 = c(9, 0.4)))),
               "one row per site")
  expect_error(trophic_control(a, mortality = matrix(-1, 2, 2)), "matrix `mortality`")
  expect_error(trophic_control(a, mortality = matrix(1, 2, 3)), "matrix `mortality`")
  expect_error(trophic_control(a, mortality = matrix(1, 2, 2, dimnames = list(NULL, 1:2))),
               "column names of `mortality`")
})

test_that("mortality by site works with rates that depend on an evolving trait", {
  sp <- c("R", "N", "P")
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["N", "R"] <- 5
  a["P", "N"] <- 4
  dt <- 0.01
  run <- function(mortality) {
    troph <- trophic_control(a, efficiency = 0.1, mortality = mortality, step_length = dt,
                             deterministic = TRUE,
                             trait_attack = list(N = list(consumption = function(x) x,
                                                          vulnerability = function(x) x^2)))
    tr <- data.frame(optimum = c(0, 0.5, 0), sigma = 1, r_max = c(exp(5 * dt), 1, 1),
                     row.names = sp)
    evo <- evolution_control(genetic_var = c(0, 0.05, 0), ne_ratio = Inf, founder = FALSE,
                             env = 0, traits = tr)
    mc_dynamics(matrix(1, 1, 3), diag(c((exp(5 * dt) - 1) / 5, 0, 0)), dispersal = 0,
                n_steps = 20, seed_steps = numeric(0), species = sp, evolution = evo,
                trophic = troph,
                initial = matrix(c(5, 0.5, 0.2), 1, dimnames = list(NULL, sp)))
  }
  rates <- c(R = 0, N = 0.3, P = 0.2)
  expect_equal(run(matrix(rates, 1, dimnames = list(NULL, sp)))$abundance,
               run(rates)$abundance)
})

test_that("habitat selection matches a hand calculation in two sites", {
  zero <- matrix(0, 1, 1, dimnames = list("a", "a"))
  troph <- trophic_control(zero, basal = "ricker", deterministic = TRUE, threshold = 0)
  run <- function(rule, survival = 0.9, ...) {
    mc_dynamics(matrix(exp(c(2, 1)), 2, 1), matrix(0.2), dispersal = 0.5, n_steps = 1,
                seed_steps = numeric(0), species = "a", trophic = troph,
                initial = matrix(1, 2, 1, dimnames = list(NULL, "a")),
                dispersal_rule = rule, disperser_survival = survival, ...)$abundance[, 1]
  }
  n <- exp(c(2, 1) - 0.2)
  # the fitness at the next step is higher in site 1: its dispersers return, those of site
  # 2 settle there, and all pay the survival
  expect_gt(2 - 0.2 * n[1], 1 - 0.2 * n[2])
  expect_equal(unname(run("habitat_selection")),
               c(n[1] - 0.5 * n[1] + 0.9 * 0.5 * (n[1] + n[2]), 0.5 * n[2]))
  # the same through a dispersal matrix
  swap <- matrix(c(0, 1, 1, 0), 2)
  expect_equal(run("habitat_selection", disp_matrix = swap), run("habitat_selection"))
  # passive dispersers settle where they arrive
  expect_equal(unname(run("passive", disp_matrix = swap)),
               c(0.5 * n[1] + 0.9 * 0.5 * n[2], 0.5 * n[2] + 0.9 * 0.5 * n[1]))
  # equal fitness is not strictly greater: nobody moves between equal sites
  even <- mc_dynamics(matrix(exp(2), 2, 1), matrix(0.2), dispersal = 0.5, n_steps = 3,
                      seed_steps = numeric(0), species = "a", trophic = troph,
                      initial = matrix(1, 2, 1, dimnames = list(NULL, "a")),
                      dispersal_rule = "habitat_selection")
  alone <- mc_dynamics(matrix(exp(2), 2, 1), matrix(0.2), dispersal = 0, n_steps = 3,
                       seed_steps = numeric(0), species = "a", trophic = troph,
                       initial = matrix(1, 2, 1, dimnames = list(NULL, "a")))
  expect_equal(even$abundance, alone$abundance)
  expect_equal(unname(even$immigrants[, 1]), c(0, 0))
})

test_that("habitat selection needs expected flows", {
  zero <- matrix(0, 1, 1, dimnames = list("a", "a"))
  run <- function(troph, ...) {
    mc_dynamics(matrix(2, 2, 1), matrix(0.2), dispersal = 0.5, n_steps = 1, species = "a",
                trophic = troph, dispersal_rule = "habitat_selection", ...)
  }
  expect_error(run(NULL), "deterministic = TRUE")
  expect_error(run(trophic_control(zero)), "deterministic = TRUE")
  det <- trophic_control(zero, deterministic = TRUE)
  expect_error(run(det, disperser_survival = 1.2), "`disperser_survival`")
  expect_error(run(det, disperser_survival = c(1, 1)), "`disperser_survival`")
  # a lottery with random draws has no expected flows either
  expect_error(run(trophic_control(zero), recruitment = "lottery", microsites = 10),
               "deterministic = TRUE")
  expect_true(mc_check_habitat(TRUE))
})

test_that("the survival of dispersers thins immigrants in runs with random draws", {
  set.seed(1)
  ls <- landscape_grid(4)
  tr <- ape::rcoal(4)
  traits <- species_traits(tr)
  start <- matrix(5, 16, 4, dimnames = list(NULL, rownames(traits)))
  run <- function(...) {
    set.seed(3)
    simulate_metacommunity(ls, traits, competition_matrix(tr, "phylo"), dispersal = 0.3,
                           n_steps = 40, seed_steps = numeric(0), initial = start, ...)
  }
  plain <- run()
  expect_identical(run(disperser_survival = 1)$abundance, plain$abundance)
  dead <- run(disperser_survival = 0)
  expect_true(all(dead$immigrants == 0, na.rm = TRUE))
  expect_identical(dead$dispersal_rule, "passive")
  expect_identical(dead$disperser_survival, 0)
  some <- run(disperser_survival = c(1, 0.5, 0.5, 0.5))
  expect_true(all(some$abundance == round(some$abundance)))
  expect_equal(dispersers_surviving(matrix(4, 2, 2), c(1, 0.5), TRUE),
               matrix(c(4, 4, 2, 2), 2))
})

test_that("simulate_metacommunity() passes the rule of dispersal to the engine", {
  set.seed(1)
  ls <- landscape_grid(3)
  tr <- ape::rcoal(3)
  traits <- species_traits(tr)
  zero <- matrix(0, 3, 3, dimnames = list(rownames(traits), rownames(traits)))
  sim <- simulate_metacommunity(ls, traits, competition_matrix(tr, "phylo"), dispersal = 0.2,
                                n_steps = 30,
                                trophic = trophic_control(zero, deterministic = TRUE),
                                dispersal_rule = "habitat_selection",
                                disperser_survival = 0.9)
  expect_identical(sim$dispersal_rule, "habitat_selection")
  expect_true(all(is.finite(sim$abundance)))
  expect_error(simulate_metacommunity(ls, traits, competition_matrix(tr, "phylo"),
                                      dispersal_rule = "other"), "should be one of")
})

test_that("the lineages of a species share its fitness and its decisions", {
  mod <- hs_model()
  lin <- dispersal_lineages(mod$sp, list(R = c(0.1, 0.3), N = c(0, 0.2, 0.4)),
                            alpha = mod$alpha, attack = mod$attack, r = mod$r,
                            initial = mod$start)
  expect_equal(colSums(lin$initial), rep(c(3, 1), 2:3), ignore_attr = TRUE)
  # the per capita rates that habitat selection compares
  troph <- trophic_control(lin$attack, efficiency = 0.1, mortality = 0.2, basal = "ricker",
                           deterministic = TRUE)
  at <- t(lin$alpha)
  at[troph$consumer, ] <- 0
  inner <- list(attack = lin$attack, handling = troph$handling,
                efficiency = troph$efficiency, mortality = unname(troph$mortality),
                consumer = unname(troph$consumer), dt = 1, ricker = TRUE)
  start <- unname(lin$initial)
  fit <- habitat_trophic(start, lin$r * exp(-start %*% at), inner, 1:5)
  expect_equal(fit[, 1], fit[, 2], tolerance = 1e-14)
  expect_equal(fit[, 3], fit[, 4], tolerance = 1e-14)
  expect_equal(fit[, 3], fit[, 5], tolerance = 1e-14)
  expect_equal(fit[, 1], unname(exp(log(mod$r[, 1]) - 0.2 * mod$start[, "R"] -
                                      0.5 * mod$start[, "N"])))
  expect_equal(fit[, 3], unname(exp(0.1 * 0.5 * mod$start[, "R"] - 0.2)))
  # one step: the totals of the species are those of a run without lineages at the mean
  # propensity of each species (0.2), with either rule
  for (rule in c("passive", "habitat_selection")) {
    whole <- hs_run(mod, dispersal = 0.2, dispersal_rule = rule, disperser_survival = 0.9)
    split <- hs_run(mod, lin, dispersal_rule = rule, disperser_survival = 0.9)
    total <- vapply(mod$sp, function(s) {
      rowSums(split$abundance[, lin$lineages$species == s, drop = FALSE])
    }, numeric(3))
    expect_equal(total, whole$abundance, ignore_attr = TRUE, tolerance = 1e-12)
  }
  # habitat selection moves individuals away from the poor patch
  far <- hs_run(mod, dispersal = 0.2, n_steps = 200, dispersal_rule = "habitat_selection")
  expect_true(all(is.finite(far$abundance)))
  expect_false(isTRUE(all.equal(far$abundance,
                                hs_run(mod, dispersal = 0.2, n_steps = 200)$abundance)))
})

test_that("dispersal_lineages() expands the inputs of the engine", {
  mod <- hs_model()
  sites <- array(c(mod$attack, 2 * mod$attack), c(2, 2, 2),
                 dimnames = list(mod$sp, mod$sp, NULL))
  tr <- data.frame(optimum = c(0.2, 0.8), row.names = c("N", "R"))
  lin <- dispersal_lineages(mod$sp, c(0, 1), alpha = mod$alpha[2:1, 2:1], attack = sites,
                            handling = 0, efficiency = unname(mod$attack),
                            mortality = c(N = 0.2, R = 0), interference = c(0, 0.1),
                            r = unname(mod$r), traits = tr)
  expect_s3_class(lin, "dispersal_lineages")
  expect_identical(lin$species, c("R_d0", "R_d1", "N_d0", "N_d1"))
  expect_identical(lin$lineages$propensity, c(0, 1, 0, 1))
  expect_identical(as.vector(lin$dispersal), c(0, 1, 0, 1))
  expect_identical(names(lin$dispersal), lin$species)
  expect_identical(lin$alpha["R_d0", ], c(R_d0 = 0.2, R_d1 = 0.2, N_d0 = 0, N_d1 = 0))
  expect_identical(dim(lin$attack), c(4L, 4L, 2L))
  expect_identical(lin$attack["N_d1", "R_d0", ], c(0.5, 1))
  expect_identical(lin$handling, 0)
  expect_identical(lin$efficiency["N_d0", "R_d1"], 0.5)
  expect_identical(lin$mortality, c(R_d0 = 0, R_d1 = 0, N_d0 = 0.2, N_d1 = 0.2))
  expect_identical(unname(lin$interference), c(0, 0, 0.1, 0.1))
  expect_identical(colnames(lin$r), lin$species)
  expect_identical(lin$traits$optimum, c(0.8, 0.8, 0.2, 0.2))
  by_order <- dispersal_lineages(mod$sp, 0.5, traits = data.frame(optimum = c(0.2, 0.8)))
  expect_identical(by_order$traits$optimum, c(0.2, 0.8))
  expect_identical(rownames(by_order$traits), by_order$species)
  expect_output(print(lin), "4 lineages of 2 species")
  expect_output(print(lin), "N : 2 lineages, propensity from 0 to 1")
  # the default lineages of McPeek et al. (2024)
  expect_identical(nrow(dispersal_lineages("a")$lineages), 21L)
  expect_identical(anyDuplicated(dispersal_lineages("a")$species), 0L)
})

test_that("dispersal_lineages() checks its arguments", {
  mod <- hs_model()
  expect_error(dispersal_lineages(c("a", "a")), "`species`")
  expect_error(dispersal_lineages(1:2), "`species`")
  expect_error(dispersal_lineages("a", c(0.1, 0.1)), "without repeats")
  expect_error(dispersal_lineages("a", 1.5), "between 0 and 1")
  expect_error(dispersal_lineages(mod$sp, list(R = 0.1)), "named by the species")
  expect_error(dispersal_lineages(mod$sp, 0.1, alpha = matrix(0, 3, 3)), "`alpha`")
  expect_error(dispersal_lineages(mod$sp, 0.1, attack = mod$attack[, 2:1]),
               "same species on rows and columns")
  bad <- mod$attack
  dimnames(bad) <- list(c("x", "y"), c("x", "y"))
  expect_error(dispersal_lineages(mod$sp, 0.1, attack = bad), "names of `attack`")
  expect_error(dispersal_lineages(mod$sp, 0.1, mortality = 1:3), "`mortality`")
  expect_error(dispersal_lineages(mod$sp, 0.1, r = matrix(1, 2, 3)), "`r`")
  expect_error(dispersal_lineages(mod$sp, 0.1, initial = 1:2), "`initial`")
  expect_error(dispersal_lineages(mod$sp, 0.1, traits = data.frame(x = 1:3)), "`traits`")
  # propensities that the names of the lineages cannot tell apart
  expect_error(dispersal_lineages("a", c(0.1, 0.1 + 1e-12)), "same name \\(a_d0.1\\)")
  # row names of `traits`: all the species or none
  expect_error(dispersal_lineages(mod$sp, 0.1,
                                  traits = data.frame(x = 1:2, row.names = c("R", "other"))),
               "row names of `traits`")
  # competition coefficients
  expect_error(dispersal_lineages(mod$sp, 0.1, alpha = matrix(c(0.2, NA, 0, 0), 2)), "`alpha`")
  expect_error(dispersal_lineages(mod$sp, 0.1, alpha = matrix(c(0.2, -1, 0, 0), 2)), "`alpha`")
  expect_error(dispersal_lineages(mod$sp, 0.1, alpha = -1), "`alpha`")
  expect_error(dispersal_lineages(mod$sp, 0.1, alpha = "a"), "`alpha`")
})

test_that("the engines refuse evolution with lineages", {
  set.seed(1)
  tree <- ape::rcoal(3)
  tr <- species_traits(tree)
  lin <- dispersal_lineages(rownames(tr), c(0, 0.2), traits = tr,
                            alpha = competition_matrix(tree, "phylo"))
  # the mark is the species of each lineage
  map <- stats::setNames(lin$lineages$species, lin$species)
  expect_identical(attr(lin$traits, "dispersal_lineages"), map)
  expect_identical(attr(lin$alpha, "dispersal_lineages"), map)
  expect_identical(attr(lin$dispersal, "dispersal_lineages"), map)
  ls <- landscape_implicit(4)
  evo <- evolution_control(0.01)
  msg <- "`evolution` cannot be used with lineages"
  # each carrier of the mark is enough
  expect_error(simulate_metacommunity(ls, lin$traits, unname(lin$alpha), dispersal = 0.1,
                                      n_steps = 5, evolution = evo), msg)
  expect_error(simulate_metacommunity(ls, list(a = lin$traits), unname(lin$alpha),
                                      dispersal = 0.1, n_steps = 5, evolution = evo,
                                      env = data.frame(a = ls$env)), msg)
  plain <- as.data.frame(unclass(lin$traits)[1:3], row.names = lin$species)
  expect_error(simulate_metacommunity(ls, plain, lin$alpha, dispersal = 0.1, n_steps = 5,
                                      evolution = evo), msg)
  expect_error(simulate_metacommunity(ls, plain, unname(lin$alpha), dispersal = lin$dispersal,
                                      n_steps = 5, evolution = evo), msg)
  r <- matrix(2, 4, 6)
  evo$traits <- plain
  evo$env <- ls$env
  expect_error(mc_dynamics(r, lin$alpha, dispersal = 0.1, n_steps = 5, evolution = evo),
               "mc_dynamics\\(\\): `evolution` cannot")
  expect_error(mc_dynamics(r, unname(lin$alpha), dispersal = lin$dispersal, n_steps = 5,
                           evolution = evo), msg)
  start <- matrix(5, 4, 6, dimnames = list(NULL, lin$species))
  expect_error(simulate_individuals(ls, lin$traits, start, n_steps = 5, evolution = evo), msg)
  spec <- speciation_control("point", rate = 0.01)
  # the evolving engine refuses lineages, with or without evolution, by each carrier
  gone <- "lineages from `dispersal_lineages\\(\\)` cannot be used, with or without"
  expect_error(simulate_evolving_metacommunity(ls, lin$traits, spec, evolution = evo,
                                               n_steps = 5), gone)
  expect_error(simulate_evolving_metacommunity(ls, lin$traits, spec, n_steps = 5), gone)
  expect_error(simulate_evolving_metacommunity(ls, plain, spec, dispersal = lin$dispersal,
                                               n_steps = 5), gone)
  # without evolution the lineages run, and the output counts them as species
  sim <- simulate_metacommunity(ls, lin$traits, lin$alpha, dispersal = lin$dispersal,
                                n_steps = 5, initial = start)
  expect_identical(colnames(sim$abundance), lin$species)
  expect_identical(sort(sim$tree$tip.label), sort(lin$species))
})

test_that("the tree of the traits is rebuilt for the lineages", {
  set.seed(2)
  tree <- ape::rcoal(3)
  tr <- species_traits(tree, nodes = TRUE)
  sp <- rownames(tr)
  lin <- dispersal_lineages(sp, stats::setNames(list(c(0, 0.5, 1), 0.2, c(0, 1)), sp),
                            traits = tr)
  new <- attr(lin$traits, "tree")
  expect_s3_class(new, "phylo")
  expect_setequal(new$tip.label, lin$species)
  expect_null(attr(lin$traits, "nodes"))
  # lineages of a species are at distance 0, and those of two species at that of the species
  d <- ape::cophenetic.phylo(new)[lin$species, lin$species]
  expect_equal(unname(d), unname(ape::cophenetic.phylo(tree)[lin$lineages$species,
                                                             lin$lineages$species]))
  # a tree without branch lengths keeps none
  bare <- tr
  attr(bare, "tree")$edge.length <- NULL
  topo <- attr(dispersal_lineages(sp, c(0, 1), traits = bare)$traits, "tree")
  expect_null(topo$edge.length)
  expect_identical(ape::Ntip(topo), 6L)
  # a tree that is not that of the species is dropped, as is the absence of one
  other <- tr
  attr(other, "tree") <- ape::rcoal(4)
  expect_null(attr(dispersal_lineages(sp, c(0, 1), traits = other)$traits, "tree"))
  expect_null(attr(dispersal_lineages(sp, 0.5, traits = data.frame(x = 1:3))$traits, "tree"))
})

test_that("summary() gives the frequencies of the propensities", {
  lin <- dispersal_lineages(c("a", "b"), c(0, 0.5, 1))
  n <- matrix(c(1, 3, 1, 1, 2, 0, 0, 0, 0, 0, 0, 4), 2, dimnames = list(NULL, lin$species))
  s <- summary(lin, n, groups = c("good", "bad"))
  expect_named(s, c("frequency", "mean"))
  expect_identical(unique(s$frequency$group), c("all", "bad", "good"))
  all_a <- s$frequency[s$frequency$species == "a" & s$frequency$group == "all", ]
  expect_equal(all_a$frequency, c(4, 2, 2) / 8)
  m <- s$mean
  expect_equal(m$mean_propensity[m$species == "a" & m$group == "all"], 0.375)
  expect_equal(m$var_propensity[m$species == "a" & m$group == "all"],
               (4 * 0.375^2 + 2 * 0.125^2 + 2 * 0.625^2) / 8)
  expect_equal(m$mean_propensity[m$species == "b" & m$group == "bad"], 1)
  expect_equal(m$abundance[m$species == "b" & m$group == "bad"], 4)
  # a species absent from a group has no frequencies
  expect_true(is.na(m$mean_propensity[m$species == "b" & m$group == "good"]))
  # columns by name, a run instead of a matrix, and no groups
  s2 <- summary(lin, list(abundance = n[, 6:1]))
  expect_equal(s2$frequency, s$frequency[s$frequency$group == "all", ], ignore_attr = TRUE)
  expect_equal(summary(lin, unname(n))$mean, s2$mean)
  expect_error(summary(lin, n[, 1:3]), "`abundance`")
  expect_error(summary(lin, n, groups = "good"), "`groups`")
  colnames(n)[1] <- "other"
  expect_error(summary(lin, n), "names of `abundance`")
})
