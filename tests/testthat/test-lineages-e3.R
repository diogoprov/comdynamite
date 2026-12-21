# dispersal_lineages() with the other options of the engine: the lineages of a species act as
# one species in everything but dispersal (data-raw/validation_lineages_e3.R, L1 to L12)

le_model <- function() {
  sp <- c("R", "N")
  a <- matrix(c(0, 0.5, 0, 0), 2, dimnames = list(sp, sp))
  alpha <- matrix(c(0.2, 0, 0, 0), 2, dimnames = list(sp, sp))
  list(sp = sp, attack = a, alpha = alpha, r = cbind(R = exp(c(2, 2, 1, 1)), N = 1),
       initial = cbind(R = c(3, 4, 5, 6), N = c(1, 2, 1, 2)),
       interference = c(R = 0, N = 0.3))
}

# a run with the species (`lin` NULL) or with their lineages, all with dispersal `d` unless
# `d` is NULL (the propensities of the lineages); `tc` changes trophic_control()
le_run <- function(mod, lin = NULL, d = 0.2, tc = list(), n_steps = 20, seed = 1,
                   initial = NULL, ...) {
  x <- if (is.null(lin)) c(mod, list(species = mod$sp)) else lin
  tc_args <- utils::modifyList(list(attack = x$attack, efficiency = 0.1, mortality = 0.2,
                                    deterministic = TRUE, threshold = 0), tc)
  if (isTRUE(tc$interference)) tc_args$interference <- x$interference
  args <- utils::modifyList(
    list(r = x$r, alpha = x$alpha, dispersal = if (is.null(d)) x$dispersal else d,
         n_steps = n_steps, seed_steps = numeric(0),
         initial = if (is.null(initial)) x$initial else initial, species = x$species,
         trophic = do.call(trophic_control, tc_args)), list(...))
  set.seed(seed)
  do.call(mc_dynamics, args)
}
le_lineages <- function(mod, propensity = c(0.1, 0.2, 0.4), ...) {
  dispersal_lineages(mod$sp, propensity, alpha = mod$alpha, attack = mod$attack, r = mod$r,
                     initial = mod$initial, interference = mod$interference, ...)
}
le_total <- function(out, lin) {
  t(rowsum(t(out$abundance), match(lin$lineages$species, unique(lin$lineages$species))))
}

test_that("the inputs of the lineages carry the species of each one", {
  mod <- le_model()
  lin <- le_lineages(mod, seed_mean = 0.6)
  map <- stats::setNames(rep(mod$sp, each = 3), lin$species)
  expect_identical(attr(lin$dispersal, "dispersal_lineages"), map)
  expect_identical(attr(lin$seed_mean, "dispersal_lineages"), map)
  expect_identical(lineage_map(1, list(2, lin$alpha)), map)
  expect_null(lineage_map(1, list(2, "a"), data.frame(x = 1)))
  # by the names of the species of the engine, in any order, or by position without them
  expect_identical(lineage_groups(map, rev(lin$species), 6), rep(1:2, each = 3))
  expect_identical(lineage_groups(map, NULL, 6), rep(1:2, each = 3))
  expect_identical(lineage_groups(map, paste0("s", 1:6), 6), rep(1:2, each = 3))
  expect_null(lineage_groups(NULL, lin$species, 6))
  expect_error(lineage_groups(map, paste0("s", 1:4), 4), "are not the species of the simul")
  expect_error(lineage_groups(TRUE, lin$species, 6), "older version")
  # the sums by species, in the column of each lineage, and the shared draws
  n <- matrix(1:12, 2, 6)
  expect_identical(lineage_total(n, NULL), n)
  expect_equal(lineage_total(n, rep(1:2, each = 3)),
               rbind(rep(c(9, 27), each = 3), rep(c(12, 30), each = 3)))
  set.seed(4)
  u <- lineage_draws(5, c(2, 2, 1, 2, 1))
  expect_identical(dim(u), c(5L, 5L))
  expect_identical(u[, 1], u[, 2])
  expect_identical(u[, 1], u[, 4])
  expect_identical(u[, 3], u[, 5])
  expect_false(identical(u[, 1], u[, 3]))
})

test_that("with equal propensities the lineages add up to the species (L1, L2)", {
  mod <- le_model()
  lin <- le_lineages(mod)
  uneven <- sweep(lin$initial, 2, rep(c(0.5, 1, 1.5), 2), "*")
  for (tc in list(list(), list(interference = TRUE), list(basal = "ricker"))) {
    whole <- le_run(mod, tc = tc)
    split <- le_run(mod, lin, tc = tc)
    expect_equal(le_total(split, lin), whole$abundance, tolerance = 1e-10,
                 ignore_attr = TRUE)
    # shared fitness: the frequencies of the lineages stay those of the start
    freq <- le_run(mod, lin, tc = tc, initial = uneven)
    f <- freq$abundance / lineage_total(freq$abundance, rep(1:2, each = 3))
    expect_equal(f, matrix(rep(c(1, 2, 3) / 6, 2), 4, 6, byrow = TRUE), tolerance = 1e-10,
                 ignore_attr = TRUE)
  }
  # interference is that of the consumers of the species: a lineage alone feels the same
  # denominator as the three together
  inner <- list(interference = c(0, 0, 0, 0.3, 0.3, 0.3), group = rep(1:2, each = 3))
  n <- unname(lin$initial)
  expect_equal(trophic_interference(n, inner, 1:6)[, 4:6],
               matrix(0.3 * mod$initial[, "N"], 4, 3))
  expect_equal(trophic_interference(n[, 4:6], inner, 4:6), matrix(0.3 * mod$initial[, "N"], 4, 3))
  # through simulate_metacommunity(), which rebuilds `alpha`: the species still arrive
  set.seed(2)
  tr <- species_traits(ape::rcoal(2, tip.label = c("a", "b")))
  ln <- dispersal_lineages(rownames(tr), c(0.1, 0.3), traits = tr)
  plain <- matrix(0.01, 4, 4, dimnames = list(ln$species, ln$species))
  expect_error(simulate_metacommunity(landscape_implicit(3), ln$traits, plain, dispersal = 0.1,
                                      n_steps = 12, seed_steps = 10),
               "need `seed_mean` from `dispersal_lineages")
})

test_that("with different propensities one step is that of the mean propensity (L5)", {
  mod <- le_model()
  lin <- le_lineages(mod)
  for (rule in c("passive", "habitat_selection")) {
    for (tc in list(list(), list(interference = TRUE))) {
      whole <- le_run(mod, d = mean(c(0.1, 0.2, 0.4)), tc = tc, n_steps = 1,
                      dispersal_rule = rule)
      split <- le_run(mod, lin, d = NULL, tc = tc, n_steps = 1, dispersal_rule = rule)
      expect_equal(le_total(split, lin), whole$abundance, tolerance = 1e-12,
                   ignore_attr = TRUE)
    }
  }
})

test_that("the lineages of a species in a site are lost together (L7)", {
  mod <- le_model()
  lin <- le_lineages(mod)
  losses <- list(list(extirpation = 0.2),
                 list(disturbance = 0.4, disturbance_sensitivity = 0.5),
                 list(disturbance = 0.4, disturbance_sensitivity = 0.5,
                      dormancy = dormancy_control(0.6, 0.8, bank_disturbance = 0.5)))
  for (loss in losses) {
    whole <- do.call(le_run, c(list(mod, n_steps = 12, seed = 7, record_steps = 1:12), loss))
    split <- do.call(le_run, c(list(mod, lin, n_steps = 12, seed = 7, record_steps = 1:12),
                               loss))
    # one draw per species and site in both runs: the same losses with the same seed
    expect_equal(le_total(split, lin), whole$abundance, tolerance = 1e-10,
                 ignore_attr = TRUE)
    here <- split$history > 0
    count <- apply(here, 3, function(x) x[, 1:3, drop = FALSE] %*% rep(1, 3))
    expect_true(all(count %in% c(0, 3)))
    expect_true(any(count == 0))
    count <- apply(here, 3, function(x) x[, 4:6, drop = FALSE] %*% rep(1, 3))
    expect_true(all(count %in% c(0, 3)))
    # the bank of dormancy too
    if (!is.null(loss$dormancy)) {
      expect_equal(t(rowsum(t(split$bank), rep(1:2, each = 3))), whole$bank,
                   tolerance = 1e-10, ignore_attr = TRUE)
      banked <- split$bank_history > 0
      count <- apply(banked, 3, function(x) x %*% (outer(rep(1:2, each = 3), 1:2, "==") + 0))
      expect_true(all(count %in% c(0, 3)))
      expect_true(any(count == 0))
    }
  }
  # without lineages the draws are those of before
  set.seed(3)
  u <- stats::runif(4 * 2)
  one <- le_run(mod, n_steps = 1, seed = 3, extirpation = 0.5, d = 0)
  expect_identical(unname(one$abundance == 0), matrix(u < 0.5, 4, 2))
})

test_that("a species receives its seeds once (L8)", {
  mod <- le_model()
  lin <- le_lineages(mod, seed_mean = 0.6)
  expect_equal(as.numeric(lin$seed_mean), rep(0.2, 6))
  expect_identical(names(lin$seed_mean), lin$species)
  # one value per species, by name or in order, and lineages in unequal numbers
  two <- dispersal_lineages(mod$sp, list(R = c(0, 1), N = c(0, 0.5, 1)),
                            seed_mean = c(N = 3, R = 1))
  expect_equal(as.numeric(two$seed_mean), c(0.5, 0.5, 1, 1, 1))
  expect_equal(as.numeric(dispersal_lineages(mod$sp, c(0, 1), seed_mean = c(1, 3))$seed_mean),
               c(0.5, 0.5, 1.5, 1.5))
  expect_error(dispersal_lineages(mod$sp, 0.1, seed_mean = 1:3), "`seed_mean`")
  expect_error(dispersal_lineages(mod$sp, 0.1, seed_mean = -1), "`seed_mean`")
  expect_error(dispersal_lineages(mod$sp, 0.1, seed_mean = "a"), "`seed_mean`")
  expect_error(dispersal_lineages(mod$sp, 0.1, seed_mean = c(a = 1, b = 2)),
               "names of `seed_mean`")
  whole <- le_run(mod, seed_steps = c(5, 10), seed_mean = 0.6)
  split <- le_run(mod, lin, seed_steps = c(5, 10), seed_mean = lin$seed_mean)
  expect_equal(le_total(split, lin), whole$abundance, tolerance = 1e-10, ignore_attr = TRUE)
  # seeds with another `seed_mean` would give every lineage the seeds of its species
  msg <- "need `seed_mean` from `dispersal_lineages"
  expect_error(le_run(mod, lin, seed_steps = c(5, 10), seed_mean = 0.6), msg)
  expect_error(le_run(mod, lin, seed_steps = 5, seed_mean = rep(0.2, 6)), msg)
  # the start without `initial` is made of seeds too
  args <- list(lin$r, lin$alpha, 0.2, n_steps = 2, seed_steps = numeric(0),
               species = lin$species)
  expect_error(do.call(mc_dynamics, args), msg)
  set.seed(5)
  start <- do.call(mc_dynamics, c(args, list(seed_mean = lin$seed_mean)))
  expect_identical(dim(start$abundance), c(4L, 6L))
  # seed steps outside the run are no seeds
  expect_no_error(le_run(mod, lin, seed_steps = 50))
  expect_true(check_lineages_seeds(NULL, 0.5, 5, NULL, 10))
})

test_that("the threshold acts on the species (L9)", {
  mod <- le_model()
  lin <- le_lineages(mod)
  # N has 1 / 3 per lineage in sites 1 and 3, below the threshold, and 1 as a species
  expect_true(all(lin$initial[c(1, 3), 4:6] < 0.5))
  for (steps in c(1, 20)) {
    whole <- le_run(mod, tc = list(threshold = 0.5), n_steps = steps)
    split <- le_run(mod, lin, tc = list(threshold = 0.5), n_steps = steps)
    expect_equal(le_total(split, lin), whole$abundance, tolerance = 1e-10,
                 ignore_attr = TRUE)
  }
  expect_true(all(le_run(mod, lin, tc = list(threshold = 0.5), n_steps = 1)$abundance > 0))
  # a species below the threshold loses all its lineages
  low <- le_run(mod, lin, tc = list(threshold = 2), n_steps = 1, d = 0)
  gone <- le_run(mod, tc = list(threshold = 2), n_steps = 1, d = 0)$abundance == 0
  expect_true(any(gone))
  expect_identical(unname(low$abundance == 0), unname(gone[, rep(1:2, each = 3)]))
  # the bank of dormancy too
  dorm <- dormancy_control(0.6, 0.8)
  whole <- le_run(mod, tc = list(threshold = 0.5), dormancy = dorm)
  split <- le_run(mod, lin, tc = list(threshold = 0.5), dormancy = dorm)
  expect_equal(le_total(split, lin), whole$abundance, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(t(rowsum(t(split$bank), rep(1:2, each = 3))), whole$bank, tolerance = 1e-10,
               ignore_attr = TRUE)
})

test_that("the refusals with lineages stop with their reasons (L11)", {
  mod <- le_model()
  lin <- le_lineages(mod)
  expect_error(le_run(mod, lin, tc = list(deterministic = FALSE), initial = lin$initial * 3,
                      dispersal_rule = "habitat_selection"), "works on expected flows")
  expect_error(le_run(mod, lin, recruitment = "lottery", microsites = 50, mortality = 0.3,
                      dormancy = dormancy_control(0.6, 0.8)),
               "`dormancy` does not work with `recruitment = \"lottery\"`")
  expect_error(le_run(mod, lin, tc = list(deterministic = FALSE)), "whole numbers")
  set.seed(1)
  tr <- species_traits(ape::rcoal(3))
  ln <- dispersal_lineages(rownames(tr), c(0, 0.2), traits = tr)
  spec <- speciation_control("point", rate = 0.01)
  expect_error(simulate_evolving_metacommunity(landscape_implicit(4), ln$traits, spec,
                                               dispersal = ln$dispersal, n_steps = 5),
               "would not compete as one species, and they would speciate")
})
