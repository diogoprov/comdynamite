# `natal_site` in the snapshots of simulate_individuals() and loci_effects_for_G() (#230).
# The criteria L0 to L5 are in data-raw/validation_natal_site.R; these are their fast forms.
# L0 (nothing else changes) is in the fixture tests of test-individuals-mv.R and
# test-individuals-natal.R, which drop the column with individuals_v0_strip().

ns_modes <- list(
  survival = function(...) {
    individual_control(microsites = 40, capacity = 30, snapshots = TRUE, ...)
  },
  lottery = function(...) {
    individual_control(selection = "fecundity", microsites = 30, snapshots = TRUE, ...)
  },
  viability = function(...) {
    individual_control(selection = "fecundity", recruitment = "viability", microsites = 30,
                       snapshots = TRUE, ...)
  })
ns_run <- function(mode, dispersal, two = FALSE, n_steps = 12, seed = 5, ...) {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * 20, sp2 = (ls$env == 60) * 20)
  set.seed(seed)
  if (!two) {
    return(simulate_individuals(
      ls, traits, initial, dispersal = dispersal, n_steps = n_steps,
      record_steps = seq_len(n_steps),
      evolution = evolution_control(genetic_var = 4, env_var = 2),
      control = ns_modes[[mode]](), ...))
  }
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  simulate_individuals(
    ls, list(axis1 = traits, axis2 = axis2), initial, dispersal = dispersal,
    n_steps = n_steps, record_steps = seq_len(n_steps),
    env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)),
    evolution = evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                                  env_var = matrix(c(2, -0.5, -0.5, 1), 2)),
    control = ns_modes[[mode]](), ...)
}
# the individuals born at each step with a natal site that is not their site
ns_foreign <- function(sim, survival) {
  vapply(seq_along(sim$individuals), function(step) {
    ind <- sim$individuals[[step]]
    if (survival) {
      # 20 founders in each of the 9 sites
      before <- if (step == 1L) seq_len(180) else sim$individuals[[step - 1L]]$id
      ind <- ind[!ind$id %in% before, ]
    }
    sum(ind$natal_site != ind$site)
  }, numeric(1))
}

test_that("natal_site is the last column of every snapshot and names a site", {
  for (mode in names(ns_modes)) {
    for (two in c(FALSE, TRUE)) {
      sim <- ns_run(mode, 0.1, two, n_steps = 4)
      for (ind in sim$individuals) {
        expect_identical(names(ind)[ncol(ind)], "natal_site", info = mode)
        expect_true(all(ind$natal_site %in% rownames(sim$abundance)), info = mode)
        expect_type(ind$natal_site, "character")
      }
    }
  }
  # no snapshots, no column
  ls <- landscape_implicit(2)
  set.seed(1)
  plain <- simulate_individuals(
    ls, data.frame(optimum = 0, sigma = 5, r_max = 5, row.names = "sp1"),
    matrix(20, 2, 1, dimnames = list(NULL, "sp1")), n_steps = 3, record_steps = 3,
    control = individual_control(microsites = 30, capacity = 20))
  expect_null(plain$individuals)
})

test_that("recruits with another natal site are the immigrants of demography (L1)", {
  for (mode in names(ns_modes)) {
    for (two in c(FALSE, TRUE)) {
      sim <- ns_run(mode, 0.1, two)
      info <- paste(mode, two)
      expect_gt(sum(sim$demography[, "immigrants"]), 0)
      expect_identical(ns_foreign(sim, mode == "survival"),
                       unname(sim$demography[, "immigrants"]), info = info)
    }
  }
})

test_that("without dispersal every natal site is the site (L2)", {
  for (mode in names(ns_modes)) {
    sim <- ns_run(mode, 0)
    for (ind in sim$individuals) expect_identical(ind$natal_site, ind$site, info = mode)
  }
})

test_that("founders have their own site as natal site (L3)", {
  sim <- ns_run("survival", 0.3)
  n_founders <- 180  # 20 in each of the 9 sites
  seen <- 0L
  for (ind in sim$individuals) {
    founders <- ind[ind$id <= n_founders, ]
    seen <- seen + nrow(founders)
    expect_identical(founders$natal_site, founders$site)
  }
  expect_gt(seen, 0L)
})

test_that("natal_site follows the individual with by-species dispersal and disturbance", {
  for (mode in names(ns_modes)) {
    sim <- ns_run(mode, c(0.05, 0.3), disturbance = 0.05, n_steps = 15, seed = 8)
    # an individual keeps its natal site for life (survival: the same id across snapshots)
    all_ind <- do.call(rbind, sim$individuals)
    expect_true(all(tapply(all_ind$natal_site, all_ind$id,
                           function(x) length(unique(x))) == 1L), info = mode)
    expect_true(any(all_ind$natal_site != all_ind$site), info = mode)
  }
})

test_that("loci_effects_for_G() gives G0 exactly, with effects that sum to zero (L4)", {
  set.seed(10401)
  for (q in 1:4) {
    G0 <- stats::rWishart(1, q + 2, diag(q))[, , 1]
    for (n_loci in c(q + 1, 20)) {
      for (p in c(0.5, 0.2)) {
        effect <- loci_effects_for_G(if (q == 1) as.numeric(G0) else G0, n_loci, p)
        info <- paste(q, n_loci, p)
        if (q == 1) {
          # one effect, the same at every locus, as `loci` takes it for one trait
          expect_length(effect, 1)
          effect <- matrix(effect, n_loci, 1)
        } else {
          expect_identical(dim(effect), c(as.integer(n_loci), q), info = info)
          expect_lte(max(abs(colSums(effect))), 1e-10)
        }
        expect_lte(max(abs(loci_covariance(rep(p, n_loci), effect) - G0)) / max(diag(G0)),
                   1e-10)
      }
    }
  }
  # deterministic, and the names of the traits are kept
  G0 <- matrix(c(1, 0.6, 0.6, 2), 2, dimnames = list(NULL, c("a", "b")))
  expect_identical(loci_effects_for_G(G0, 10), loci_effects_for_G(G0, 10))
  expect_identical(colnames(loci_effects_for_G(G0, 10)), c("a", "b"))
  expect_s3_class(evolution_control(env_var = diag(2), loci = list(
    n = 10, effect = loci_effects_for_G(G0, 10, 0.3), mutation = 0, frequency = 0.3)),
    "mc_evolution")
})

test_that("loci_effects_for_G() checks its arguments", {
  G0 <- matrix(c(1, 0.6, 0.6, 2), 2)
  expect_error(loci_effects_for_G(G0, 2), "must be greater than the number of traits \\(2\\)")
  expect_error(loci_effects_for_G(1, 1), "must be greater than the number of traits \\(1\\)")
  expect_error(loci_effects_for_G(G0, 2.5), "`n_loci` must be one whole number")
  expect_error(loci_effects_for_G(matrix(c(1, 2, 2, 1), 2), 10), "positive definite")
  expect_error(loci_effects_for_G(matrix(c(1, 1, 1, 1), 2), 10), "positive definite")
  expect_error(loci_effects_for_G(matrix(c(1, 1, 1, 1), 2), 10, 0.2), "positive definite")
  expect_error(loci_effects_for_G(matrix(0, 2, 2), 10), "positive definite")
  expect_error(loci_effects_for_G(matrix(c(1, 0.5, 0.2, 1), 2), 10), "symmetric")
  expect_error(loci_effects_for_G(matrix(1, 2, 3), 10), "symmetric")
  expect_error(loci_effects_for_G(matrix(c(1, NA, NA, 1), 2), 10), "symmetric")
  expect_error(loci_effects_for_G(matrix("a", 2, 2), 10), "symmetric")
  expect_error(loci_effects_for_G(0, 10), "`G0` must be")
  expect_error(loci_effects_for_G(-1, 10), "`G0` must be")
  expect_error(loci_effects_for_G(c(1, 2), 10), "`G0` must be")
  for (p in list(0, 1, 1.2, NA_real_, c(0.2, 0.5), "a")) {
    expect_error(loci_effects_for_G(G0, 10, p), "`frequency` must be")
  }
})

test_that("founders made with loci_effects_for_G() carry G0 (L5, small)", {
  G0 <- matrix(c(1, 0.6, 0.6, 2), 2)
  n <- 4000
  ls <- landscape_implicit(2)
  sp <- data.frame(optimum = 0, sigma = Inf, r_max = 5, row.names = "sp1")
  set.seed(10501)
  sim <- simulate_individuals(
    ls, list(t1 = sp, t2 = sp), matrix(n, 2, 1, dimnames = list(NULL, "sp1")),
    dispersal = 0, env = data.frame(t1 = c(0, 0), t2 = c(0, 0)), n_steps = 1,
    record_steps = 1,
    evolution = evolution_control(loci = list(
      n = 20, effect = loci_effects_for_G(G0, 20), mutation = 0, frequency = 0.5)),
    control = individual_control(selection = "fecundity", inheritance = "clonal",
                                 microsites = n, snapshots = TRUE))
  ind <- sim$individuals[[1]]
  v <- Reduce(`+`, lapply(split(ind[c("breeding_value_t1", "breeding_value_t2")], ind$site),
                          stats::cov)) / 2
  expect_lt(max(abs(unname(v) - G0) / sqrt(outer(diag(G0), diag(G0)))), 0.1)
})
