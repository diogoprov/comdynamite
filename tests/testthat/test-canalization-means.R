# maladaptation(), trait_change() and sample_individuals() from the means of the populations
# with the canalization of simulate_individuals(): without it and with a matrix of zeros,
# the results of the code before the canalization offset existed (K0, values stored to full
# precision from that code); with it, the phenotype against the snapshots (K1), the
# deviation in one site (K2), the partition of trait_change() (K3), the load with the
# expressed variance (K4), several traits, and the individuals drawn from the means.

cm_kappa <- 0.4
# two species on a 3 x 3 torus with selection on survival, one or two traits
cm_run <- function(two = FALSE, plasticity = "developmental", ...) {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  initial <- cbind(sp1 = (ls$env == 40) * 20, sp2 = (ls$env == 60) * 20)
  control <- individual_control(microsites = 60, capacity = 45, snapshots = TRUE,
                                plasticity = plasticity)
  set.seed(11)
  if (!two) {
    return(simulate_individuals(
      ls, traits, initial, dispersal = 0.1, n_steps = 8, record_steps = c(4, 8),
      evolution = evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.3),
      control = control, ...))
  }
  axis2 <- data.frame(optimum = c(0, 1), sigma = 3, r_max = 1, row.names = sp)
  simulate_individuals(
    ls, list(axis1 = traits, axis2 = axis2), initial, dispersal = 0.1, n_steps = 8,
    record_steps = c(4, 8), env = data.frame(axis1 = ls$env, axis2 = rep(c(0, 1, 2), 3)),
    evolution = evolution_control(genetic_var = matrix(c(4, 1, 1, 2), 2),
                                  env_var = matrix(c(2, -0.5, -0.5, 1), 2),
                                  plasticity = c(0.3, 0.1)),
    control = control, ...)
}
# an environment that rises in time, which a labile phenotype and its canalization follow
cm_warming <- outer(rep(c(40, 60, 40), 3), 0.5 * seq_len(8), "+")
cm_labile <- function(...) {
  cm_run(plasticity = "labile", env_time = cm_warming,
         canalization = matrix(cm_kappa, 9, 8), ...)
}
# the mean of the canalized phenotype without the environmental deviation, (1 - kappa)
# (breeding value + plastic part) + kappa theta, of each population of a snapshot, with
# `theta` the environment of the sites; in the order of the rows of maladaptation()
cm_snapshot_means <- function(snap, theta, sites, kappa = cm_kappa, suffix = "") {
  value <- (1 - kappa) * (snap[[paste0("breeding_value", suffix)]] +
                            snap[[paste0("plastic", suffix)]]) +
    kappa * theta[match(snap$site, sites)]
  out <- stats::aggregate(value, list(species = snap$species, site = snap$site), mean)
  out[order(match(out$site, sites), out$species), ]
}
cm_new <- c("canalized", "canalized_history", "canalized_keep2", "canalized_keep2_history")

test_that("K0: without canalization the output and the functions are those of before", {
  sim <- cm_run()
  expect_false(any(cm_new %in% names(sim$evolution)))
  expect_identical(names(sim$evolution),
                   c("genetic", "plastic", "phenotype", "history", "environment",
                     "environment_history", "since_change", "reference", "genetic_variance",
                     "variance_history", "settings", "plastic_history"))
  m <- maladaptation(sim)
  m4 <- maladaptation(sim, 4)
  tc <- trait_change(sim)
  # values of the code before the canalization offset, to full precision
  expect_identical(dim(m), c(15L, 9L))
  expect_identical(dim(m4), c(12L, 9L))
  expect_equal(m$phenotype[c(1, 7)], c(38.290750626945439, 44.167075036756302),
               tolerance = 1e-12)
  expect_equal(m$load[c(1, 7)], c(0.0035952831710547306, 0.26775511778906469),
               tolerance = 1e-12)
  expect_equal(m$distance[3], 0.25270245207854758, tolerance = 1e-12)
  expect_equal(m4$deviation[c(2, 5)], c(-17.192090786867332, 1.445418622641526),
               tolerance = 1e-12)
  expect_equal(m4$load[c(2, 5)], c(0.30510879295433901, 0.0025696423032947058),
               tolerance = 1e-12)
  expect_equal(tc$community$within[c(1, 5)], c(0.15570897876750647, -0.141529739603655),
               tolerance = 1e-12)
  expect_equal(tc$community$total[2], 0.13017284075299074, tolerance = 1e-12)
  expect_equal(tc$growth$total[2], 0.031282688932218861, tolerance = 1e-12)
  set.seed(5)
  ind <- sample_individuals(sim, n = 3, source = "evolution")
  expect_equal(ind$trait[c(1, 10)], c(36.306250393979177, 38.589469812978642),
               tolerance = 1e-12)

  # a matrix of zeros: the same results, with an offset of zero and a share of one
  zero <- cm_run(canalization = matrix(0, 9, 8))
  expect_true(all(cm_new %in% names(zero$evolution)))
  present <- !is.na(zero$evolution$genetic)
  expect_identical(unname(zero$evolution$canalized[present]), rep(0, sum(present)))
  expect_identical(unname(zero$evolution$canalized_keep2[present]), rep(1, sum(present)))
  expect_true(all(zero$evolution$canalized_history == 0, na.rm = TRUE))
  expect_identical(maladaptation(zero), m)
  expect_identical(maladaptation(zero, 4), m4)
  expect_identical(trait_change(zero), tc)
  set.seed(5)
  expect_identical(sample_individuals(zero, n = 3, source = "evolution"), ind)
})

test_that("K0: several traits without canalization and with zeros", {
  sim <- cm_run(two = TRUE)
  expect_false(any(cm_new %in% names(sim$evolution)))
  m <- maladaptation(sim)
  m4 <- maladaptation(sim, 4)
  tc <- trait_change(sim, trait = "axis2")
  expect_equal(m$phenotype_axis2[c(1, 7)], c(0.16575873073044456, 0.087353480867171179),
               tolerance = 1e-12)
  expect_equal(m$load[c(1, 7)], c(0.0034175775298495026, 0.0045858137983609826),
               tolerance = 1e-12)
  expect_equal(m4$distance[c(2, 5)], c(1.0547133692023574, 0.3920883768553266),
               tolerance = 1e-12)
  expect_equal(tc$community$total[2], -0.27991167325823096, tolerance = 1e-12)
  set.seed(5)
  ind <- sample_individuals(sim, n = 3, source = "evolution")
  expect_equal(ind$axis2[c(1, 10)], c(-0.69398264031211843, -1.9582704924109642),
               tolerance = 1e-12)
  set.seed(5)
  noisy <- sample_individuals(sim, n = 3, source = "evolution", intraspecific_sd = 0.5)
  expect_equal(noisy$axis1[c(1, 10)], c(40.93666245477776, 34.837543369490305),
               tolerance = 1e-12)

  zero <- cm_run(two = TRUE, canalization = matrix(0, 9, 8))
  expect_identical(dim(zero$evolution$canalized), dim(zero$evolution$plastic))
  expect_identical(dim(zero$evolution$canalized_keep2_history),
                   dim(zero$evolution$plastic_history))
  # the Mahalanobis distance is solved population by population with canalization, which
  # can differ in the last bits from the solution by species
  expect_equal(maladaptation(zero), m, tolerance = 1e-12)
  expect_equal(maladaptation(zero, 4), m4, tolerance = 1e-12)
  expect_identical(trait_change(zero, trait = "axis2"), tc)
  # the individuals are drawn with the same numbers, scaled trait by trait
  set.seed(5)
  expect_equal(sample_individuals(zero, n = 3, source = "evolution"), ind,
               tolerance = 1e-12)
})

test_that("K1: the phenotype of maladaptation() is the mean canalized one of the snapshots", {
  sim <- cm_labile()
  ev <- sim$evolution
  sites <- rownames(sim$abundance)
  for (s in c(4, 8)) {
    label <- paste0("step", s)
    want <- cm_snapshot_means(sim$individuals[[label]], ev$environment_history[, label],
                              sites)
    got <- maladaptation(sim, s)
    expect_identical(got$site, want$site)
    expect_identical(got$species, want$species)
    expect_equal(got$phenotype, want$x, tolerance = 1e-10)
    expect_equal(got$deviation, got$env - want$x, tolerance = 1e-10)
  }
  # the last step, read from the state at the end, and the plastic part matters
  expect_equal(maladaptation(sim)$phenotype, maladaptation(sim, 8)$phenotype,
               tolerance = 1e-10)
  expect_gt(max(abs(ev$plastic), na.rm = TRUE), 0.1)
  expect_gt(max(abs(ev$canalized), na.rm = TRUE), 0.1)
  expect_equal(ev$canalized_history[, , "step8"], ev$canalized, tolerance = 1e-12)

  # plasticity during development, in a constant environment
  dev <- cm_run(canalization = matrix(cm_kappa, 9, 8))
  want <- cm_snapshot_means(dev$individuals$step8, dev$evolution$environment, sites)
  expect_equal(maladaptation(dev)$phenotype, want$x, tolerance = 1e-10)
})

test_that("K2: in one site, the deviation shrinks by 1 - kappa", {
  ls <- landscape_implicit(2)
  # the second site, empty, moves the reference of the reaction norm away from 12
  ls$env <- c(12, 20)
  traits <- data.frame(optimum = 10, sigma = 4, r_max = 3, row.names = "sp1")
  set.seed(3)
  sim <- simulate_individuals(
    ls, traits, matrix(c(30, 0), 2, 1, dimnames = list(NULL, "sp1")), dispersal = 0,
    n_steps = 6, record_steps = c(3, 6),
    evolution = evolution_control(genetic_var = 1, env_var = 0.5, plasticity = 0.5),
    control = individual_control(microsites = 40, capacity = 30),
    canalization = matrix(cm_kappa, 2, 6))
  ev <- sim$evolution
  m <- maladaptation(sim)
  expect_identical(nrow(m), 1L)
  expect_gt(abs(ev$plastic[1, 1]), 0.1)
  expect_equal(m$deviation, (1 - cm_kappa) * (12 - ev$genetic[1, 1] - ev$plastic[1, 1]),
               tolerance = 1e-10)
  m3 <- maladaptation(sim, 3)
  expect_equal(m3$deviation, (1 - cm_kappa) * (12 - ev$history[1, 1, "step3"] -
                                                 ev$plastic_history[1, 1, "step3"]),
               tolerance = 1e-10)
})

test_that("K3: the partition of trait_change() adds up to the canalized change", {
  sim <- cm_labile()
  ev <- sim$evolution
  sites <- rownames(sim$abundance)
  # the community mean of the canalized phenotype of each site, from the snapshots
  community <- function(label) {
    snap <- sim$individuals[[label]]
    value <- (1 - cm_kappa) * (snap$breeding_value + snap$plastic) +
      cm_kappa * ev$environment_history[match(snap$site, sites), label]
    as.vector(tapply(value, factor(snap$site, sites), mean))
  }
  tc <- trait_change(sim)
  com <- tc$community
  expect_identical(com$site, sites)
  expect_equal(com$mean_from, community("step4"), tolerance = 1e-10)
  expect_equal(com$mean_to, community("step8"), tolerance = 1e-10)
  expect_equal(com$sorting + com$turnover + com$within + com$covariance,
               community("step8") - community("step4"), tolerance = 1e-10)
  expect_equal(com$genetic + com$plastic, com$within, tolerance = 1e-10)
  expect_equal(com$cov_genetic + com$cov_plastic, com$covariance, tolerance = 1e-10)
  # the plastic component is not that of the run read without the offset
  bare <- sim
  bare$evolution <- ev[setdiff(names(ev), cm_new)]
  expect_gt(max(abs(trait_change(bare)$community$plastic - com$plastic)), 0.01)
  expect_equal(trait_change(bare)$community$genetic, com$genetic, tolerance = 1e-12)
  # and the partition of the growth rate still has no residual
  gr <- tc$growth
  expect_gt(nrow(gr), 0)
  expect_equal(gr$genetic + gr$plastic + gr$environment, gr$total, tolerance = 1e-10)
})

test_that("K4: the load uses the expressed variance", {
  sim <- cm_labile()
  ev <- sim$evolution
  sites <- rownames(sim$abundance)
  present <- !is.na(ev$genetic)
  expect_equal(unname(ev$canalized_keep2[present]), rep((1 - cm_kappa)^2, sum(present)),
               tolerance = 1e-12)
  cell <- function(m, x) x[cbind(match(m$site, sites), match(m$species, colnames(x)))]
  # the last step: the variance of the breeding values of each population plus VE
  m <- maladaptation(sim)
  want <- cm_snapshot_means(sim$individuals$step8, ev$environment, sites)
  v <- cell(m, ev$genetic_variance)
  v[is.na(v)] <- 0
  width <- 20^2 + cell(m, ev$canalized_keep2) * (v + 2)
  d <- m$env - want$x
  expect_equal(m$load, 1 - exp(-d^2 / (2 * width)), tolerance = 1e-10)
  expect_equal(m$distance, abs(d) / sqrt(width), tolerance = 1e-10)
  # a recorded step: the genetic variance of the settings plus VE
  m4 <- maladaptation(sim, 4)
  want <- cm_snapshot_means(sim$individuals$step4, ev$environment_history[, "step4"], sites)
  width <- 20^2 + cell(m4, ev$canalized_keep2_history[, , "step4"]) * (4 + 2)
  d <- m4$env - want$x
  expect_equal(m4$load, 1 - exp(-d^2 / (2 * width)), tolerance = 1e-10)
  # the load is not the one of the variance without canalization
  expect_gt(max(abs(m4$load - (1 - exp(-d^2 / (2 * (20^2 + 6)))))), 1e-6)
})

test_that("several traits: phenotype, load and trait_change() per axis", {
  kappa <- c(axis1 = 0.4, axis2 = 0.2)
  env2 <- array(c(cm_warming, matrix(rep(c(0, 1, 2), 3), 9, 8)), c(9, 8, 2),
                dimnames = list(NULL, NULL, names(kappa)))
  sim <- cm_run(two = TRUE, plasticity = "labile", env_time = env2,
                canalization = list(axis1 = matrix(kappa[[1]], 9, 8),
                                    axis2 = matrix(kappa[[2]], 9, 8)))
  ev <- sim$evolution
  sites <- rownames(sim$abundance)
  for (s in c(4, 8)) {
    label <- paste0("step", s)
    m <- maladaptation(sim, s)
    for (axis in names(kappa)) {
      want <- cm_snapshot_means(sim$individuals[[label]],
                                ev$environment_history[, axis, label], sites,
                                kappa = kappa[[axis]], suffix = paste0("_", axis))
      expect_equal(m[[paste0("phenotype_", axis)]], want$x, tolerance = 1e-10)
    }
  }
  # the Mahalanobis distance of each population under Omega + P, with the variance of each
  # trait times its mean (1 - kappa)^2 and the covariance times the root of their product
  root <- diag(1 - kappa)
  p <- root %*% (ev$genetic_var$sp1 + ev$env_var$sp1) %*% root
  m <- maladaptation(sim)
  dev <- as.matrix(m[c("deviation_axis1", "deviation_axis2")])
  want <- sqrt(rowSums((dev %*% solve(diag(c(20, 3)^2) + p)) * dev))
  expect_equal(m$distance, unname(want), tolerance = 1e-10)
  expect_equal(m$load, 1 - exp(-unname(want)^2 / 2), tolerance = 1e-10)
  # trait_change() on the second axis: the canalized means and no residual
  com <- trait_change(sim, trait = "axis2")$community
  snap <- sim$individuals$step8
  value <- (1 - kappa[[2]]) * (snap$breeding_value_axis2 + snap$plastic_axis2) +
    kappa[[2]] * ev$environment[match(snap$site, sites), "axis2"]
  expect_equal(com$mean_to, as.vector(tapply(value, factor(snap$site, sites), mean)),
               tolerance = 1e-10)
  expect_equal(com$sorting + com$turnover + com$within + com$covariance, com$total,
               tolerance = 1e-10)
  expect_equal(com$genetic + com$plastic, com$within, tolerance = 1e-10)
})

test_that("sample_individuals() from the means draws the canalized phenotype", {
  sim <- cm_labile()
  ev <- sim$evolution
  m <- maladaptation(sim)
  set.seed(9)
  ind <- sample_individuals(sim, n = 4, source = "evolution")
  key <- match(paste(ind$site, ind$species), paste(m$site, m$species))
  expect_equal(ind$population_mean, m$phenotype[key], tolerance = 1e-10)
  # the deviations: those of the variance of the breeding values plus VE, times 1 - kappa
  v <- ev$genetic_variance[cbind(match(ind$site, rownames(ev$genetic)),
                                 match(ind$species, colnames(ev$genetic)))]
  v[is.na(v)] <- 0
  set.seed(9)
  expect_equal(ind$trait - ind$population_mean,
               stats::rnorm(nrow(ind)) * (1 - cm_kappa) * sqrt(v + 2), tolerance = 1e-10)

  # several traits: the means per axis, and the deviations shrink by 1 - kappa of the axis
  kappa <- c(0.4, 0.2)
  two <- cm_run(two = TRUE, canalization = array(rep(kappa, each = 72), c(9, 8, 2)))
  free <- two
  free$evolution$canalized_keep2[] <- 1
  m2 <- maladaptation(two)
  set.seed(9)
  ind2 <- sample_individuals(two, n = 4, source = "evolution")
  set.seed(9)
  ind_free <- sample_individuals(free, n = 4, source = "evolution")
  key <- match(paste(ind2$site, ind2$species), paste(m2$site, m2$species))
  for (a in 1:2) {
    axis <- paste0("axis", a)
    mean_a <- ind2[[paste0("mean_", axis)]]
    expect_equal(mean_a, m2[[paste0("phenotype_", axis)]][key], tolerance = 1e-10)
    expect_equal(ind2[[axis]] - mean_a, (1 - kappa[a]) * (ind_free[[axis]] - mean_a),
                 tolerance = 1e-10)
  }
})

test_that("sample_individuals() with several traits adds the error of intraspecific_sd whole", {
  kappa <- c(0.4, 0.2)
  two <- cm_run(two = TRUE, canalization = array(rep(kappa, each = 72), c(9, 8, 2)))
  set.seed(9)
  plain <- sample_individuals(two, n = 4, source = "evolution")
  set.seed(9)
  noisy <- sample_individuals(two, n = 4, source = "evolution", intraspecific_sd = 0.5)
  # the canalized deviations are drawn first, so the error is a further, unshrunk draw
  extra <- noisy$axis1 - plain$axis1
  expect_true(all(is.finite(extra)) && any(abs(extra) > 0))
  expect_equal(noisy$mean_axis1, plain$mean_axis1)
})
