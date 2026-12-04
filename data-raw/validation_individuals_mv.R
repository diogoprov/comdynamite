# Validation of simulate_individuals() with an environment that varies in time, plasticity
# and several traits (the infinitesimal model with covariance matrices, and loci with effects
# on several traits). All data are simulated; no empirical data are used.
#
# Design and criteria, fixed before running V3 to V8 (2026-12-03). V0 to V2 are exact and are
# also tests of the package (tests/testthat/test-individuals-mv.R). Before the criteria were
# committed, the script was run only with IND_MV_SMOKE=1 (tiny sizes, nothing saved, values
# not inspected) to check that it runs. Seeds are fixed below; each replicate run sets its
# own seed, so that the results do not depend on the number of cores. Unless stated, the life
# cycle is selection on fecundity (generations that do not overlap), inheritance is sexual,
# there is one species with optimum 0 on every axis, and demes are isolated (dispersal 0), so
# that the demes of a run are replicates.
#
# V0 defaults. With one trait, no `env`, no `env_time` and no plasticity, the output is
#    identical, bit for bit, to that of commit afd362c9 for the same seed: the eight cases of
#    tests/testthat/helper-individuals-v0.R (both life cycles; infinitesimal, loci and no
#    evolution; snapshots, dispersal by species, pool_from, disturbance, clonal inheritance,
#    mutation_var, omega), against the outputs of afd362c9 kept in
#    tests/testthat/fixtures/individuals_v0.rds. The element `control` is left out, since
#    individual_control() gained `plasticity`. Criterion: identical() for every case.
# V1 constant env_time. An `env_time` that repeats the environment of the landscape gives an
#    output identical to that without `env_time`, in both life cycles, with one trait
#    (plasticity 0.3, microsite_sd 1 on survival, both kinds of plasticity) and with two
#    traits. Criterion: identical() for every case.
# V2 reaction norm. With G = 0 and VE = 0, in an environment that steps up by 10 at step 6,
#    the phenotype of every individual in the snapshots of steps 1 to 12 equals optimum +
#    b (e - E0) exactly: with labile plasticity, e is the environment of its microsite (its
#    site, on fecundity) at the recorded step, in both life cycles; with developmental
#    plasticity on survival, the individuals alive before step 6 keep at step 6 the plastic
#    part they had at step 5, and those born at step 6 have that of the new environment; with
#    developmental plasticity on fecundity, e is the environment of the step of the lottery.
#    Criterion: identical() between the phenotypes and the expression above.
# V3 multivariate segregation. Three traits, no selection (sigma = Inf on all axes),
#    G = [1, 0.6, -0.3; 0.6, 2, 0.4; -0.3, 0.4, 1.5], E = diag(0.5, 1, 2), 20 demes of
#    N = 2000, 50 generations, seed 3003. V is the covariance matrix of the breeding values
#    within each deme at generation 50 (`genetic_covariance`). Criterion: for the mean of V
#    over the demes, |V_ij - G_ij| / sqrt(G_ii G_jj) <= 0.1 for every i, j. The largest such
#    deviation in any single deme is reported, without a criterion.
# V4 correlated response. Two traits, G = [1, 0.5; 0.5, 1.5], E = [0.5, -0.2; -0.2, 1];
#    axis 1 with sigma = 2 and r_max = 20, axis 2 with sigma = Inf; 40 demes of N = 1000; the
#    environment of axis 1 is 0 for 10 generations (the optimum) and 4 from generation 11 on,
#    seed 4004. The change of the mean breeding value of each deme is that between the
#    generations 10 and 15 (five generations of selection). Criterion: the ratio of the mean
#    change on axis 2 to the mean change on axis 1 (means over demes) is within 10% of
#    G_12 / G_11 = 0.5.
# V5 neutral divergence. Two traits, no selection, G = [1, 0.6; 0.6, 2], E = diag(1, 0.5),
#    2000 demes of N = 25 (4 runs of 500 demes, seeds 5001 to 5004), t = 20 generations. B is
#    the covariance matrix among demes of the mean breeding values at generation 20.
#    Criteria: (a) |B_ij / tr(B) - G_ij / tr(G)| <= 0.1 for every i, j; (b) tr(B) is within
#    15% of t tr(G) / N. The expectation of (b) ignores the sampling of the founders, which
#    adds about tr(G) / N, and the loss of variance within demes of 25 individuals, which
#    removes about 1 / N of the variance; these are a few percent and of opposite signs.
# V6 erosion of G with loci. Two traits, no selection, 20 loci with frequency 0.5 in the
#    founders, no mutation, effects of 0.5 on trait 1 and of (0.5, 0.5, -0.5, 0), repeated
#    five times, on trait 2, so that G_0 = [2.5, 0.625; 0.625, 1.875] at the frequencies of
#    the founders; N = 10 (4000 demes: 8 runs of 500, seeds 6101 to 6108) and N = 25 (2000
#    demes: 4 runs of 500, seeds 6201 to 6204); t = 50 generations. G_t is 2 sum_l p_l
#    (1 - p_l) e_l e_l' with the allele frequencies of each deme at generation 50, averaged
#    over demes. Criteria, for each N: (a) tr(G_t) / tr(G_0) is within 10% of
#    (1 - 1 / (2N))^t; (b) |G_t,ij / tr(G_t) - G_0,ij / tr(G_0)| <= 0.1 for every i, j. G_0
#    is that of the frequencies given, not of the founders drawn: the draw of the 2N genes of
#    the founders of a deme is one more round of sampling, so that the expected ratio is
#    (1 - 1 / (2N))^(t + 1), 5% (N = 10) and 2% (N = 25) below the value of the criterion,
#    which is kept as stated; the comparison with t + 1 is reported without a criterion.
# V7 agreement with the population engine. One species, two sites that differ on two axes
#    (environments (2, 1) and (-2, -1), so that E0 = 0), dispersal m = 0.02, labile
#    plasticity b = (0.3, 0.1), sigma = (5, 4), G = [1, 0.4; 0.4, 0.8],
#    E = [0.6, -0.3; -0.3, 1.2] (not proportional to G). Individual engine: 2000 microsites
#    per site, r_max = 5, 200 generations, 8 replicates (seeds 7001 to 7008). Population
#    engine: simulate_metacommunity() with the same niche and environment, Beverton-Holt
#    recruitment (the lottery is not available there with several traits) with alpha = 0.002,
#    2000 individuals per site at the start, no seeds, evolution_control(ne_ratio = Inf) (no
#    drift), 4 replicates (seeds 7101 to 7104). The divergence d is the difference between
#    the mean genetic values of the two sites, on each axis, averaged over the generations
#    101 to 200 and over replicates. The analytic value is the equilibrium of the recursion
#    of the population engine, d' = (1 - 2m) [(I - K) d + K (I - B) dE], with
#    K = G (Omega + P)^-1, Omega = diag(sigma^2), P = G + E, B = diag(b) and dE the
#    difference between the environments of the two sites:
#    d* = [I - (1 - 2m)(I - K)]^-1 (1 - 2m) K (I - B) dE, the multivariate version of d* of
#    the documentation of evolution_control(). Criteria, on each axis: (a) d of the
#    individual engine within 10% of d of the population engine; (b) within 10% of d*.
# V8 plastic lag. One trait, G = 0, VE = 0, b = 0.5, sigma = 20; selection on survival with
#    the default demography (600 microsites, capacity 400, birth 2, mortality 0.1); 20 demes
#    with 400 individuals at the start; the environment is 50 (the optimum) for 100 steps and
#    55 from step 101 on (dE = 5); 120 steps, seed 8001 (labile) and 8002 (developmental).
#    Criteria: (a) labile: the mean plastic part of every deme is 0 at step 100 and b dE = 2.5
#    at step 101 (differences below 1e-12); (b) developmental: at k = 1, 5, 10 and 20 steps
#    after the change, the mean plastic part over all individuals is within 15% of
#    b dE (1 - N_100 s^k / N_(100 + k)), where N_t is the number of individuals at step t and
#    s = (1 - 0.1) exp(-dE^2 / (2 sigma^2)) the survival probability per step of an individual
#    that developed before the change, so that N_100 s^k is the expected number of them still
#    alive; (c) developmental, exact: the same mean equals b dE times the share of the
#    individuals of that step whose `id` is not in the snapshot of step 100 (differences
#    below 1e-12).
#
# Result (2026-12-03, 7 s on 8 cores, with the code and the criteria of commit b6d3d7de):
# all of V0 to V8 passed.
# V0: the eight cases were identical to the outputs of afd362c9. V1: the six cases were
#    identical. V2: all six comparisons were identical (160 individuals kept their plastic
#    part across the change and 81 were born in step 6).
# V3: the mean of V over the 20 demes differed from G by at most 0.009 on the correlation
#    scale (limit 0.1); the largest deviation in a single deme was 0.115.
# V4: the mean changes were 2.313 (SE 0.013) on axis 1 and 1.141 (SE 0.020) on axis 2, a
#    ratio of 0.493 against G_12 / G_11 = 0.5 (-1.4%; limit 10%).
# V5: B = [0.802, 0.498; 0.498, 1.561] among 2000 demes; B / tr(B) differed from G / tr(G) by
#    at most 0.011 (limit 0.1) and tr(B) = 2.363 against t tr(G) / N = 2.4 (-1.5%; limit 15%).
# V6: tr(G_t) / tr(G_0) was 0.0721 against 0.0769 for N = 10 (-6.3%; limit 10%) and 0.3586
#    against 0.3642 for N = 25 (-1.5%); against the expectation with the draw of the
#    founders, (1 - 1 / (2N))^(t + 1), the differences were -1.4% and +0.5%. G_t / tr(G_t)
#    differed from G_0 / tr(G_0) by at most 0.004 (N = 10) and 0.005 (N = 25; limit 0.1).
# V7: the divergence was (1.599, 1.219) in the individual engine (SE 0.010 and 0.008 among
#    8 replicates), (1.511, 1.154) in the population engine and (1.507, 1.152) from the
#    recursion: the individual engine was 5.8% and 5.6% above the population engine and 6.1%
#    and 5.9% above d* (limit 10%), and the population engine was within 0.3% of d*. The
#    criteria were met, but the excess of the individual engine is several times its
#    standard error, so it is a difference between the engines and not sampling noise; its
#    cause was not tested here.
# V8: labile, the mean plastic part of every deme was exactly 0 at step 100 and exactly 2.5
#    at step 101. Developmental, the mean plastic part at 1, 5, 10 and 20 steps after the
#    change was 0.382, 1.266, 1.867 and 2.334, against 0.375, 1.253, 1.869 and 2.339
#    predicted (differences of +1.6%, +1.1%, -0.2% and -0.2%; limit 15%), and equal to b dE
#    times the share of individuals born after the change (differences below 1e-12).
#
# Run from the root of the package: Rscript data-raw/validation_individuals_mv.R
# The results are saved in data-raw/validation_individuals_mv.rds.

library(parallel)

# Settings ----
n_cores <- 8
smoke <- nzchar(Sys.getenv("IND_MV_SMOKE"))
out_file <- "data-raw/validation_individuals_mv.rds"

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
# sizes: the declared ones, or tiny ones to check that the script runs
size <- function(full, tiny) if (smoke) tiny else full
one_species <- function(optimum = 0, sigma = Inf, r_max = 1) {
  data.frame(optimum = optimum, sigma = sigma, r_max = r_max, row.names = "sp1")
}
start <- function(demes, n) matrix(n, demes, 1, dimnames = list(NULL, "sp1"))
lottery <- function(n, ...) {
  individual_control(selection = "fecundity", microsites = n, ...)
}
trace <- function(m) sum(diag(m))
# `n` replicate runs of `f` (a function of the number of the run, which sets its seed) on
# several cores; stops if one of them failed
runs_of <- function(n, f) {
  out <- mclapply(seq_len(n), f, mc.cores = n_cores)
  failed <- vapply(out, inherits, logical(1), what = "try-error")
  if (any(failed)) stop("a replicate run failed: ", out[[which(failed)[1]]])
  out
}
within <- function(value, target, tol) all(abs(value / target - 1) <= tol)

# V0: the defaults against commit afd362c9 ----
v0 <- function() {
  source("tests/testthat/helper-individuals-v0.R", local = TRUE)
  old <- readRDS("tests/testthat/fixtures/individuals_v0.rds")
  cases <- individuals_v0_cases()
  same <- vapply(names(cases), function(case) {
    identical(individuals_v0_strip(cases[[case]]()), old[[case]])
  }, logical(1))
  list(identical = same, pass = all(same))
}

# the case of V1 and V2: two species on a 3 x 3 torus
small_case <- function() {
  ls <- landscape_grid(side = 3, disp_scale = 0.5)
  ls$env <- rep(c(40, 60, 40), 3)
  sp <- c("sp1", "sp2")
  traits <- data.frame(optimum = c(40, 60), sigma = 20, r_max = 5, row.names = sp)
  list(ls = ls, traits = traits,
       initial = cbind(sp1 = (ls$env == 40) * 20, sp2 = (ls$env == 60) * 20),
       step_up = cbind(matrix(ls$env, 9, 5), matrix(ls$env + 10, 9, 7)),
       niche = list(axis1 = traits,
                    axis2 = data.frame(optimum = c(0, 1), sigma = Inf, r_max = 1,
                                       row.names = sp)),
       env = data.frame(axis1 = ls$env, axis2 = rep(0:2, 3)))
}
modes <- list(
  survival = function(...) individual_control(microsites = 30, capacity = 24, ...),
  fecundity = function(...) individual_control(selection = "fecundity", microsites = 24, ...)
)

# V1: an environment constant in env_time ----
v1 <- function() {
  cs <- small_case()
  same <- c()
  for (mode in names(modes)) {
    for (when in c("developmental", "labile")) {
      run <- function(...) {
        set.seed(1001)
        simulate_individuals(
          cs$ls, cs$traits, cs$initial, dispersal = 0.05, n_steps = 12,
          record_steps = c(6, 12),
          evolution = evolution_control(genetic_var = 4, env_var = 2, plasticity = 0.3),
          control = modes[[mode]](snapshots = TRUE, plasticity = when, microsite_sd = 1), ...)
      }
      same[paste(mode, when)] <- identical(run(env_time = matrix(cs$ls$env, 9, 12)), run())
    }
    run2 <- function(...) {
      set.seed(1002)
      simulate_individuals(
        cs$ls, cs$niche, cs$initial, dispersal = 0.05, n_steps = 12, record_steps = c(6, 12),
        env = cs$env,
        evolution = evolution_control(genetic_var = matrix(c(4, 2, 2, 3), 2),
                                      env_var = diag(2), plasticity = c(0.3, 0)),
        control = modes[[mode]](snapshots = TRUE, microsite_sd = 1), ...)
    }
    constant <- lapply(cs$env, function(e) matrix(e, 9, 12))
    same[paste(mode, "two traits")] <- identical(run2(env_time = constant), run2())
  }
  list(identical = same, pass = all(same))
}

# V2: the reaction norm without variance ----
v2 <- function() {
  cs <- small_case()
  b <- c(0.5, 0.2)
  e0 <- mean(cs$ls$env)
  run <- function(mode, when) {
    set.seed(2001)
    simulate_individuals(
      cs$ls, cs$traits, cs$initial, dispersal = 0.1, n_steps = 12, record_steps = 1:12,
      evolution = evolution_control(genetic_var = 0, plasticity = b), env_time = cs$step_up,
      control = modes[[mode]](snapshots = TRUE, plasticity = when,
                              microsite_sd = if (mode == "survival") 2 else 0))
  }
  norm <- function(snap) {
    j <- match(snap$species, c("sp1", "sp2"))
    cs$traits$optimum[j] + b[j] * (snap$microsite_env - e0)
  }
  every <- function(sim) {
    all(vapply(sim$individuals, function(s) identical(s$phenotype, norm(s)), logical(1)))
  }
  dev <- run("survival", "developmental")
  before <- dev$individuals$step5
  after <- dev$individuals$step6
  old <- match(before$id, after$id)
  born <- !after$id %in% before$id
  same <- c(
    labile_survival = every(run("survival", "labile")),
    labile_fecundity = every(run("fecundity", "labile")),
    developmental_fecundity = every(run("fecundity", "developmental")),
    developmental_survival_before = identical(before$phenotype, norm(before)),
    developmental_survival_kept = identical(after$plastic[old[!is.na(old)]],
                                            before$plastic[!is.na(old)]),
    developmental_survival_born = identical(after$phenotype[born], norm(after)[born])
  )
  list(identical = same, kept = sum(!is.na(old)), born = sum(born), pass = all(same))
}

# V3: multivariate segregation ----
v3 <- function() {
  G <- matrix(c(1, 0.6, -0.3, 0.6, 2, 0.4, -0.3, 0.4, 1.5), 3)
  E <- diag(c(0.5, 1, 2))
  demes <- size(20, 2)
  n <- size(2000, 50)
  t <- size(50, 3)
  niche <- list(axis1 = one_species(r_max = 3), axis2 = one_species(), axis3 = one_species())
  set.seed(3003)
  sim <- simulate_individuals(
    landscape_implicit(demes), niche, start(demes, n), dispersal = 0, n_steps = t,
    env = matrix(0, demes, 3), evolution = evolution_control(genetic_var = G, env_var = E),
    control = lottery(n))
  V <- sim$evolution$genetic_covariance[, 1, , ]
  scale <- sqrt(outer(diag(G), diag(G)))
  mean_V <- apply(V, c(2, 3), mean)
  dev <- abs(mean_V - G) / scale
  each <- apply(V, 1, function(v) max(abs(matrix(v, 3) - G) / scale))
  list(G = G, mean_V = unname(mean_V), deviation = unname(dev), max_deviation = max(dev),
       max_deviation_single_deme = max(each), demes = demes, n = n, t = t,
       pass = max(dev) <= 0.1)
}

# V4: correlated response ----
v4 <- function() {
  G <- matrix(c(1, 0.5, 0.5, 1.5), 2)
  E <- matrix(c(0.5, -0.2, -0.2, 1), 2)
  demes <- size(40, 2)
  n <- size(1000, 50)
  niche <- list(axis1 = one_species(sigma = 2, r_max = 20), axis2 = one_species())
  env_time <- list(axis1 = cbind(matrix(0, demes, 10), matrix(4, demes, 5)),
                   axis2 = matrix(0, demes, 15))
  set.seed(4004)
  sim <- simulate_individuals(
    landscape_implicit(demes), niche, start(demes, n), dispersal = 0, n_steps = 15,
    record_steps = c(10, 15), env = matrix(0, demes, 2), env_time = env_time,
    evolution = evolution_control(genetic_var = G, env_var = E), control = lottery(n))
  h <- sim$evolution$history
  change <- h[, 1, , "step15"] - h[, 1, , "step10"]
  ratio <- mean(change[, 2]) / mean(change[, 1])
  target <- G[1, 2] / G[1, 1]
  list(mean_change = colMeans(change), se_change = apply(change, 2, stats::sd) / sqrt(demes),
       ratio = ratio, target = target, relative = ratio / target - 1,
       abundance = range(sim$abundance), demes = demes, n = n,
       pass = within(ratio, target, 0.1))
}

# V5: neutral divergence ----
v5 <- function() {
  G <- matrix(c(1, 0.6, 0.6, 2), 2)
  E <- diag(c(1, 0.5))
  demes <- size(500, 4)
  runs <- size(4, 2)
  n <- 25
  t <- size(20, 3)
  niche <- list(axis1 = one_species(r_max = 4), axis2 = one_species())
  means <- do.call(rbind, runs_of(runs, function(i) {
    set.seed(5000 + i)
    sim <- simulate_individuals(
      landscape_implicit(demes), niche, start(demes, n), dispersal = 0, n_steps = t,
      env = matrix(0, demes, 2), evolution = evolution_control(genetic_var = G, env_var = E),
      control = lottery(n))
    cbind(sim$evolution$genetic[, 1, ], n = sim$abundance[, 1])
  }))
  B <- unname(stats::cov(means[, 1:2]))
  shape <- abs(B / trace(B) - G / trace(G))
  expected <- t * trace(G) / n
  list(G = G, B = B, shape_deviation = shape, max_shape_deviation = max(shape),
       trace_B = trace(B), expected_trace = expected, relative_trace = trace(B) / expected - 1,
       demes = nrow(means), abundance = range(means[, "n"]), n = n, t = t,
       pass_shape = max(shape) <= 0.1, pass_trace = within(trace(B), expected, 0.15),
       pass = max(shape) <= 0.1 && within(trace(B), expected, 0.15))
}

# V6: erosion of G with loci of effects on two traits ----
v6_one <- function(n, runs, seed) {
  effect <- cbind(rep(0.5, 20), rep(c(0.5, 0.5, -0.5, 0), 5))
  loci <- list(n = 20, effect = effect, mutation = 0, frequency = 0.5)
  demes <- size(500, 4)
  t <- size(50, 3)
  niche <- list(axis1 = one_species(r_max = 4), axis2 = one_species())
  # mean over demes of p (1 - p) at each locus, and the number of demes, of each run
  het <- runs_of(runs, function(i) {
    set.seed(seed + i)
    sim <- simulate_individuals(
      landscape_implicit(demes), niche, start(demes, n), dispersal = 0, n_steps = t,
      env = matrix(0, demes, 2), evolution = evolution_control(loci = loci),
      control = lottery(n))
    p <- sim$evolution$allele_frequency[, 1, ]
    list(het = colMeans(p * (1 - p)), abundance = range(sim$abundance))
  })
  pq <- rowMeans(vapply(het, function(h) h$het, numeric(20)))
  G0 <- 2 * crossprod(effect * sqrt(0.25))
  Gt <- 2 * crossprod(effect * sqrt(pq))
  ratio <- trace(Gt) / trace(G0)
  expected <- (1 - 1 / (2 * n))^t
  shape <- abs(Gt / trace(Gt) - G0 / trace(G0))
  list(n = n, t = t, demes = demes * runs, G0 = G0, Gt = Gt, ratio = ratio,
       expected = expected, relative = ratio / expected - 1,
       relative_with_founders = ratio / (1 - 1 / (2 * n))^(t + 1) - 1,
       max_shape_deviation = max(shape),
       abundance = range(vapply(het, function(h) h$abundance, numeric(2))),
       pass_trace = within(ratio, expected, 0.1), pass_shape = max(shape) <= 0.1,
       pass = within(ratio, expected, 0.1) && max(shape) <= 0.1)
}
v6 <- function() {
  out <- list(n10 = v6_one(10, size(8, 2), 6100), n25 = v6_one(25, size(4, 2), 6200))
  out$pass <- out$n10$pass && out$n25$pass
  out
}

# V7: agreement with the population engine with several traits ----
v7 <- function() {
  G <- matrix(c(1, 0.4, 0.4, 0.8), 2)
  E <- matrix(c(0.6, -0.3, -0.3, 1.2), 2)
  b <- c(0.3, 0.1)
  sigma <- c(5, 4)
  m <- 0.02
  n <- size(2000, 60)
  t <- size(200, 6)
  kept <- size(101, 4):t
  env <- data.frame(axis1 = c(2, -2), axis2 = c(1, -1))
  ls <- landscape_points(cbind(c(0, 1), c(0, 0)), env$axis1, disp_scale = 0.5)
  niche <- list(axis1 = one_species(sigma = sigma[1], r_max = 5),
                axis2 = one_species(sigma = sigma[2]))
  divergence <- function(sim) {
    h <- sim$evolution$history
    rowMeans(h[1, 1, , , drop = TRUE] - h[2, 1, , , drop = TRUE])
  }
  ind <- runs_of(size(8, 2), function(i) {
    set.seed(7000 + i)
    divergence(simulate_individuals(
      ls, niche, start(2, n), dispersal = m, n_steps = t, record_steps = kept, env = env,
      evolution = evolution_control(genetic_var = G, env_var = E, plasticity = b),
      control = lottery(n, plasticity = "labile")))
  })
  pop <- runs_of(size(4, 2), function(i) {
    set.seed(7100 + i)
    divergence(simulate_metacommunity(
      ls, niche, matrix(0.002, 1, 1, dimnames = list("sp1", "sp1")), dispersal = m,
      n_steps = t, seed_steps = integer(0), initial = start(2, n), record_steps = kept,
      env = env,
      evolution = evolution_control(genetic_var = G, env_var = E, plasticity = b,
                                    ne_ratio = Inf)))
  })
  ind <- do.call(rbind, ind)
  pop <- do.call(rbind, pop)
  K <- G %*% solve(diag(sigma^2) + G + E)
  dE <- unlist(env[1, ] - env[2, ])
  analytic <- as.vector(solve(diag(2) - (1 - 2 * m) * (diag(2) - K)) %*%
                          ((1 - 2 * m) * K %*% ((1 - b) * dE)))
  d_ind <- colMeans(ind)
  d_pop <- colMeans(pop)
  list(individual = d_ind, se_individual = apply(ind, 2, stats::sd) / sqrt(nrow(ind)),
       population = d_pop, analytic = analytic,
       relative_population = d_ind / d_pop - 1, relative_analytic = d_ind / analytic - 1,
       population_vs_analytic = d_pop / analytic - 1,
       pass_population = within(d_ind, d_pop, 0.1), pass_analytic = within(d_ind, analytic, 0.1),
       pass = within(d_ind, d_pop, 0.1) && within(d_ind, analytic, 0.1))
}

# V8: plastic lag ----
v8 <- function() {
  b <- 0.5
  dE <- 5
  sigma <- 20
  demes <- size(20, 2)
  t0 <- size(100, 5)
  lags <- size(c(1, 5, 10, 20), c(1, 2))
  t <- t0 + max(lags)
  env_time <- cbind(matrix(50, demes, t0), matrix(50 + dE, demes, max(lags)))
  ls <- landscape_implicit(demes)
  ls$env <- rep(50, demes)
  run <- function(when, seed) {
    set.seed(seed)
    simulate_individuals(
      ls, one_species(optimum = 50, sigma = sigma), start(demes, 400), dispersal = 0,
      n_steps = t, record_steps = t0:t, env_time = env_time,
      evolution = evolution_control(genetic_var = 0, plasticity = b),
      control = individual_control(snapshots = TRUE, plasticity = when))
  }
  lab <- run("labile", 8001)
  ph <- lab$evolution$plastic_history[, 1, ]
  labile <- c(before = max(abs(ph[, 1])), after = max(abs(ph[, 2] - b * dE)))
  dev <- run("developmental", 8002)
  total <- colSums(dev$history[, 1, ])
  s <- (1 - 0.1) * exp(-dE^2 / (2 * sigma^2))
  first <- dev$individuals[[1]]$id
  rows <- lapply(lags, function(k) {
    snap <- dev$individuals[[k + 1]]
    observed <- mean(snap$plastic)
    predicted <- b * dE * (1 - total[[1]] * s^k / total[[k + 1]])
    c(lag = k, observed = observed, predicted = predicted,
      relative = observed / predicted - 1,
      by_id = b * dE * mean(!snap$id %in% first))
  })
  rows <- do.call(rbind, rows)
  list(labile = labile, developmental = rows, survival_before = s, individuals = total,
       pass_labile = all(labile < 1e-12),
       pass_lag = all(abs(rows[, "relative"]) <= 0.15),
       pass_id = all(abs(rows[, "observed"] - rows[, "by_id"]) < 1e-12),
       pass = all(labile < 1e-12) && all(abs(rows[, "relative"]) <= 0.15) &&
         all(abs(rows[, "observed"] - rows[, "by_id"]) < 1e-12))
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  began <- Sys.time()
  checks <- list(V0 = v0, V1 = v1, V2 = v2, V3 = v3, V4 = v4, V5 = v5, V6 = v6, V7 = v7,
                 V8 = v8)
  results <- lapply(names(checks), function(v) {
    stamp(v, " started")
    out <- checks[[v]]()
    stamp(v, " done")
    out
  })
  names(results) <- names(checks)
  minutes <- as.numeric(difftime(Sys.time(), began, units = "mins"))
  if (smoke) {
    # a run with tiny sizes, to check that the script runs: nothing is shown or saved
    stamp("smoke run completed: ", toString(names(results)))
  } else {
    pass <- vapply(results, function(r) isTRUE(r$pass), logical(1))
    print(pass)
    saveRDS(list(results = results, pass = pass, minutes = minutes, cores = n_cores,
                 date = format(began, "%Y-%m-%d %H:%M %Z", tz = "America/Campo_Grande"),
                 commit = system("git rev-parse HEAD", intern = TRUE),
                 r_version = R.version.string),
            out_file)
    stamp("saved ", out_file, " (", round(minutes, 1), " min)")
  }
}
