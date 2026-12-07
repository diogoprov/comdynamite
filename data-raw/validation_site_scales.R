# Validation of site- and step-specific selection width (`omega_scale`, issue #225),
# environmental variance (`env_var_scale`, #226) and microsites (#227) in
# simulate_individuals(). All data are simulated; no empirical data are used.
#
# Background. In the individual engine the width of the fitness function (sigma of each
# species and axis, or `omega`), the environmental variance E (`env_var` of each species) and
# the number of microsites are the same in every site and step. Hypotheses where stabilizing
# selection, non-heritable variance or local population size (and so drift) depend on the
# habitat cannot be simulated. These are items C1-C3 of the second IBM pilot of a study of
# within-pond phenotypic variance.
#
# Design (fixed with these criteria, 2026-12-06), following the sites x steps pattern of
# `env_time` and `disturbance`:
#   omega_scale (argument of simulate_individuals()): NULL (the default), a matrix of sites x
#     steps (one niche axis, or the same factor on every axis) or a list with one such matrix
#     per axis, named as the axes. The width used at site j and step t is sigma * s_jt,
#     computed as that product, so that a constant factor s gives the same run as sigma * s
#     in `traits`. Axes with sigma = Inf stay unselected. It applies wherever the Gaussian
#     fitness is evaluated: the survival probability (selection = "survival"), the fecundity
#     weight (recruitment = "lottery") and the viability (recruitment = "viability"), with
#     the factor of the site and step in which the fitness is evaluated.
#   env_var_scale (argument of simulate_individuals()): NULL or a matrix of sites x steps of
#     factors s_jt > 0 that multiply the standard deviation of the environmental deviation
#     (E_j = s_j^2 E, the whole matrix with several traits). The deviation is drawn once,
#     when the individual settles, with the factor of its settlement site and step: on
#     survival, the microsite it takes; on fecundity, the site where it recruits (with
#     "viability", where it develops before selection). Founders use step 1.
#   microsites (of individual_control(), or overridden by an argument of
#     simulate_individuals() if a sites x steps matrix needs the number of sites; the
#     implementer chooses and documents): one number (as now), a vector of one per site or a
#     matrix of sites x steps. On fecundity the lottery of step t fills microsites[j, t]. On
#     survival, when the microsites of a site fall below its residents at the start of a step,
#     residents are removed at random (independently of their phenotype) down to the new
#     number, before survival; the removed count as deaths. `initial` is checked against step 1.
#
# Criteria, fixed and committed before implementing and running (2026-12-06):
#   S0. Defaults unchanged, bit for bit: (a) the cases of tests/testthat/helper-individuals-v0.R
#       against tests/testthat/fixtures/individuals_v0.rds; (b) in both life cycles (and both
#       recruitment modes of fecundity), omega_scale = NULL vs a matrix of ones, env_var_scale
#       = NULL vs ones, microsites = n vs rep(n, m) vs matrix(n, m, n_steps): identical();
#       (c) a constant omega_scale s = 0.5 gives the same output as sigma * 0.5 in `traits`,
#       in both life cycles: identical().
#   S1. Bulmer equilibrium per site (C1). One trait, sexual, infinitesimal, 6 isolated demes
#       of 5000 microsites, r_max 5, e = optimum = 0, G = 1, E = 1, sigma^2 = 8, omega_scale
#       constant in time with w_j^2 = (sigma s_j)^2 in {2, 8, 50}, two demes each; 300
#       generations, statistics over steps 101-300; both recruitment modes, seeds 8101
#       (lottery) and 8102 (viability). With V*_j the fixed point of
#       V' = G / 2 + (V - V^2 / (V + E + w_j^2)) / 2 and P_j = V*_j + E, criteria for each w_j:
#       lottery, variance of breeding values within 3% of V*_j; viability, variance of breeding
#       values within 3% of V*_j - V*_j^2 / (P_j + w_j^2) and phenotypic variance within 3% of
#       P_j w_j^2 / (P_j + w_j^2).
#   S1b. Several axes: two traits, G = E = diag(1, 1), axis 1 sigma^2 = 8 with the factors of
#       S1, axis 2 sigma = Inf with a factor of 0.5 on every deme (must have no effect);
#       viability, seed 8103. Criteria: axis 1 as S1 (viability); axis 2 variance of breeding
#       values within 3% of G_22 = 1.
#   S1c. In time: 2 demes, viability, 400 generations, w^2 = 50 up to step 150 and 2 from step
#       151, seed 8104. Criteria: breeding variance over steps 101-150 within 3% of
#       V*(50) - V*(50)^2 / (P + 50); over steps 251-400 within 3% of the same for w^2 = 2.
#   S1d. Survival life cycle (no analytic target): 2 isolated sites of 600 microsites,
#       capacity 400, mortality 0.1, G = E = 1, sigma^2 = 8, factors giving w^2 = 2 and 50,
#       1000 steps, seed 8105. Criterion: over steps 501-1000 the site with w^2 = 2 has the
#       lower mean breeding and phenotypic variance.
#   S2. Environmental variance (C2). No selection (sigma = Inf), infinitesimal, sexual,
#       4 isolated demes of 5000 with s_j in {0.5, 1, 1.5, 2}, G = 1, E = 1, 50 generations,
#       statistics over steps 11-50. (a) Fecundity lottery, one trait, seed 8201: for every
#       deme, mean within-deme (var(phenotype) - var(breeding value)) within 3% of s_j^2 E.
#       (b) The same with two traits, G = [1, 0.5; 0.5, 1.5], E = [0.5, -0.2; -0.2, 1], seed
#       8202: for every deme and i, j, |mean(cov(Z)_ij - cov(A)_ij) - s_j^2 E_ij| <=
#       0.03 s_j^2 sqrt(E_ii E_jj). (c) Survival life cycle, one trait, 4 sites of 2000
#       microsites, capacity 1500, 500 steps, statistics over steps 101-500, seed 8203: as (a).
#       (d) With sigma = Inf, the breeding values of every snapshot are identical() between
#       env_var_scale = NULL and the scaled run, in both life cycles (same draws).
#   S3. Microsites per site (C3). Fecundity lottery, no selection, no migration, 20 loci with
#       frequency 0.5 in the founders and effect 0.5, no mutation, sexual; G_t = 2 sum_l
#       p_l (1 - p_l) e_l^2 from the allele frequencies of each deme, averaged over demes of
#       the same size; t = 50. (a) Vector: N_j in {10, 25, 50}, 600 demes each in one run
#       (sites in blocks), seed 8301. Criterion for each N: G_50 / G_0 within 10% of
#       (1 - 1 / (2N))^50. (b) Matrix: 1000 demes with 50 microsites up to step 25 and 10 from
#       step 26, seed 8302: G_50 / G_0 within 10% of (1 - 1/100)^25 (1 - 1/20)^25. The
#       expectation (1 - 1/(2N))^(t + 1), which counts the draw of the founders, is reported
#       beside it, as in V6 of data-raw/validation_individuals_mv.R.
#   Tests of the package: wrong dimensions, negative or NA factors, microsites below 1 and an
#   `initial` above the microsites of step 1 stop; on survival, after microsites fall below
#   the residents, no site holds more individuals than its microsites.
# Everything is reported, failures included. Plumbing of the run code below may be fixed
# while implementing without changing the numbers above; any change to a criterion is a new
# dated entry below the results.
#
# Results (2026-12-07, full run, 7 s on 8 cores, with the code of commit 317e2338 and the
# criteria of commit ca61aa2d). No criterion was changed. All of S0 to S3 passed. The
# script was run in full twice: once before the merge of the viability in batches (commit
# 32d34592 of #228), when every criterion also passed, and once after it, which is the run
# reported and saved; the merge changes the random draws of the viability runs only (S1
# viability, S1b, S1c), and the other numbers were the same in both. Before each, the script
# was run with SITE_SCALES_SMOKE=1, to check that it runs (with those sizes the tolerances
# are not expected to hold).
# Choices left to the implementation: the matrix of microsites goes in `microsites` of
# individual_control(), whose dimensions are checked in simulate_individuals(), as `omega`
# is; on survival the removal comes at the start of the step, before disturbance; S0 (b)
# and (c) compare the outputs without `control` and `microsites` (and `omega_scale`,
# `env_var_scale` and, in (c), `traits`), which hold the settings as given; where the
# header gives no value: r_max 5 (S1, S2) and 4 (S3, as V6), 400 founders per site in S1d,
# 1500 in S2c, birth 2 and mortality 0.1 in S2c (the defaults).
# S0: (a) the eight cases were identical to the fixtures. (b) In the three modes (survival,
#    lottery, viability; 5 sites, 20 steps, snapshots), the runs with omega_scale of ones,
#    env_var_scale of ones, microsites as rep(n, m) and as matrix(n, m, n_steps) were
#    identical to the run with the defaults. (c) In the three modes, omega_scale = 0.5 was
#    identical to sigma * 0.5 in `traits`, and different from the run without it.
# S1 (limit 3%), by w^2, mean of the two demes:
#    lottery, breeding variance against V*: 2: 0.8244 against 0.8229 (+0.18%); 8: 0.9136
#      against 0.9155 (-0.21%); 50: 0.9794 against 0.9815 (-0.21%). (The phenotypic
#      variances, without a criterion: 1.8255, 1.9145 and 1.9784 against P = 1.8229, 1.9155
#      and 1.9815.)
#    viability, breeding variance against V* - V*^2 / (P + w^2) and phenotypic variance
#      against P w^2 / (P + w^2): 2: 0.6457 against 0.6458 (-0.01%) and 0.9539 against
#      0.9537 (+0.03%); 8: 0.8307 against 0.8310 (-0.03%) and 1.5473 against 1.5454
#      (+0.12%); 50: 0.9633 against 0.9629 (+0.04%) and 1.9071 against 1.9059 (+0.06%).
# S1b (limit 3%): axis 1, breeding and phenotypic variance: 2: 0.6458 (+0.00%) and 0.9532
#    (-0.05%); 8: 0.8285 (-0.30%) and 1.5450 (-0.03%); 50: 0.9615 (-0.15%) and 1.9037
#    (-0.12%). Axis 2 (sigma = Inf, factor 0.5), breeding variance against 1: 0.9993, 1.0029
#    and 0.9980 in the demes of w^2 = 2, 8 and 50 (-0.07%, +0.29%, -0.20%).
# S1c (limit 3%): breeding variance 0.9615 against 0.9629 over steps 101-150 (-0.15%) and
#    0.6443 against 0.6458 over steps 251-400 (-0.22%).
# S1d: over steps 501-1000 the site with w^2 = 2 had breeding variance 0.553 and phenotypic
#    variance 0.715, the site with w^2 = 50 had 0.825 and 1.540: lower in the narrow site,
#    as required. Mean numbers of individuals at the recorded steps: 439 and 422.
# S2 (limit 3% of s^2 E), for s = 0.5, 1, 1.5, 2: (a) var(phenotype) - var(breeding value)
#    was 0.2521, 1.0044, 2.2426 and 3.9865 against 0.25, 1, 2.25 and 4 (+0.82%, +0.44%,
#    -0.33%, -0.34%). (b) The largest |mean(cov(Z)_ij - cov(A)_ij) - s^2 E_ij| was 0.0108
#    s^2 sqrt(E_ii E_jj) (limit 0.03; s = 0.5, the covariance: -0.0519 against -0.05).
#    (c) Survival: 0.2540, 0.9929, 2.2874 and 3.9691 (+1.60%, -0.71%, +1.66%, -0.77%), the
#    comparison closest to its limit in this script. (d) In the runs of (a) and (c), the
#    identifiers, sites and breeding values of every snapshot were identical to those of
#    the run without env_var_scale and the same seed.
# S3 (limit 10%): (a) G_50 / G_0 was 0.0796 against 0.0769 for N = 10 (+3.4%), 0.3579
#    against 0.3642 for N = 25 (-1.7%) and 0.6003 against 0.6050 for N = 50 (-0.8%);
#    against (1 - 1 / (2N))^51, which counts the draw of the founders: +8.9%, +0.3% and
#    +0.2%. Every deme held its N individuals at the end. (b) 0.2129 against 0.2158 (-1.3%);
#    with the draw of the founders (one more factor of 1 - 1/100), -0.4%. Every deme held 50
#    individuals at step 25 and 10 at step 50.
# The +8.9% of N = 10 against the expectation with the founders was looked at, since V6 had
# -1.4% there with 4000 demes: 16 more runs of the design of (a) with other seeds (901 to
# 916; not saved) gave a mean of -1.2% for N = 10, with a standard deviation among runs of
# 3.6% (the standard error within a run, from the 600 demes, is 2.9%), and 16 runs with one
# number of microsites (10; 600 demes) gave +0.9% and 3.0%. The run of seed 8301 is thus
# about 2.5 standard deviations high, and vectors of microsites show no bias.
#
# Run from the root of the package: Rscript data-raw/validation_site_scales.R
# The results are saved in data-raw/validation_site_scales.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).

library(parallel)

# Settings ----
n_cores <- 8
smoke <- nzchar(Sys.getenv("SITE_SCALES_SMOKE"))
out_file <- "data-raw/validation_site_scales.rds"

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
size <- function(full, tiny) if (smoke) tiny else full
within <- function(x, target, tol) abs(x / target - 1) <= tol
one_species <- function(sigma = Inf, r_max = 1) {
  data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
}
demes_ls <- function(demes) {
  ls <- landscape_implicit(demes)
  ls$env <- rep(0, demes)
  ls
}
start <- function(n, demes = length(n)) {
  matrix(n, demes, 1, dimnames = list(NULL, "sp1"))
}
fec <- function(n, recruitment = "lottery", ...) {
  individual_control(selection = "fecundity", microsites = n, recruitment = recruitment, ...)
}
# the mean over the snapshots of a statistic `f` of the individuals of each site (a data
# frame per site and step): one row per site, in the order of the sites
by_site <- function(sim, f) {
  sites <- paste0("site", seq_len(nrow(sim$abundance)))
  per_step <- lapply(sim$individuals, function(s) {
    parts <- split(s, factor(s$site, levels = sites))
    do.call(rbind, lapply(parts, f))
  })
  Reduce(`+`, per_step) / length(per_step)
}
variances <- function(d) c(va = stats::var(d$breeding_value), vp = stats::var(d$phenotype))
# a run without the settings that differ between two ways of asking for the same run
strip <- function(sim, drop = NULL) {
  sim <- unclass(sim)
  sim[setdiff(names(sim), c("control", "microsites", "omega_scale", "env_var_scale", drop))]
}

# S0: the defaults and the neutral values ----
s0 <- function() {
  source("tests/testthat/helper-individuals-v0.R", local = TRUE)
  old <- readRDS("tests/testthat/fixtures/individuals_v0.rds")
  cases <- individuals_v0_cases()
  fixtures <- vapply(names(cases), function(case) {
    identical(individuals_v0_strip(cases[[case]]()), old[[case]])
  }, logical(1))
  # (b) and (c): 5 sites that exchange migrants, 20 steps, with snapshots. The outputs are
  # compared without `control` and `microsites` (the forms given) and, in (c), `traits`
  m <- 5
  steps <- 20
  n <- 60
  ls <- demes_ls(m)
  ls$env <- seq(-1, 1, length.out = m)
  modes <- list(
    survival = function(microsites) {
      individual_control(microsites = microsites, capacity = 45, microsite_sd = 0.5,
                         snapshots = TRUE)
    },
    lottery = function(microsites) fec(microsites, snapshots = TRUE),
    viability = function(microsites) fec(microsites, "viability", snapshots = TRUE))
  run <- function(mode, microsites = n, sigma = 2, ...) {
    set.seed(8001)
    simulate_individuals(ls, one_species(sigma, 5), start(40, m), dispersal = 0.1,
                         n_steps = steps, record_steps = c(10, 20),
                         evolution = evolution_control(genetic_var = 1, env_var = 1),
                         control = modes[[mode]](microsites), ...)
  }
  ones <- matrix(1, m, steps)
  neutral <- vapply(names(modes), function(mode) {
    base <- strip(run(mode))
    c(omega_ones = identical(strip(run(mode, omega_scale = ones)), base),
      env_var_ones = identical(strip(run(mode, env_var_scale = ones)), base),
      microsites_vector = identical(strip(run(mode, rep(n, m))), base),
      microsites_matrix = identical(strip(run(mode, matrix(n, m, steps))), base))
  }, logical(4))
  constant <- vapply(names(modes), function(mode) {
    scaled <- strip(run(mode, omega_scale = matrix(0.5, m, steps)), "traits")
    # the factor has an effect, and it is that of sigma * 0.5
    identical(scaled, strip(run(mode, sigma = 2 * 0.5), "traits")) &&
      !identical(scaled, strip(run(mode), "traits"))
  }, logical(1))
  list(fixtures = fixtures, neutral = neutral, constant = constant,
       pass_a = all(fixtures), pass_b = all(neutral), pass_c = all(constant),
       pass = all(fixtures) && all(neutral) && all(constant))
}

# S1: the Bulmer equilibrium of each site ----
bulmer <- function(G, E, w2) {
  V <- G
  for (i in 1:10000) V <- G / 2 + (V - V^2 / (V + E + w2)) / 2
  V
}
# the expected variances of the breeding values and of the phenotypes of the individuals
# recorded, with G = E = 1: before selection (lottery) and after it (viability)
bulmer_expected <- function(w2, recruitment) {
  V <- bulmer(1, 1, w2)
  P <- V + 1
  if (recruitment == "lottery") return(c(V_star = V, P = P, va = V, vp = P))
  c(V_star = V, P = P, va = V - V^2 / (P + w2), vp = P * w2 / (P + w2))
}
s1_w2 <- c(2, 8, 50)
s1_sigma2 <- 8
s1_one <- function(recruitment, seed) {
  w2 <- rep(s1_w2, each = 2)
  demes <- length(w2)
  n <- size(5000, 300)
  t_end <- size(300, 30)
  keep <- size(101:300, 11:30)
  set.seed(seed)
  sim <- simulate_individuals(
    demes_ls(demes), one_species(sqrt(s1_sigma2), 5), start(n, demes), dispersal = 0,
    n_steps = t_end, record_steps = keep,
    evolution = evolution_control(genetic_var = 1, env_var = 1),
    omega_scale = matrix(sqrt(w2 / s1_sigma2), demes, t_end),
    control = fec(n, recruitment, snapshots = TRUE))
  v <- by_site(sim, variances)
  out <- lapply(s1_w2, function(w) {
    obs <- colMeans(v[w2 == w, , drop = FALSE])
    expected <- bulmer_expected(w, recruitment)
    ok_va <- within(obs[["va"]], expected[["va"]], 0.03)
    ok_vp <- within(obs[["vp"]], expected[["vp"]], 0.03)
    list(w2 = w, observed = obs, expected = expected,
         relative = obs / expected[c("va", "vp")] - 1,
         # the lottery has a criterion for the breeding values only
         pass = if (recruitment == "lottery") ok_va else ok_va && ok_vp)
  })
  list(recruitment = recruitment, by_w2 = out,
       pass = all(vapply(out, function(o) o$pass, logical(1))))
}

# S1b: two axes, the second without selection and with a factor that must do nothing ----
s1b <- function() {
  w2 <- rep(s1_w2, each = 2)
  demes <- length(w2)
  n <- size(5000, 300)
  t_end <- size(300, 30)
  keep <- size(101:300, 11:30)
  niche <- list(axis1 = one_species(sqrt(s1_sigma2), 5), axis2 = one_species())
  set.seed(8103)
  sim <- simulate_individuals(
    landscape_implicit(demes), niche, start(n, demes), dispersal = 0, n_steps = t_end,
    record_steps = keep, env = data.frame(axis1 = rep(0, demes), axis2 = 0),
    evolution = evolution_control(genetic_var = diag(2), env_var = diag(2)),
    omega_scale = list(axis1 = matrix(sqrt(w2 / s1_sigma2), demes, t_end),
                       axis2 = matrix(0.5, demes, t_end)),
    control = fec(n, "viability", snapshots = TRUE))
  v <- by_site(sim, function(d) {
    c(va = stats::var(d$breeding_value_axis1), vp = stats::var(d$phenotype_axis1),
      va2 = stats::var(d$breeding_value_axis2))
  })
  out <- lapply(s1_w2, function(w) {
    obs <- colMeans(v[w2 == w, , drop = FALSE])
    expected <- c(bulmer_expected(w, "viability")[c("va", "vp")], va2 = 1)
    list(w2 = w, observed = obs, expected = expected, relative = obs / expected - 1,
         pass = all(within(obs, expected, 0.03)))
  })
  list(by_w2 = out, pass = all(vapply(out, function(o) o$pass, logical(1))))
}

# S1c: the width changes in time ----
s1c <- function() {
  demes <- 2
  n <- size(5000, 300)
  t_end <- size(400, 40)
  change <- size(150, 15)
  early <- size(101:150, 11:15)
  late <- size(251:400, 26:40)
  w2 <- rep(c(50, 2), c(change, t_end - change))
  set.seed(8104)
  sim <- simulate_individuals(
    demes_ls(demes), one_species(sqrt(s1_sigma2), 5), start(n, demes), dispersal = 0,
    n_steps = t_end, record_steps = c(early, late),
    evolution = evolution_control(genetic_var = 1, env_var = 1),
    omega_scale = matrix(sqrt(w2 / s1_sigma2), demes, t_end, byrow = TRUE),
    control = fec(n, "viability"))
  # the variance of the breeding values of each deme at each recorded step
  va <- colMeans(sim$evolution$variance_history[, 1, ])
  obs <- c(early = mean(va[seq_along(early)]), late = mean(va[-seq_along(early)]))
  expected <- c(early = bulmer_expected(50, "viability")[["va"]],
                late = bulmer_expected(2, "viability")[["va"]])
  list(observed = obs, expected = expected, relative = obs / expected - 1,
       pass = all(within(obs, expected, 0.03)))
}

# S1d: the survival life cycle, direction only ----
s1d <- function() {
  w2 <- c(2, 50)
  t_end <- size(1000, 100)
  keep <- size(501:1000, 51:100)
  set.seed(8105)
  sim <- simulate_individuals(
    demes_ls(2), one_species(sqrt(s1_sigma2)), start(400, 2), dispersal = 0,
    n_steps = t_end, record_steps = keep,
    evolution = evolution_control(genetic_var = 1, env_var = 1),
    omega_scale = matrix(sqrt(w2 / s1_sigma2), 2, t_end),
    control = individual_control(microsites = 600, capacity = 400, mortality = 0.1,
                                 snapshots = TRUE))
  v <- by_site(sim, variances)
  rownames(v) <- paste0("w2_", w2)
  list(observed = v, abundance = rowMeans(sim$history[, 1, ]),
       pass = v[1, "va"] < v[2, "va"] && v[1, "vp"] < v[2, "vp"])
}

# S2: the environmental variance of each site ----
s2_factor <- c(0.5, 1, 1.5, 2)
# a run of S2 and its twin without `env_var_scale`, with the same seed: the breeding values
# of every snapshot must be the same (d)
s2_pair <- function(seed, run) {
  set.seed(seed)
  scaled <- run(TRUE)
  set.seed(seed)
  plain <- run(FALSE)
  columns <- grep("^breeding_value", names(scaled$individuals[[1]]), value = TRUE)
  same <- all(vapply(seq_along(scaled$individuals), function(i) {
    identical(scaled$individuals[[i]][c("id", "site", columns)],
              plain$individuals[[i]][c("id", "site", columns)])
  }, logical(1)))
  list(sim = scaled, same_breeding_values = same)
}
s2_judge <- function(v) {
  expected <- s2_factor^2
  list(factor = s2_factor, observed = v, expected = expected, relative = v / expected - 1,
       pass = all(within(v, expected, 0.03)))
}
s2a <- function() {
  demes <- 4
  n <- size(5000, 300)
  t_end <- size(50, 15)
  pair <- s2_pair(8201, function(scaled) {
    simulate_individuals(
      demes_ls(demes), one_species(r_max = 5), start(n, demes), dispersal = 0,
      n_steps = t_end, record_steps = 11:t_end,
      evolution = evolution_control(genetic_var = 1, env_var = 1),
      env_var_scale = if (scaled) matrix(s2_factor, demes, t_end),
      control = fec(n, snapshots = TRUE))
  })
  v <- by_site(pair$sim, variances)
  c(s2_judge(unname(v[, "vp"] - v[, "va"])), same_breeding_values = pair$same_breeding_values)
}
s2b <- function() {
  demes <- 4
  n <- size(5000, 300)
  t_end <- size(50, 15)
  G <- matrix(c(1, 0.5, 0.5, 1.5), 2)
  E <- matrix(c(0.5, -0.2, -0.2, 1), 2)
  niche <- list(axis1 = one_species(r_max = 5), axis2 = one_species())
  set.seed(8202)
  sim <- simulate_individuals(
    landscape_implicit(demes), niche, start(n, demes), dispersal = 0, n_steps = t_end,
    record_steps = 11:t_end, env = data.frame(axis1 = rep(0, demes), axis2 = 0),
    evolution = evolution_control(genetic_var = G, env_var = E),
    env_var_scale = matrix(s2_factor, demes, t_end),
    control = fec(n, snapshots = TRUE))
  # cov(Z) - cov(A) of each deme, as the four elements of the matrix
  d <- by_site(sim, function(s) {
    as.vector(stats::cov(cbind(s$phenotype_axis1, s$phenotype_axis2)) -
                stats::cov(cbind(s$breeding_value_axis1, s$breeding_value_axis2)))
  })
  expected <- outer(s2_factor^2, as.vector(E))
  limit <- outer(s2_factor^2, as.vector(0.03 * sqrt(outer(diag(E), diag(E)))))
  list(factor = s2_factor, observed = unname(d), expected = expected,
       # the departure in units of s^2 sqrt(E_ii E_jj), whose limit is 0.03
       departure = unname(d - expected) / (limit / 0.03),
       pass = all(abs(d - expected) <= limit))
}
s2c <- function() {
  sites <- 4
  t_end <- size(500, 60)
  keep <- size(101:500, 21:60)
  pair <- s2_pair(8203, function(scaled) {
    simulate_individuals(
      demes_ls(sites), one_species(), start(size(1500, 150), sites), dispersal = 0,
      n_steps = t_end, record_steps = keep,
      evolution = evolution_control(genetic_var = 1, env_var = 1),
      env_var_scale = if (scaled) matrix(s2_factor, sites, t_end),
      control = individual_control(microsites = size(2000, 200),
                                   capacity = size(1500, 150), snapshots = TRUE))
  })
  v <- by_site(pair$sim, variances)
  c(s2_judge(unname(v[, "vp"] - v[, "va"])), same_breeding_values = pair$same_breeding_values,
    list(abundance = rowMeans(pair$sim$history[, 1, ])))
}

# S3: the erosion of the genetic variance with the microsites of each site ----
s3_effect <- 0.5
s3_loci <- list(n = 20, effect = s3_effect, mutation = 0, frequency = 0.5)
s3_G0 <- 2 * 20 * 0.25 * s3_effect^2
# G of each deme from its allele frequencies at the end of the run
s3_G <- function(sim) {
  p <- sim$evolution$allele_frequency[, 1, ]
  2 * rowSums(p * (1 - p)) * s3_effect^2
}
s3a <- function() {
  sizes <- c(10, 25, 50)
  each <- size(600, 6)
  t <- size(50, 3)
  n <- rep(sizes, each = each)
  set.seed(8301)
  sim <- simulate_individuals(
    demes_ls(length(n)), one_species(r_max = 4), start(n), dispersal = 0, n_steps = t,
    evolution = evolution_control(loci = s3_loci), control = fec(n))
  G <- s3_G(sim)
  out <- lapply(sizes, function(N) {
    ratio <- mean(G[n == N]) / s3_G0
    expected <- (1 - 1 / (2 * N))^t
    list(n = N, t = t, demes = each, ratio = ratio, expected = expected,
         relative = ratio / expected - 1,
         relative_with_founders = ratio / (1 - 1 / (2 * N))^(t + 1) - 1,
         abundance = range(sim$abundance[n == N, ]), pass = within(ratio, expected, 0.1))
  })
  list(by_n = out, pass = all(vapply(out, function(o) o$pass, logical(1))))
}
s3b <- function() {
  demes <- size(1000, 10)
  t <- size(50, 4)
  half <- t %/% 2
  microsites <- cbind(matrix(50L, demes, half), matrix(10L, demes, t - half))
  set.seed(8302)
  sim <- simulate_individuals(
    demes_ls(demes), one_species(r_max = 4), start(50, demes), dispersal = 0, n_steps = t,
    record_steps = c(half, t), evolution = evolution_control(loci = s3_loci),
    control = fec(microsites))
  ratio <- mean(s3_G(sim)) / s3_G0
  expected <- (1 - 1 / 100)^half * (1 - 1 / 20)^(t - half)
  list(t = t, demes = demes, ratio = ratio, expected = expected,
       relative = ratio / expected - 1,
       relative_with_founders = ratio / (expected * (1 - 1 / 100)) - 1,
       # the individuals of each deme at the last step of each number of microsites
       abundance = apply(sim$history[, 1, ], 2, range), pass = within(ratio, expected, 0.1))
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()
  stamp("S0")
  res <- list(s0 = s0())
  # the other criteria are independent runs, each with its own seed
  tasks <- list(s1_lottery = function() s1_one("lottery", 8101),
                s1_viability = function() s1_one("viability", 8102),
                s1b = s1b, s1c = s1c, s1d = s1d, s2a = s2a, s2b = s2b, s2c = s2c,
                s3a = s3a, s3b = s3b)
  stamp("S1 to S3: ", length(tasks), " runs on ", n_cores, " cores")
  done <- mclapply(names(tasks), function(name) {
    out <- tryCatch(tasks[[name]](), error = function(e) list(error = conditionMessage(e),
                                                              pass = FALSE))
    stamp(name, if (isTRUE(out$pass)) " passed" else " FAILED")
    out
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  res <- c(res, stats::setNames(done, names(tasks)))
  res$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  stamp("done in ", round(res$minutes, 1), " min")
  if (!smoke) saveRDS(res, out_file)
  print(res)
  stamp("all passed: ", all(vapply(res[names(res) != "minutes"], function(r) isTRUE(r$pass),
                                   logical(1))))
}
