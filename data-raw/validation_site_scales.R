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
# Run from the root of the package: Rscript data-raw/validation_site_scales.R
# The results are saved in data-raw/validation_site_scales.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).
