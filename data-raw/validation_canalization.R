# Validation of canalizing plasticity in simulate_individuals() (`canalization`, issue #231).
# All data are simulated.
#
# Background. Plasticity is a linear reaction norm z = a + b (e - E0) + epsilon: it shifts the
# mean phenotype of a site but never changes how much of the genetic and environmental
# variation is expressed. Canalization (developmental buffering that pulls phenotypes towards
# a target and reduces expressed variance) cannot be simulated, so a habitat-dependent
# reduction of within-population variance can only come from selection, drift or a scaled
# environmental variance. Item C6 (optional module V_kappa) of the second IBM pilot of a
# study of within-pond phenotypic variance.
#
# Design (fixed with these criteria, 2026-12-07). `simulate_individuals(canalization = NULL)`:
# NULL (the default), a matrix of sites x steps of kappa in [0, 1), or one such matrix per
# niche axis (a list named with the axes or an array sites x steps x axes), following the
# input pattern of `omega_scale`. At development the phenotype becomes
#     z = theta_jt + (1 - kappa_jt) (a + plastic + epsilon - theta_jt),
# with theta_jt the environment of the site on that axis (the optimum of the fitness
# function there) and j, t the site and step whose environment sets the plastic part under
# the `plasticity` option of individual_control() ("developmental": settlement; "labile":
# every step; "natal": the site of the mother at birth). Without plasticity the timing is
# that of "developmental". The breeding value is not changed, so the response to selection
# falls because less genetic variance is expressed. Snapshots record the canalized
# phenotype; no random draw is added or moved.
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   K0. Defaults unchanged: the fixtures of tests/testthat (v0, pre-natal) identical() after
#       dropping natal_site; canalization = NULL and a matrix of zeros give identical()
#       outputs in both life cycles and both recruitment modes, one and two traits.
#   K1. Exact expression: no selection (sigma = Inf), G = 1, E = 1, 4 isolated demes at
#       environments (-2, 0, 2, 4) with kappa_j = (0, 0.2, 0.5, 0.8), 2000 microsites,
#       10 generations, every step recorded with snapshots, plasticity b = 0.5
#       ("developmental"), fecundity lottery, seed 12101. Against a run with canalization =
#       NULL and the same seed: the breeding values are identical() and every phenotype
#       equals theta_j + (1 - kappa_j) (z0 - theta_j), with z0 the phenotype of the run
#       without canalization, to 1e-10. The same with survival (1000 microsites, 30 steps,
#       seed 12102) and with viability (seed 12103).
#   K2. Expressed variance: the design of K1 without plasticity, 5000 microsites, 30
#       generations, statistics over steps 11-30, seed 12201. For every deme, the mean
#       within-deme phenotypic variance is within 3% of (1 - kappa_j)^2 (V_A + E), with V_A
#       the within-deme variance of the breeding values at the same steps.
#   K3. Response to directional selection: one trait, G = 1, E = 1 (P = 2), sigma^2 = 20,
#       200 isolated demes of 1000 per value of kappa in (0, 0.3, 0.6), fecundity lottery,
#       sexual, infinitesimal; the environment is 0 (the optimum of the founders) at step 1
#       and D = 3 from step 2 on; seed 12301 + cell. The change of the mean breeding value
#       between the snapshots of steps 1 and 2, averaged over demes, is within 10% of
#       (1 - kappa) G D / (sigma^2 + (1 - kappa)^2 P). The adults that reproduce at step 2
#       developed at step 1, in environment 0, so canalization pulls them to 0 (their mean
#       breeding value): their phenotype is (1 - kappa) u with u = a + epsilon, the gradient
#       on it is D / (sigma^2 + (1 - kappa)^2 P) (Gaussian selection, exact), and the
#       covariance of a with the phenotype is (1 - kappa) G.
#   Tests of the package: kappa outside [0, 1), NA, wrong dimensions stop.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Run from the root of the package: Rscript data-raw/validation_canalization.R
# The results are saved in data-raw/validation_canalization.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).
