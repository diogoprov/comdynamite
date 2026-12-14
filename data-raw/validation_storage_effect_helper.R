# Validation of storage_effect(), the helper for the environment-competition covariance and
# the storage effect of a simulation (issue #284). All data are simulated.
#
# Background. The validation of environment-cued germination
# (data-raw/validation_dormancy_storage_effect.R, D0-D5 pass) measured the storage effect with
# code written for that script. storage_effect() moves the measurement into the package. For
# each species j, site x and step t, from the state recorded at the start of the step (active
# plus dormant, T), it computes
#     E_j = log(lambda_j g_j),  C_j = log(1 + sum_k alpha_jk g_k T_k),
#     log rho_j = log(s_j (1 - g_j) + lambda_j g_j / (1 + sum_k alpha_jk g_k T_k)),
# with lambda_j the growth rate of the niche in the environment of the step, g_j the germination
# probability of the step (with the environmental cue if any) and s_j the survival in the bank
# (g = 1 and s = 0 without a bank). It returns, per species, pooled over sites and steps, the
# covariance and correlation of E and C (Chesson 1994, 2000), the mean of log rho (rbar; for an
# absent species, its invasion growth rate against the residents), the same mean with the
# competition series permuted in time within each site (rbar#, Ellner et al. 2016) and the
# storage-effect component rbar - rbar#. The storage effect of an invader i against residents r
# is then Delta_i = (rbar_i - rbar_i#) - (rbar_r - rbar_r#), with scaling factor 1 for
# mirror-symmetric species as here.
#
# Design (fixed with these criteria, 2026-12-13). The design of the earlier validation: two
# species A and B with optima 50 -/+ 15, sigma 15, r_max 20, alpha 0.01 for every pair, g = 0.5
# at the optimum, germination_min 0.02, two sites of landscape_implicit() without dispersal or
# seeding, E from Uniform(20, 80) in each site and step (seed 29101), deterministic transitions,
# resident alone from 10 individuals, 500 steps of burn-in and 5000 steps evaluated, 200
# permutations (seed 29201, drawn per permutation and then per site, as in the earlier script).
#
# Criteria, fixed and committed before implementing and running (2026-12-13):
#   H1. Same as the earlier validation: in its D2 design (s = 0.9), Delta computed from the
#       output of storage_effect() for each resident run equals the D2 values saved in
#       data-raw/validation_dormancy_storage_effect.rds within 1e-10 (absolute), for both
#       species.
#   H2. Same as the engine: in a deterministic run without dispersal or seeding (s = 0.5, both
#       species from 10 individuals, 300 steps), exp(log rho_j) of storage_effect() equals
#       T_j(t + 1) / T_j(t) of the engine within a relative difference of 1e-10 in every site
#       and step, for both species.
#   H3. Exact nulls: |rbar - rbar#| < 1e-10 for both species (resident and absent invader) with
#       s = 0 (cue on), without a bank (dormancy = NULL), and with a constant environment
#       (E = 50 in every site and step, s = 0.9); with the constant environment also
#       |cov(E, C)| < 1e-10.
#   H4. Theoretical sign (Chesson 1994): in the D2 design, cov(E, C) of the resident is positive
#       and larger than that of the absent invader, in both resident runs.
#   H5. Inputs: storage_effect() stops with a clear message for each of: record_steps not
#       consecutive over the steps asked, recruitment = "lottery", evolution, a trophic setting
#       with a non-zero attack, disturbance > 0, bank_disturbance > 0, and env_time whose
#       dimensions do not match the simulation (tests).
#   H6. Package: tests of H2, H3 and H5 in tests/testthat/test-storage-effect.R; the function in
#       _pkgdown.yml, R/comdynamite-package.R and the srr tags; Ellner et al. (2016) in
#       inst/CITATION and cite_method().
# Not covered: the scaling factors of Ellner et al. (2016) for species that are not symmetric
# (left to the user and documented), steps with seeding (the recorded state lacks the seeds;
# documented), and the spatial storage effect.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated entry
# below the results.
#
# References: Chesson, P. (1994). Multispecies competition in variable environments.
# Theoretical Population Biology, 45, 227-276. doi:10.1006/tpbi.1994.1013
# Chesson, P. (2000). Mechanisms of maintenance of species diversity. Annual Review of Ecology
# and Systematics, 31, 343-366. doi:10.1146/annurev.ecolsys.31.1.343
# Ellner, S. P., Snyder, R. E., & Adler, P. B. (2016). How to quantify the temporal storage
# effect using simulations instead of math. Ecology Letters, 19, 1333-1342.
# doi:10.1111/ele.12672
#
# Run from the root of the package: Rscript data-raw/validation_storage_effect_helper.R
# The results are saved in data-raw/validation_storage_effect_helper.rds.
