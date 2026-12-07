# Validation of `natal_site` in the snapshots of simulate_individuals() and of the helper
# loci_effects_for_G() (issue #230). All data are simulated.
#
# Background. Snapshots of the individual engine do not say which individuals are
# immigrants; `demography` only counts them. Validating statistics about gene flow (whether a
# connectivity statistic tracks the immigrant share) needs the origin of each individual.
# Building `loci$effect` that reproduces a target G0 (any matrix, not necessarily
# proportional to E or P) takes several lines of linear algebra that every user rewrites.
# Item C7 of the second IBM pilot of a study of within-pond phenotypic variance.
#
# Design (fixed with these criteria, 2026-12-07).
#   natal_site: a column of every snapshot data frame, added after the existing columns: the
#     site of the mother when the individual was born (on survival, the site of the
#     microsite of the mother; on fecundity, her site at reproduction, before dispersal).
#     Founders have their own site. No random draw is added or moved, so every other element
#     of the output is unchanged.
#   loci_effects_for_G(G0, n_loci, frequency = 0.5): exported; returns the matrix of effects
#     (n_loci x traits, a vector for one trait) such that 2 sum_l p (1 - p) e_l e_l' = G0 at
#     founder frequency p, for `loci = list(n = n_loci, effect = <it>, frequency = p, ...)` of
#     evolution_control(). Construction: Q R, with R = chol(G0 / (2 p (1 - p))) and Q an
#     n_loci x traits matrix with orthonormal columns orthogonal to the vector of ones (so
#     that the effects of each trait sum to 0), built deterministically (no random draw).
#     Stops when G0 is not a symmetric positive definite matrix (a positive number for one
#     trait), when n_loci <= number of traits, or when frequency is not in (0, 1).
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   L0. Unchanged otherwise: the cases of tests/testthat/helper-individuals-v0.R and
#       tests/testthat/helper-individuals-natal.R against their fixtures are identical() once
#       the column `natal_site` is dropped from the snapshots.
#   L1. Immigrants. Both life cycles (survival; fecundity with lottery and with viability),
#       one and two traits, 9 sites on a torus, dispersal 0.1, disturbance 0, every step
#       recorded with snapshots, 30 steps, seed 10101 + case. At every step, the number of
#       individuals born in that step (on fecundity, all recruits; on survival, identifiers
#       not present in the previous snapshot) whose natal_site differs from site equals the
#       `immigrants` of `demography` at that step. Criterion: equality at every step.
#   L2. No dispersal: with dispersal 0, natal_site equals site for every individual of every
#       snapshot, in all cycles. Criterion: identical().
#   L3. Founders: in a survival run with snapshots from step 1, every founder still alive
#       (identifiers 1 to the number of founders) has natal_site equal to its site.
#   L4. The helper, exactly: for G0 drawn as Wishart matrices of dimension q = 1 to 6 (seed
#       10401), n_loci in {q + 1, 20, 100} and frequency in {0.5, 0.2}:
#       max |2 sum_l p (1 - p) e_l e_l' - G0| / max(diag(G0)) <= 1e-10 and the column sums of
#       the effects are within 1e-10 of 0. Errors as in the design.
#   L5. The helper in a simulation: G0 = [1, 0.6, -0.3; 0.6, 2, 0.4; -0.3, 0.4, 1.5], 20 loci,
#       frequency 0.5, fecundity, clonal inheritance, no selection, no mutation, 50 isolated
#       demes of 2000, one step, seed 10501. The covariance of the breeding values within each
#       deme in the snapshot of step 1, averaged over demes, is within 0.05 of G0 on the
#       scale |V_ij - G0_ij| / sqrt(G0_ii G0_jj), for every i, j.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated
# entry below the results.
#
# Run from the root of the package: Rscript data-raw/validation_natal_site.R
# The results are saved in data-raw/validation_natal_site.rds.
#
# The run code is written with the implementation (the criteria above are what is fixed).
