# Validation of environment-cued germination in dormancy_control() (`env_cue`, issue #284):
# does it produce the storage effect? All data are simulated.
#
# Background. With `env_cue = TRUE`, the germination probability of species i at site x in step
# t is g_i(x, t) = g_min + (g_i - g_min) f_i(E(x, t)), with f_i the niche response used for
# growth scaled to a maximum of 1. Species with different optima then recruit in different
# steps, and a long-lived bank buffers the steps in which they do not. These are the
# ingredients of the storage effect (Chesson 1994, 2000): species-specific responses to the
# environment, covariance between environment and competition, and buffered population growth.
# In one site without dispersal or seeding, the engine is then the annual plant model of
# Chesson (1994) with a seed bank: for the total (active plus dormant) of species j,
#     T_j(t+1) = s (1 - g_j(t)) T_j(t) + lambda_j(t) g_j(t) T_j(t) / (1 + C(t)),
#     C(t) = sum_k alpha_jk g_k(t) T_k(t),
# with lambda_j(t) the growth rate of the niche in the environment of step t. An invader i,
# rare against a resident r, grows at rate
#     rho_i(t) = s (1 - g_i(t)) + lambda_i(t) g_i(t) / (1 + alpha g_r(t) T_r(t)).
# The storage effect is measured as in Ellner et al. (2016): the invasion growth rate minus
# that with the competition series permuted in time relative to the environment (which breaks
# the environment-competition covariance and keeps everything else), invader minus resident:
#     Delta_i = [rbar_i - rbar_i#] - [rbar_r - rbar_r#],
# with rbar the mean of log rho over the steps and # the mean over permutations, the same
# permutations for invader and resident. Their scaling factor is 1 here, because the two
# species are mirror images of each other around the mean environment. When E and C enter log
# rho additively (no bank, or s = 0), a permutation leaves the mean unchanged and Delta is 0
# exactly; with a bank (s > 0) log rho is subadditive in E and C, and Chesson's theory predicts
# Delta > 0 for species with different responses.
#
# Design (fixed with these criteria, 2026-12-12).
#   Two species, A and B, with optima 50 - gap / 2 and 50 + gap / 2 (gap = 30 unless stated),
#   niche breadth sigma = 15, r_max = 20; competition alpha = 0.01 for every pair (intra =
#   inter, so that nothing stabilises coexistence in a constant environment). Germination g =
#   0.5 at the optimum, germination_min = 0.02. landscape_implicit(n_sites = 2), dispersal 0,
#   no seeding (seed_steps = numeric(0)), each site with its own environment, E drawn
#   independently in each step from Uniform(20, 80) (env_time, seed 29101). Deterministic
#   transitions, through trophic_control(attack = zeros, deterministic = TRUE), as the
#   documentation of simulate_metacommunity() prescribes for expected-value runs.
#   Resident alone from 10 individuals, 500 steps of burn-in and 5000 steps evaluated; the
#   invasion rates use the resident series of the engine in the recursion above (justified by
#   D1), averaged over the 10000 site-steps of the two sites; 200 permutations (seed 29201).
#   Design precondition, checked before fixing the criteria (2026-12-12, without competitors):
#   each species alone grows from low density in every condition below, the smallest rate
#   being 0.175 per step at s = 0 (mean of log(s (1 - g) + lambda g) over Uniform(20, 80)).
#
# Criteria, fixed and committed before implementing and running (2026-12-12):
#   D0. Constant environment: with E = 50 in every step and site, env_cue = TRUE and constant
#       germination g_i = g_min + (g - g_min) f_i(50) (computed with the expression of the engine)
#       give (a) trajectories (abundance and bank) within 1e-10 in deterministic runs, s = 0.9,
#       300 steps, both species present from 10 individuals; and (b) identical() results in
#       runs with random draws, same seed (29001).
#   D1. Engine = recursion: deterministic, s = 0.5, cue on, both species from 10 individuals,
#       300 steps, fluctuating E: the totals T_j(t) of the engine (abundance + bank) match the
#       recursion above within a relative difference of 1e-10 in every step and site.
#   D2. Storage effect with cued germination and a bank (s = 0.9): Delta > 0 for both species,
#       and the invasion growth rate rbar_i > 0 for both (mutual invasibility).
#   D3. It needs fluctuating germination: with constant germination equal to the time mean of
#       the cued germination of each species over the same series (env_cue = FALSE, s = 0.9),
#       |Delta| < 0.1 x Delta of D2 for both species, and rbar_i is lower than in D2 for both.
#   D4. It needs buffering: Delta is 0 (|Delta| < 1e-10) with s = 0 (cue on) and without a bank
#       (dormancy = NULL); Delta at s = 0.5 is positive and smaller than at s = 0.9, for both
#       species. Without a bank, |rbar_i| < 0.1 x rbar_i of D2 for both species (neutral
#       species are not stabilised).
#   D5. It needs species-specific responses: with gap = 0 (identical species), |Delta| < 1e-10;
#       Delta at gap = 10 is positive and smaller than at gap = 30, for both species (s = 0.9).
#   Tests of the package: not new (env_cue was tested in PR #285); a short version of D1 enters
#   tests/testthat/test-dormancy.R if it passes.
# Not covered: runs with random draws (demographic noise), several sites with dispersal (the
# spatial storage effect), and a helper for the environment-competition covariance in the
# package, which stays open in #284.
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
# Run from the root of the package: Rscript data-raw/validation_dormancy_storage_effect.R
# The results are saved in data-raw/validation_dormancy_storage_effect.rds.

# ⚙️ Settings ----
# =================================================================================================
# (run code to be written after the criteria are committed)
