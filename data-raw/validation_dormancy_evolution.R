# Validation of dormancy_control() with evolution_control(), phase 1 (criterion E3 of the
# article "Experimental functions and how they become stable"). All data are simulated.
#
# Background. A bank of dormant individuals keeps genotypes of earlier steps, a genetic memory
# that slows the response to selection (Templeton & Levin 1979; Hairston & De Stasio 1988).
# Before this phase, `dormancy` stopped with `evolution`. Phase 1 adds one evolving trait with a
# fixed genetic variance G (`genetic_var`, without `mutation_var`, `loci`, several traits or
# `immigrant_selection`); those stop with a message naming them, and the lottery stays refused
# by design.
#
# Model (fixed with these criteria, 2026-12-19). The bank of each population carries its own
# genetic mean of the optimum, zb. At the start of each step, active (N, mean z) and dormant
# (D, mean zb) individuals pool, with mean zp = (N z + D zb) / (N + D) (z or zb alone when the
# other is empty); the split into active and dormant passes zp to both parts (no drift from the
# split, which is documented). Only the active individuals grow, are selected (the step of Lande
# 1976 already in the engine), drift and receive gene flow; the dormant part keeps zp until the
# next step. A population whose active individuals are lost but whose bank persists is founded
# again by germination with the mean of its bank, not with that of the regional pool.
#
# Criteria, fixed and committed before implementing and running (2026-12-19):
#   V1. An empty bank changes nothing: with germination = 1, runs with evolution and dormancy
#       give identical() results (abundance, history, evolution) to runs without dormancy with
#       the same seed, and results within 1e-10 in deterministic runs.
#   V2. Engine = recursion: one site, deterministic, no dispersal, no seeding, constant
#       environment away from the initial optimum, g = 0.3 and s = 0.9, 200 steps: the genetic
#       means of the active individuals and of the bank follow a recursion written apart in this
#       script (pooled mean, split, the Lande step of the active, the bank unchanged) within
#       1e-10 (absolute) in every step, and the totals follow the demographic recursion within a
#       relative difference of 1e-10.
#   V3. Genetic memory: after an abrupt change of the optimum, in the design of V2 at
#       equilibrium, the number of steps until the lag of the pooled mean falls to half is larger
#       with a bank (g = 0.3, s = 0.9) than without one, and larger with g = 0.1 than with
#       g = 0.3 (s = 0.9 in both).
#   V4. Refounding from the bank: a population whose active individuals are removed while its
#       bank persists comes back by germination with the mean of its bank, not with the mean of
#       the pool (unit test).
#   V5. Refusals: each option outside phase 1 (`mutation_var`, `loci`, several traits,
#       `immigrant_selection`) stops with dormancy with a message that names it (tests).
#   V6. Package: help pages of dormancy_control() and evolution_control(), NEWS, tests of V1,
#       V2 (short), V4 and V5 in tests/testthat/, Templeton & Levin (1979) and Hairston & De
#       Stasio (1988) in inst/CITATION and cite_method(), and the experimental article (E3).
# Not covered: dynamic genetic variance, loci, several traits, immigrant_selection, the lottery,
# and drift in the split between active and dormant.
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated entry
# below the results.
#
# References: Hairston, N. G., Jr., & De Stasio, B. T., Jr. (1988). Rate of evolution slowed by
# a dormant propagule pool. Nature, 336, 239-242. doi:10.1038/336239a0
# Lande, R. (1976). Natural selection and random genetic drift in phenotypic evolution.
# Evolution, 30, 314-334. doi:10.1111/j.1558-5646.1976.tb00911.x
# Templeton, A. R., & Levin, D. A. (1979). Evolutionary consequences of seed pools. The American
# Naturalist, 114, 232-249. doi:10.1086/283471
#
# Run from the root of the package: Rscript data-raw/validation_dormancy_evolution.R
# The results are saved in data-raw/validation_dormancy_evolution.rds.
