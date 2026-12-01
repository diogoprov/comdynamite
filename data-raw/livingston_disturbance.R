# Test of two features of the experiment of Livingston et al. (2017) that the model left out:
# the fresh resources of a disturbed patch, and the cysts of Didinium in its counts. Run from
# the root of the package:
#   Rscript data-raw/livingston_disturbance.R
# Needs vegan, spdep and adespatial (data-raw only) and the installed comdynamite.
#
# Background. In the predictive test (data-raw/livingston_predictive.R), no mechanism of low
# effective dispersal of the predator, nor interference among predators, reproduced the
# response to disturbance: the unique fraction of Didinium in the variation partitioning stayed
# at 0.30-0.40 at every level of disturbance, whereas in the experiment it fell from 0.29 to
# 0.07, and the simulated predator persisted less under disturbance than the observed one. The
# Methods of the paper describe three features that are not in the model:
#   (a) a disturbed patch was replaced by a new dish with sterile medium and no protists, which
#       also brought fresh resources: Chlamydomonas in unseeded patches and a new wheat seed in
#       seeded ones;
#   (b) 10% of the medium of every patch was renewed each week;
#   (c) the counts of Didinium included its cysts, and presence was scored from active
#       individuals and cysts together.
# In an exploratory run (roadmap 2q), cysts made the unique fraction of Didinium fall with
# disturbance (0.18, 0.15, 0.11), but that run was calibrated on all targets and its result is
# not a test. Here (a) and (c) are tested as mechanisms and (b) is part of every model.
#
# Design, fixed before running (2026-12-01).
#
# Common to all models: the landscape of replication_livingston2017.R (10 x 10 grid without
# torus, one step a day, dispersal to the four neighbours on the second day of each week,
# disturbance on the first day, Didinium introduced in one third of the patches at week 2),
# run as a single simulation per landscape (as liv_simulate(), not chained), with immigration
# = "multinomial". Disturbance removes every individual of a patch, active and dormant. The
# weekly renewal of 10% of the medium (b) is a daily loss of 1 - 0.9^(1/7) (1.5%) of every
# species, active and dormant: the growth of the prey is multiplied by 0.985, the mortality of
# active Didinium is increased by -log(0.985) and the survival of its cysts is multiplied by
# 0.985. The small pulse of resources brought by the renewed medium is not modelled.
#
# Models:
#   B  base: the engine with (b) only. A reference for the mechanisms, not a candidate.
#   R  fresh resources (a): the growth of both prey in a patch is multiplied by
#      1 + A exp(-t / tau), t the days since the dish was set up (all dishes at the start, and
#      each replaced dish from the day after its disturbance). A 0.5, 1 or 2; tau 2 or 5 days.
#      With Beverton-Holt growth this raises both the growth rate and the equilibrium of the
#      prey in young dishes.
#   K  cysts (c): Didinium has a bank of cysts (dormancy_control()): each day an individual is
#      active with probability F / (F + K), F the encounter rate with active prey, and a cyst
#      survives with probability s; cysts do not disperse and are removed by disturbance.
#      K 1, 10 or 100; s 0.9 or 0.99. Presence of Didinium is scored from active individuals
#      and cysts, as in the experiment (it was so in every model of the predictive test only
#      for active individuals).
#   RK both, with the two grids crossed (36 combinations).
# The predator grid is the same for all models: attack on Paramecium 0.05, 0.1, 0.2, 0.5; daily
# mortality 0.01, 0.03, 0.05, 0.1; efficiency 0.02, 0.05, 0.1, 0.2; weekly dispersal of
# Didinium 0.01, 0.03 or 0.1 (prey 0.1). Dispersal is free here because the test is about the
# response to disturbance, not about dispersal; its values are calibrated, like the others, on
# the landscapes without disturbance only.
#
# Calibration, as in the amendment of the predictive test, in two steps on the landscapes
# without disturbance (20 landscapes per set; transitions over weeks 3-6 and Moran's I and
# occupancies over weeks 4-6):
#   step A: the prey grid of the amendment (c_seed 1.1, 1.3, 1.6, 2; c_noseed 1 to 1.4, at or
#      below c_seed; a_cp 0.6, 0.8, 1, 1.25, 1.5) with a reference predator (attack 0.1,
#      mortality 0.03, efficiency 0.1, dispersal 0.03) and the middle values of the mechanism
#      (A 1, tau 2; K 10, s 0.99), ranked by the four occupancies of the prey; the best prey is
#      frozen for that model;
#   step B: the predator grid crossed with the grid of the mechanism, ranked by the total
#      absolute deviation from the eight targets of the predictive test (persistence of
#      Didinium 0.994, colonisation of a patch with an occupied neighbour 0.064, Moran's I 0.082,
#      occupancy of Didinium 0.307, of Paramecium 0.391 with Didinium and 0.992 without, of
#      Colpidium 0.511 seeded and 0.260 unseeded). The best set is used; the second and third
#      are run as sensitivity.
#
# Technical check, before the calibration:
#   T0 the single run of this script with A = 0, no cysts and no renewal reproduces the
#      statistics of liv_simulate() with the same parameters within 0.02 (50 landscapes each).
#
# Criteria, fixed before running (50 landscapes per level of disturbance, weeks 4-6, the best
# set frozen). The predictive test showed that the models cannot match the colonisation and the
# occupancy of Didinium at the same time, so the calibration is reported but not required, and
# the criteria are about the response to disturbance, which no model has reproduced:
#   D1 unique fraction of Didinium: in each level of disturbance, the mean simulated fraction of
#      the full model falls within the observed mean +/- 2 SE (none 0.289 +/- 0.027,
#      intermediate 0.135 +/- 0.023, high 0.074 +/- 0.019), and it decreases from none to
#      intermediate to high.
#   D2 Didinium under disturbance: under intermediate and high disturbance, its persistence
#      (observed 0.904 and 0.759), colonisation of patches with an occupied neighbour (0.097
#      and 0.026) and occupancy (0.211 and 0.130) within 0.05 of the observed values (P4 of the
#      predictive test).
#   D3 the rest of the partition: the resource and space fractions of the full model within the
#      observed mean +/- 2 SE in each level (none 0.044 +/- 0.024 and 0.099 +/- 0.022;
#      intermediate 0.088 +/- 0.023 and 0.064 +/- 0.029; high 0.056 +/- 0.022 and 0.120 +/-
#      0.034).
#   Reported, not required: P1 (the eight targets within 0.05), C1-C3 of the replication, the
#   total explained, and the P5 signatures of the predictive test (logistic slopes of
#   colonisation on the Paramecium of source and receiving patches, 200 samples of the
#   observed size; observed -0.22 and -0.17).
#
# Decision rule, fixed before running:
#   - a mechanism explains the fall of the effect of the predator with disturbance if its model
#     (R, K or RK) passes D1 and the base model B fails D1;
#   - it explains the response to disturbance if it also passes D2, and the partition if it
#     also passes D3;
#   - if B passes D1, the renewal of the medium alone explains it, and R, K and RK are reported
#     without credit for D1;
#   - if R and K each pass D1 alone, both are reported as sufficient; if only RK passes, the
#     two are needed together.
#
# Registered expectations: K passes D1 (as in the exploratory run) but not D2, since cysts are
# removed by disturbance and do not raise the persistence of Didinium in disturbed landscapes;
# R lowers the unique fraction of Didinium by making young dishes differ in prey composition
# by their age, and raises the resource fraction toward the observed one if the boom differs
# between seeded and unseeded patches; B fails D1, as all models of the predictive test did.
