# Predictive test of why the predator of Livingston et al. (2017) dispersed so little, after the
# replication in data-raw/replication_livingston2017.R. Run from the root of the package:
#   Rscript data-raw/livingston_predictive.R
# Needs vegan, spdep and adespatial (data-raw only) and the installed comdynamite.
#
# Background. The qualitative replication failed with the criteria C1-C3 fixed before running.
# A post hoc analysis showed that C1-C3 pass when the weekly dispersal of Didinium is 5 to 10
# times lower than that of its prey (0.01-0.02 against 0.1), but that value was chosen after
# seeing the failure, so it explains the result without replicating it. Here the parameters
# are calibrated only on statistics that do not enter the variation partitioning, from the
# landscapes without disturbance, and the partition and the disturbed landscapes are then
# predicted without refitting. Three mechanisms for a low effective dispersal of the predator
# are compared.
#
# Design, fixed before running (2026-11-30).
#
# Common to all models: the engine and landscape of replication_livingston2017.R (10 x 10 grid
# without torus, one step a day, dispersal to the four neighbours on the second day of each
# week, disturbance on the first day, Didinium introduced at week 2), without resting cysts,
# with the prey parameters of set 1 of round 2 (liv_parameters(1)) and a weekly dispersal of
# the prey of 0.1. Two changes, the same for all models: immigration = "multinomial", which
# conserves individuals as a transfer of medium does, and the run is chained week by week
# (mc_dynamics() with `initial`), so that the rules below can act between steps.
#
# Free parameters of the predator, the same grid for all models (64 combinations): attack on
# Paramecium 0.05, 0.1, 0.2, 0.5; daily mortality 0.01, 0.03, 0.05, 0.1; efficiency 0.02, 0.05,
# 0.1, 0.2.
#   M1 low emigration: weekly dispersal of Didinium 0.005, 0.01, 0.02 or 0.05 (256 sets). A
#      reference, not a blind test, since 0.01-0.02 already passed C1-C3 post hoc.
#   M2 rarity: the weekly dispersal of Didinium equals that of the prey (0.1), as a transfer of
#      medium moves the same fraction of every species; each individual emigrates with that
#      probability (binomial, as in the engine), so a predator rare in its patch seldom
#      leaves it. No extra parameter (64 sets).
#   M3 establishment failure: dispersal 0.1 as in M2, and each Didinium that arrives in a patch
#      without active Didinium survives the day of arrival with probability P / (P + K_e), P
#      the count of Paramecium in that patch; K_e 10, 30, 100 or 300 (256 sets).
#
# Calibration targets (landscapes without disturbance; transitions over weeks 3-6 and Moran's
# I and occupancies over weeks 4-6, as in liv_mechanism()): persistence of Didinium 0.994,
# colonisation of a patch with an occupied neighbour 0.064, Moran's I of its presence 0.082,
# occupancy of Didinium 0.307, of Paramecium 0.391 with Didinium and 0.992 without, of Colpidium
# 0.511 in seeded and 0.260 in unseeded patches. The colonisation of isolated patches (0.028)
# is not a target here, since none of the three models has a way to produce it (stage 2).
# Each set is run in 20 landscapes without disturbance; the best set of each model is the one
# of smallest total absolute deviation (the rule of round 2), and the second and third are run
# as sensitivity. The decision uses the best set.
#
# Technical check, before the calibration:
#   P0 the week-by-week chain with Poisson immigration and set 1 of round 2 gives the
#      statistics of liv_mechanism() of the single run within 0.02 (50 landscapes each). If
#      it fails, the chain is fixed before anything else is run.
#
# Criteria, fixed before running (50 landscapes per level of disturbance, weeks 4-6, the
# parameters of the best set frozen):
#   P1 calibration: each of the eight targets within 0.05 of the observed value. A model that
#      fails P1 cannot reproduce the dynamics without disturbance; its P2-P5 are reported but
#      do not count as support.
#   P2 qualitative partition: C1, C2 and C3 of replication_livingston2017.R pass.
#   P3a quantitative partition: in each level of disturbance, the mean simulated unique
#      fractions of Didinium and resource and the space fraction of the full model fall within
#      the observed mean +/- 2 SE over the seven landscapes with Didinium (none: Didinium
#      0.289 +/- 0.027, resource 0.044 +/- 0.024, space 0.099 +/- 0.022; intermediate: 0.135
#      +/- 0.023, 0.088 +/- 0.023, 0.064 +/- 0.029; high: 0.074 +/- 0.019, 0.056 +/- 0.022,
#      0.120 +/- 0.034).
#   P3b total explained: the same band for the total explained by the full model (0.47 +/-
#      0.025, 0.41 +/- 0.062, 0.30 +/- 0.045) and by the partial model (0.19 +/- 0.046, 0.28
#      +/- 0.062, 0.23 +/- 0.033). Reported, but not required for support: the engine is known
#      to explain too much (61% against 47%), a lack of noise (item 3 of the list of missing
#      mechanisms) that is not addressed here.
#   P4 out of condition: under intermediate and high disturbance, which were not used in the
#      calibration, the persistence of Didinium (observed 0.904 and 0.759), its colonisation of
#      patches with an occupied neighbour (0.097 and 0.026) and its occupancy (0.211 and 0.130)
#      within 0.05 of the observed values.
#   P5 signatures, descriptive and of low power (44 colonisations in the data): a logistic
#      regression of the colonisation of unoccupied patches with an occupied neighbour on the
#      mean log(1 + Paramecium) of the occupied neighbours (source) and log(1 + Paramecium) of
#      the receiving patch, both at the previous week, with the level of disturbance as a
#      factor. Observed slopes: source -0.22 (SE 0.22), receiving -0.17 (SE 0.11). For each
#      model, the regression is fitted to 200 samples of simulated candidate patch-weeks of
#      the observed size in each level (267, 226 and 191); a model is inconsistent with the
#      data if an observed slope falls outside the central 95% of its simulated slopes.
#      Registered expectation: M2 gives a positive source slope (more predators, more
#      emigrants) and M3 a positive receiving slope.
#
# Decision rule, fixed before running: a model is supported if it passes P1, P2, P3a and P4.
# Support for a mechanism of low effective dispersal needs M2 or M3 to pass, since M1 is not
# blind. If both pass, P5 decides, and if P5 does not separate them, both are reported as
# compatible with the data, M2 with fewer parameters.
#
# Stage 2, only if neither M2 nor M3 is supported. Added to the model, M2 or M3, of smallest
# total deviation over P1, P3a and P4, and calibrated as above with the colonisation of
# isolated patches (0.028) as a ninth target (P1 for it: within 0.02):
#   2a contamination: a share epsilon of the emigrants of every species goes to a patch drawn
#      at random from the whole grid (a mixture of the rook and a uniform kernel); epsilon
#      0.01, 0.03 or 0.1;
#   2b detection that depends on density: each Didinium is seen in the sample with
#      probability v, so a patch with N predators is recorded as occupied with probability
#      1 - (1 - v)^N; v 0.05, 0.1, 0.2 or 0.5. Unlike the constant detection tested post hoc
#      (p_det), rare predators are missed more often than common ones.
# Same criteria P1-P5 and decision rule.
#
# Stage 4, only if stage 2 gives no supported model. Added to the best model of stage 2:
#   4a emigration of the predator that depends on prey: the weekly dispersal of Didinium in a
#      patch is 0.1 K_d / (K_d + P), P the count of Paramecium there, set week by week through
#      `dispersal_site`; K_d 10, 30, 100 or 300;
#   4b interference among predators (a functional response of Beddington-DeAngelis type). It
#      needs a new argument of trophic_control(), a change to the engine that is not made
#      without the approval of the user; only 4a runs without it.
# Same criteria P1-P5 and decision rule.
#
# Result: not run yet.
