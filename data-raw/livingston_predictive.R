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
# Result of stage 1 (2026-11-30, 12,870 runs in 2.3 min): P0 passed (largest difference
# 0.017); no model was supported, so the rule calls for stage 2.
#   P1 failed for all three. The occupancy of Colpidium in unseeded patches was 0.03-0.05
#      against 0.260 in every set, since the prey parameters were fixed at set 1 of round 2
#      (no set of the grid gave more than 0.21); a flaw of the design, not of a mechanism.
#      Besides it, the best set of M1 missed Moran's I (0.142) and the occupancy of Didinium
#      (0.226), that of M3 the same two (0.165, 0.176), and that of M2 the colonisation of
#      patches with an occupied neighbour (0.250 against 0.064) and Moran's I (0.290).
#   P2 C1-C3 passed with the best sets of M1 and M3, not with that of M2.
#   P3a failed for all: with M1 and M3 the unique fraction of Didinium fell too little with
#      disturbance (0.29 to 0.19-0.22, observed 0.29 to 0.07) and space rose too much under
#      high disturbance (0.25, observed 0.12); with M2 the fraction of Didinium was 0.12 without
#      disturbance (observed 0.29).
#   P4 failed for all: the simulated predator lost more patches under disturbance than the
#      observed one (persistence 0.68-0.84 against 0.76-0.90 with M1, occupancy 0.07-0.13
#      against 0.13-0.21).
#   P5 every model predicted a positive slope on the Paramecium of the receiving patch (median
#      0.13-0.75), whereas the observed slope was -0.17; it fell outside the simulated 95% with
#      the best sets of all three. The expected positive source slope of M2 did not appear
#      (median 0.00).
# Rarity alone (M2) was rejected: with the dispersal of the prey, no set of the grid kept the
# colonisation of neighbours below 0.25 at an occupancy of Didinium of 0.25 or more (M1 0.055,
# M3 0.136). Establishment failure (M3) lowered colonisation and passed C1-C3, but predicted the
# dependence on prey in the receiving patch that the data do not show.
#
# Amendment, made after seeing stage 1 (2026-12-01), so post hoc as a design but fixed before
# the runs below. The prey parameters are calibrated too. A pilot with the best set of M1
# (occupancies only, 10 landscapes) showed that no value of the growth of Colpidium in unseeded
# patches matches both of its occupancies when the other prey parameters stay at set 1: lower
# competition of Paramecium on Colpidium raises the unseeded occupancy to 0.26 but the seeded
# one to 0.8. Three prey parameters are therefore free: the daily growth of Colpidium in seeded
# patches (c_seed 1.1, 1.3, 1.6, 2) and in unseeded ones (c_noseed 1, 1.1, 1.2, 1.3, 1.4, kept
# at or below c_seed), and the competition of Paramecium on Colpidium (a_cp 0.6, 0.8, 1, 1.25,
# 1.5, in units of 1/150). A joint grid would multiply the runs by about 70, so the calibration
# is sequential:
#   step A: for each model, the prey grid with the best predator set of stage 1, ranked by the
#      total absolute deviation of the four occupancies of the prey (Paramecium with and
#      without Didinium, Colpidium seeded and unseeded); the best prey set is frozen;
#   step B: the predator grid of stage 1 with that prey, ranked by the eight targets, as before.
# The criteria P0-P5, the predictions and the decision rule are unchanged.
#
# Stage 2 runs, as registered, only if neither M2 nor M3 is supported after the amendment. Two
# details not fixed above are fixed here. The base model is the one of M2 and M3 with the
# smaller sum of absolute deviations over the eight targets of P1, the nine values of P3a and
# the six of P4 (best set). 2a and 2b are run as two separate variants of it; each repeats
# steps A and B for each value of its parameter (epsilon or v), with step A using the best
# predator set of the base model, and step B ranking by the nine targets (the colonisation of
# isolated patches added). A variant is supported under the same rule, with P1 including the
# isolated colonisation within 0.02.
#
# Result of the amendment and stage 2 (2026-12-01, 7.8 min; MODE=amended, saved in
# data-raw/livingston_predictive_amended.rds). P0 passed again. Step A chose the same prey for
# the three models (c_seed 1.6, c_noseed 1.4, a_cp 0.8), and the occupancy of Colpidium in
# unseeded patches was then 0.26-0.29, so the flaw of stage 1 was removed. No model was
# supported:
#   P1 still failed for all three, now on the predator. The best set of M1 (dispersal 0.005)
#      kept colonisation of neighbours at 0.039 but Didinium occupied 0.196 of the patches
#      (observed 0.307); that of M3 (attack 0.1, mortality 0.01, K_e 300) occupied 0.251 but
#      colonised neighbours at 0.148 and had Moran's I 0.215; that of M2 colonised at 0.254.
#      In M1 and M3 the sets that colonised little also occupied little: no set reached both.
#   P2 C1-C3 passed with M1; C2 failed with M2 and M3.
#   P3a failed for all, and the resource fraction was now 0.006-0.011 in every model (observed
#      0.044-0.088). The unique fraction of Didinium stayed at 0.30 across disturbance with M3
#      and fell only from 0.44 to 0.31 with M1 (observed 0.29 to 0.07).
#   P4 failed for all: persistence under intermediate and high disturbance 0.77-0.83 and
#      0.63-0.70 (observed 0.904 and 0.759), occupancy 0.07-0.17 (observed 0.211 and 0.130).
#   P5 the receiving slope was positive with M2 and M3 (median 0.19-0.56); the observed -0.17
#      fell outside the simulated 95% with M3, inside with M1.
# Stage 2 ran on M3 (total deviation 1.36, against 1.70 for M2). The best value of each
# variant was the largest of its grid (epsilon 0.1, v 0.5). Contamination raised the
# colonisation of isolated patches to 0.011 (observed 0.028, within 0.02) but left the
# colonisation of neighbours at 0.154; detection that depends on density gave 0.003. Neither
# variant was supported, and both kept the constant unique fraction of Didinium across
# disturbance (0.30-0.36) and the positive receiving slope (0.52-0.55). By the rule, stage 4
# is next; it has not been run.
#
# Stage 4a, details fixed before running (2026-12-01). The best model of stage 2 is the variant
# with the smaller total deviation (as defined above, best set): M3 with contamination epsilon
# 0.1 (1.368, against 1.388 for detection v 0.5). Epsilon stays at 0.1, and for each K_d (10,
# 30, 100, 300) steps A and B are repeated as in stage 2, with step A starting from the best
# set of that variant and step B ranking by the nine targets. The arrival rule of M3 still acts
# on the predators that the prey-dependent emigration moves. The value of K_d is the one of the
# smallest step B deviation; criteria and decision rule as in stage 2. 4b is not run.
#
# Result of stage 4a (2026-12-01, 1.7 min; MODE=stage4, saved in
# data-raw/livingston_predictive_stage4a.rds). K_d 10, the strongest dependence on prey of the
# grid, gave the smallest deviation (0.262, against 0.30-0.33). Its best set (attack 0.05,
# mortality 0.05, efficiency 0.2, K_e 300) was not supported. It matched the occupancy of
# Didinium (0.304) and its persistence (0.995), but colonised neighbours at 0.129 (observed
# 0.064) and isolated patches at 0.012 (0.028). P2 failed on C2; P3a failed, with the unique
# fraction of Didinium at 0.40 in every level of disturbance; P4 failed (persistence 0.85 and
# 0.69, occupancy 0.17 and 0.10). The source slope became negative (median -0.15, observed
# -0.22), as emigration that falls with prey predicts, but the receiving slope stayed positive
# (0.56), and the total deviation (1.43) was larger than that of the base model (1.37). The
# predictive test thus ends without a supported mechanism: none of the dispersal mechanisms
# reproduced the fall of the unique fraction of Didinium with disturbance, which was the
# failure common to every model and stage.
#
# Stage 4b, approved by the user and fixed before running (2026-12-01). The engine change is
# the new argument `interference` of trophic_control(): the denominator of the functional
# response of Didinium gains c N_D, its own count in the patch (Beddington-DeAngelis). As 4a,
# it is added to M3 with contamination epsilon 0.1, without the prey-dependent emigration of
# 4a; for each c (0.01, 0.03, 0.1, 0.3) steps A and B are repeated, step A from the best set of
# that variant of stage 2 and step B ranking by the nine targets; the value of c is the one of
# the smallest step B deviation; criteria and decision rule as in stage 2. The grid of c spans
# interference much weaker to as strong as handling, since a h P is about 1 with the attack
# rates and prey counts of the grid and Didinium counts are of the order of 10.
#
# Result of stage 4b (2026-12-01, 1.7 min; MODE=stage4 VARIANT=4b, saved in
# data-raw/livingston_predictive_stage4b.rds). c 0.03 gave the smallest deviation (0.348,
# against 0.37-0.57); stronger interference worsened the fit. Its best set (attack 0.2,
# mortality 0.03, efficiency 0.1, K_e 300) was not supported. P1 failed: colonisation of
# neighbours 0.135 (observed 0.064), Moran's I 0.183 (0.082), occupancy of Didinium 0.270. P2
# failed on C2; P3a failed, with the unique fraction of Didinium at 0.36-0.39 in every level of
# disturbance; P4 failed (persistence 0.81 and 0.68, occupancy 0.15 and 0.08); both observed
# slopes of P5 fell outside the simulated 95% (source median -0.07, receiving 0.52). The total
# deviation (1.50) was the largest of the stages run on M3. Interference, like the dispersal
# mechanisms, left the unique fraction of Didinium unchanged by disturbance.
#
# Note for what follows (not part of the registered design). In the experiment (Livingston et
# al. 2017, Methods), a disturbed patch was replaced by a new dish with sterile medium and no
# protists, immediately before dispersal, as here; but the new dish also brought fresh
# resources (algae in unseeded patches, a new wheat seed in seeded ones), 10% of the medium of
# every patch was renewed each week, and the counts of Didinium included its cysts. None of
# these is in the model.

options(comdynamite.cite = FALSE)
source("data-raw/replication_livingston2017.R")  # liv_*(); its main block is guarded

# ---- models -------------------------------------------------------------------------------

# parameters of one set: the prey of set 1 of round 2, the predator from `pred` (attack,
# mortality, efficiency) and the mechanism (`model`, with `extra` its parameter)
lp_parameters <- function(pred, model = c("M1", "M2", "M3"), extra = NA, stage = list(),
                          prey = NULL) {
  model <- match.arg(model)
  par <- liv_parameters(1)
  # amendment: prey parameters (c_seed, c_noseed, a_cp)
  if (!is.null(prey)) {
    par$r_seed["C"] <- prey[["c_seed"]]
    par$r_noseed["C"] <- prey[["c_noseed"]]
    par$alpha["C", "P"] <- prey[["a_cp"]] / 150
  }
  par$attack["P"] <- pred[["attack"]]
  par$mortality <- pred[["mortality"]]
  par$efficiency <- pred[["efficiency"]]
  par$disp_pred <- if (model == "M1") extra else par$disp_prey
  par$K_e <- if (model == "M3") extra else NA
  par$model <- model
  par$immigration <- "multinomial"
  # stage 2 and 4: epsilon (contamination), v (detection), K_d (emigration on prey)
  par[names(stage)] <- stage
  par
}

lp_kernel <- function(eps = 0, side = 10) {
  k <- liv_rook(side)
  if (eps > 0) {
    n <- side^2
    u <- (1 - diag(n)) / (n - 1)
    k <- (1 - eps) * k + eps * u
  }
  k
}

# one landscape, chained week by week from the introduction of the predator; returns the
# recorded counts and presences at weeks 2-6 in the format of liv_simulate()
lp_simulate <- function(n_dist, par, side = 10) {
  n <- side^2
  sp <- c("P", "C", "D")
  seeded <- sample(rep(c(TRUE, FALSE), length.out = n))
  r <- t(sapply(seeded, function(s) if (s) par$r_seed else par$r_noseed))
  colnames(r) <- sp
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["D", "P"] <- par$attack["P"]
  a["D", "C"] <- par$attack["C"]
  # 4b: interference among Didinium (c of a Beddington-DeAngelis response)
  inter <- if (is.null(par$interference)) 0 else c(P = 0, C = 0, D = par$interference)
  troph <- comdynamite::trophic_control(a, handling = par$handling, efficiency = par$efficiency,
                                        mortality = par$mortality, interference = inter)
  disp <- lp_kernel(if (is.null(par$epsilon)) 0 else par$epsilon, side)
  imm <- if (is.null(par$immigration)) "poisson" else par$immigration
  run <- function(initial, steps, dist = 0, disp_days = integer(0), site = NULL) {
    dt <- matrix(0, steps, 3)
    dt[disp_days, ] <- rep(c(par$disp_prey, par$disp_prey, par$disp_pred),
                           each = length(disp_days))
    comdynamite::mc_dynamics(r, par$alpha, dispersal = c(1, 1, 1), n_steps = steps,
                             seed_steps = numeric(0), disp_matrix = disp,
                             record_steps = steps, initial = initial, species = sp,
                             disturbance = dist, dispersal_time = dt, trophic = troph,
                             immigration = imm, dispersal_site = site)$abundance
  }
  start <- matrix(0, n, 3, dimnames = list(NULL, sp))
  who <- sample(rep(1:3, length.out = n))
  start[who == 1, "P"] <- par$start
  start[who == 2, "C"] <- par$start
  rec <- list(run(start, 14, 0, 8))
  state <- rec[[1]]
  state[sample(n, round(n / 3)), "D"] <- 1
  for (week in 1:4) {
    hit <- matrix(0, n, 1)
    hit[sample(n, n_dist), 1] <- 1
    s1 <- run(state, 1, hit)
    if (is.null(par$K_d)) {
      s2 <- run(s1, 1, 0, 1)
    } else {
      # 4a: the multipliers of `dispersal_site` act on all species, so the day of dispersal is
      # split: growth and dispersal of the prey in the engine, then the predator emigrates
      # with probability disp_pred K_d / (K_d + P), P the Paramecium of its patch
      dt_prey <- matrix(c(par$disp_prey, par$disp_prey, 0), 1, 3)
      s2 <- comdynamite::mc_dynamics(r, par$alpha, dispersal = c(1, 1, 1), n_steps = 1,
                                     seed_steps = numeric(0), disp_matrix = disp,
                                     record_steps = 1, initial = s1, species = sp,
                                     disturbance = 0, dispersal_time = dt_prey, trophic = troph,
                                     immigration = imm)$abundance
      p_em <- pmin(par$disp_pred * par$K_d / (par$K_d + s2[, "P"]), 1)
      em <- stats::rbinom(n, s2[, "D"], p_em)
      arrive <- numeric(n)
      for (i in which(em > 0)) arrive <- arrive + stats::rmultinom(1, em[i], disp[i, ])[, 1]
      s2[, "D"] <- s2[, "D"] - em + arrive
    }
    if (!is.null(par$K_e) && !is.na(par$K_e)) {
      new <- s1[, "D"] == 0 & s2[, "D"] > 0
      s2[new, "D"] <- stats::rbinom(sum(new), s2[new, "D"],
                                    s2[new, "P"] / (s2[new, "P"] + par$K_e))
    }
    state <- run(s2, 5)
    rec[[week + 1]] <- state
  }
  do.call(rbind, lapply(seq_along(rec), function(i) {
    h <- rec[[i]]
    seen <- h[, "D"] > 0
    if (!is.null(par$v)) seen <- stats::runif(n) < 1 - (1 - par$v)^h[, "D"]
    data.frame(patch = seq_len(n), week = i + 1, seeded = seeded,
               didinium = if (i == 1) NA else seen, paramecium = h[, "P"],
               colpidium = h[, "C"])
  }))
}

lp_landscapes <- function(n_rep, levels, par, cores, seed0 = 0, chain = TRUE) {
  grid <- expand.grid(replicate = seq_len(n_rep), disturbance = names(levels),
                      stringsAsFactors = FALSE)
  xy <- expand.grid(x = 1:10, y = 1:10)
  out <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    set.seed(seed0 + i)
    s <- if (chain) lp_simulate(levels[[grid$disturbance[i]]], par) else
      liv_simulate(levels[[grid$disturbance[i]]], par)
    s$replicate <- grid$replicate[i]
    s$disturbance <- grid$disturbance[i]
    s$x <- xy$x[s$patch]
    s$y <- xy$y[s$patch]
    s
  }, mc.cores = cores)
  out <- do.call(rbind, out)
  out$disturbance <- factor(out$disturbance, names(levels))
  out
}

# ---- statistics ---------------------------------------------------------------------------

lp_targets <- c(persistence = 0.994, colonisation_neighbour = 0.064, moran = 0.082,
                occ_D = 0.307, occ_P_withD = 0.391, occ_P_noD = 0.992, occ_C_seed = 0.511,
                occ_C_noseed = 0.260)
lp_iso_target <- 0.028

lp_stats <- function(x) {
  m <- liv_mechanism(x)
  l <- x[x$week >= 4, ]
  c(m[c("persistence", "colonisation_neighbour", "moran", "colonisation_isolated")],
    occ_D = mean(l$didinium), occ_P_withD = mean(l$paramecium[l$didinium] > 0),
    occ_P_noD = mean(l$paramecium[!l$didinium] > 0),
    occ_C_seed = mean(l$colpidium[l$seeded] > 0),
    occ_C_noseed = mean(l$colpidium[!l$seeded] > 0))
}

# candidate patch-weeks for P5: unoccupied, with an occupied neighbour
lp_candidates <- function(x) {
  w <- (liv_rook() > 0) * 1
  x <- x[!is.na(x$didinium), ]
  x <- x[order(x$replicate, x$disturbance, x$week, x$y, x$x), ]
  out <- lapply(split(x, paste(x$replicate, x$disturbance)), function(d) {
    wk <- sort(unique(d$week))
    do.call(rbind, lapply(which(diff(wk) == 1), function(k) {
      a <- d$didinium[d$week == wk[k]]
      pn <- d$paramecium[d$week == wk[k]]
      data.frame(dist = as.character(d$disturbance[1]), a = a,
                 b = d$didinium[d$week == wk[k + 1]], nb = c(w %*% a) > 0,
                 src = c(w %*% (a * log1p(pn))) / pmax(c(w %*% a), 1), recv = log1p(pn))
    }))
  })
  out <- do.call(rbind, out)
  out[!out$a & out$nb, ]
}

lp_slopes <- function(cand) {
  cand$dist <- factor(cand$dist, c("none", "intermediate", "high"))
  if (sum(cand$b) < 3) return(c(src = NA, recv = NA))
  co <- suppressWarnings(stats::coef(stats::glm(b ~ src + recv + dist, stats::binomial, cand)))
  co[c("src", "recv")]
}

lp_p5 <- function(sim, observed, n_obs = c(none = 267, intermediate = 226, high = 191),
                  n_boot = 200, seed = 60000) {
  # the bootstrap has its own seed (added 2026-12-28; the saved results are from before it),
  # and the state of the generator is put back, so nothing drawn after it changes
  if (exists(".Random.seed", globalenv())) {
    old <- get(".Random.seed", globalenv())
    on.exit(assign(".Random.seed", old, globalenv()))
  }
  set.seed(seed)
  cand <- lp_candidates(sim)
  sl <- t(replicate(n_boot, {
    s <- do.call(rbind, lapply(names(n_obs), function(l) {
      d <- cand[cand$dist == l, ]
      d[sample(nrow(d), n_obs[[l]], replace = nrow(d) < n_obs[[l]]), ]
    }))
    lp_slopes(s)
  }))
  q <- apply(sl, 2, stats::quantile, c(0.025, 0.5, 0.975), na.rm = TRUE)
  inside <- observed >= q[1, ] & observed <= q[3, ]
  list(quantiles = q, consistent = inside)
}

# observed values for P3 and P4 (fixed in the header)
lp_obs_full <- data.frame(
  disturbance = c("none", "intermediate", "high"),
  didinium = c(0.289, 0.135, 0.074), didinium_se = c(0.027, 0.023, 0.019),
  resource = c(0.044, 0.088, 0.056), resource_se = c(0.024, 0.023, 0.022),
  space = c(0.099, 0.064, 0.120), space_se = c(0.022, 0.029, 0.034),
  explained = c(0.47, 0.41, 0.30), explained_se = c(0.025, 0.062, 0.045),
  explained_partial = c(0.19, 0.28, 0.23), explained_partial_se = c(0.046, 0.062, 0.033))
lp_obs_p4 <- data.frame(disturbance = c("intermediate", "high"),
                        persistence = c(0.904, 0.759), colonisation_neighbour = c(0.097, 0.026),
                        occ_D = c(0.211, 0.130))

lp_criteria <- function(sim, sm, cal_stats, observed_slopes, iso = FALSE) {
  t1 <- lp_targets
  dev1 <- abs(cal_stats[names(t1)] - t1)
  p1 <- all(dev1 <= 0.05)
  if (iso) p1 <- p1 && abs(cal_stats[["colonisation_isolated"]] - lp_iso_target) <= 0.02
  f <- sm[sm$model == "full", ]
  pt <- sm[sm$model == "partial", ]
  f <- f[match(lp_obs_full$disturbance, f$disturbance), ]
  pt <- pt[match(lp_obs_full$disturbance, pt$disturbance), ]
  band <- function(sim_v, obs, se) abs(sim_v - obs) <= 2 * se
  p3a <- all(band(f$didinium, lp_obs_full$didinium, lp_obs_full$didinium_se),
             band(f$resource, lp_obs_full$resource, lp_obs_full$resource_se),
             band(f$space, lp_obs_full$space, lp_obs_full$space_se))
  p3b <- all(band(f$explained, lp_obs_full$explained, lp_obs_full$explained_se),
             band(pt$explained, lp_obs_full$explained_partial, lp_obs_full$explained_partial_se))
  p4s <- do.call(rbind, lapply(lp_obs_p4$disturbance, function(l)
    lp_stats(sim[sim$disturbance == l, ])))
  p4 <- all(abs(p4s[, c("persistence", "colonisation_neighbour", "occ_D")] -
                  as.matrix(lp_obs_p4[, -1])) <= 0.05)
  p5 <- lp_p5(sim, observed_slopes)
  list(P1 = p1, P2 = liv_criteria(sm), P3a = p3a, P3b = p3b, P4 = p4,
       P5 = p5$consistent, p5_quantiles = p5$quantiles, p4_stats = p4s,
       deviation = sum(dev1), supported = p1 && all(liv_criteria(sm)) && p3a && p4)
}

# ---- calibration and prediction ----------------------------------------------------------

lp_pred_grid <- expand.grid(attack = c(0.05, 0.1, 0.2, 0.5), mortality = c(0.01, 0.03, 0.05, 0.1),
                            efficiency = c(0.02, 0.05, 0.1, 0.2))

lp_sets <- function(model) {
  extra <- switch(model, M1 = c(0.005, 0.01, 0.02, 0.05), M2 = NA, M3 = c(10, 30, 100, 300))
  g <- merge(lp_pred_grid, data.frame(extra = extra))
  g$model <- model
  g
}

lp_prey_grid <- subset(expand.grid(c_seed = c(1.1, 1.3, 1.6, 2), c_noseed = c(1, 1.1, 1.2, 1.3, 1.4),
                                   a_cp = c(0.6, 0.8, 1, 1.25, 1.5)), c_noseed <= c_seed)
lp_prey_targets <- c("occ_P_withD", "occ_P_noD", "occ_C_seed", "occ_C_noseed")

lp_calibrate <- function(sets, cores, n_rep = 20, stage = function(i) list(), iso = FALSE,
                         rank_by = NULL, seed0 = 30000) {
  jobs <- expand.grid(set = seq_len(nrow(sets)), rep = seq_len(n_rep))
  xy <- expand.grid(x = 1:10, y = 1:10)
  sims <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    i <- jobs$set[j]
    set.seed(seed0 + j)
    prey <- if ("c_seed" %in% names(sets)) unlist(sets[i, c("c_seed", "c_noseed", "a_cp")])
    par <- lp_parameters(unlist(sets[i, c("attack", "mortality", "efficiency")]),
                         sets$model[i], sets$extra[i], stage(i), prey)
    s <- tryCatch(lp_simulate(0, par), error = function(e) NULL)
    if (is.null(s)) return(NULL)
    s$replicate <- jobs$rep[j]
    s$disturbance <- factor("none", c("none", "intermediate", "high"))
    s$x <- xy$x[s$patch]
    s$y <- xy$y[s$patch]
    s$set <- i
    s
  }, mc.cores = cores)
  sims <- do.call(rbind, sims)
  st <- do.call(rbind, lapply(split(sims, sims$set), function(s) {
    v <- suppressWarnings(lp_stats(s))
    data.frame(set = s$set[1], t(v))
  }))
  t1 <- if (iso) c(lp_targets, colonisation_isolated = lp_iso_target) else lp_targets
  if (!is.null(rank_by)) t1 <- t1[rank_by]
  dev <- as.matrix(st[names(t1)]) - matrix(t1, nrow(st), length(t1), byrow = TRUE)
  st$deviation <- rowSums(abs(dev))
  st$deviation[!is.finite(st$deviation)] <- Inf
  cbind(sets[st$set, ], st)[order(st$deviation), ]
}

lp_predict <- function(par, cores, observed_slopes, cal_stats, mem, iso = FALSE, seed0 = 50000) {
  sim <- lp_landscapes(50, c(none = 0, intermediate = 15, high = 30), par, cores, seed0)
  simp <- do.call(rbind, parallel::mclapply(split(sim, sim$replicate), liv_landscapes, mem = mem,
                                            mc.cores = cores))
  sm <- liv_summary(simp)
  cal <- lp_stats(sim[sim$disturbance == "none", ])
  list(summary = sm, criteria = lp_criteria(sim, sm, cal, observed_slopes, iso),
       stats_none = cal, calibration_stats = cal_stats)
}

# steps A and B of the amendment for one model, from the predictor set `start` (one row with
# attack, mortality, efficiency, extra and model); `stage` (epsilon or v) applies to every set
lp_two_step <- function(model, start, cores, n_rep = 20, stage = list(), iso = FALSE) {
  pa <- cbind(start[rep(1, nrow(lp_prey_grid)), c("attack", "mortality", "efficiency", "extra",
                                                  "model")], lp_prey_grid, row.names = NULL)
  a <- lp_calibrate(pa, cores, n_rep, function(i) stage, iso, rank_by = lp_prey_targets,
                    seed0 = 70000)
  g <- lp_sets(model)
  pb <- cbind(g, a[rep(1, nrow(g)), c("c_seed", "c_noseed", "a_cp")], row.names = NULL)
  list(step_a = a, step_b = lp_calibrate(pb, cores, n_rep, function(i) stage, iso))
}

lp_par_row <- function(b, stage = list()) {
  lp_parameters(unlist(b[c("attack", "mortality", "efficiency")]), b$model, b$extra, stage,
                unlist(b[c("c_seed", "c_noseed", "a_cp")]))
}

# sum of absolute deviations over the eight targets of P1, the nine values of P3a and the six
# of P4, to choose the base model of stage 2
lp_total_deviation <- function(pr) {
  cr <- pr$criteria
  f <- pr$summary[pr$summary$model == "full", ]
  f <- f[match(lp_obs_full$disturbance, f$disturbance), ]
  d3 <- sum(abs(f$didinium - lp_obs_full$didinium), abs(f$resource - lp_obs_full$resource),
            abs(f$space - lp_obs_full$space))
  d4 <- sum(abs(cr$p4_stats[, c("persistence", "colonisation_neighbour", "occ_D")] -
                  as.matrix(lp_obs_p4[, -1])))
  cr$deviation + d3 + d4
}

lp_print <- function(name, pr) {
  cr <- pr$criteria
  cat("\n==", name, "\n")
  print(pr$summary, digits = 3)
  print(round(pr$stats_none, 3))
  print(round(cr$p4_stats, 3))
  print(round(cr$p5_quantiles, 2))
  cat("P1", cr$P1, " P2", cr$P2, " P3a", cr$P3a, " P3b", cr$P3b, " P4", cr$P4,
      " P5", cr$P5, " supported", cr$supported, "\n")
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  cores <- max(1, parallel::detectCores() - 2)
  mode <- Sys.getenv("MODE", "full")
  mem <- liv_mem()
  load("data/livingston2017.rda")
  observed_slopes <- lp_slopes(lp_candidates(livingston2017))
  print(round(observed_slopes, 2))
  # P0: the chain against the single run, Poisson immigration, set 1 of round 2
  p0_par <- liv_parameters(1)
  p0 <- rbind(single = lp_stats(lp_landscapes(50, c(none = 0), p0_par, cores, chain = FALSE)),
              chain = lp_stats(lp_landscapes(50, c(none = 0), p0_par, cores, 1000)))
  print(round(p0, 3))
  p0_pass <- all(abs(p0[1, ] - p0[2, ]) <= 0.02, na.rm = TRUE)
  cat("P0", p0_pass, "\n")
  if (mode == "p0") quit(save = "no")
  if (!p0_pass) stop("P0 failed: fix the chain before the calibration")
  if (mode == "stage4") {
    amended <- readRDS("data-raw/livingston_predictive_amended.rds")
    s2 <- amended$stage2
    tot <- vapply(s2$prediction, function(p) p[[1]]$total_deviation, numeric(1))
    vbase <- names(tot)[which.min(tot)]
    base_stage <- list(as.numeric(sub(".*=", "", vbase)))
    names(base_stage) <- sub("=.*", "", vbase)
    cat("stage", Sys.getenv("VARIANT", "4a"), "on", s2$base, vbase, "\n")
    start <- s2$calibration[[vbase]]$step_b[1, ]
    t0 <- Sys.time()
    variant <- Sys.getenv("VARIANT", "4a")
    if (variant == "4a") {
      kd <- c(10, 30, 100, 300)
      extra4 <- lapply(kd, function(k) list(K_d = k))
    } else {
      kd <- c(0.01, 0.03, 0.1, 0.3)
      extra4 <- lapply(kd, function(k) list(interference = k))
    }
    s4 <- lapply(extra4, function(x) lp_two_step(s2$base, start, cores,
                                                 stage = c(base_stage, x), iso = TRUE))
    names(s4) <- paste0(names(extra4[[1]]), "=", kd)
    dev4 <- vapply(s4, function(x) x$step_b$deviation[1], numeric(1))
    print(round(dev4, 3))
    for (k in names(s4)) {
      cat("\n", k, "step B best sets\n")
      print(head(s4[[k]]$step_b, 3), digits = 3)
    }
    ix <- which.min(dev4)
    st <- c(base_stage, extra4[[ix]])
    pred4 <- lapply(1:3, function(k) {
      b <- s4[[ix]]$step_b[k, ]
      pr <- lp_predict(lp_par_row(b, st), cores, observed_slopes, b, mem, TRUE)
      pr$total_deviation <- lp_total_deviation(pr)
      lp_print(paste(s2$base, vbase, names(s4)[ix], "set", k), pr)
      pr
    })
    cat("supported", pred4[[1]]$criteria$supported, " total deviation",
        round(pred4[[1]]$total_deviation, 3), "\n")
    cat("time", format(Sys.time() - t0), "\n")
    saveRDS(list(base = s2$base, stage2_variant = vbase, calibration = s4, prediction = pred4,
                 supported = pred4[[1]]$criteria$supported),
            paste0("data-raw/livingston_predictive_stage", variant, ".rds"), version = 2)
    quit(save = "no")
  }
  if (mode == "amended") {
    stage1 <- readRDS("data-raw/livingston_predictive.rds")
    t0 <- Sys.time()
    run_pred <- function(cal, stage = list(), iso = FALSE, label = "") {
      lapply(1:3, function(k) {
        b <- cal$step_b[k, ]
        pr <- lp_predict(lp_par_row(b, stage), cores, observed_slopes, b, mem, iso)
        pr$total_deviation <- lp_total_deviation(pr)
        lp_print(paste(label, "set", k), pr)
        pr
      })
    }
    cal <- lapply(c("M1", "M2", "M3"), function(m) lp_two_step(m, stage1$calibration[[m]][1, ],
                                                               cores))
    names(cal) <- c("M1", "M2", "M3")
    for (m in names(cal)) {
      cat("\n", m, "step A best prey\n")
      print(head(cal[[m]]$step_a, 3), digits = 3)
      cat("\n", m, "step B best sets\n")
      print(head(cal[[m]]$step_b, 3), digits = 3)
    }
    pred <- lapply(names(cal), function(m) run_pred(cal[[m]], label = m))
    names(pred) <- names(cal)
    supported <- vapply(pred, function(p) p[[1]]$criteria$supported, logical(1))
    total <- vapply(pred, function(p) p[[1]]$total_deviation, numeric(1))
    print(supported)
    print(round(total, 3))
    out <- list(observed_slopes = observed_slopes, p0 = p0, amended_calibration = cal,
                amended_prediction = pred, amended_supported = supported, total_deviation = total)
    if (!supported[["M2"]] && !supported[["M3"]]) {
      base <- if (total[["M2"]] <= total[["M3"]]) "M2" else "M3"
      cat("\nstage 2 on", base, "\n")
      start <- cal[[base]]$step_b[1, ]
      variants <- c(lapply(c(0.01, 0.03, 0.1), function(e) list(epsilon = e)),
                    lapply(c(0.05, 0.1, 0.2, 0.5), function(v) list(v = v)))
      s2 <- lapply(variants, function(st) lp_two_step(base, start, cores, stage = st, iso = TRUE))
      vname <- vapply(variants, function(st) paste0(names(st), "=", st[[1]]), character(1))
      names(s2) <- vname
      best <- vapply(split(seq_along(s2), substr(vname, 1, 1)), function(ix)
        ix[which.min(vapply(s2[ix], function(x) x$step_b$deviation[1], numeric(1)))], integer(1))
      s2_pred <- lapply(best, function(ix) run_pred(s2[[ix]], variants[[ix]], TRUE,
                                                    paste(base, vname[ix])))
      names(s2_pred) <- vname[best]
      for (ix in best) {
        cat("\n", vname[ix], "deviation of the best set of each value\n")
        print(vapply(s2[substr(vname, 1, 1) == substr(vname[ix], 1, 1)],
                     function(x) x$step_b$deviation[1], numeric(1)), digits = 3)
      }
      out$stage2 <- list(base = base, calibration = s2,
                         prediction = s2_pred,
                         supported = vapply(s2_pred, function(p) p[[1]]$criteria$supported,
                                            logical(1)))
      print(out$stage2$supported)
    }
    cat("time", format(Sys.time() - t0), "\n")
    saveRDS(out, "data-raw/livingston_predictive_amended.rds", version = 2)
    quit(save = "no")
  }
  n_cal <- if (mode == "pilot") 2 else 20
  sets <- if (mode == "pilot") lapply(c("M1", "M2", "M3"), function(m) lp_sets(m)[1:4, ]) else
    lapply(c("M1", "M2", "M3"), lp_sets)
  t0 <- Sys.time()
  cal <- lapply(sets, lp_calibrate, cores = cores, n_rep = n_cal)
  names(cal) <- c("M1", "M2", "M3")
  cat("calibration time", format(Sys.time() - t0), "\n")
  if (mode == "pilot") {
    print(lapply(cal, head, 2))
    quit(save = "no")
  }
  for (m in names(cal)) {
    cat("\n", m, "best sets\n")
    print(head(cal[[m]], 3), digits = 3)
  }
  pred <- lapply(names(cal), function(m) lapply(1:3, function(k) {
    b <- cal[[m]][k, ]
    par <- lp_parameters(unlist(b[c("attack", "mortality", "efficiency")]), m, b$extra)
    pr <- lp_predict(par, cores, observed_slopes, b, mem)
    lp_print(paste(m, "set", k), pr)
    pr
  }))
  names(pred) <- names(cal)
  supported <- vapply(pred, function(p) p[[1]]$criteria$supported, logical(1))
  print(supported)
  out <- list(observed_slopes = observed_slopes, p0 = p0, calibration = cal, prediction = pred,
              supported = supported)
  saveRDS(out, "data-raw/livingston_predictive.rds", version = 2)
  cat("elapsed", format(Sys.time() - started), "\n")
}
