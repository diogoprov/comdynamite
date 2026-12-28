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
#
# Results (2026-12-01; T0 passed; calibration and predictions 1.9 h; data-raw/
# livingston_disturbance.rds). No model passes D1, D2 or D3, with the best set or with the
# second and third, so neither fresh resources nor cysts explain the response to disturbance.
# Best sets (step B): B attack 0.1, mortality 0.1, efficiency 0.2, dispersal 0.01 (deviation
# 0.33); R the same predator as the second set of B with A 1, tau 2 (0.24); K attack 0.5,
# mortality 0.05, efficiency 0.1, dispersal 0.03, K 10, s 0.99 (0.33); RK the same predator
# with A 0.5, tau 5, K 10, s 0.99 (0.23). P1 fails in every model.
#   D1: with the renewal of the medium, the unique fraction of Didinium now falls with
#      disturbance in every model, including B, but it starts too high and falls too little
#      (none, intermediate, high; observed 0.289, 0.135, 0.074): B 0.48, 0.43, 0.34; R 0.43,
#      0.43, 0.32; K 0.47, 0.44, 0.32; RK 0.51, 0.50, 0.41. The simulated fall is 25-30% of the
#      value without disturbance; the observed fall is 75%. Without disturbance the fraction is
#      already above the observed interval in every model, and the second and third sets give
#      the same picture (0.39-0.59 without disturbance).
#   D2: the simulated Didinium persists less under disturbance than the observed one (B 0.82
#      and 0.66; K 0.82 and 0.66; observed 0.904 and 0.759) and occupies fewer patches (0.13-
#      0.17 and 0.08-0.09; observed 0.211 and 0.130). Cysts did not raise its persistence, as
#      expected.
#   D3: the resource fraction stays at 0.005-0.02 in every model (observed 0.044-0.088); fresh
#      resources did not raise it. The space fraction is within the interval without
#      disturbance and above it under high disturbance in most sets.
#   Reported: C1-C3 pass in most sets. The cysts halve the colonisation of patches with an
#   occupied neighbour (0.03 against 0.08 in B; observed 0.064) and lower Moran's I. The slope
#   of colonisation on the Paramecium of the source patch is near zero in B and R and positive
#   with cysts (0.5-0.7); the slope on the receiving patch is positive in every model (observed
#   -0.22 and -0.17).
# Expectations: B fails D1, as expected; K does not pass D1, against the expectation, since the
# exploratory run of roadmap 2q was calibrated on all targets, and calibrated without
# disturbance the effect of the predator is too strong at the start; R lowers the unique
# fraction only without disturbance (0.43 against 0.48) and does not raise the resource
# fraction. The gap seems to lie less in the response to disturbance than in the strength of
# the predator in undisturbed landscapes: every model that matches the occupancies of the prey
# and of Didinium without disturbance gives Didinium a unique fraction of 0.4-0.5.
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): T0, calibration, summaries and every criterion equal to the saved results. Only
# the quantiles of P5 differ, because the bootstrap of lp_p5() has no seed (e.g. a median of
# 0.143 against 0.119); no verdict of P5 changed. The .rds was not replaced.
# On 2026-12-28 lp_p5() got a seed of its own; the saved quantiles are from before it, so the
# next run will differ from them in the same way, and the runs after that will not.

options(comdynamite.cite = FALSE)
source("data-raw/livingston_predictive.R")  # lp_*() and liv_*(); main blocks are guarded

# ---- model ---------------------------------------------------------------------------------

ld_loss <- 1 - 0.9^(1 / 7)  # daily share of the weekly renewal of 10% of the medium

# parameters of one set (one row of the grid): prey, predator and mechanism
ld_parameters <- function(b, renewal = TRUE, immigration = "multinomial") {
  par <- liv_parameters(1)
  if (!is.null(b$c_seed) && !is.na(b$c_seed)) {
    par$r_seed["C"] <- b$c_seed
    par$r_noseed["C"] <- b$c_noseed
    par$alpha["C", "P"] <- b$a_cp / 150
  }
  par$attack["P"] <- b$attack
  par$mortality <- b$mortality
  par$efficiency <- b$efficiency
  par$disp_pred <- b$disp_pred
  par$A <- if (is.null(b$A) || is.na(b$A)) 0 else b$A
  par$tau <- if (is.null(b$tau) || is.na(b$tau)) 1 else b$tau
  par$K <- if (is.null(b$K)) NA else b$K
  par$s <- if (is.null(b$s)) NA else b$s
  par$renewal <- renewal
  par$immigration <- immigration
  par
}

# one landscape: a single run of 14 days, Didinium added, then four weeks; returns the counts
# and presences at weeks 2-6 in the format of liv_simulate()
ld_simulate <- function(n_dist, par, side = 10) {
  n <- side^2
  sp <- c("P", "C", "D")
  seeded <- sample(rep(c(TRUE, FALSE), length.out = n))
  r0 <- t(sapply(seeded, function(s) if (s) par$r_seed else par$r_noseed))
  colnames(r0) <- sp
  loss <- if (par$renewal) ld_loss else 0
  r0[, c("P", "C")] <- r0[, c("P", "C")] * (1 - loss)
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["D", "P"] <- par$attack["P"]
  a["D", "C"] <- par$attack["C"]
  troph <- comdynamite::trophic_control(a, handling = par$handling, efficiency = par$efficiency,
                                        mortality = par$mortality - log(1 - loss))
  dorm <- if (!is.na(par$K)) {
    comdynamite::dormancy_control(c(P = 1, C = 1, D = 1), c(P = 1, C = 1, D = par$s * (1 - loss)),
                                  cue_half = c(P = NA, C = NA, D = par$K), bank_disturbance = 1)
  }
  disp <- liv_rook(side)
  # disturbance on the first day of weeks 3-6 (days 15, 22, 29, 36), drawn beforehand so that
  # the age of each dish is known: a dish disturbed at the end of day d is new on day d + 1
  dist <- matrix(0, n, 28)
  for (w in seq(1, 28, 7)) dist[sample(n, n_dist), w] <- 1
  age <- matrix(0, n, 42)
  age[, 1] <- 0
  for (d in 2:42) {
    age[, d] <- age[, d - 1] + 1
    if (d > 15) age[dist[, d - 15] == 1, d] <- 0
  }
  rfun <- function(offset) function(step) {
    m <- 1 + par$A * exp(-age[, offset + step] / par$tau)
    r <- r0
    r[, c("P", "C")] <- r0[, c("P", "C")] * m
    r
  }
  weekly <- function(steps, days) {
    m <- matrix(0, steps, 3)
    m[days, ] <- rep(c(par$disp_prey, par$disp_prey, par$disp_pred), each = length(days))
    m
  }
  run <- function(initial, steps, d, days, offset) {
    comdynamite::mc_dynamics(rfun(offset), par$alpha, dispersal = c(1, 1, 1), n_steps = steps,
                             seed_steps = numeric(0), disp_matrix = disp,
                             record_steps = seq(7, steps, 7), initial = initial, species = sp,
                             disturbance = d, dispersal_time = weekly(steps, days),
                             trophic = troph, dormancy = dorm, immigration = par$immigration)
  }
  start <- matrix(0, n, 3, dimnames = list(NULL, sp))
  who <- sample(rep(1:3, length.out = n))
  start[who == 1, "P"] <- par$start
  start[who == 2, "C"] <- par$start
  first <- run(start, 14, 0, 8, 0)
  init <- first$abundance
  init[sample(n, round(n / 3)), "D"] <- 1
  second <- run(init, 28, dist, seq(2, 28, 7), 14)
  # as in the experiment, cysts count as presence of Didinium
  wk <- function(x, i, week) {
    h <- x$history
    d <- h[, "D", i] + if (is.null(x$bank_history)) 0 else x$bank_history[, "D", i]
    data.frame(patch = seq_len(n), week = week, seeded = seeded,
               didinium = if (week == 2) NA else d > 0,
               paramecium = h[, "P", i], colpidium = h[, "C", i])
  }
  rbind(wk(first, 2, 2), do.call(rbind, lapply(1:4, function(i) wk(second, i, i + 2))))
}

ld_landscapes <- function(n_rep, levels, par, cores, seed0 = 0, fun = ld_simulate) {
  grid <- expand.grid(replicate = seq_len(n_rep), disturbance = names(levels),
                      stringsAsFactors = FALSE)
  xy <- expand.grid(x = 1:10, y = 1:10)
  out <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    set.seed(seed0 + i)
    s <- fun(levels[[grid$disturbance[i]]], par)
    s$replicate <- grid$replicate[i]
    s$disturbance <- grid$disturbance[i]
    s$x <- xy$x[s$patch]
    s$y <- xy$y[s$patch]
    s
  }, mc.cores = cores)
  out <- do.call(rbind, out)
  out$disturbance <- factor(out$disturbance, c("none", "intermediate", "high"))
  out
}

# ---- grids and calibration -----------------------------------------------------------------

ld_pred_grid <- expand.grid(attack = c(0.05, 0.1, 0.2, 0.5),
                            mortality = c(0.01, 0.03, 0.05, 0.1),
                            efficiency = c(0.02, 0.05, 0.1, 0.2), disp_pred = c(0.01, 0.03, 0.1))
ld_mech_grid <- function(model) {
  r <- expand.grid(A = c(0.5, 1, 2), tau = c(2, 5))
  k <- expand.grid(K = c(1, 10, 100), s = c(0.9, 0.99))
  switch(model, B = data.frame(A = NA, tau = NA, K = NA, s = NA),
         R = cbind(r, K = NA, s = NA), K = cbind(A = NA, tau = NA, k), RK = merge(r, k))
}
ld_mech_middle <- function(model) {
  switch(model, B = data.frame(A = NA, tau = NA, K = NA, s = NA),
         R = data.frame(A = 1, tau = 2, K = NA, s = NA),
         K = data.frame(A = NA, tau = NA, K = 10, s = 0.99),
         RK = data.frame(A = 1, tau = 2, K = 10, s = 0.99))
}

ld_calibrate <- function(sets, cores, n_rep = 20, rank_by = names(lp_targets), seed0 = 30000) {
  jobs <- expand.grid(set = seq_len(nrow(sets)), rep = seq_len(n_rep))
  xy <- expand.grid(x = 1:10, y = 1:10)
  sims <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    i <- jobs$set[j]
    set.seed(seed0 + j)
    s <- tryCatch(ld_simulate(0, ld_parameters(sets[i, ])), error = function(e) NULL)
    if (is.null(s)) return(NULL)
    s$replicate <- jobs$rep[j]
    s$disturbance <- factor("none", c("none", "intermediate", "high"))
    s$x <- xy$x[s$patch]
    s$y <- xy$y[s$patch]
    s$set <- i
    s
  }, mc.cores = cores)
  sims <- do.call(rbind, sims)
  st <- do.call(rbind, lapply(split(sims, sims$set), function(s)
    data.frame(set = s$set[1], t(suppressWarnings(lp_stats(s))))))
  t1 <- lp_targets[rank_by]
  dev <- as.matrix(st[names(t1)]) - matrix(t1, nrow(st), length(t1), byrow = TRUE)
  st$deviation <- rowSums(abs(dev))
  st$deviation[!is.finite(st$deviation)] <- Inf
  out <- cbind(sets[st$set, ], st)
  out[order(out$deviation), ]
}

# steps A and B for one model
ld_two_step <- function(model, cores, n_rep = 20, pred = NULL, mech = NULL) {
  ref <- data.frame(attack = 0.1, mortality = 0.03, efficiency = 0.1, disp_pred = 0.03)
  pa <- cbind(ref[rep(1, nrow(lp_prey_grid)), ], ld_mech_middle(model)[rep(1, nrow(lp_prey_grid)), ],
              lp_prey_grid, model = model, row.names = NULL)
  a <- ld_calibrate(pa, cores, n_rep, rank_by = lp_prey_targets, seed0 = 70000)
  if (is.null(pred)) pred <- ld_pred_grid
  if (is.null(mech)) mech <- ld_mech_grid(model)
  g <- merge(pred, mech)
  pb <- cbind(g, a[rep(1, nrow(g)), c("c_seed", "c_noseed", "a_cp")], model = model,
              row.names = NULL)
  list(step_a = a, step_b = ld_calibrate(pb, cores, n_rep))
}

# ---- criteria ------------------------------------------------------------------------------

ld_criteria <- function(sim, sm, cal_stats, observed_slopes) {
  f <- sm[sm$model == "full", ]
  f <- f[match(lp_obs_full$disturbance, f$disturbance), ]
  pt <- sm[sm$model == "partial", ]
  pt <- pt[match(lp_obs_full$disturbance, pt$disturbance), ]
  band <- function(v, obs, se) abs(v - obs) <= 2 * se
  d1 <- all(band(f$didinium, lp_obs_full$didinium, lp_obs_full$didinium_se)) &&
    all(diff(f$didinium) < 0)
  p4s <- do.call(rbind, lapply(lp_obs_p4$disturbance, function(l)
    lp_stats(sim[sim$disturbance == l, ])))
  d2 <- all(abs(p4s[, c("persistence", "colonisation_neighbour", "occ_D")] -
                  as.matrix(lp_obs_p4[, -1])) <= 0.05)
  d3 <- all(band(f$resource, lp_obs_full$resource, lp_obs_full$resource_se),
            band(f$space, lp_obs_full$space, lp_obs_full$space_se))
  p1 <- all(abs(cal_stats[names(lp_targets)] - lp_targets) <= 0.05)
  p3b <- all(band(f$explained, lp_obs_full$explained, lp_obs_full$explained_se),
             band(pt$explained, lp_obs_full$explained_partial, lp_obs_full$explained_partial_se))
  p5 <- lp_p5(sim, observed_slopes)
  list(D1 = d1, D2 = d2, D3 = d3, P1 = p1, C = liv_criteria(sm), P3b = p3b,
       P5 = p5$consistent, p5_quantiles = p5$quantiles, p4_stats = p4s,
       didinium_fraction = f$didinium)
}

ld_predict <- function(par, cores, observed_slopes, mem, seed0 = 50000) {
  sim <- ld_landscapes(50, c(none = 0, intermediate = 15, high = 30), par, cores, seed0)
  simp <- do.call(rbind, parallel::mclapply(split(sim, sim$replicate), liv_landscapes, mem = mem,
                                            mc.cores = cores))
  sm <- liv_summary(simp)
  cal <- lp_stats(sim[sim$disturbance == "none", ])
  list(summary = sm, stats_none = cal, criteria = ld_criteria(sim, sm, cal, observed_slopes))
}

ld_print <- function(name, pr) {
  cr <- pr$criteria
  cat("\n==", name, "\n")
  print(pr$summary, digits = 3)
  print(round(pr$stats_none, 3))
  print(round(cr$p4_stats, 3))
  print(round(cr$p5_quantiles, 2))
  cat("D1", cr$D1, " D2", cr$D2, " D3", cr$D3, " | P1", cr$P1, " C1-C3", cr$C, " P3b", cr$P3b,
      " P5", cr$P5, "\n")
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  cores <- max(1, parallel::detectCores() - 2)
  mode <- Sys.getenv("MODE", "full")
  mem <- liv_mem()
  load("data/livingston2017.rda")
  observed_slopes <- lp_slopes(lp_candidates(livingston2017))
  # T0: this single run without the new features against liv_simulate()
  b0 <- data.frame(attack = 0.2, mortality = 0.05, efficiency = 0.1, disp_pred = 0.1)
  t0_par <- ld_parameters(b0, renewal = FALSE, immigration = "poisson")
  t0 <- rbind(liv = lp_stats(ld_landscapes(50, c(none = 0), liv_parameters(1), cores,
                                           fun = liv_simulate)),
              this = lp_stats(ld_landscapes(50, c(none = 0), t0_par, cores, 1000)))
  print(round(t0, 3))
  t0_pass <- all(abs(t0[1, ] - t0[2, ]) <= 0.02, na.rm = TRUE)
  cat("T0", t0_pass, "\n")
  if (mode == "t0") quit(save = "no")
  if (!t0_pass) stop("T0 failed")
  models <- c("B", "R", "K", "RK")
  n_cal <- if (mode == "pilot") 2 else 20
  t1 <- Sys.time()
  cal <- lapply(models, function(m) {
    if (mode == "pilot") ld_two_step(m, cores, n_cal, ld_pred_grid[1:4, ],
                                      ld_mech_grid(m)[1, , drop = FALSE]) else
      ld_two_step(m, cores, n_cal)
  })
  names(cal) <- models
  cat("calibration time", format(Sys.time() - t1), "\n")
  for (m in models) {
    cat("\n", m, "step A best prey\n")
    print(head(cal[[m]]$step_a, 2), digits = 3)
    cat("\n", m, "step B best sets\n")
    print(head(cal[[m]]$step_b, 3), digits = 3)
  }
  if (mode == "pilot") quit(save = "no")
  pred <- lapply(models, function(m) lapply(1:3, function(k) {
    pr <- ld_predict(ld_parameters(cal[[m]]$step_b[k, ]), cores, observed_slopes, mem)
    ld_print(paste(m, "set", k), pr)
    pr
  }))
  names(pred) <- models
  d <- t(sapply(pred, function(p) unlist(p[[1]]$criteria[c("D1", "D2", "D3")])))
  print(d)
  explains <- c(R = d["R", "D1"], K = d["K", "D1"], RK = d["RK", "D1"]) & !d["B", "D1"]
  print(explains)
  saveRDS(list(observed_slopes = observed_slopes, t0 = t0, calibration = cal, prediction = pred,
               criteria = d, explains = explains),
          "data-raw/livingston_disturbance.rds", version = 2)
  cat("elapsed", format(Sys.time() - started), "\n")
}
