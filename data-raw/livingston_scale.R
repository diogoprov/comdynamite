# Test of the scale of the counts and of dispersal in the replication of Livingston et al.
# (2017). Run from the root of the package:
#   Rscript data-raw/livingston_scale.R
# Needs vegan, spdep and adespatial (data-raw only) and the installed comdynamite.
#
# Background. In the predictive test (data-raw/livingston_predictive.R, roadmap 2zi) and the
# test with fresh resources and cysts (data-raw/livingston_disturbance.R, 2zk), no mechanism
# reproduced the variation partitioning: every model that matched the occupancies without
# disturbance gave Didinium a unique fraction of 0.4-0.5 (observed 0.289), which fell by 25-30%
# with disturbance (observed 75%), and a resource fraction of 0.005-0.02 (observed 0.044-0.088).
# An audit of the pipeline (2026-12-01) found that the partition is faithful: on the data of
# the package, liv_landscapes() reproduces the fractions archived by the authors within 6e-15.
# It found instead three differences of scale between the model and the experiment (Methods of
# Livingston et al. 2017):
#   (a) a count is the number of individuals in a 100 uL sample of a 12 mL dish, 1/120 of the
#       dish, whereas the model uses the abundance of the whole patch (K about 150) as the count;
#   (b) dispersal moved 3 uL to each neighbour, about 0.001 of the dish per week for the three
#       species, whereas the model moves 0.1 of the prey and 0.01-0.1 of Didinium, so that a
#       patch refills to K within the week;
#   (c) the counts of Paramecium without Didinium vary much more in the experiment (quartiles of
#       the non-zero counts 22, 40, 72 in weeks 4-6 without disturbance) than in the model (131,
#       141, 152), and Colpidium is released in unseeded patches once Paramecium is eaten
#       (occupancy of Colpidium 0.57 with Didinium and 0.36 without in the model; 0.395 and 0.381
#       observed).
# Exploratory counterfactuals of the audit (not a test): with the simulated maps of Didinium
# and seed and both prey drawn from the observed counts, the Didinium fraction was 0.21, 0.14
# and 0.08 and the resource fraction 0.04, 0.08 and 0.04; Poisson noise on the present counts
# changed nothing. An uncalibrated rescaled model made the Didinium fraction fall by 55-80%
# with disturbance, but overshot the space fraction and the colonisation of neighbours.
#
# Design, fixed before running (2026-12-01).
#
# Common: the landscape and schedule of livingston_disturbance.R (10 x 10 grid without torus,
# one step a day, disturbance on the first day of weeks 3-6, dispersal on the second day of each
# week, Didinium introduced in one third of the patches at week 2, single run per landscape,
# immigration = "multinomial", weekly renewal of 10% of the medium as in model B there; no
# fresh-resource boom and no cysts, since neither helped in 2zk).
# Model S (scale):
#   - the state is the number of individuals in a 12 mL dish. The carrying capacity of the prey
#     is set on the scale of a count, k (individuals per 100 uL without competitor), so that
#     K per dish = 120 k: the competition coefficients and the attack rates of the reference
#     model are divided by f = 120 k / 150. k 40, 60 or 90;
#   - dishes differ in quality: in each dish (and each new dish after a disturbance) the
#     carrying capacity of both prey is multiplied by a lognormal factor of mean 1 and log sd
#     sigma, through r = 1 + m (r - 1) for the Beverton-Holt growth of each prey. sigma 0, 0.4,
#     0.8 or 1.2;
#   - dispersal is fixed by the protocol at 0.001 per week for the three species (rows of the
#     rook matrix normalised, as before, so edge dishes send the same total; no free parameter);
#   - the prey are inoculated at 600 individuals per dish (5 per 100 uL); Didinium is introduced
#     with I_D individuals, 1 or 20 (the paper does not give the number);
#   - the counts of prey are Binomial(N, 1/120) samples of the dish;
#   - presence of Didinium is scored in two variants, calibrated and tested separately, since the
#     source does not say whether it came from the sample only: S_sample, at least one
#     individual in the Binomial(N_D, 1/120) sample; S_dish, at least one individual in the dish.
#   Colpidium in unseeded patches is not forced to be a sink: c_noseed stays free (0.8 to 1.4),
#   since a sink (c_noseed <= 1) gave an unseeded occupancy of 0.04 in the audit (observed
#   0.260); its release by the predator is constrained by two new targets instead.
#
# Calibration, in two steps on the landscapes without disturbance (20 landscapes per set;
# transitions over weeks 3-6, Moran's I, occupancies and quartiles over weeks 4-6):
#   step A: prey grid c_seed 1.1, 1.3, 1.6, 2; c_noseed 0.8, 0.9, 1, 1.1, 1.2, 1.4 at or below
#     c_seed; a_cp 0.6, 1, 1.5; k 40, 60, 90; sigma 0, 0.4, 0.8, 1.2 (756 sets), with a reference
#     predator (attack 0.1, mortality 0.03, efficiency 0.1, I_D 1), ranked by the prey targets:
#     occupancy of Paramecium with and without Didinium (0.391, 0.992), of Colpidium seeded and
#     unseeded (0.511, 0.260) and with and without Didinium (0.395, 0.381), and the quartiles of
#     the non-zero counts of Paramecium without Didinium (22, 40, 72) as relative deviations
#     |sim / obs - 1|; the best prey is frozen;
#   step B: attack (on the scale of a count) 0.05, 0.1, 0.2, 0.5; mortality 0.01, 0.03, 0.05,
#     0.1; efficiency 0.02, 0.05, 0.1, 0.2; I_D 1 or 20 (128 sets), ranked by the total deviation
#     from the eight targets of the predictive test, the two Colpidium targets and the three
#     quartiles. The best set is used; the second and third are run as sensitivity.
#
# Technical check, before the calibration:
#   T0 with volume 1, k 150, sigma 0, the dispersal of 2zk (prey 0.1, Didinium 0.03), I_D 1 and
#      presence in the dish, model S reproduces the statistics of ld_simulate() (model B of 2zk)
#      with the same parameters within 0.02 (50 landscapes each).
#      Correction before the calibration: the first run of T0 used different seeds for the two
#      models and failed by Monte Carlo noise (Moran's I 0.181 against 0.160, the other
#      statistics within 0.014). At this setting the two models make the same random draws in
#      the same order, so T0 now uses the same seeds and should agree exactly.
#
# Criteria, fixed before running (50 landscapes per level, weeks 4-6, best set frozen), the same
# as in 2zk for comparison:
#   P1s calibration: the ten occupancy and transition targets within 0.05 and the three quartiles
#      within 25% of the observed values.
#   D1 unique fraction of Didinium within the observed mean +/- 2 SE in each level (0.289 +/-
#      0.027, 0.135 +/- 0.023, 0.074 +/- 0.019) and decreasing.
#   D2 persistence (0.904, 0.759), colonisation of patches with an occupied neighbour (0.097,
#      0.026) and occupancy (0.211, 0.130) of Didinium under intermediate and high disturbance
#      within 0.05.
#   D3 resource and space fractions within +/- 2 SE in each level (none 0.044 +/- 0.024 and
#      0.099 +/- 0.022; intermediate 0.088 +/- 0.023 and 0.064 +/- 0.029; high 0.056 +/- 0.022
#      and 0.120 +/- 0.034).
#   Reported, not required: C1-C3, the total explained, the P5 slopes, and D4, the prey without
#   Didinium under disturbance: occupancy of Paramecium (0.953, 0.883) within 0.05 and share of
#   empty Didinium-free patches (0.034, 0.082) within 0.03. The audit noted that the SE bands
#   treat the seven landscape-weeks of a level as independent and are therefore narrow; they are
#   kept unchanged for comparison with 2zi and 2zk.
#
# Decision rule, fixed before running:
#   - the scale hypothesis is supported if a variant passes P1s and D1; the replication is
#     complete if it also passes D2 and D3;
#   - if a variant passes D1 but not P1s, the support is partial: the partition is reproduced only
#     by a dynamics that misses the calibration;
#   - if no variant passes D1, the hypothesis is rejected; with partial or no support the
#     replication of Livingston et al. (2017) is closed as partial (C1-C3 qualitative, partition
#     not reproduced quantitatively);
#   - if both variants pass, both are reported and the scoring of presence stays open.
#
# Registered expectations: from the uncalibrated probe of the audit, the Didinium fraction falls
# more steeply with disturbance than in 2zk, so the decrease in D1 is likely; the space fraction
# and the colonisation of neighbours may overshoot, which puts P1s and D3 at risk; sigma is
# expected near 0.8-1.2 to reach the observed quartiles, and S_sample to have a lower occupancy of
# Didinium than S_dish for the same parameters.
#
# Results (2026-12-01; T0 passed after the declared correction; calibration and predictions
# 8.7 min; data-raw/livingston_scale.rds). No variant passes P1s, D1, D2 or D3, with the best
# set or with the second and third, so by the registered rule the scale hypothesis is rejected
# and the replication of Livingston et al. (2017) is closed as partial.
# Best prey in both variants: c_seed 2, c_noseed 1.4, k 60, sigma 0.4 (a_cp 1.5 in S_sample, 1
# in S_dish). Best predator: S_sample attack 0.2, mortality 0.01, efficiency 0.1, I_D 20
# (deviation 0.84); S_dish attack 0.5, mortality 0.1, efficiency 0.1, I_D 20 (0.90).
#   P1s: the quartiles of Paramecium now match (21-24, 43-45, 63-66; observed 22, 40, 72) and
#      so do the occupancies of Colpidium with and without Didinium (S_sample 0.39 and 0.45), but
#      Paramecium without Didinium occupies 0.80-0.84 of the patches (observed 0.992) and in
#      S_sample the colonisation of neighbours is 0.10-0.12 (observed 0.064).
#   D1: the unique fraction of Didinium now falls by 75-80% with disturbance, as observed, but it
#      is too low at every level (none, intermediate, high; observed 0.289, 0.135, 0.074):
#      S_sample 0.124, 0.067, 0.029; S_dish 0.099, 0.046, 0.022. The second and third sets give
#      0.06-0.13 without disturbance.
#   D2: Didinium persists less under disturbance than observed (0.77-0.79 and 0.63-0.66;
#      observed 0.904 and 0.759).
#   D3: the resource fraction is now of the observed order (S_sample 0.060, 0.031, 0.020;
#      observed 0.044, 0.088, 0.056), within the band without and under high disturbance and
#      below it under intermediate disturbance; the space fraction is 0.22-0.31 at every level
#      (observed 0.064-0.120), and the total explained is 0.36, 0.30, 0.29 (observed 0.47,
#      0.41, 0.30).
#   D4: Didinium-free patches stay empty far more often under disturbance (0.15 and 0.33;
#      observed 0.034 and 0.082), and Paramecium occupies 0.68-0.70 and 0.53-0.55 of them
#      (observed 0.953 and 0.883).
#   Reported: in S_sample, detection by the sample makes isolated colonisation 0.05-0.06
#   (observed 0.028), which no model without sampling produced. C1 fails (space exceeds the
#   Didinium fraction).
# Expectations: the decrease in D1 came, as expected, and the space fraction overshot, as feared;
# P1s failed on the occupancy of Paramecium rather than on colonisation. Interpretation (not a
# criterion): the scale of the counts accounts for the relative fall of the Didinium fraction and
# for the resource fraction, but dispersal fixed at 0.001 per week leaves emptied and never
# colonised dishes empty for weeks, which builds spatial structure in the prey that the experiment
# did not have; the recolonisation in the experiment seems faster than 3 uL transfers and the
# growth rates of the model allow. With one dispersal for both, the model cannot make the prey
# fill the landscape and keep the predator's effect at the observed level.

options(comdynamite.cite = FALSE)
source("data-raw/livingston_disturbance.R")  # ld_*(), lp_*() and liv_*(); main blocks guarded

ls_volume <- 120  # 12 mL dish / 100 uL sample

# ---- model ---------------------------------------------------------------------------------

# parameters of one set: prey (c_seed, c_noseed, a_cp, k, sigma), predator (attack, mortality,
# efficiency, intro) and the variant of presence; volume = 1 and the old dispersal for T0
ls_parameters <- function(b, presence = c("sample", "dish"), volume = ls_volume,
                          dispersal = c(prey = 0.001, pred = 0.001)) {
  presence <- match.arg(presence)
  par <- liv_parameters(1)
  par$r_seed["C"] <- b$c_seed
  par$r_noseed["C"] <- b$c_noseed
  par$alpha["C", "P"] <- b$a_cp / 150
  f <- volume * b$k / 150
  par$alpha <- par$alpha / f
  par$attack <- c(P = b$attack, C = par$attack[["C"]]) / f
  par$mortality <- b$mortality
  par$efficiency <- b$efficiency
  par$disp_prey <- dispersal[["prey"]]
  par$disp_pred <- dispersal[["pred"]]
  par$start <- 5 * volume
  par$intro <- b$intro
  par$sigma <- b$sigma
  par$volume <- volume
  par$presence <- presence
  par
}

# one landscape: as ld_simulate() with renewal and multinomial immigration, plus dish quality,
# the introduction of I_D Didinium and the sample of 1/volume of the dish
ls_simulate <- function(n_dist, par, side = 10) {
  n <- side^2
  sp <- c("P", "C", "D")
  seeded <- sample(rep(c(TRUE, FALSE), length.out = n))
  r0 <- t(sapply(seeded, function(s) if (s) par$r_seed else par$r_noseed))
  colnames(r0) <- sp
  loss <- ld_loss
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["D", "P"] <- par$attack["P"]
  a["D", "C"] <- par$attack["C"]
  troph <- comdynamite::trophic_control(a, handling = par$handling, efficiency = par$efficiency,
                                        mortality = par$mortality - log(1 - loss))
  disp <- liv_rook(side)
  dist <- matrix(0, n, 28)
  for (w in seq(1, 28, 7)) dist[sample(n, n_dist), w] <- 1
  # quality of each dish, redrawn for a new dish the day after its disturbance
  draw <- function(k) if (par$sigma > 0) exp(par$sigma * stats::rnorm(k) - par$sigma^2 / 2) else
    rep(1, k)
  q <- matrix(0, n, 42)
  q[, 1] <- draw(n)
  for (d in 2:42) {
    q[, d] <- q[, d - 1]
    new <- if (d > 15) which(dist[, d - 15] == 1) else integer(0)
    if (length(new)) q[new, d] <- draw(length(new))
  }
  rfun <- function(offset) function(step) {
    r <- r0
    r[, c("P", "C")] <- (1 + q[, offset + step] * (r0[, c("P", "C")] - 1)) * (1 - loss)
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
                             trophic = troph, immigration = "multinomial")
  }
  start <- matrix(0, n, 3, dimnames = list(NULL, sp))
  who <- sample(rep(1:3, length.out = n))
  start[who == 1, "P"] <- par$start
  start[who == 2, "C"] <- par$start
  first <- run(start, 14, 0, 8, 0)
  init <- first$abundance
  init[sample(n, round(n / 3)), "D"] <- par$intro
  second <- run(init, 28, dist, seq(2, 28, 7), 14)
  sample_of <- function(v) {
    v <- round(v)
    if (par$volume == 1) v else stats::rbinom(length(v), v, 1 / par$volume)
  }
  wk <- function(x, i, week) {
    h <- x$history
    seen <- if (par$presence == "dish") h[, "D", i] > 0 else sample_of(h[, "D", i]) > 0
    data.frame(patch = seq_len(n), week = week, seeded = seeded,
               didinium = if (week == 2) NA else seen,
               paramecium = sample_of(h[, "P", i]), colpidium = sample_of(h[, "C", i]))
  }
  rbind(wk(first, 2, 2), do.call(rbind, lapply(1:4, function(i) wk(second, i, i + 2))))
}

# ---- statistics, targets and calibration ---------------------------------------------------

ls_extra <- function(x) {
  l <- x[x$week >= 4 & !is.na(x$didinium), ]
  p <- l$paramecium[l$paramecium > 0 & !l$didinium]
  q <- if (length(p)) stats::quantile(p, c(0.25, 0.5, 0.75), names = FALSE) else rep(NA, 3)
  c(occ_C_withD = mean(l$colpidium[l$didinium] > 0),
    occ_C_noD = mean(l$colpidium[!l$didinium] > 0),
    P_q25 = q[1], P_q50 = q[2], P_q75 = q[3])
}
ls_stats <- function(x) c(lp_stats(x), ls_extra(x))

ls_targets <- c(lp_targets, occ_C_withD = 0.395, occ_C_noD = 0.381)
ls_quartiles <- c(P_q25 = 22, P_q50 = 40, P_q75 = 72)
ls_prey_targets <- c("occ_P_withD", "occ_P_noD", "occ_C_seed", "occ_C_noseed", "occ_C_withD",
                     "occ_C_noD")

ls_deviation <- function(st, occ) {
  d <- rowSums(abs(as.matrix(st[occ]) - matrix(ls_targets[occ], nrow(st), length(occ),
                                                 byrow = TRUE)))
  d + rowSums(abs(as.matrix(st[names(ls_quartiles)]) /
                    matrix(ls_quartiles, nrow(st), 3, byrow = TRUE) - 1))
}

ls_prey_grid <- subset(expand.grid(c_seed = c(1.1, 1.3, 1.6, 2),
                                   c_noseed = c(0.8, 0.9, 1, 1.1, 1.2, 1.4),
                                   a_cp = c(0.6, 1, 1.5), k = c(40, 60, 90),
                                   sigma = c(0, 0.4, 0.8, 1.2)), c_noseed <= c_seed)
ls_pred_grid <- expand.grid(attack = c(0.05, 0.1, 0.2, 0.5), mortality = c(0.01, 0.03, 0.05, 0.1),
                            efficiency = c(0.02, 0.05, 0.1, 0.2), intro = c(1, 20))

ls_calibrate <- function(sets, presence, cores, n_rep = 20, occ = names(ls_targets),
                         seed0 = 30000) {
  jobs <- expand.grid(set = seq_len(nrow(sets)), rep = seq_len(n_rep))
  xy <- expand.grid(x = 1:10, y = 1:10)
  sims <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    i <- jobs$set[j]
    set.seed(seed0 + j)
    s <- tryCatch(ls_simulate(0, ls_parameters(sets[i, ], presence)), error = function(e) NULL)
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
    data.frame(set = s$set[1], t(suppressWarnings(ls_stats(s))))))
  st$deviation <- ls_deviation(st, occ)
  st$deviation[!is.finite(st$deviation)] <- Inf
  out <- cbind(sets[st$set, ], st)
  out[order(out$deviation), ]
}

ls_two_step <- function(presence, cores, n_rep = 20, prey = ls_prey_grid, pred = ls_pred_grid) {
  ref <- data.frame(attack = 0.1, mortality = 0.03, efficiency = 0.1, intro = 1)
  a <- ls_calibrate(cbind(ref[rep(1, nrow(prey)), ], prey, row.names = NULL), presence, cores,
                    n_rep, occ = ls_prey_targets, seed0 = 70000)
  b <- cbind(pred, a[rep(1, nrow(pred)), c("c_seed", "c_noseed", "a_cp", "k", "sigma")],
             row.names = NULL)
  list(step_a = a, step_b = ls_calibrate(b, presence, cores, n_rep))
}

# ---- criteria and predictions --------------------------------------------------------------

ls_obs_d4 <- data.frame(disturbance = c("intermediate", "high"), occ_P_noD = c(0.953, 0.883),
                        empty_noD = c(0.034, 0.082))

ls_d4 <- function(sim) {
  v <- t(sapply(ls_obs_d4$disturbance, function(l) {
    d <- sim[sim$disturbance == l & sim$week >= 4 & !is.na(sim$didinium), ]
    c(occ_P_noD = mean(d$paramecium[!d$didinium] > 0),
      empty_noD = mean((d$paramecium + d$colpidium)[!d$didinium] == 0))
  }))
  list(values = v, pass = all(abs(v[, 1] - ls_obs_d4$occ_P_noD) <= 0.05,
                              abs(v[, 2] - ls_obs_d4$empty_noD) <= 0.03))
}

ls_predict <- function(par, cores, observed_slopes, mem, seed0 = 50000) {
  sim <- ld_landscapes(50, c(none = 0, intermediate = 15, high = 30), par, cores, seed0,
                       fun = ls_simulate)
  simp <- do.call(rbind, parallel::mclapply(split(sim, sim$replicate), liv_landscapes, mem = mem,
                                            mc.cores = cores))
  sm <- liv_summary(simp)
  cal <- ls_stats(sim[sim$disturbance == "none", ])
  cr <- ld_criteria(sim, sm, cal[names(lp_targets)], observed_slopes)
  cr$P1s <- all(abs(cal[names(ls_targets)] - ls_targets) <= 0.05) &&
    all(abs(cal[names(ls_quartiles)] / ls_quartiles - 1) <= 0.25)
  cr$D4 <- ls_d4(sim)
  list(summary = sm, stats_none = cal, criteria = cr)
}

ls_print <- function(name, pr) {
  cr <- pr$criteria
  cat("\n==", name, "\n")
  print(pr$summary, digits = 3)
  print(round(pr$stats_none, 3))
  print(round(cr$p4_stats, 3))
  print(round(cr$D4$values, 3))
  print(round(cr$p5_quantiles, 2))
  cat("P1s", cr$P1s, " D1", cr$D1, " D2", cr$D2, " D3", cr$D3, " | D4", cr$D4$pass, " C1-C3",
      cr$C, " P3b", cr$P3b, " P5", cr$P5, "\n")
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  cores <- max(1, parallel::detectCores() - 2)
  mode <- Sys.getenv("MODE", "full")
  mem <- liv_mem()
  load("data/livingston2017.rda")
  observed_slopes <- lp_slopes(lp_candidates(livingston2017))
  # T0: model S at the old scale against model B of 2zk
  b0 <- data.frame(attack = 0.1, mortality = 0.03, efficiency = 0.1, disp_pred = 0.03,
                   c_seed = 1.6, c_noseed = 1.4, a_cp = 0.8, k = 150, sigma = 0, intro = 1)
  t0_s <- ls_parameters(b0, "dish", volume = 1, dispersal = c(prey = 0.1, pred = 0.03))
  t0 <- rbind(ld = lp_stats(ld_landscapes(50, c(none = 0), ld_parameters(b0), cores)),
              ls = lp_stats(ld_landscapes(50, c(none = 0), t0_s, cores,
                                          fun = ls_simulate)))
  print(round(t0, 3))
  t0_pass <- all(abs(t0[1, ] - t0[2, ]) <= 0.02, na.rm = TRUE)
  cat("T0", t0_pass, "\n")
  if (mode == "t0") quit(save = "no")
  if (!t0_pass) stop("T0 failed")
  variants <- c("sample", "dish")
  n_cal <- if (mode == "pilot") 2 else 20
  t1 <- Sys.time()
  cal <- lapply(variants, function(v) {
    if (mode == "pilot") ls_two_step(v, cores, n_cal, ls_prey_grid[c(1, 200, 500), ],
                                      ls_pred_grid[1:4, ]) else ls_two_step(v, cores, n_cal)
  })
  names(cal) <- variants
  cat("calibration time", format(Sys.time() - t1), "\n")
  for (v in variants) {
    cat("\n", v, "step A best prey\n")
    print(head(cal[[v]]$step_a, 3), digits = 3)
    cat("\n", v, "step B best sets\n")
    print(head(cal[[v]]$step_b, 3), digits = 3)
  }
  if (mode == "pilot") quit(save = "no")
  pred <- lapply(variants, function(v) lapply(1:3, function(k) {
    pr <- ls_predict(ls_parameters(cal[[v]]$step_b[k, ], v), cores, observed_slopes, mem)
    ls_print(paste(v, "set", k), pr)
    pr
  }))
  names(pred) <- variants
  d <- t(sapply(pred, function(p) unlist(p[[1]]$criteria[c("P1s", "D1", "D2", "D3")])))
  print(d)
  saveRDS(list(observed_slopes = observed_slopes, t0 = t0, calibration = cal, prediction = pred,
               criteria = d), "data-raw/livingston_scale.rds", version = 2)
  cat("elapsed", format(Sys.time() - started), "\n")
}
