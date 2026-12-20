# Validation of dormancy_control() with evolution_control(), phase 2 (criterion E3 of the
# article "Experimental functions and how they become stable"). All data are simulated.
#
# Background. Phase 1 (data-raw/validation_dormancy_evolution.R, V1-V6 pass) gave the bank of
# each population its own genetic mean, for one trait with a fixed genetic variance. Phase 2
# extends it to the other options of evolution_control() that phase 1 refused: a genetic
# variance that changes (`mutation_var`, with or without `variance_selection`), explicit loci
# (`loci`), several traits, and `immigrant_selection` (TRUE and "two_class"). With these,
# dormancy works with every option of evolution_control(), and criterion E3 of
# dormancy_control() is met except for refusals that are design decisions.
#
# Model (fixed with these criteria, 2026-12-20). The rule of phase 1 is kept: at the start of
# each step, active (N) and dormant (D) individuals pool, the split passes the pooled state to
# both parts without drift from the split, and only the active individuals are selected, drift,
# mutate and receive gene flow; the bank keeps its state until the next step. The pooled state,
# for each option, follows the rule the engine already uses to mix residents and immigrants in
# gene flow (mc_flow_merge() and the loci and several-trait equivalents), with the bank in the
# place of the immigrants:
#   - genetic variance that changes: the pooled variance is the mean of the variances of the two
#     parts weighted by their numbers, (N G + D Gb) / (N + D), without a term for the difference
#     between their means (as in gene flow; documented); the same for the linkage
#     disequilibrium with sexual variance dynamics;
#   - loci: the pooled allele frequency at each locus is the weighted mean (N p + D pb) / (N + D),
#     and the mean and variance follow from the frequencies, as elsewhere in the engine;
#   - several traits: the pooled mean vector is the weighted mean of the two vectors;
#   - immigrant_selection = TRUE: immigrants are selected before they join the active
#     individuals, as without a bank; the bank is not affected;
#   - immigrant_selection = "two_class": the bank counts as residents, so the share of
#     immigrants after pooling is q N / (N + D), with q the share among the active individuals,
#     and the mean of the immigrant class is unchanged.
# A population whose active individuals are lost but whose bank persists is founded again from
# its bank, with the bank's mean, variance, frequencies or mean vector, not those of the pool.
#
# Criteria, fixed and committed before implementing and running (2026-12-20):
#   P1. An empty bank changes nothing: with germination = 1, for each of `mutation_var` (with and
#       without `variance_selection`), `loci`, several traits (two axes, fixed G matrix),
#       `immigrant_selection = TRUE` and `immigrant_selection = "two_class"`, runs with dormancy
#       give identical() abundance, history and the elements of `evolution` that runs without
#       dormancy also return, with the same seed.
#   P2. Variance that changes, engine = recursion: in the deterministic design of V2 of phase 1
#       (two uncoupled sites, E = 60 and 42, g = 0.3, s = 0.9, no drift of the mean), with
#       `mutation_var` > 0 and a finite effective size, so that the variance changes, over 200
#       steps the genetic means and variances of the active individuals and of the bank follow a
#       recursion written apart in this script (pooling by the rule above, split, the Lande step
#       and variance_update() of the active, the bank unchanged) within 1e-10 (absolute).
#   P3. Several traits, engine = recursion: the same design with two traits (two niche axes) and
#       a fixed G matrix with a non-zero covariance: the mean vectors of the active individuals
#       and of the bank follow a recursion written apart within 1e-10 (absolute), over 200 steps.
#   P4. Loci: (a) in one step of a run with random draws (mc_state() and mc_step()), the allele
#       frequencies of active and bank after pooling equal the weighted mean of those before,
#       within 1e-12, in every population with both parts; (b) genetic memory: after an abrupt
#       change of the optimum, as in V3 of phase 1 with loci (20 loci, 20 replicate runs with
#       drift), the median number of steps until the lag of the pooled mean falls to half is
#       larger with a bank (g = 0.3, s = 0.9) than without one.
#   P5. Refounding and classes (unit tests): (a) a population left only with its bank comes back
#       with the bank's variance (mutation_var), frequencies (loci) and mean vector (several
#       traits), not those of the pool; (b) with "two_class", the share of immigrants after
#       pooling is q N / (N + D) within 1e-12 and the mean of the immigrant class is unchanged;
#       (c) with immigrant_selection = TRUE, the genetic mean of the bank is the same as in a run
#       with immigrant_selection = FALSE over one step from the same state.
#   P6. Package: the refusals of phase 1 are removed (tests that each combination now runs);
#       help pages of dormancy_control() and evolution_control(), NEWS, tests of P1, P2 (short),
#       P4 (a), P5, every new line covered by tests; the experimental article (E3) updated.
# Not covered: drift in the split between active and dormant; a between-means term in the
# pooled variance; the lottery (refused by design) and habitat selection with evolution
# (refused for evolution, with or without a bank).
# Everything is reported, failures included. Plumbing of the run code may be fixed while
# implementing without changing the numbers above; any change to a criterion is a new dated entry
# below the results.
#
# References: Hairston, N. G., Jr., & De Stasio, B. T., Jr. (1988). Rate of evolution slowed by
# a dormant propagule pool. Nature, 336, 239-242. doi:10.1038/336239a0
# Templeton, A. R., & Levin, D. A. (1979). Evolutionary consequences of seed pools. The American
# Naturalist, 114, 232-249. doi:10.1086/283471
#
# Run from the root of the package: Rscript data-raw/validation_dormancy_evolution_2.R
# The results are saved in data-raw/validation_dormancy_evolution_2.rds.

# ⚙️ Settings ----
# =================================================================================================
opt0 <- 50               # optimum of the species at the start (mean of the regional pool)
sigma <- 10              # niche breadth
r_max <- 20              # growth rate at the optimum
alpha_ii <- 0.01         # intraspecific competition
g_var <- 4               # genetic variance G at the start (and of the pool)
n0 <- 10                 # individuals at the start, all active
env_v2 <- c(60, 42)      # constant environments of the two uncoupled sites (V2 of phase 1)
n_v2 <- 200              # P2 and P3: steps
g_bank <- 0.3            # germination
s_bank <- 0.9            # survival in the bank
v_mut <- 0.02            # P2: mutational variance Vm per generation
ne_large <- 1e30         # P2: Ne / N of the design without drift of the mean (see stage 2)
ne_drift <- 1            # P2: Ne / N of the design in which drift also changes the variance
seed_p2 <- 40201         # P2: seed of the drift deviates of the mean, engine and recursion
sigma_b <- 8             # P3: niche breadth on the second axis
env_b <- c(45, 58)       # P3: environments of the two sites on the second axis
g_mv <- matrix(c(4, 1.5, 1.5, 3), 2)  # P3: fixed G matrix, with a covariance
n_loci <- 20             # P4: loci
mu_loci <- 1e-4          # P4 (b): mutation probability per allele and generation
n_rep <- 20              # P4 (b): replicate runs
n_burn <- 300            # P4 (b): steps at the first optimum (V3 of phase 1)
n_after <- 400           # P4 (b): steps after the change
env_new <- 60            # P4 (b): environment after the abrupt change
seed_p1 <- 40101         # P1: seed of the runs with random draws
seed_p4 <- 40401         # P4: seeds of the state of (a) and of the replicates of (b)
seed_p5 <- 40501         # P5: seeds of the states
tol_exact <- 1e-10       # P2, P3
tol_pool <- 1e-12        # P4 (a), P5 (b)

devtools::load_all(quiet = TRUE)
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("\u23f1\ufe0f", stamp(), "start\n")
sp <- "A"
traits <- data.frame(optimum = opt0, sigma = sigma, r_max = r_max, row.names = sp)
alpha <- matrix(alpha_ii, 1, 1, dimnames = list(sp, sp))
# "One site" is two sites without dispersal, each a system of one site (the package needs two)
initial <- matrix(n0, 2, 1, dimnames = list(NULL, sp))
deterministic <- trophic_control(attack = matrix(0, 1, 1, dimnames = list(sp, sp)),
                                 deterministic = TRUE, threshold = 1e-300)
bank_on <- dormancy_control(germination = g_bank, survival = s_bank)
# the state of the engine in the deterministic design, to be advanced with mc_step(): the
# history that simulate_metacommunity() records has the means and not the variances
# With `random`, the transitions are drawn (reproduction and the split): trophic_control(),
# which gives the deterministic transitions, refuses `variance_selection` and several traits.
state_det <- function(evolution, n_steps, bank = bank_on, random = FALSE) {
  mc_state(matrix(r_max, 2, 1), alpha, 0, n_steps = n_steps, seed_steps = numeric(0),
           initial = initial, species = sp, evolution = evolution, dormancy = bank,
           trophic = if (!random) deterministic)
}
# the first phases of mc_step(), up to the pooling of active and dormant individuals
step_to_pool <- function(st, step) {
  assign("step", step, envir = st)
  mc_step_seeds(st)
  mc_step_prune(st)
  invisible(st)
}

# 1. P1: an empty bank changes nothing ----
# =================================================================================================
# runs with random draws on a grid with dispersal, seeds, extirpation, drift and founders, as
# V1 of phase 1, for each option of evolution_control() that phase 1 refused
shared <- function(a, b) {
  c(abundance = identical(a$abundance, b$abundance), history = identical(a$history, b$history),
    evolution = identical(a$evolution, b$evolution[names(a$evolution)]))
}
set.seed(seed_p1)
land_p1 <- landscape_grid(side = 5)
traits_p1 <- species_traits(6)
traits_p1b <- species_traits(6)
alpha_p1 <- matrix(0.05, 6, 6)
env_p1 <- cbind(a = land_p1$env, b = rev(land_p1$env))
run_p1 <- function(evolution, bank, several = FALSE) {
  set.seed(seed_p1 + 1)
  simulate_metacommunity(land_p1, if (several) list(a = traits_p1, b = traits_p1b) else
    traits_p1, alpha = alpha_p1, n_steps = 150, extirpation = 0.02,
    record_steps = seq(10, 150, 10), env = if (several) env_p1, evolution = evolution,
    dormancy = bank)
}
# the optima of species_traits() lie between 0 and 100: 20 loci of effect 2.5 span them
options_p1 <- list(
  mutation_var = evolution_control(genetic_var = g_var, mutation_var = v_mut),
  variance_clonal = evolution_control(genetic_var = g_var, mutation_var = v_mut,
                                      variance_selection = TRUE),
  variance_sexual = evolution_control(genetic_var = g_var, mutation_var = v_mut,
                                      variance_selection = "sexual"),
  loci = evolution_control(loci = list(n = n_loci, effect = 2.5, mutation = 1e-3)),
  several_traits = evolution_control(genetic_var = g_mv),
  immigrant_selection = evolution_control(genetic_var = g_var, immigrant_selection = TRUE),
  two_class = evolution_control(genetic_var = g_var, immigrant_selection = "two_class"))
p1 <- lapply(names(options_p1), function(name) {
  several <- name == "several_traits"
  none <- run_p1(options_p1[[name]], NULL, several)
  bank <- run_p1(options_p1[[name]], dormancy_control(germination = 1, survival = s_bank),
                 several)
  # the elements that the bank adds to `evolution` are outside the comparison: all empty
  added <- setdiff(names(bank$evolution), names(none$evolution))
  list(identical = shared(none, bank), added = added,
       empty = all(bank$bank == 0) &&
         all(vapply(bank$evolution[added], function(x) all(is.na(x)), logical(1))),
       species_left = sum(colSums(none$abundance) > 0),
       populations = sum(none$abundance > 0))
})
names(p1) <- names(options_p1)
p1_table <- t(vapply(p1, function(x) {
  c(x$identical, bank_empty = x$empty, species_left = x$species_left,
    populations = x$populations)
}, numeric(6)))
res_p1 <- list(table = p1_table, added = lapply(p1, function(x) x$added),
               pass = all(p1_table[, 1:4] == 1) && all(p1_table[, "populations"] > 0))
cat("\u23f1\ufe0f", stamp(), "P1 done\n")

# 2. P2: a variance that changes, engine = recursion ----
# =================================================================================================
# The engine draws the drift of the mean from N(0, G / (Ne)) whenever `ne_ratio` is finite, and
# `mutation_var` needs a finite `ne_ratio`, so that "no drift of the mean" and "a finite
# effective size" cannot both hold literally with drift that matters. Two designs are run, and
# both must pass:
#   (i)  ne_ratio = `ne_large`, finite: the deviates of the mean are below rounding (no drift of
#        the mean), and so is the loss of variance to drift; the variance changes by mutation;
#   (ii) ne_ratio = `ne_drift`: the variance also loses 1 / (2 Ne) per generation, and the mean
#        drifts; the recursion takes the same standard normal deviates as the engine, drawn
#        from the same seed (one per population and step, the only draws of these runs), and
#        scales them itself.
# Beyond the criterion, `variance_selection` ("clonal" and "sexual", the latter with the
# linkage disequilibrium of active individuals and bank) is checked in the same way. The
# deterministic transitions come from trophic_control(), which refuses `variance_selection`,
# so these two runs draw reproduction and the split, with ne_ratio = `ne_large`, and the
# recursion takes the numbers N and D of each step from the engine in place of its own
# Beverton-Holt step: it then checks the means, variances and disequilibria given the numbers.
#
# The recursion, written apart from the engine, for the two sites at once (environments `e`):
#   pool:   T = N + D; zp, Gp, dp = (N x + D xb) / T for the mean, the variance and the
#           disequilibrium (those of the active individuals alone while the bank is empty)
#   split:  active g T, dormant s (1 - g) T, both with zp, Gp, dp
#   growth: r = r_max sqrt(sigma^2 / (sigma^2 + Gp)) exp(-(E - zp)^2 / (2 (sigma^2 + Gp)))
#           N' = r g T / (1 + alpha g T)   (Beverton-Holt)
#   Lande:  z' = zp + Gp / (Gp + sigma^2) (E - zp) + deviate sqrt(Gp / (nu N'))
#   variance, with keep = 1 - 1 / (2 nu N'):
#           none:   G' = Gp keep + Vm
#           clonal: G' = Gp keep + Vm - Gp^2 / (Gp + sigma^2)
#           sexual: genic = (Gp - dp) keep + Vm; d' = dp keep / 2 - Gp^2 / (2 (Gp + sigma^2)),
#                   between -genic and 0; G' = genic + d'
#   bank:   zb' = zp, Gb' = Gp, db' = dp
# A part without individuals has no state (NA) and does not count in the pool, which happens
# in the first steps of the runs with random transitions.
recursion_var <- function(e, k, nu, selection, deviates, numbers = NULL) {
  n <- rep(n0, 2)
  d <- c(0, 0)
  z <- rep(opt0, 2)
  gen <- rep(g_var, 2)
  dis <- c(0, 0)
  zb <- genb <- disb <- c(NA_real_, NA_real_)
  out <- array(NA_real_, c(k, 2, 8), list(NULL, NULL, c("n", "d", "z", "zb", "g", "gb", "ld",
                                                        "ldb")))
  for (t in seq_len(k)) {
    tot <- n + d
    # a part that is empty has no state and does not count
    both <- function(x, xb) ifelse(d > 0 & n > 0, (n * x + d * xb) / tot, ifelse(d > 0, xb, x))
    zp <- both(z, zb)
    gp <- both(gen, genb)
    dp <- both(dis, disb)
    act <- g_bank * tot
    d <- s_bank * (1 - g_bank) * tot
    width <- sigma^2 + gp
    n <- r_max * sqrt(sigma^2 / width) * exp(-(e - zp)^2 / (2 * width)) * act /
      (1 + alpha_ii * act)
    if (!is.null(numbers)) {
      # the numbers that the engine drew
      n <- numbers[t, , "n"]
      d <- numbers[t, , "d"]
    }
    z <- zp + gp / width * (e - zp) + deviates[t, ] * sqrt(gp / (nu * n))
    keep <- pmax(1 - 1 / (2 * nu * n), 0)
    if (selection == "sexual") {
      genic <- pmax((gp - dp) * keep + v_mut, 0)
      dis <- pmax(pmin(dp * keep / 2 - gp^2 / (2 * width), 0), -genic)
      gen <- genic + dis
    } else {
      gen <- pmax(gp * keep + v_mut - if (selection == "clonal") gp^2 / width else 0, 0)
    }
    gone <- n == 0
    z[gone] <- gen[gone] <- dis[gone] <- NA_real_
    zb <- ifelse(d > 0, zp, NA_real_)
    genb <- ifelse(d > 0, gp, NA_real_)
    disb <- ifelse(d > 0, dp, NA_real_)
    sexual <- selection == "sexual"
    out[t, , ] <- cbind(n, d, z, zb, gen, genb, if (sexual) dis else 0,
                        if (sexual) disb else 0)
  }
  out
}
# the engine, step by step, with the same seed as the deviates of the recursion
engine_var <- function(k, nu, selection, random) {
  st <- state_det(evolution_control(
    genetic_var = g_var, ne_ratio = nu, founder = FALSE, mutation_var = v_mut,
    variance_selection = if (selection == "none") FALSE else selection, env = env_v2,
    traits = traits), k, random = random)
  out <- array(NA_real_, c(k, 2, 8), list(NULL, NULL, c("n", "d", "z", "zb", "g", "gb", "ld",
                                                        "ldb")))
  set.seed(seed_p2)
  for (t in seq_len(k)) {
    mc_step(st, t)
    sexual <- selection == "sexual"
    out[t, , ] <- cbind(st$n[, 1], st$bank[, 1], st$z[, 1], st$bank_z[, 1], st$vg[, 1],
                        st$bank_vg[, 1], if (sexual) st$vd[, 1] else 0,
                        if (sexual) st$bank_vd[, 1] else 0)
  }
  list(series = out, output = mc_finish(st))
}
designs_p2 <- data.frame(design = c("i_no_drift_of_mean", "ii_drift", "extra_clonal",
                                    "extra_sexual"),
                         ne_ratio = c(ne_large, ne_drift, ne_large, ne_large),
                         selection = c("none", "none", "clonal", "sexual"),
                         random = c(FALSE, FALSE, TRUE, TRUE))
p2 <- lapply(seq_len(nrow(designs_p2)), function(i) {
  nu <- designs_p2$ne_ratio[i]
  selection <- designs_p2$selection[i]
  random <- designs_p2$random[i]
  eng <- engine_var(n_v2, nu, selection, random)
  set.seed(seed_p2)
  # with random transitions the deviates of the engine are others, and below rounding
  deviates <- matrix(stats::rnorm(2 * n_v2), n_v2, 2, byrow = TRUE)
  rec <- recursion_var(env_v2, n_v2, nu, selection, deviates,
                       numbers = if (random) eng$series[, , c("n", "d")])
  gap <- function(v) max(abs(eng$series[, , v] - rec[, , v]), na.rm = TRUE)
  ev_out <- eng$output$evolution
  list(diff = c(active_mean = gap("z"), bank_mean = gap("zb"), active_var = gap("g"),
                bank_var = gap("gb"), active_ld = gap("ld"), bank_ld = gap("ldb"),
                total_rel = max(abs((eng$series[, , "n"] + eng$series[, , "d"]) /
                                      (rec[, , "n"] + rec[, , "d"]) - 1))),
       # what the run covers: how far the variances move, how far apart active and bank are,
       # and the largest drift deviate of the mean
       range = c(var_first = unname(eng$series[1, 1, "g"]),
                 var_last = unname(eng$series[n_v2, 1, "g"]),
                 var_gap = max(abs(eng$series[, , "g"] - eng$series[, , "gb"]), na.rm = TRUE),
                 ld_last = unname(eng$series[n_v2, 1, "ld"]),
                 # (the deviates of the runs with random transitions are others)
                 mean_deviate = if (random) NA_real_ else
                   max(abs(deviates) * sqrt(rec[, , "gb"] / (nu * rec[, , "n"]))),
                 lag_last = unname(abs(env_v2[1] - eng$series[n_v2, 1, "z"]))),
       # parts without individuals have no state: the same ones in engine and recursion
       n_na = sum(is.na(eng$series)), na_match = identical(is.na(eng$series), is.na(rec)),
       # the output of the engine holds the state of the last step
       output = isTRUE(all.equal(unname(ev_out$bank_genetic_variance[, 1]),
                                 eng$series[n_v2, , "gb"], tolerance = 0)) &&
         isTRUE(all.equal(unname(ev_out$bank_genetic[, 1]), eng$series[n_v2, , "zb"],
                          tolerance = 0)) &&
         (selection != "sexual" ||
            isTRUE(all.equal(unname(ev_out$bank_linkage_disequilibrium[, 1]),
                             eng$series[n_v2, , "ldb"], tolerance = 0))))
})
names(p2) <- designs_p2$design
p2_diff <- vapply(p2, function(x) x$diff, numeric(7))
p2_range <- vapply(p2, function(x) x$range, numeric(6))
res_p2 <- list(designs = designs_p2, diff = p2_diff, range = p2_range,
               n_na = vapply(p2, function(x) x$n_na, numeric(1)),
               na_match = vapply(p2, function(x) x$na_match, logical(1)),
               output = vapply(p2, function(x) x$output, logical(1)),
               pass = all(p2_diff[1:6, ] < tol_exact) && all(is.finite(p2_diff)) &&
                 all(vapply(p2, function(x) x$output && x$na_match, logical(1))) &&
                 # the variance does change, and in (i) the mean does not drift
                 all(abs(p2_range["var_last", ] - p2_range["var_first", ]) > 0.1) &&
                 p2_range["mean_deviate", "i_no_drift_of_mean"] < tol_exact)
# the criterion is the first two designs; the other two are beyond it
res_p2$pass_criterion <- all(p2_diff[1:6, 1:2] < tol_exact) &&
  all(res_p2$output[1:2] & res_p2$na_match[1:2] & res_p2$n_na[1:2] == 0)
cat("\u23f1\ufe0f", stamp(), "P2 done\n")

# 3. P3: several traits, engine = recursion ----
# =================================================================================================
# The deterministic transitions of V2 come from trophic_control(), which refuses several
# traits. The run therefore draws reproduction and the split (no drift of the mean:
# ne_ratio = Inf, founder = FALSE), and the recursion takes the numbers N and D of each step
# from the engine in place of its own Beverton-Holt step: it checks the mean vectors given
# the numbers. This departs from "the same design" of the criterion (see the end of the file).
traits_mv <- list(a = traits,
                  b = data.frame(optimum = opt0, sigma = sigma_b, r_max = 1, row.names = sp))
env_mv <- cbind(a = env_v2, b = env_b)
evo_mv <- evolution_control(genetic_var = g_mv, ne_ratio = Inf, founder = FALSE)
set.seed(seed_p2 + 1)
sim_p3 <- simulate_metacommunity(landscape_implicit(n_sites = 2), traits_mv, alpha,
                                 dispersal = 0, n_steps = n_v2, env = env_mv,
                                 seed_steps = numeric(0), initial = initial,
                                 record_steps = seq_len(n_v2), evolution = evo_mv,
                                 dormancy = bank_on)
# The recursion for one site with environment `e` (one value per axis), written apart, given
# the numbers of active (`n_t`) and dormant (`d_t`) individuals at the end of each step:
#   pool:   zp = (N z + D zb) / (N + D), with the numbers of the end of the last step
#   split:  both parts take zp
#   Lande (1979): z' = zp + G (Omega + G)^-1 (E - zp), Omega = diag(sigma^2) (V_E = 0, no
#           plasticity)
#   bank:   zb' = zp
recursion_mv <- function(e, k, n_t, d_t) {
  response <- g_mv %*% solve(diag(c(sigma, sigma_b)^2) + g_mv)
  n <- n0
  d <- 0
  z <- c(opt0, opt0)
  zb <- c(NA_real_, NA_real_)
  out <- matrix(NA_real_, k, 4, dimnames = list(NULL, c("z1", "z2", "zb1", "zb2")))
  for (t in seq_len(k)) {
    zp <- if (d > 0) (n * z + d * zb) / (n + d) else z
    z <- zp + c(response %*% (e - zp))
    zb <- zp
    n <- n_t[t]
    d <- d_t[t]
    out[t, ] <- c(z, zb)
  }
  out
}
p3_site <- lapply(1:2, function(i) {
  n_t <- unname(sim_p3$history[i, 1, ])
  d_t <- unname(sim_p3$bank_history[i, 1, ])
  rec <- recursion_mv(env_mv[i, ], n_v2, n_t, d_t)
  z <- t(sim_p3$evolution$history[i, 1, , ])
  zb <- t(sim_p3$evolution$bank_history[i, 1, , ])
  list(diff = c(active_mean = max(abs(z - rec[, c("z1", "z2")])),
                bank_mean = max(abs(zb - rec[, c("zb1", "zb2")])),
                min_active = min(n_t), min_bank = min(d_t)),
       # the lag of the active mean on each axis at the first and last steps, and how far the
       # bank is from the active individuals at most
       lag = c(first = abs(env_mv[i, ] - z[1, ]), last = abs(env_mv[i, ] - z[n_v2, ])),
       bank_gap = max(abs(z - zb)), n_na = sum(is.na(z)) + sum(is.na(zb)))
})
p3_diff <- vapply(p3_site, function(x) x$diff, numeric(4))
colnames(p3_diff) <- paste0("site", 1:2)
res_p3 <- list(diff = p3_diff, lag = vapply(p3_site, function(x) x$lag, numeric(4)),
               bank_gap = vapply(p3_site, function(x) x$bank_gap, numeric(1)),
               n_na = sum(vapply(p3_site, function(x) x$n_na, numeric(1))),
               last = sim_p3$evolution[c("genetic", "bank_genetic")],
               pass = all(p3_diff[c("active_mean", "bank_mean"), ] < tol_exact) &&
                 all(is.finite(p3_diff)))
cat("\u23f1\ufe0f", stamp(), "P3 done\n")

# 4. P4: loci ----
# =================================================================================================
# (a) one step of a run with random draws: 20 sites of an implicit landscape with dispersal,
# three species, seeds in the first steps, drift and founders; standing variation at the loci
# (every allele at 0.5 in the pool, genetic mean 50, G = 10)
sp_s <- c("A", "B", "C")
traits_s <- data.frame(optimum = c(40, 50, 60), sigma = 15, r_max = 5, row.names = sp_s)
alpha_s <- matrix(0.02, 3, 3, dimnames = list(sp_s, sp_s))
set.seed(seed_p4)
land_s <- landscape_implicit(n_sites = 20, env_range = c(35, 65))
loci_s <- list(n = n_loci, effect = 1, mutation = 1e-3, origin = 30, frequency = 0.5)
# the state after `steps` steps with random draws on that landscape (or on `disp_matrix`)
state_random <- function(evolution, seed, steps = 30, env = land_s$env, disp_matrix = NULL) {
  evolution$env <- env
  evolution$traits <- traits_s
  set.seed(seed)
  st <- mc_state(matrix(1, length(env), 3), alpha_s, 0.05, n_steps = steps + 1,
                 disp_matrix = disp_matrix, species = sp_s, evolution = evolution,
                 dormancy = bank_on)
  for (step in seq_len(steps)) mc_step(st, step)
  st
}
st <- state_random(evolution_control(loci = loci_s), seed_p4 + 1)
step_to_pool(st, 31)
before <- list(n = st$n, bank = st$bank, p = st$lp[, st$alive, , drop = FALSE],
               pb = st$bank_lp[, st$alive, , drop = FALSE])
mc_step_dormancy(st)
both <- before$n > 0 & before$bank > 0
weighted <- (rep(before$n, n_loci) * before$p + rep(before$bank, n_loci) * before$pb) /
  rep(before$n + before$bank, n_loci)
after_p <- st$lp[, st$alive, , drop = FALSE]
after_pb <- st$bank_lp[, st$alive, , drop = FALSE]
act <- rep(both & st$n > 0, n_loci)
dor <- rep(both & st$bank > 0, n_loci)
p4a <- c(populations_both = sum(both), active_after = sum(both & st$n > 0),
         bank_after = sum(both & st$bank > 0),
         active_abs = max(abs(after_p[act] - weighted[act])),
         bank_abs = max(abs(after_pb[dor] - weighted[dor])),
         # how far apart the two parts were before pooling: the check is not empty
         parts_apart = max(abs(before$p - before$pb)[rep(both, n_loci)]),
         # mean and variance follow from the frequencies
         mean_abs = max(abs(st$z[, st$alive] - loci_mean(after_p, loci_s)), na.rm = TRUE),
         var_abs = max(abs(st$vg[, st$alive] - loci_variance(after_p, loci_s)), na.rm = TRUE),
         bank_mean_abs = max(abs(st$bank_z[, st$alive] - loci_mean(after_pb, loci_s)),
                             na.rm = TRUE))
# (b) genetic memory: the design of V3 of phase 1 (two uncoupled sites, 300 steps at the first
# optimum, then an abrupt change to `env_new`) with loci and random draws (drift, Ne = N).
# Every allele starts at 0.5, with the effect that gives G = `g_var` at the start and the
# origin that gives the mean `opt0`
effect_b <- sqrt(g_var / (2 * 0.25 * n_loci))
loci_b <- list(n = n_loci, effect = effect_b, mutation = mu_loci,
               origin = opt0 - n_loci * effect_b, frequency = 0.5)
env_time_p4 <- matrix(rep(c(opt0, env_new), c(n_burn, n_after)), 2, n_burn + n_after,
                      byrow = TRUE)
half_time <- function(bank, seed) {
  set.seed(seed)
  sim <- simulate_metacommunity(landscape_implicit(n_sites = 2), traits, alpha, dispersal = 0,
                                n_steps = n_burn + n_after, env_time = env_time_p4,
                                seed_steps = numeric(0), initial = initial,
                                record_steps = seq_len(n_burn + n_after),
                                evolution = evolution_control(loci = loci_b), dormancy = bank)
  n <- unname(sim$history[1, 1, ])
  z <- unname(sim$evolution$history[1, 1, ])
  pooled <- z
  if (!is.null(bank)) {
    d <- unname(sim$bank_history[1, 1, ])
    zb <- unname(sim$evolution$bank_history[1, 1, ])
    pooled <- ifelse(d > 0, (n * z + d * zb) / (n + d), z)
  }
  lag <- abs(env_new - pooled)
  after <- lag[n_burn + seq_len(n_after)]
  c(half = unname(which(after <= lag[n_burn] / 2)[1]), lag_at_change = lag[n_burn],
    lag_end = lag[n_burn + n_after], min_active = min(n))
}
p4b <- list(no_bank = t(vapply(seq_len(n_rep), function(i) half_time(NULL, seed_p4 + 100 + i),
                               numeric(4))),
            bank = t(vapply(seq_len(n_rep), function(i) half_time(bank_on, seed_p4 + 100 + i),
                            numeric(4))))
p4b_median <- vapply(p4b, function(x) stats::median(x[, "half"]), numeric(1))
res_p4 <- list(a = p4a, b = p4b, median_half = p4b_median,
               pass_a = p4a["populations_both"] > 0 && p4a["parts_apart"] > 0 &&
                 all(p4a[c("active_abs", "bank_abs", "mean_abs", "var_abs",
                           "bank_mean_abs")] < tol_pool),
               pass_b = isTRUE(p4b_median["bank"] > p4b_median["no_bank"]))
res_p4$pass <- unname(res_p4$pass_a && res_p4$pass_b)
cat("\u23f1\ufe0f", stamp(), "P4 done\n")

# 5. P5: refounding and classes (the unit tests, repeated here on the state of the engine) ----
# =================================================================================================
# (a) the active individuals of site 1 are removed after 20 steps, as extirpation does at the
# end of a step, and one more step is run
# mutation_var, design (i) of P2: the population comes back with the mean and the variance of
# its bank and one step of selection and mutation, not with those of the pool
st <- state_det(evolution_control(genetic_var = g_var, ne_ratio = ne_large, founder = FALSE,
                                  mutation_var = v_mut, env = env_v2, traits = traits), 21)
for (step in 1:20) mc_step(st, step)
st$n[1, 1] <- 0
st$z[1, 1] <- NA_real_
st$vg[1, 1] <- NA_real_
bank_was <- c(mean = st$bank_z[1, 1], var = st$bank_vg[1, 1])
mc_step(st, 21)
lande <- function(z, g) z + g / (g + sigma^2) * (env_v2[1] - z)
p5a_var <- c(bank_mean = unname(bank_was["mean"]), bank_var = unname(bank_was["var"]),
             active_after = unname(st$n[1, 1]), active_mean = st$z[1, 1], active_var = st$vg[1, 1],
             mean_from_bank = unname(lande(bank_was["mean"], bank_was["var"])),
             var_from_bank = unname(bank_was["var"]) + v_mut,
             mean_from_pool = lande(opt0, g_var), var_from_pool = g_var + v_mut,
             bank_mean_after = st$bank_z[1, 1], bank_var_after = st$bank_vg[1, 1])
pass_var <- p5a_var["active_after"] > 0 &&
  abs(p5a_var["active_mean"] - p5a_var["mean_from_bank"]) < tol_exact &&
  abs(p5a_var["active_var"] - p5a_var["var_from_bank"]) < tol_exact &&
  abs(p5a_var["bank_mean_after"] - p5a_var["bank_mean"]) < tol_exact &&
  abs(p5a_var["bank_var_after"] - p5a_var["bank_var"]) < tol_exact &&
  abs(p5a_var["active_mean"] - p5a_var["mean_from_pool"]) > 1 &&
  abs(p5a_var["active_var"] - p5a_var["var_from_pool"]) > 0.1
# several traits, the design of P3 (random transitions)
set.seed(seed_p5)
st <- state_det(evolution_control(genetic_var = g_mv, ne_ratio = Inf, founder = FALSE,
                                  env = env_mv, traits = traits_mv), 21, random = TRUE)
for (step in 1:20) mc_step(st, step)
st$n[1, 1] <- 0L
st$z[1, 1, ] <- NA_real_
bank_was <- st$bank_z[1, 1, ]
mc_step(st, 21)
lande_mv <- function(z) {
  z + c(g_mv %*% solve(diag(c(sigma, sigma_b)^2) + g_mv) %*% (env_mv[1, ] - z))
}
p5a_mv <- rbind(bank_mean = bank_was, active_mean = st$z[1, 1, ],
                mean_from_bank = lande_mv(bank_was), mean_from_pool = lande_mv(c(opt0, opt0)),
                bank_mean_after = st$bank_z[1, 1, ])
pass_mv <- st$n[1, 1] > 0 &&
  max(abs(p5a_mv["active_mean", ] - p5a_mv["mean_from_bank", ])) < tol_exact &&
  max(abs(p5a_mv["bank_mean_after", ] - p5a_mv["bank_mean", ])) < tol_exact &&
  max(abs(p5a_mv["active_mean", ] - p5a_mv["mean_from_pool", ])) > 1
# loci, the state of P4 (a): the active individuals of every population with a bank are
# removed; those that germinate carry the frequencies of the bank exactly
st <- state_random(evolution_control(loci = loci_s), seed_p5 + 1)
lost <- st$n > 0 & st$bank > 0
st$n[lost] <- 0L
st$lp[rep(lost, n_loci)] <- NA_real_
st$z[lost] <- NA_real_
st$vg[lost] <- NA_real_
bank_was <- st$bank_lp
step_to_pool(st, 31)
mc_step_dormancy(st)
back <- rep(lost & st$n > 0, n_loci)
p5a_loci <- c(populations = sum(lost), germinated = sum(lost & st$n > 0),
              active_abs = max(abs(st$lp[back] - bank_was[back])),
              from_pool_abs = max(abs(st$lp[back] - st$pool_p[back])),
              bank_abs = max(abs(st$bank_lp - bank_was)[rep(lost & st$bank > 0, n_loci)]),
              var_abs = max(abs(st$vg - loci_variance(st$lp, loci_s))[lost & st$n > 0]))
pass_loci <- p5a_loci["germinated"] > 0 && p5a_loci["active_abs"] == 0 &&
  p5a_loci["bank_abs"] == 0 && p5a_loci["var_abs"] == 0 && p5a_loci["from_pool_abs"] > 0.01
# (b) "two_class": the share of immigrants after pooling is q N / (N + D), and the mean of the
# immigrant class is unchanged
st <- state_random(evolution_control(genetic_var = g_var, immigrant_selection = "two_class"),
                   seed_p5 + 2)
step_to_pool(st, 31)
before <- list(n = st$n, bank = st$bank, q = st$imm_share, zi = st$imm_z, z = st$z,
               zb = st$bank_z)
mc_step_dormancy(st)
classes <- before$q > 0 & before$bank > 0
expected <- before$q * before$n / (before$n + before$bank)
# the mean of the residents that mc_classes_growth() recovers from the pooled mean is the mean
# of the residents among the active individuals and of the bank, weighted by their numbers
res_before <- (before$z - before$q * before$zi) / (1 - before$q)
res_pooled <- ((1 - before$q) * before$n * res_before + before$bank * before$zb) /
  ((1 - before$q) * before$n + before$bank)
pooled_z <- (before$n * before$z + before$bank * before$zb) / (before$n + before$bank)
res_engine <- (pooled_z - expected * before$zi) / (1 - expected)
p5b <- c(populations = sum(classes), share_before = mean(before$q[classes]),
         share_after = mean(st$imm_share[classes]),
         share_abs = max(abs(st$imm_share - expected)[classes]),
         share_no_bank_abs = max(abs(st$imm_share - before$q)[before$bank == 0]),
         immigrant_mean_identical = identical(st$imm_z, before$zi),
         resident_mean_abs = max(abs(res_engine - res_pooled)[classes]))
pass_classes <- p5b["populations"] > 0 && p5b["share_abs"] < tol_pool &&
  p5b["share_no_bank_abs"] == 0 && p5b["immigrant_mean_identical"] == 1 &&
  p5b["resident_mean_abs"] < tol_exact
# (c) immigrant_selection = TRUE: one step from the same state, with the same seed, with and
# without it (a grid, which it needs); the state is copied and the setting switched
set.seed(seed_p5)
land_g <- landscape_grid(side = 5)
st <- state_random(evolution_control(genetic_var = g_var), seed_p5 + 3, env = land_g$env,
                   disp_matrix = land_g$dispersal)
copy_state <- function(st) list2env(as.list(st, all.names = TRUE), parent = parent.env(st))
st_off <- copy_state(st)
st_on <- copy_state(st)
st_on$ev$imm_sel <- TRUE
set.seed(seed_p5 + 4)
mc_step(st_off, 31)
set.seed(seed_p5 + 4)
mc_step(st_on, 31)
p5c <- c(banks = sum(st_off$bank > 0),
         bank_mean_identical = identical(st_on$bank_z, st_off$bank_z),
         bank_identical = identical(st_on$bank, st_off$bank),
         # the setting does act on the active individuals in this step
         active_mean_differs = sum(abs(st_on$z - st_off$z) > 0, na.rm = TRUE),
         abundance_differs = sum(st_on$n != st_off$n))
pass_selected <- p5c["banks"] > 0 && p5c["bank_mean_identical"] == 1 &&
  p5c["active_mean_differs"] > 0
res_p5 <- list(a_variance = p5a_var, a_several_traits = p5a_mv, a_loci = p5a_loci,
               b_two_class = p5b, c_immigrant_selection = p5c,
               pass_parts = c(a_variance = unname(pass_var), a_several_traits = pass_mv,
                              a_loci = unname(pass_loci), b = unname(pass_classes),
                              c = unname(pass_selected)))
res_p5$pass <- all(res_p5$pass_parts)
cat("\u23f1\ufe0f", stamp(), "P5 done\n")

# 6. Report ----
# =================================================================================================
verdict <- c(P1 = res_p1$pass, P2 = res_p2$pass, P3 = res_p3$pass, P4 = res_p4$pass,
             P5 = res_p5$pass)
cat("\n\U0001f4cb P1 identical() with germination = 1, random draws (seed", seed_p1 + 1,
    "); 1 = TRUE:\n")
print(res_p1$table)
cat("   elements added to `evolution` by the bank, left out of identical():\n")
for (name in names(res_p1$added)) {
  cat("   ", name, ":", paste(res_p1$added[[name]], collapse = ", "), "\n")
}
cat("\U0001f4cb P2 engine against the recursion, largest absolute difference over", n_v2,
    "steps (total_rel is relative):\n")
print(signif(res_p2$diff, 3))
cat("   what the runs cover (site 1): variance of the active at the first and last step,",
    "largest gap between\n   active and bank variance, disequilibrium at the last step,",
    "largest drift deviate of the mean, lag at the end:\n")
print(signif(res_p2$range, 4))
cat("   NA in the series of the engine:", res_p2$n_na, "| the same in the recursion:",
    res_p2$na_match, "\n   output holds the last state:",
    res_p2$output, "\n   the criterion (designs i and ii):", res_p2$pass_criterion,
    "| with the two runs beyond it:", res_p2$pass, "\n")
cat("\U0001f4cb P3 engine against the recursion with two traits (random transitions, given",
    "the numbers),\n   largest absolute difference over", n_v2, "steps, and the smallest",
    "numbers:\n")
print(signif(res_p3$diff, 3))
cat("   NA in the means of the engine:", res_p3$n_na, "| largest gap between active and",
    "bank means:", signif(res_p3$bank_gap, 4), "\n   lag of the active mean, by axis, first",
    "and last step:\n")
print(signif(res_p3$lag, 4))
cat("\U0001f4cb P4 (a) pooled allele frequencies in one step with random draws (seed",
    seed_p4 + 1, "):\n")
print(signif(res_p4$a, 3))
cat("\U0001f4cb P4 (b) steps until the lag of the pooled mean is half,", n_rep,
    "replicates (seeds", seed_p4 + 101, "to", seed_p4 + 100 + n_rep, "):\n")
cat("   no bank:", res_p4$b$no_bank[, "half"], "\n   bank:   ", res_p4$b$bank[, "half"], "\n")
cat("   median:", res_p4$median_half["no_bank"], "without a bank,", res_p4$median_half["bank"],
    "with one | replicates in which the bank is slower:",
    sum(res_p4$b$bank[, "half"] > res_p4$b$no_bank[, "half"], na.rm = TRUE), "of", n_rep,
    "\n   lag at the change, range: no bank",
    paste(signif(range(res_p4$b$no_bank[, "lag_at_change"]), 4), collapse = " to "), "| bank",
    paste(signif(range(res_p4$b$bank[, "lag_at_change"]), 4), collapse = " to "),
    "| smallest active population:", min(res_p4$b$no_bank[, "min_active"]), "and",
    min(res_p4$b$bank[, "min_active"]), "\n")
cat("\U0001f4cb P5 (a) refounding from the bank, mutation_var (site 1):\n")
print(signif(res_p5$a_variance, 10))
cat("   several traits (site 1):\n")
print(signif(res_p5$a_several_traits, 10))
cat("   loci (random draws, seed", seed_p5 + 1, "):\n")
print(signif(res_p5$a_loci, 4))
cat("\U0001f4cb P5 (b) two_class (random draws, seed", seed_p5 + 2, "):\n")
print(signif(res_p5$b_two_class, 4))
cat("\U0001f4cb P5 (c) immigrant_selection = TRUE against FALSE, one step from the same state:\n")
print(res_p5$c_immigrant_selection)
cat("   parts of P5:\n")
print(res_p5$pass_parts)
cat("   parts of P4: (a)", res_p4$pass_a, "| (b)", res_p4$pass_b, "\n\n")
print(verdict)
cat("P6 is tests and documents of the package (tests/testthat/test-dormancy.R).\n")
saveRDS(list(p1 = res_p1, p2 = res_p2, p3 = res_p3, p4 = res_p4, p5 = res_p5,
             verdict = verdict,
             settings = list(opt0 = opt0, sigma = sigma, r_max = r_max, alpha = alpha_ii,
                             genetic_var = g_var, n0 = n0, env_v2 = env_v2, n_v2 = n_v2,
                             g_bank = g_bank, s_bank = s_bank, v_mut = v_mut,
                             ne_large = ne_large, ne_drift = ne_drift, seed_p2 = seed_p2,
                             sigma_b = sigma_b, env_b = env_b, g_mv = g_mv, n_loci = n_loci,
                             mu_loci = mu_loci, n_rep = n_rep, n_burn = n_burn,
                             n_after = n_after, env_new = env_new, seed_p1 = seed_p1,
                             seed_p4 = seed_p4, seed_p5 = seed_p5)),
        "data-raw/validation_dormancy_evolution_2.rds")
cat("\u23f1\ufe0f", stamp(), "done\n")

# Departures from the designs of the criteria, found while implementing and recorded here as
# the header asks (2026-12-19 America/Campo_Grande, before the results were used anywhere; no
# threshold was changed). They are for the author to accept or to revise:
#   P2. "No drift of the mean" and "a finite effective size, so that the variance changes"
#       cannot both hold in the engine with drift that matters: with a finite `ne_ratio` the
#       mean always takes a deviate N(0, G / Ne), and `mutation_var` needs a finite `ne_ratio`.
#       Two designs were run, and P2 needs both: (i) ne_ratio = 1e30, in which the mean does
#       not drift (deviates below 1e-15) and the variance changes by mutation alone; (ii)
#       ne_ratio = 1, in which the variance also loses 1 / (2 Ne) and the mean drifts, with
#       the recursion taking the standard normal deviates from the seed of the engine.
#   P3. The deterministic transitions of V2 come from trophic_control(), which refuses several
#       traits (and `variance_selection`, `loci` and `immigrant_selection`). P3 was run with
#       random transitions (reproduction and the split), no drift of the mean, and a recursion
#       of the mean vectors that takes the numbers N and D of each step from the engine. The
#       check of the means is exact (the pooled mean, the response of Lande 1979, the bank
#       unchanged), but the numbers are not predicted by the recursion as they were in V2.
