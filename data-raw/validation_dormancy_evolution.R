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

# ⚙️ Settings ----
# =================================================================================================
opt0 <- 50               # optimum of the species at the start (mean of the regional pool)
sigma <- 10              # niche breadth
r_max <- 20              # growth rate at the optimum
alpha_ii <- 0.01         # intraspecific competition
g_var <- 4               # genetic variance G (fixed)
n0 <- 10                 # individuals at the start, all active
env_v2 <- c(60, 42)      # V2: constant environments of the two uncoupled sites, away from opt0
n_v2 <- 200              # V2: steps
g_bank <- 0.3            # germination, V2 and V3
s_bank <- 0.9            # survival in the bank, V2 and V3
g_slow <- 0.1            # V3: the lower germination
n_burn <- 300            # V3: steps at the first optimum (opt0), to the demographic equilibrium
n_after <- 400           # V3: steps after the change
env_new <- 60            # V3: environment after the abrupt change
seed_v1 <- 30101         # V1: seed of the runs with random draws
tol_exact <- 1e-10       # V1 (deterministic) and V2

devtools::load_all(quiet = TRUE)
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("\u23f1\ufe0f", stamp(), "start\n")
sp <- "A"
traits <- data.frame(optimum = opt0, sigma = sigma, r_max = r_max, row.names = sp)
alpha <- matrix(alpha_ii, 1, 1, dimnames = list(sp, sp))
# The package needs two sites or more: "one site" is here two sites without dispersal, each a
# system of one site, and both are checked.
initial <- matrix(n0, 2, 1, dimnames = list(NULL, sp))
deterministic <- trophic_control(attack = matrix(0, 1, 1, dimnames = list(sp, sp)),
                                 deterministic = TRUE, threshold = 1e-300)
# No drift in the deterministic runs: the engine draws the drift of the mean from
# N(0, G / (nu N)) whatever the transitions, so the runs use ne_ratio = Inf (no draw), and
# founder = FALSE so that the populations at the start take the optimum of the pool exactly.
evo_det <- evolution_control(genetic_var = g_var, ne_ratio = Inf, founder = FALSE)

# one deterministic run in two uncoupled sites, every step recorded; `env_time` is sites x steps
run_det <- function(env_time, bank) {
  set.seed(1)
  land <- landscape_implicit(n_sites = 2)
  k <- ncol(env_time)
  simulate_metacommunity(land, traits, alpha, dispersal = 0, n_steps = k, env_time = env_time,
                         seed_steps = numeric(0), initial = initial,
                         record_steps = seq_len(k), evolution = evo_det, dormancy = bank,
                         trophic = deterministic)
}

# The recursion, written apart from the engine: the state at the end of each step, for one site
# with environment `e` (one value per step). Without a bank (g = 1), D stays 0 and zb NA.
#   pool:   T = N + D, zp = (N z + D zb) / T
#   split:  active g T, dormant s (1 - g) T, both with mean zp
#   growth: r = r_max sqrt(sigma^2 / (sigma^2 + G)) exp(-(E - zp)^2 / (2 (sigma^2 + G)))
#           (Gaussian niche averaged over the phenotypes of the population, no plasticity)
#           N' = r g T / (1 + alpha g T)   (Beverton-Holt)
#   Lande:  z' = zp + G / (G + sigma^2) (E - zp), one step per generation, V_E = 0
#   bank:   zb' = zp
recursion <- function(e, g, s) {
  k <- length(e)
  out <- data.frame(n = numeric(k), d = numeric(k), z = numeric(k), zb = numeric(k))
  n <- n0
  d <- 0
  z <- opt0
  zb <- NA_real_
  for (t in seq_len(k)) {
    tot <- n + d
    zp <- if (d > 0) (n * z + d * zb) / tot else z
    act <- g * tot
    d <- s * (1 - g) * tot
    r <- r_max * sqrt(sigma^2 / (sigma^2 + g_var)) *
      exp(-(e[t] - zp)^2 / (2 * (sigma^2 + g_var)))
    n <- r * act / (1 + alpha_ii * act)
    z <- zp + g_var / (g_var + sigma^2) * (e[t] - zp)
    zb <- if (d > 0) zp else NA_real_
    out[t, ] <- c(n, d, z, zb)
  }
  out
}

# 1. V1: an empty bank changes nothing ----
# =================================================================================================
# (a) runs with random draws: a grid with dispersal, seeds, extirpation, drift and founders
shared <- function(a, b) {
  c(abundance = identical(a$abundance, b$abundance), history = identical(a$history, b$history),
    evolution = identical(a$evolution, b$evolution[names(a$evolution)]))
}
set.seed(seed_v1)
land_v1 <- landscape_grid(side = 5)
traits_v1 <- species_traits(6)
alpha_v1 <- matrix(0.05, 6, 6)
run_v1 <- function(bank) {
  set.seed(seed_v1 + 1)
  simulate_metacommunity(land_v1, traits_v1, alpha = alpha_v1, n_steps = 150,
                         extirpation = 0.02, record_steps = seq(10, 150, 10),
                         evolution = evolution_control(genetic_var = g_var), dormancy = bank)
}
v1_none <- run_v1(NULL)
v1_bank <- run_v1(dormancy_control(germination = 1, survival = s_bank))
v1_identical <- shared(v1_none, v1_bank)
# the elements that the bank adds to `evolution` are outside the comparison: all empty
v1_added <- setdiff(names(v1_bank$evolution), names(v1_none$evolution))
v1_empty <- all(v1_bank$bank == 0) && all(is.na(v1_bank$evolution$bank_genetic)) &&
  all(is.na(v1_bank$evolution$bank_history))
# (b) deterministic runs, in the design of V2
env_time_v2 <- matrix(env_v2, 2, n_v2)
d_none <- run_det(env_time_v2, NULL)
d_bank <- run_det(env_time_v2, dormancy_control(germination = 1, survival = s_bank))
v1_det <- c(abundance = max(abs(d_none$history - d_bank$history)),
            genetic = max(abs(d_none$evolution$history - d_bank$evolution$history)))
res_v1 <- list(identical = v1_identical, added = v1_added, bank_empty = v1_empty,
               species_left = sum(colSums(v1_none$abundance) > 0),
               max_abs_deterministic = v1_det,
               pass = all(v1_identical) && v1_empty && all(v1_det < tol_exact))
cat("\u23f1\ufe0f", stamp(), "V1 done\n")

# 2. V2: engine = recursion ----
# =================================================================================================
sim_v2 <- run_det(env_time_v2, dormancy_control(germination = g_bank, survival = s_bank))
v2_site <- lapply(1:2, function(i) {
  rec <- recursion(env_time_v2[i, ], g_bank, s_bank)
  eng <- data.frame(n = sim_v2$history[i, 1, ], d = sim_v2$bank_history[i, 1, ],
                    z = sim_v2$evolution$history[i, 1, ],
                    zb = sim_v2$evolution$bank_history[i, 1, ])
  list(engine = eng, recursion = rec,
       diff = c(active_mean_abs = max(abs(eng$z - rec$z)),
                bank_mean_abs = max(abs(eng$zb - rec$zb)),
                total_rel = max(abs((eng$n + eng$d) / (rec$n + rec$d) - 1)),
                active_rel = max(abs(eng$n / rec$n - 1)),
                bank_rel = max(abs(eng$d / rec$d - 1))),
       # how far the run goes: the lag of the active mean at the first and last steps
       lag = c(first = abs(env_v2[i] - eng$z[1]), last = abs(env_v2[i] - eng$z[n_v2])),
       n_na = sum(is.na(eng$z)) + sum(is.na(eng$zb)))
})
v2_diff <- vapply(v2_site, function(x) x$diff, numeric(5))
colnames(v2_diff) <- paste0("site", 1:2, "_E", env_v2)
res_v2 <- list(diff = v2_diff, lag = vapply(v2_site, function(x) x$lag, numeric(2)),
               n_na = sum(vapply(v2_site, function(x) x$n_na, numeric(1))),
               last = sim_v2$evolution[c("genetic", "bank_genetic")],
               pass = all(v2_diff[c("active_mean_abs", "bank_mean_abs", "total_rel"), ] <
                            tol_exact) && all(is.finite(v2_diff)))
cat("\u23f1\ufe0f", stamp(), "V2 done\n")

# 3. V3: genetic memory ----
# =================================================================================================
# the species starts at its optimum (opt0), reaches the demographic equilibrium in `n_burn`
# steps, and the environment then changes to `env_new` in both sites
env_time_v3 <- matrix(rep(c(opt0, env_new), c(n_burn, n_after)), 2, n_burn + n_after,
                      byrow = TRUE)
# steps after the change until the lag of the pooled mean (active and dormant, weighted by
# their numbers at the end of each step) is half the lag at the change or less
half_time <- function(bank) {
  sim <- run_det(env_time_v3, bank)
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
  list(half = unname(which(after <= lag[n_burn] / 2)[1]), lag_at_change = lag[n_burn],
       lag_end = lag[n_burn + n_after],
       # equilibrium before the change: relative change of the total in the last burn-in step
       burn_rel = abs((n[n_burn] + if (is.null(bank)) 0 else d[n_burn]) /
                        (n[n_burn - 1] + if (is.null(bank)) 0 else d[n_burn - 1]) - 1),
       n_min = min(n[n_burn + seq_len(n_after)]), lag_series = after)
}
v3 <- list(no_bank = half_time(NULL),
           g0.3 = half_time(dormancy_control(germination = g_bank, survival = s_bank)),
           g0.1 = half_time(dormancy_control(germination = g_slow, survival = s_bank)))
v3_table <- t(vapply(v3, function(x) {
  c(half_steps = x$half, lag_at_change = x$lag_at_change, lag_end = x$lag_end,
    burn_rel = x$burn_rel, min_active = x$n_min)
}, numeric(5)))
res_v3 <- list(table = v3_table, series = lapply(v3, function(x) x$lag_series),
               pass = isTRUE(v3_table["g0.3", "half_steps"] > v3_table["no_bank", "half_steps"]) &&
                 isTRUE(v3_table["g0.1", "half_steps"] > v3_table["g0.3", "half_steps"]))
cat("\u23f1\ufe0f", stamp(), "V3 done\n")

# 4. V4: refounding from the bank (the unit test, repeated here on the state of the engine) ----
# =================================================================================================
# the state after 20 steps of V2; the active individuals of site 1 are removed, as extirpation
# does at the end of a step, and one more step is run
st <- mc_state(matrix(r_max, 2, 1), alpha, 0, n_steps = 21, seed_steps = numeric(0),
               initial = initial, species = sp,
               evolution = evolution_control(genetic_var = g_var, ne_ratio = Inf,
                                             founder = FALSE, env = env_v2, traits = traits),
               dormancy = dormancy_control(germination = g_bank, survival = s_bank),
               trophic = deterministic)
for (step in 1:20) mc_step(st, step)
st$n[1, 1] <- 0
st$z[1, 1] <- NA_real_
zb_before <- st$bank_z[1, 1]
bank_before <- st$bank[1, 1]
mc_step(st, 21)
# after the step: the bank keeps the pooled mean, here that of the bank alone, and the active
# individuals that germinated from it have that mean plus one Lande step
z_expected <- zb_before + g_var / (g_var + sigma^2) * (env_v2[1] - zb_before)
z_from_pool <- opt0 + g_var / (g_var + sigma^2) * (env_v2[1] - opt0)
res_v4 <- list(bank_before = bank_before, bank_mean_before = zb_before,
               active_after = st$n[1, 1], active_mean_after = st$z[1, 1],
               bank_mean_after = st$bank_z[1, 1], expected_from_bank = z_expected,
               expected_from_pool = z_from_pool,
               pass = st$n[1, 1] > 0 && abs(st$z[1, 1] - z_expected) < tol_exact &&
                 abs(st$bank_z[1, 1] - zb_before) < tol_exact &&
                 abs(st$z[1, 1] - z_from_pool) > 1)
cat("\u23f1\ufe0f", stamp(), "V4 done\n")

# 5. Report ----
# =================================================================================================
verdict <- c(V1 = res_v1$pass, V2 = res_v2$pass, V3 = res_v3$pass, V4 = res_v4$pass)
cat("\n\U0001f4cb V1 identical with random draws (seed", seed_v1 + 1, "):\n")
print(res_v1$identical)
cat("   elements added to `evolution` by the bank, left out of identical():",
    paste(res_v1$added, collapse = ", "), "| all empty:", res_v1$bank_empty,
    "| species left:", res_v1$species_left, "\n")
cat("   deterministic, max absolute difference: abundance",
    signif(res_v1$max_abs_deterministic["abundance"], 3), "| genetic mean",
    signif(res_v1$max_abs_deterministic["genetic"], 3), "\n")
cat("\U0001f4cb V2 engine against the recursion, largest difference over", n_v2, "steps:\n")
print(signif(res_v2$diff, 3))
cat("   NA in the means of the engine:", res_v2$n_na, "| lag of the active mean, first and",
    "last step:\n")
print(signif(res_v2$lag, 4))
cat("\U0001f4cb V3 steps until the lag of the pooled mean is half (change from", opt0, "to",
    env_new, "):\n")
print(signif(res_v3$table, 4))
cat("\U0001f4cb V4 site 1 after its active individuals are removed: bank", signif(bank_before, 6),
    "with mean", signif(zb_before, 10), "\n   one step later: active",
    signif(res_v4$active_after, 6), "with mean", signif(res_v4$active_mean_after, 10),
    "| expected from the bank", signif(z_expected, 10), "| from the pool",
    signif(z_from_pool, 10), "\n")
cat("\n")
print(verdict)
cat("V5 and V6 are tests and documents of the package (tests/testthat/test-dormancy.R).\n")
saveRDS(list(v1 = res_v1, v2 = res_v2, v3 = res_v3, v4 = res_v4, verdict = verdict,
             settings = list(opt0 = opt0, sigma = sigma, r_max = r_max, alpha = alpha_ii,
                             genetic_var = g_var, n0 = n0, env_v2 = env_v2, n_v2 = n_v2,
                             g_bank = g_bank, s_bank = s_bank, g_slow = g_slow,
                             n_burn = n_burn, n_after = n_after, env_new = env_new,
                             seed_v1 = seed_v1)),
        "data-raw/validation_dormancy_evolution.rds")
cat("\u23f1\ufe0f", stamp(), "done\n")
