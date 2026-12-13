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
n_burn <- 500            # steps of burn-in of the resident alone
n_eval <- 5000           # steps evaluated after the burn-in
n_perm <- 200            # permutations of the competition series
g_top <- 0.5             # germination at the optimum
g_floor <- 0.02          # germination_min
sigma <- 15              # niche breadth
r_max <- 20              # growth rate at the optimum
alpha_all <- 0.01        # competition, every pair
env_range <- c(20, 80)   # the environment of each step, Uniform
tol_exact <- 1e-10       # D0, D1, D4, D5: exact equalities
tol_ratio <- 0.1         # D3, D4: "near 0" relative to D2

devtools::load_all(quiet = TRUE)
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("⏱️", stamp(), "start\n")
sp <- c("A", "B")
alpha <- matrix(alpha_all, 2, 2, dimnames = list(sp, sp))
traits_gap <- function(gap) {
  data.frame(optimum = 50 + c(-1, 1) * gap / 2, sigma = sigma, r_max = r_max, row.names = sp)
}
n_steps <- n_burn + n_eval
set.seed(29101)
env_series <- matrix(stats::runif(2 * n_steps, env_range[1], env_range[2]), 2, n_steps)
deterministic <- trophic_control(attack = matrix(0, 2, 2, dimnames = list(sp, sp)),
                                 deterministic = TRUE, threshold = 1e-300)

# one run in two sites without dispersal or seeding; `germ` is "cue", "const" (with `g_const`,
# one per species) or "none" (no bank). Returns the totals (active + dormant) at the start of
# each step, sites x species x steps, the first being `initial`.
run <- function(traits, env_time, initial, s, germ = "cue", g_const = NULL, stochastic = FALSE) {
  bank <- switch(germ,
                 cue = dormancy_control(g_top, s, env_cue = TRUE, germination_min = g_floor),
                 const = dormancy_control(g_const, s),
                 none = NULL)
  land <- landscape_implicit(n_sites = 2, env_range = env_range)
  k <- ncol(env_time)
  sim <- simulate_metacommunity(land, traits, alpha, dispersal = 0, n_steps = k,
                                env_time = env_time, seed_steps = numeric(0),
                                initial = initial, record_steps = seq_len(k),
                                dormancy = bank, trophic = if (!stochastic) deterministic)
  after <- sim$history
  if (!is.null(sim$bank_history)) after <- after + sim$bank_history
  list(sim = sim, total = array(c(initial, after[, , -k]), c(2, 2, k),
                                dimnames = list(NULL, sp, NULL)))
}

# niche response, growth rates and germination of each species in each site and step
response <- function(traits, env_time) {
  f <- lapply(sp, function(j) exp(-(env_time - traits[j, "optimum"])^2 / (2 * sigma^2)))
  stats::setNames(f, sp)
}
germ_cue <- function(f) g_floor + (g_top - g_floor) * pmin(pmax(f, 0), 1)

# 1. D0: constant environment ----
# =================================================================================================
cat("\U0001f9ea", stamp(), "D0\n")
tr <- traits_gap(30)
env_const <- matrix(50, 2, 300)
r50 <- growth_rates(c(50), tr)
g_eff <- stats::setNames(g_floor + (g_top - g_floor) * pmin(pmax(r50[1, ] / tr$r_max, 0), 1), sp)
init10 <- matrix(10, 2, 2, dimnames = list(NULL, sp))
d0_cue <- run(tr, env_const, init10, 0.9, "cue")
d0_const <- run(tr, env_const, init10, 0.9, "const", g_eff)
d0a <- max(abs(d0_cue$total - d0_const$total) / pmax(d0_const$total, 1e-300))
set.seed(29001)
s0_cue <- run(tr, env_const, init10, 0.9, "cue", stochastic = TRUE)$sim
set.seed(29001)
s0_const <- run(tr, env_const, init10, 0.9, "const", g_eff, stochastic = TRUE)$sim
d0b <- identical(s0_cue$history, s0_const$history) &&
  identical(s0_cue$bank_history, s0_const$bank_history)
res_d0 <- list(max_rel = d0a, identical = d0b, pass = d0a <= tol_exact && d0b)

# 2. D1: engine against the recursion ----
# =================================================================================================
cat("\U0001f9ea", stamp(), "D1\n")
env300 <- env_series[, 1:300]
d1 <- run(tr, env300, init10, 0.5, "cue")$total
f <- response(tr, env300)
rec <- array(0, dim(d1))
rec[, , 1] <- init10
for (t in 1:299) {
  g <- cbind(germ_cue(f$A[, t]), germ_cue(f$B[, t]))
  lam <- cbind(r_max * f$A[, t], r_max * f$B[, t])
  tot <- rec[, , t]
  comp <- c((g * tot) %*% alpha)
  rec[, , t + 1] <- 0.5 * (1 - g) * tot + lam * g * tot / (1 + comp)
}
d1_rel <- max(abs(d1 - rec) / rec)
res_d1 <- list(max_rel = d1_rel, pass = d1_rel <= tol_exact)

# 3. Invasion growth rates and the storage effect ----
# =================================================================================================
eval_steps <- n_burn + seq_len(n_eval)
set.seed(29201)
perms <- replicate(n_perm, list(sample(n_eval), sample(n_eval)), simplify = FALSE)

# germination of each species in each site and step for a condition
germ_of <- function(f, germ, g_const) {
  switch(germ,
         cue = lapply(f, germ_cue),
         const = lapply(sp, function(j) matrix(g_const[j], 2, ncol(f[[j]]))),
         none = lapply(f, function(x) matrix(1, 2, ncol(x))))
}

# invasion growth rate of `inv` against `res` and the storage effect, in a condition
invasion <- function(traits, s, germ = "cue", g_const = NULL) {
  f <- response(traits, env_series)
  g <- stats::setNames(germ_of(f, germ, g_const), sp)
  s_eff <- if (germ == "none") 0 else s
  out <- list()
  for (res in sp) {
    inv <- setdiff(sp, res)
    initial <- matrix(0, 2, 2, dimnames = list(NULL, sp))
    initial[, res] <- 10
    total <- run(traits, env_series, initial, s, germ, g_const)$total[, res, ]
    persists <- min(total[, eval_steps]) > 1e-6
    # competition felt by any species in each site and step: alpha times the active resident
    comp <- alpha_all * g[[res]][, eval_steps] * total[, eval_steps]
    log_rho <- function(j, comp) {
      gj <- g[[j]][, eval_steps]
      log(s_eff * (1 - gj) + r_max * f[[j]][, eval_steps] * gj / (1 + comp))
    }
    shuffled <- function(j) {
      mean(vapply(perms, function(p) {
        mean(log_rho(j, rbind(comp[1, p[[1]]], comp[2, p[[2]]])))
      }, numeric(1)))
    }
    r_inv <- mean(log_rho(inv, comp))
    r_res <- mean(log_rho(res, comp))
    delta <- (r_inv - shuffled(inv)) - (r_res - shuffled(res))
    out[[inv]] <- c(rbar = r_inv, rbar_resident = r_res, delta = delta, persists = persists)
  }
  do.call(rbind, out)
}

cat("\U0001f9ea", stamp(), "D2 to D5\n")
tr30 <- traits_gap(30)
f30 <- response(tr30, env_series)
g_mean <- vapply(sp, function(j) mean(germ_cue(f30[[j]][, eval_steps])), numeric(1))
cond <- list(
  cue_s0.9 = invasion(tr30, 0.9, "cue"),
  const_s0.9 = invasion(tr30, 0.9, "const", g_mean),
  cue_s0.5 = invasion(tr30, 0.5, "cue"),
  cue_s0 = invasion(tr30, 0, "cue"),
  no_bank = invasion(tr30, 0.9, "none"),
  gap0 = invasion(traits_gap(0), 0.9, "cue"),
  gap10 = invasion(traits_gap(10), 0.9, "cue")
)
for (nm in names(cond)) {
  cat("\n", nm, "\n")
  print(signif(cond[[nm]], 4))
}
d2 <- cond$cue_s0.9
res_d2 <- list(pass = all(d2[, "delta"] > 0) && all(d2[, "rbar"] > 0))
res_d3 <- list(pass = all(abs(cond$const_s0.9[, "delta"]) < tol_ratio * d2[, "delta"]) &&
                 all(cond$const_s0.9[, "rbar"] < d2[, "rbar"]))
res_d4 <- list(pass = all(abs(cond$cue_s0[, "delta"]) < tol_exact) &&
                 all(abs(cond$no_bank[, "delta"]) < tol_exact) &&
                 all(cond$cue_s0.5[, "delta"] > 0) &&
                 all(cond$cue_s0.5[, "delta"] < d2[, "delta"]) &&
                 all(abs(cond$no_bank[, "rbar"]) < tol_ratio * d2[, "rbar"]))
res_d5 <- list(pass = all(abs(cond$gap0[, "delta"]) < tol_exact) &&
                 all(cond$gap10[, "delta"] > 0) &&
                 all(cond$gap10[, "delta"] < d2[, "delta"]))
all_persist <- all(vapply(cond, function(x) all(x[, "persists"] == 1), logical(1)))

# 4. Report ----
# =================================================================================================
verdict <- c(D0 = res_d0$pass, D1 = res_d1$pass, D2 = res_d2$pass, D3 = res_d3$pass,
             D4 = res_d4$pass, D5 = res_d5$pass)
cat("\n\U0001f4cb D0 max relative difference", signif(res_d0$max_rel, 3), "| identical draws",
    res_d0$identical, "\n")
cat("\U0001f4cb D1 max relative difference", signif(res_d1$max_rel, 3), "\n")
cat("\U0001f4cb residents persist in every condition:", all_persist, "\n")
print(verdict)
saveRDS(list(d0 = res_d0, d1 = res_d1, conditions = cond, g_mean = g_mean,
             verdict = verdict, persist = all_persist),
        "data-raw/validation_dormancy_storage_effect.rds")
cat("⏱️", stamp(), "done\n")
