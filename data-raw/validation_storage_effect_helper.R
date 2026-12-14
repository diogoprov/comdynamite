# Validation of storage_effect(), the helper for the environment-competition covariance and
# the storage effect of a simulation (issue #284). All data are simulated.
#
# Background. The validation of environment-cued germination
# (data-raw/validation_dormancy_storage_effect.R, D0-D5 pass) measured the storage effect with
# code written for that script. storage_effect() moves the measurement into the package. For
# each species j, site x and step t, from the state recorded at the start of the step (active
# plus dormant, T), it computes
#     E_j = log(lambda_j g_j),  C_j = log(1 + sum_k alpha_jk g_k T_k),
#     log rho_j = log(s_j (1 - g_j) + lambda_j g_j / (1 + sum_k alpha_jk g_k T_k)),
# with lambda_j the growth rate of the niche in the environment of the step, g_j the germination
# probability of the step (with the environmental cue if any) and s_j the survival in the bank
# (g = 1 and s = 0 without a bank). It returns, per species, pooled over sites and steps, the
# covariance and correlation of E and C (Chesson 1994, 2000), the mean of log rho (rbar; for an
# absent species, its invasion growth rate against the residents), the same mean with the
# competition series permuted in time within each site (rbar#, Ellner et al. 2016) and the
# storage-effect component rbar - rbar#. The storage effect of an invader i against residents r
# is then Delta_i = (rbar_i - rbar_i#) - (rbar_r - rbar_r#), with scaling factor 1 for
# mirror-symmetric species as here.
#
# Design (fixed with these criteria, 2026-12-13). The design of the earlier validation: two
# species A and B with optima 50 -/+ 15, sigma 15, r_max 20, alpha 0.01 for every pair, g = 0.5
# at the optimum, germination_min 0.02, two sites of landscape_implicit() without dispersal or
# seeding, E from Uniform(20, 80) in each site and step (seed 29101), deterministic transitions,
# resident alone from 10 individuals, 500 steps of burn-in and 5000 steps evaluated, 200
# permutations (seed 29201, drawn per permutation and then per site, as in the earlier script).
#
# Criteria, fixed and committed before implementing and running (2026-12-13):
#   H1. Same as the earlier validation: in its D2 design (s = 0.9), Delta computed from the
#       output of storage_effect() for each resident run equals the D2 values saved in
#       data-raw/validation_dormancy_storage_effect.rds within 1e-10 (absolute), for both
#       species.
#   H2. Same as the engine: in a deterministic run without dispersal or seeding (s = 0.5, both
#       species from 10 individuals, 300 steps), exp(log rho_j) of storage_effect() equals
#       T_j(t + 1) / T_j(t) of the engine within a relative difference of 1e-10 in every site
#       and step, for both species.
#   H3. Exact nulls: |rbar - rbar#| < 1e-10 for both species (resident and absent invader) with
#       s = 0 (cue on), without a bank (dormancy = NULL), and with a constant environment
#       (E = 50 in every site and step, s = 0.9); with the constant environment also
#       |cov(E, C)| < 1e-10.
#   H4. Theoretical sign (Chesson 1994): in the D2 design, cov(E, C) of the resident is positive
#       and larger than that of the absent invader, in both resident runs.
#   H5. Inputs: storage_effect() stops with a clear message for each of: record_steps not
#       consecutive over the steps asked, recruitment = "lottery", evolution, a trophic setting
#       with a non-zero attack, disturbance > 0, bank_disturbance > 0, and env_time whose
#       dimensions do not match the simulation (tests).
#   H6. Package: tests of H2, H3 and H5 in tests/testthat/test-storage-effect.R; the function in
#       _pkgdown.yml, R/comdynamite-package.R and the srr tags; Ellner et al. (2016) in
#       inst/CITATION and cite_method().
# Not covered: the scaling factors of Ellner et al. (2016) for species that are not symmetric
# (left to the user and documented), steps with seeding (the recorded state lacks the seeds;
# documented), and the spatial storage effect.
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
# Run from the root of the package: Rscript data-raw/validation_storage_effect_helper.R
# The results are saved in data-raw/validation_storage_effect_helper.rds.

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
tol_exact <- 1e-10       # H1, H2, H3

devtools::load_all(quiet = TRUE)
options(comdynamite.cite = FALSE)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
cat("⏱️", stamp(), "start\n")
sp <- c("A", "B")
alpha <- matrix(alpha_all, 2, 2, dimnames = list(sp, sp))
traits <- data.frame(optimum = 50 + c(-15, 15), sigma = sigma, r_max = r_max, row.names = sp)
n_steps <- n_burn + n_eval
# the same environment as the earlier validation (seed 29101)
set.seed(29101)
env_series <- matrix(stats::runif(2 * n_steps, env_range[1], env_range[2]), 2, n_steps)
deterministic <- trophic_control(attack = matrix(0, 2, 2, dimnames = list(sp, sp)),
                                 deterministic = TRUE, threshold = 1e-300)
land <- landscape_implicit(n_sites = 2, env_range = env_range)

# one deterministic run in two sites without dispersal or seeding; `bank` is "cue" or "none"
run <- function(env_time, initial, s, bank = "cue") {
  dorm <- if (bank == "cue") {
    dormancy_control(g_top, s, env_cue = TRUE, germination_min = g_floor)
  }
  k <- ncol(env_time)
  simulate_metacommunity(land, traits, alpha, dispersal = 0, n_steps = k,
                         env_time = env_time, seed_steps = numeric(0), initial = initial,
                         record_steps = seq_len(k), dormancy = dorm, trophic = deterministic)
}
resident_alone <- function(res) {
  initial <- matrix(0, 2, 2, dimnames = list(NULL, sp))
  initial[, res] <- 10
  initial
}

# 1. H1 and H4: the D2 design of the earlier validation ----
# =================================================================================================
# The earlier script used the initial state as the state at the start of step 1 and evaluated
# steps 501 to 5500, each with the state recorded at the end of the step before.
cat("\U0001f9ea", stamp(), "H1, H4\n")
eval_steps <- n_burn + seq_len(n_eval)
d2_saved <- readRDS("data-raw/validation_dormancy_storage_effect.rds")$conditions$cue_s0.9
h1 <- list()
for (res in sp) {
  inv <- setdiff(sp, res)
  sim <- run(env_series, resident_alone(res), 0.9)
  # the earlier script drew the permutations once, before both residents (seed 29201)
  set.seed(29201)
  se <- storage_effect(sim, env_series, steps = eval_steps, n_perm = n_perm)
  h1[[inv]] <- c(delta = se[inv, "component"] - se[res, "component"],
                 delta_saved = d2_saved[inv, "delta"],
                 rbar = se[inv, "rbar"], rbar_saved = d2_saved[inv, "rbar"],
                 cov_resident = se[res, "cov_ec"], cov_invader = se[inv, "cov_ec"])
}
h1 <- do.call(rbind, h1)
print(signif(h1, 6))
res_h1 <- list(table = h1, max_abs = max(abs(h1[, "delta"] - h1[, "delta_saved"])),
               pass = all(abs(h1[, "delta"] - h1[, "delta_saved"]) < tol_exact))
res_h4 <- list(pass = all(h1[, "cov_resident"] > 0) &&
                 all(h1[, "cov_resident"] > h1[, "cov_invader"]))

# 2. H2: the per capita rates are those of the engine ----
# =================================================================================================
cat("\U0001f9ea", stamp(), "H2\n")
init10 <- matrix(10, 2, 2, dimnames = list(NULL, sp))
sim2 <- run(env_series[, 1:300], init10, 0.5)
se2 <- storage_effect(sim2, env_series[, 1:300], n_perm = 2)
total2 <- sim2$history + sim2$bank_history
# rho of step t (states at the end of t - 1) against T(t) / T(t - 1), steps 2 to 299
ratio <- total2[, , 2:299] / total2[, , 1:298]
rho <- exp(attr(se2, "series")$log_rho[, , 1:298])
h2_rel <- max(abs(rho - ratio) / ratio)
res_h2 <- list(max_rel = h2_rel, pass = h2_rel < tol_exact)

# 3. H3: exact nulls ----
# =================================================================================================
cat("\U0001f9ea", stamp(), "H3\n")
null_component <- function(env_time, s, bank) {
  sim <- run(env_time, resident_alone("A"), s, bank)
  se <- storage_effect(sim, env_time, steps = eval_steps, n_perm = 50)
  se
}
h3_s0 <- null_component(env_series, 0, "cue")
h3_none <- null_component(env_series, 0.9, "none")
h3_const <- null_component(matrix(50, 2, n_steps), 0.9, "cue")
h3 <- rbind(s0 = h3_s0$component, no_bank = h3_none$component, constant = h3_const$component)
colnames(h3) <- sp
print(signif(h3, 4))
cat("cov(E, C) in the constant environment:", signif(h3_const$cov_ec, 4), "\n")
res_h3 <- list(components = h3, cov_constant = h3_const$cov_ec,
               pass = all(abs(h3) < tol_exact) && all(abs(h3_const$cov_ec) < tol_exact))

# 4. Report ----
# =================================================================================================
verdict <- c(H1 = res_h1$pass, H2 = res_h2$pass, H3 = res_h3$pass, H4 = res_h4$pass)
cat("\n\U0001f4cb H1 max |Delta - saved|", signif(res_h1$max_abs, 3), "\n")
cat("\U0001f4cb H2 max relative difference", signif(res_h2$max_rel, 3), "\n")
print(verdict)
saveRDS(list(h1 = res_h1, h2 = res_h2, h3 = res_h3, h4 = res_h4, verdict = verdict),
        "data-raw/validation_storage_effect_helper.rds")
cat("⏱️", stamp(), "done\n")
