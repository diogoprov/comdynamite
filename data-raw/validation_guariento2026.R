# Validation of `trait_attack` of trophic_control() with `evolution` (experimental): the
# defence-competition trade-off of Guariento et al. (2026, Ecology 107: e70518,
# doi:10.1002/ecy.70518). A logistic resource R, a prey N with allocation x in [0, 1] and a
# predator P, with linear responses:
#   dR/dt = lambda R (K - R) - g x R N
#   dN/dt = N (e_N g x R - f x^alpha P - d_N)
#   dP/dt = P (e_P f x^alpha N - d_P)
# with the values of their Table S1: d_N = 0.3, d_P = 0.2, f = 4, g = 5, e_N = e_P = 0.1,
# lambda = 1 (so that r = lambda K). The prey eats the resource at the rate g x and is eaten
# at the rate f x^alpha: `attack` holds g and f, and `trait_attack` has consumption = x and
# vulnerability = x^alpha for the prey.
#
# Analytic expectation. With alpha = 2, the selection gradient e_N g R - 2 f x P is zero at
# the ecological equilibrium with the three species when x* = (g d_P / (e_P f lambda) +
# 2 d_N / (e_N g)) / K = 3.7 / K: 0.74, 0.37, 0.185 and 0.074 at K = 5, 10, 20 and 50 (the
# paper reports 0.739, 0.370, 0.1845 and 0.074). With alpha <= 1, x = 1 wins.
#
# Settings and criterion, fixed BEFORE running (2026-11-29):
# - the logistic resource is encoded by the exact Beverton-Holt step of length dt: growth rate
#   r = exp(lambda K dt) and competition coefficient (r - 1) / K;
# - dt = 0.005, G (`genetic_var` of the prey) = 0.02, horizon 5000 units of time (10^6 steps);
# - deterministic trophic mode, no drift (`ne_ratio = Inf`), no sampling of founders, one
#   site, no dispersal; `threshold = 0`, so that no population is lost, as in the equations;
# - start at R = K, N = 0.5, P = 0.2, and x0 in {0.2, 0.9};
# - K in {5, 10, 20, 50}, alpha in {0.5, 1, 2}: 24 runs.
# Criterion: with alpha = 2, the evolved x ends within 0.03 of x* (the values reported in the
# paper) at each K and from each x0; with alpha = 0.5 and alpha = 1, it ends above 0.97.
#
# Disclosure: before this script was run, the example of ?trophic_control (K = 5, alpha = 2,
# dt = 0.01, G = 0.05, x0 = 0.5, 20 units of time) had been run once to time the engine, and
# its final x was seen (0.707). No setting above was changed after that, and no validation
# run had been made. Any rerun with other settings after seeing the results below is post hoc
# and must be labelled so here.
#
# Result of that single run (2026-11-29, data-raw/validation_guariento2026.rds): 24 of 24 runs
# meet the criterion. With alpha = 2, x ends at 0.7420, 0.3720, 0.1871 and 0.0761 at K = 5,
# 10, 20 and 50, the same from both x0, i.e. 0.002 to 0.003 above x*, a difference not
# investigated (possibly the finite step); with alpha = 0.5 and 1, x ends at 1.
#
# Run again on 2026-12-27 with the code of 1.0.0 after the fix for a consumer without prey
# (PR #354): results equal to the saved ones, 24 of 24 runs meet the criterion; the .rds was
# not replaced.
#
# Run from the root of the package: Rscript data-raw/validation_guariento2026.R. CORES and
# OUTPUT change the run.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
cores <- as.integer(Sys.getenv("CORES", "8"))
output <- Sys.getenv("OUTPUT", "data-raw/validation_guariento2026.rds")
par_g <- list(d_n = 0.3, d_p = 0.2, f = 4, g = 5, e = 0.1, lambda = 1)
dt <- 0.005
g_var <- 0.02
horizon <- 5000
x_star <- c("5" = 0.739, "10" = 0.370, "20" = 0.1845, "50" = 0.074)

# final abundances and allocation of the prey for one carrying capacity `k_cap`, exponent
# `shape` (alpha) of the vulnerability and allocation at the start `x0`
guariento_run <- function(k_cap, shape, x0, dt, g_var, horizon, p = par_g) {
  sp <- c("R", "N", "P")
  a <- matrix(0, 3, 3, dimnames = list(sp, sp))
  a["N", "R"] <- p$g
  a["P", "N"] <- p$f
  troph <- trophic_control(a, efficiency = p$e, mortality = c(R = 0, N = p$d_n, P = p$d_p),
                           step_length = dt, deterministic = TRUE, threshold = 0,
                           trait_attack = list(N = list(consumption = function(x) x,
                                                        vulnerability = function(x) x^shape)))
  r <- exp(p$lambda * k_cap * dt)
  tr <- data.frame(optimum = c(0, x0, 0), sigma = 1, r_max = c(r, 1, 1), row.names = sp)
  evo <- evolution_control(genetic_var = c(0, g_var, 0), ne_ratio = Inf, founder = FALSE,
                           env = 0, traits = tr)
  out <- mc_dynamics(matrix(1, 1, 3), diag(c((r - 1) / k_cap, 0, 0)), dispersal = 0,
                     n_steps = round(horizon / dt), seed_steps = numeric(0), species = sp,
                     evolution = evo, trophic = troph,
                     initial = matrix(c(k_cap, 0.5, 0.2), 1, dimnames = list(NULL, sp)))
  data.frame(K = k_cap, alpha = shape, x0 = x0, x = out$evolution$genetic[1, "N"],
             R = out$abundance[1, "R"], N = out$abundance[1, "N"], P = out$abundance[1, "P"])
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  cells <- expand.grid(K = c(5, 10, 20, 50), alpha = c(0.5, 1, 2), x0 = c(0.2, 0.9))
  runs <- parallel::mclapply(seq_len(nrow(cells)), function(i) {
    guariento_run(cells$K[i], cells$alpha[i], cells$x0[i], dt, g_var, horizon)
  }, mc.cores = cores)
  res <- do.call(rbind, runs)
  rownames(res) <- NULL
  res$x_star <- ifelse(res$alpha == 2, x_star[as.character(res$K)], 1)
  res$pass <- ifelse(res$alpha == 2, abs(res$x - res$x_star) <= 0.03, res$x > 0.97)
  res <- res[order(res$alpha, res$K, res$x0), ]
  print(res, digits = 4, row.names = FALSE)
  cat("Runs that meet the criterion:", sum(res$pass), "of", nrow(res), "\n")
  saveRDS(list(results = res, settings = c(par_g, dt = dt, genetic_var = g_var,
                                           horizon = horizon),
               elapsed = format(Sys.time() - started)), output)
}
