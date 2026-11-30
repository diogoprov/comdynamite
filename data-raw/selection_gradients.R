# Recovery of selection gradients, item (iv) of block K of dev/ROADMAP.md: can the linear and
# quadratic selection gradients of Lande & Arnold (1983, Evolution 37: 1210-1226,
# doi:10.1111/j.1558-5646.1983.tb00236.x) be recovered from individuals measured in simulated
# populations, against the adaptive landscape of the simulation, and how many individuals per
# population does that take?
#
# Design, fixed before running (2026-11-29). Simulations with one evolving trait on a 6 x 6 grid
# with eight species (ape::rcoal), niche breadth sigma = 15, r_max 4, phylogenetic competition
# scaled by 0.01 (so that many populations hold more than 400 individuals), G = 4 and V_E = 1
# (P = 5), 200 steps in an environment that warms by 0.1 per step, so that populations lag
# behind the optimum. 20 replicate simulations. In each, sample_individuals(source =
# "evolution") measures n individuals per population (n in 25, 50, 100, 200 and 400, with
# min_n = n, so only populations with at least n individuals), and each individual leaves a
# Poisson number of offspring with mean equal to its growth rate under the Gaussian niche of
# growth_rates(), r_max exp(-(E - z)^2 / (2 sigma^2)), with E the environment of its site.
#
# Estimates, within each population, on the trait standardised by the sample mean and standard
# deviation and relative fitness (offspring / mean offspring): beta from lm(w ~ z) and gamma as
# twice the coefficient of z^2 in lm(w ~ z + I(z^2)), with ordinary least-squares 95%
# intervals. True values, from the phenotypic mean m of the population (`population_mean`) and P:
# beta = (E - m) / (sigma^2 + P) * sqrt(P) and gamma = ((E - m)^2 / (sigma^2 + P)^2 -
# 1 / (sigma^2 + P)) * P, the gradients of a normal phenotype under Gaussian selection, in
# units of phenotypic standard deviations. Populations deep in a sink, with an expected mean
# fitness below 0.5 (r_max sigma / sqrt(sigma^2 + P) exp(-(E - m)^2 / (2 (sigma^2 + P)))), are
# left out, a rule based on the true values and not on the offspring.
#
# Criteria fixed before running:
#   L1 for n >= 100, the mean error of beta over populations is within 10% of the mean |beta|;
#   L2 for n >= 100, the 95% interval of beta covers the true value in 90% to 98% of the
#      populations;
#   L3 for n = 400, the mean error of gamma is within 20% of the mean |gamma|, and its 95%
#      interval covers the true value in 90% to 98% of the populations.
# For each criterion, the smallest n that meets it is reported as well.
#
# Result (2026-11-29, 20 simulations, 15492 of 15904 populations kept): L1, L2 and L3 passed,
# and each criterion was met from n = 25. The mean error of beta was below 0.001 (mean |beta|
# 0.06 to 0.08) and of gamma below 0.004 (mean |gamma| 0.017 to 0.020), and the intervals
# covered the true values in 94.6% to 96.5% of the populations.
#
# Post hoc (computed after the criteria, and declared as such): precision and power. The root
# mean square error of beta fell from 0.128 (n = 25) to 0.027 (n = 400), and the share of
# populations in which beta differed from 0 rose from 10% to 56%; for |beta| > 0.1 it rose from
# 18% to 98%, with 84% at n = 200. Gamma, about -0.02 here, was detected in 5% to 7% of the
# populations at any n, the rate of false positives: the weak stabilising selection of a niche
# much wider than the phenotypic variation seems out of reach of the quadratic regression.
#
# Calibrated sensitivity run, fixed before running (2026-11-29). Warming by 0.1 per step asks
# for 0.1 / sqrt(P) = 0.045 haldanes, above the 99th percentile of the records of PROCEED v6.2
# with 100 to 1000 generations (data-raw/proceed_calibration.R, median 0.0036). With RATE =
# 0.0085 the optimum moves at 0.0038 haldanes. Under a steadily moving optimum the breeder's
# equation gives a lag at which the standardised beta equals the rate in haldanes over the
# heritability, here 0.0038 / 0.8 = 0.0048, so selection from warming should become an order
# of magnitude weaker, and what remains of beta should come from the mismatch between the
# optima of species and the environment of the sites they reach by dispersal. Criteria:
#   L1 to L3 as above, judged again on the calibrated run;
#   C1 the median |beta| of the kept populations is below 0.03, against 0.06 with RATE = 0.1.
# Output in data-raw/selection_gradients_calibrated.rds.
#
# Calibrated result (2026-11-29, 20 simulations, 14771 of 15404 populations kept): L1, L2, L3
# and C1 passed, L1 and L2 from n = 25 and L3 from n = 50. The median |beta| fell from 0.06 to
# 0.027, not to the 0.005 expected from warming alone, so most of the remaining selection seems
# to come from dispersal into sites far from the optimum of a species. The power for
# |beta| > 0.1 hardly changed (83% at n = 200), and the power over all populations fell to 8%
# (n = 25) and 27% (n = 400). With the median rate of PROCEED, beta of the size reported by
# Morrissey (2016, J. Evol. Biol. 29: 1882-1904, doi:10.1111/jeb.12950; mean |beta| 0.090)
# would need a heritability near 0.04 if selection kept its direction (interpretation).
#
# Run from the root of the package: Rscript data-raw/selection_gradients.R. REPS, CORES, RATE and
# OUTPUT change the run (RATE = 0.0085 for the calibrated run).
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
reps <- as.integer(Sys.getenv("REPS", "20"))
cores <- as.integer(Sys.getenv("CORES", "12"))
rate <- as.numeric(Sys.getenv("RATE", "0.1"))
output <- Sys.getenv("OUTPUT", if (rate == 0.1) "data-raw/selection_gradients.rds" else
  "data-raw/selection_gradients_calibrated.rds")
sizes <- c(25, 50, 100, 200, 400)
sigma <- 15
r_max <- 4
g_var <- 4
e_var <- 1
p_var <- g_var + e_var
n_steps <- 200

one_sim <- function(rep) {
  set.seed(2000 + rep)
  ls <- landscape_grid(6)
  tr <- ape::rcoal(8)
  traits <- species_traits(tr, sigma = rep(sigma, 8), r_max = rep(r_max, 8))
  alpha <- competition_matrix(tr, "phylo") * 0.01
  env_time <- outer(ls$env, rate * seq_len(n_steps), "+")
  simulate_metacommunity(ls, traits, alpha, n_steps = n_steps, env_time = env_time,
                         evolution = evolution_control(g_var, env_var = e_var))
}

gradients <- function(ind) {
  z <- (ind$trait - mean(ind$trait)) / stats::sd(ind$trait)
  w_abs <- r_max * exp(-(ind$env - ind$trait)^2 / (2 * sigma^2))
  off <- stats::rpois(length(z), w_abs)
  if (sum(off) == 0) return(NULL)
  w <- off / mean(off)
  lin <- stats::lm(w ~ z)
  quad <- stats::lm(w ~ z + I(z^2))
  ci_b <- stats::confint(lin)["z", ]
  ci_g <- 2 * stats::confint(quad)["I(z^2)", ]
  d <- ind$env[1] - ind$population_mean[1]
  width <- sigma^2 + p_var
  data.frame(beta_hat = unname(stats::coef(lin)["z"]), beta_lo = ci_b[1], beta_hi = ci_b[2],
             gamma_hat = 2 * unname(stats::coef(quad)["I(z^2)"]), gamma_lo = ci_g[1],
             gamma_hi = ci_g[2], beta = d / width * sqrt(p_var),
             gamma = (d^2 / width^2 - 1 / width) * p_var,
             mean_fitness = r_max * sigma / sqrt(width) * exp(-d^2 / (2 * width)),
             offspring = sum(off), row.names = NULL)
}

one_rep <- function(rep) {
  sim <- one_sim(rep)
  do.call(rbind, lapply(sizes, function(n) {
    set.seed(3000 + 10 * rep + match(n, sizes))
    ind <- sample_individuals(sim, n = n, min_n = n, source = "evolution")
    pops <- split(ind, paste(ind$site, ind$species))
    est <- lapply(pops, gradients)
    keep <- !vapply(est, is.null, logical(1))
    if (!any(keep)) return(NULL)
    cbind(rep = rep, n = n, population = names(pops)[keep], do.call(rbind, est[keep]))
  }))
}

summarise_sizes <- function(est) {
  do.call(rbind, lapply(split(est, est$n), function(d) {
    data.frame(n = d$n[1], populations = nrow(d),
               mean_abs_beta = mean(abs(d$beta)),
               bias_beta = mean(d$beta_hat - d$beta),
               cover_beta = mean(d$beta_lo <= d$beta & d$beta <= d$beta_hi),
               mean_abs_gamma = mean(abs(d$gamma)),
               bias_gamma = mean(d$gamma_hat - d$gamma),
               cover_gamma = mean(d$gamma_lo <= d$gamma & d$gamma <= d$gamma_hi))
  }))
}

if (sys.nframe() == 0) {
  started <- Sys.time()
  runs <- parallel::mclapply(seq_len(reps), one_rep, mc.cores = cores)
  failed <- vapply(runs, inherits, logical(1), "try-error")
  if (any(failed)) stop(runs[[which(failed)[1]]])
  est_all <- do.call(rbind, runs)
  est <- est_all[est_all$mean_fitness >= 0.5, ]
  by_n <- summarise_sizes(est)
  by_n$l1 <- abs(by_n$bias_beta) <= 0.1 * by_n$mean_abs_beta
  by_n$l2 <- by_n$cover_beta >= 0.9 & by_n$cover_beta <= 0.98
  by_n$l3 <- abs(by_n$bias_gamma) <= 0.2 * by_n$mean_abs_gamma &
    by_n$cover_gamma >= 0.9 & by_n$cover_gamma <= 0.98
  big <- by_n$n >= 100
  criteria <- c(L1 = all(by_n$l1[big]), L2 = all(by_n$l2[big]), L3 = by_n$l3[by_n$n == 400],
                C1 = stats::median(abs(est$beta)) < 0.03)
  smallest <- vapply(c("l1", "l2", "l3"), function(k) {
    ok <- by_n[[k]]
    i <- which(rev(cumprod(rev(ok))) == 1)
    if (length(i)) by_n$n[min(i)] else NA_real_
  }, numeric(1))
  # post hoc, after the criteria: precision and power by n
  power <- do.call(rbind, lapply(split(est, est$n), function(d) {
    strong <- abs(d$beta) > 0.1
    data.frame(n = d$n[1], rmse_beta = sqrt(mean((d$beta_hat - d$beta)^2)),
               rmse_gamma = sqrt(mean((d$gamma_hat - d$gamma)^2)),
               power_beta = mean(d$beta_lo > 0 | d$beta_hi < 0),
               power_beta_strong = mean((d$beta_lo > 0 | d$beta_hi < 0)[strong]),
               power_gamma = mean(d$gamma_lo > 0 | d$gamma_hi < 0))
  }))
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  saveRDS(list(estimates = est_all, by_n = by_n, criteria = criteria, smallest = smallest,
               post_hoc_power = power,
               excluded = c(total = nrow(est_all), kept = nrow(est)), minutes = minutes,
               settings = list(reps = reps, sizes = sizes, sigma = sigma, r_max = r_max,
                               g_var = g_var, e_var = e_var, n_steps = n_steps, rate = rate),
               date = Sys.Date()), output, compress = "xz")
  print(by_n, digits = 3, row.names = FALSE)
  print(criteria)
  print(smallest)
  print(power, digits = 3, row.names = FALSE)
  cat("populations kept:", nrow(est), "of", nrow(est_all), "\n")
  cat("median |beta|:", signif(stats::median(abs(est$beta)), 3), "\n")
  cat(round(minutes, 1), "min\n")
}
