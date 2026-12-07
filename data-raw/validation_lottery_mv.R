# Validation of `recruitment = "lottery"` with several traits in the population engine
# (simulate_metacommunity() with a list of `traits` and `evolution`). All data are simulated.
#
# Before this change the engine stopped with "`recruitment = "lottery"` is not yet available
# with several traits". The lottery with one trait: adults survive with probability
# 1 - mortality, survivors are a sample of the adults (drift of their mean), offspring are
# selected (response G (sigma^2 + P)^-1 d), the vacant microsites are filled by a draw among
# the offspring, recruits are a sample of the offspring (drift of their mean), founders are
# sampled once when they recruit, and the new mean is that of survivors and recruits weighted
# by their numbers. With several traits each of these steps uses the multivariate analogue
# (drift deviates from N(0, G x / nu), response G (Omega + P)^-1 d).
#
# Criteria, fixed and committed before implementing and running (2026-12-07):
#   LM0. Unchanged paths: one trait with a lottery, and several traits with Beverton-Holt,
#        give results identical to the package before the change (main at 8fd4e8c1). Checked
#        in the tests of the package; this script does not repeat it.
#   LM1. Reduction to one trait: two traits with diagonal G and E, axis 2 with sigma = Inf
#        (no selection, no cost), ne_ratio = Inf and founder = FALSE (so that no trait draw
#        is made), lottery with mortality 0.5: the abundances are identical and the genetic
#        means on axis 1 at every recorded step agree within 1e-12 with the one-trait run of
#        axis 1 with the same seed.
#   LM2. Drift with non-overlapping generations: neutral (sigma = Inf on both axes), 2000
#        isolated demes, 20 microsites, mortality 1, ne_ratio 1, G with correlation 0.5,
#        t = 20: the covariance among demes of the genetic means B has tr(B) within 10% of
#        t tr(G) / N, and the largest difference between the correlations of B and G is at
#        most 0.1.
#   LM3. Drift with overlapping generations (mortality 0.5), otherwise as LM2: shape of B as
#        in LM2 (0.1), and tr(B) within 10% of the sum, over the two axes, of the variance
#        among demes from the one-trait lottery with G_11 and with G_22 (2000 demes each).
#   LM4. Selection: the design of criterion V7 of data-raw/validation_individuals_mv.R (two
#        sites, G, E, plasticity, sigma and env as there), lottery with 100000 microsites,
#        r_max = 50 on axis 1, ne_ratio = Inf, m = 0.005, 0.02, 0.05 and 0.1: with
#        immigrant_selection FALSE, the equilibrium divergence (mean over steps 151 to 300) is
#        within 1% of d* on both axes; with "two_class", within 1% of the two-class recursion
#        of data-raw/validation_individuals_v7_posthoc.R (the original T2 of
#        data-raw/validation_two_class.R).
# Everything is reported, failures included.
#
# Run from the root of the package: Rscript data-raw/validation_lottery_mv.R
# The results are saved in data-raw/validation_lottery_mv.rds.

# Settings ----
out_file <- "data-raw/validation_lottery_mv.rds"
demes <- 2000
microsites_drift <- 20
t_drift <- 20
G_drift <- matrix(c(1, 0.5, 0.5, 1), 2)

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
one_sp <- function(sigma, r_max) data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
alpha1 <- matrix(0.002, 1, 1, dimnames = list("sp1", "sp1"))

# LM1: two traits reduced to one
lm1 <- function() {
  ls <- landscape_points(cbind(c(0, 1, 2), c(0, 0, 1)), c(1, -1, 0.5), disp_scale = 0.8)
  env2 <- data.frame(axis1 = c(1, -1, 0.5), axis2 = c(0.3, -0.2, 0))
  start <- matrix(150L, 3, 1, dimnames = list(NULL, "sp1"))
  run <- function(two) {
    set.seed(11)
    if (two) {
      simulate_metacommunity(
        ls, list(axis1 = one_sp(1.5, 5), axis2 = one_sp(Inf, 1)), alpha1, dispersal = 0.1,
        n_steps = 40, seed_steps = integer(0), initial = start, record_steps = c(10, 25, 40),
        env = env2,
        evolution = evolution_control(genetic_var = diag(c(0.5, 0.3)),
                                      env_var = diag(c(0.2, 0.1)), ne_ratio = Inf,
                                      founder = FALSE),
        recruitment = "lottery", microsites = 200, mortality = 0.5)
    } else {
      simulate_metacommunity(
        ls, one_sp(1.5, 5), alpha1, dispersal = 0.1, n_steps = 40, seed_steps = integer(0),
        initial = start, record_steps = c(10, 25, 40),
        evolution = evolution_control(genetic_var = 0.5, env_var = 0.2, ne_ratio = Inf,
                                      founder = FALSE),
        recruitment = "lottery", microsites = 200, mortality = 0.5)
    }
  }
  a <- run(TRUE)
  b <- run(FALSE)
  h2 <- a$evolution$history
  h1 <- b$evolution$history
  diff_mean <- max(abs(h2[, , "axis1", ] - h1[, 1, ]), na.rm = TRUE)
  list(abundance_identical = identical(a$abundance, b$abundance), max_diff = diff_mean,
       pass = identical(a$abundance, b$abundance) && diff_mean <= 1e-12)
}

# among-deme covariance of the genetic means at the last step, neutral, isolated demes
drift_run <- function(G, mortality, seed) {
  set.seed(seed)
  two <- is.matrix(G)
  traits <- if (two) list(axis1 = one_sp(Inf, 5), axis2 = one_sp(Inf, 5)) else one_sp(Inf, 5)
  sim <- simulate_metacommunity(
    landscape_implicit(demes), traits, alpha1, dispersal = 0, n_steps = t_drift,
    seed_steps = integer(0),
    initial = matrix(microsites_drift, demes, 1, dimnames = list(NULL, "sp1")),
    env = if (two) data.frame(axis1 = rep(0, demes), axis2 = rep(0, demes)) else rep(0, demes),
    evolution = evolution_control(genetic_var = G, env_var = if (two) diag(2) else 1,
                                  ne_ratio = 1),
    recruitment = "lottery", microsites = microsites_drift, mortality = mortality)
  g <- sim$evolution$genetic
  if (two) stats::cov(matrix(g, demes)) else stats::var(as.vector(g))
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()

  stamp("LM1")
  r1 <- lm1()
  print(r1)

  stamp("LM2")
  B2 <- drift_run(G_drift, 1, 21)
  expected2 <- t_drift * sum(diag(G_drift)) / microsites_drift
  r2 <- list(B = B2, trace_ratio = sum(diag(B2)) / expected2,
             shape = max(abs(stats::cov2cor(B2) - stats::cov2cor(G_drift))))
  r2$pass <- abs(r2$trace_ratio - 1) <= 0.1 && r2$shape <= 0.1
  print(r2)

  stamp("LM3")
  B3 <- drift_run(G_drift, 0.5, 31)
  uni <- drift_run(G_drift[1, 1], 0.5, 32) + drift_run(G_drift[2, 2], 0.5, 33)
  r3 <- list(B = B3, trace_ratio = sum(diag(B3)) / uni,
             shape = max(abs(stats::cov2cor(B3) - stats::cov2cor(G_drift))))
  r3$pass <- abs(r3$trace_ratio - 1) <= 0.1 && r3$shape <= 0.1
  print(r3)

  stamp("LM4")
  source("data-raw/validation_individuals_v7_posthoc.R", local = (v7 <- new.env()))
  r4 <- do.call(rbind, lapply(c(0.005, 0.02, 0.05, 0.1), function(m) {
    niche <- list(axis1 = one_sp(v7$sigma[1], 50), axis2 = one_sp(v7$sigma[2], 1))
    run <- function(imm) {
      set.seed(1)
      sim <- simulate_metacommunity(
        v7$ls, niche, alpha1, dispersal = m, n_steps = 300, seed_steps = integer(0),
        initial = v7$start, record_steps = 151:300, env = v7$env,
        evolution = evolution_control(genetic_var = v7$G, env_var = v7$E, plasticity = v7$b,
                                      ne_ratio = Inf, immigrant_selection = imm),
        recruitment = "lottery", microsites = 1e5)
      h <- sim$evolution$history
      rowMeans(h[1, 1, , ] - h[2, 1, , ])
    }
    merged <- run(FALSE)
    two <- run("two_class")
    exp_merged <- v7$dstar(m)
    exp_two <- v7$two_class(m) * v7$dstar(m)
    data.frame(m = m, axis = 1:2, merged = merged, dstar = exp_merged,
               rel_merged = merged / exp_merged - 1, two_class = two, recursion = exp_two,
               rel_two = two / exp_two - 1,
               pass = abs(merged / exp_merged - 1) <= 0.01 & abs(two / exp_two - 1) <= 0.01)
  }))
  print(r4, digits = 4)

  pass <- c(LM1 = r1$pass, LM2 = r2$pass, LM3 = r3$pass, LM4 = all(r4$pass))
  saveRDS(list(lm1 = r1, lm2 = r2, lm3 = r3, lm4 = r4, pass = pass,
               elapsed_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          out_file)
  stamp(paste(names(pass), pass, collapse = ", "))
}
