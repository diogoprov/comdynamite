# Validation of `immigrant_selection = "two_class"` in the population engine
# (simulate_metacommunity() with evolution). All data are simulated.
#
# Background (investigated 2026-12-04, before this option existed). By default the population
# engine merges immigrants and residents into one mean and then selects it. In the
# individual-based engine (simulate_individuals()) immigrants reproduce with their own breeding
# values, so they are selected as a distinct group before recombination merges them with
# residents. With two sites, one trait and the width W = sigma^2 + P = 1, the merged model
# underestimated the equilibrium divergence of the individual engine by up to 2.4 times when
# the optima differ by D = 2 to 4, and, with Beverton-Holt demography, one site collapsed into
# a sink adapted to the other site (divergence 0), whereas the individual engine kept both
# sites full and adapted. A deterministic recursion with two classes (residents and immigrants,
# each reweighted by its mean fitness and shifted by its own response before the offspring
# merge) reproduced the individual engine within 3% in 4 of 5 cases.
#
# The option. With `immigrant_selection = "two_class"`, the residents and the immigrants of a
# population keep separate genetic means (and phenotypes) from gene flow to the next selection
# step. There each class has its mean Gaussian fitness in the site, w_c, with the width of the
# growth rate (sigma^2 + P, or Omega + P with several traits), and is shifted by its own
# response G (sigma^2 + P)^-1 (e - p_c); the new mean is the mean of the shifted classes
# weighted by (1 - q) w_res and q w_imm, with q the share of immigrants by number. The growth
# rate of the population is r_max times the cost of the variance times (1 - q) w_res + q w_imm.
# The mean recorded after dispersal is the mean of the two classes weighted by their numbers.
#
# Criteria, fixed and committed before running (2026-12-04):
#   T0. Unchanged defaults: `immigrant_selection = FALSE` and `TRUE` give results identical,
#       bit for bit, to the package before the option (main at f411ef90), for 4 cases (one
#       trait and two traits, each with FALSE and TRUE). Checked in the tests of the package
#       against stored digests; this script only reports them.
#   T1. One trait, demography held constant (recruitment = "lottery", 100000 microsites, r_max =
#       50, ne_ratio = Inf): the equilibrium divergence between the two sites (mean over steps
#       401 to 800) is within 1% of the two-class recursion, in the five cells below.
#   T2. Two traits, the design of criterion V7 of data-raw/validation_individuals_mv.R (G, E,
#       plasticity, sigma and env as there, m = 0.005, 0.02, 0.05 and 0.1), lottery with 100000
#       microsites and r_max = 50 on axis 1: within 1% of the two-class recursion of
#       data-raw/validation_individuals_v7_posthoc.R on both axes.
#   T3. Against the individual engine (selection on fecundity, sexual inheritance, 2000
#       microsites, r_max = 5, 4 replicates of 800 generations, steps 401 to 800), with the
#       population engine on lottery with 2000 microsites: within 5% in cells 2 to 5. Cell 1
#       (weak selection, K = 0.05, D = 2), where the recursion already fell 20% short of the
#       individual engine, is reported without a criterion.
#   T4. Beverton-Holt demography (the default, a_ii = 0.002, r_max = 5): with "two_class", at
#       the last step the smaller population is at least half the larger one in cells 1, 4 and
#       5, where the merged default collapses one site.
# Amendment to T2, before the validation was run (2026-12-04): the engine does not yet allow
#   `recruitment = "lottery"` with several traits, so T2 as written stops with an error. T2
#   uses Beverton-Holt instead, with a_ii = 2e-5 and r_max = 5 on axis 1 (about 170000
#   individuals per site, so that drift-free demography stays nearly symmetric), with the
#   same tolerance of 1%. The implementer had run a smoke check of this setting (deviations
#   up to 0.1%) before the amendment, so T2 is not blind.
# Cells (K = G / W, m, D): 1 (0.05, 0.05, 2); 2 (0.2, 0.1, 2); 3 (0.05, 0.01, 4);
# 4 (0.5, 0.2, 4); 5 (0.2, 0.05, 4). G = K, E = min(K, 0.2), sigma^2 = 1 - G - E.
# Everything is reported, failures included.
#
# Run from the root of the package: Rscript data-raw/validation_two_class.R
# The results are saved in data-raw/validation_two_class.rds.

library(parallel)

# Settings ----
n_cores <- 8
out_file <- "data-raw/validation_two_class.rds"
cells <- data.frame(K = c(0.05, 0.2, 0.05, 0.5, 0.2), m = c(0.05, 0.1, 0.01, 0.2, 0.05),
                    D = c(2, 2, 4, 4, 4))
t_end <- 800
rec <- 401:800
reps <- 4

stamp <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
}
one_sp <- function(sigma, r_max) data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
cell_par <- function(r) {
  K <- cells$K[r]
  G <- K
  E <- min(K, 0.2)
  list(K = K, m = cells$m[r], D = cells$D[r], G = G, E = E, sigma = sqrt(1 - G - E),
       ls = landscape_points(cbind(c(0, 1), c(0, 0)), c(cells$D[r] / 2, -cells$D[r] / 2),
                             disp_scale = 0.5))
}

# two-class recursion, one trait, W = 1; divergence of the adults after dispersal
recursion_1 <- function(K, m, D, steps = 50000) {
  e <- c(D / 2, -D / 2)
  a <- c(0, 0)
  w <- function(d) exp(-d^2 / 2)
  for (i in seq_len(steps)) {
    new <- a
    for (s in 1:2) {
      o <- 3 - s
      dr <- e[s] - a[s]
      di <- e[s] - a[o]
      wr <- (1 - m) * w(dr)
      wi <- m * w(di)
      new[s] <- (wr * (a[s] + K * dr) + wi * (a[o] + K * di)) / (wr + wi)
    }
    if (max(abs(new - a)) < 1e-14) {
      a <- new
      break
    }
    a <- new
  }
  (1 - 2 * m) * (a[1] - a[2])
}

divergence <- function(sim) {
  h <- sim$evolution$history
  if (length(dim(h)) == 4) rowMeans(h[1, 1, , ] - h[2, 1, , ]) else mean(h[1, 1, ] - h[2, 1, ])
}

population <- function(p, recruitment, microsites = NULL, r_max = 5, imm = "two_class",
                       seed = 1) {
  set.seed(seed)
  simulate_metacommunity(
    p$ls, one_sp(p$sigma, r_max), matrix(0.002, 1, 1, dimnames = list("sp1", "sp1")),
    dispersal = p$m, n_steps = t_end, seed_steps = integer(0),
    initial = matrix(2000, 2, 1, dimnames = list(NULL, "sp1")), record_steps = rec,
    evolution = evolution_control(genetic_var = p$G, env_var = p$E, ne_ratio = Inf,
                                  immigrant_selection = imm),
    recruitment = recruitment, microsites = microsites)
}

individual <- function(p, r) {
  out <- mclapply(seq_len(reps), function(i) {
    set.seed(100 * r + i)
    divergence(simulate_individuals(
      p$ls, one_sp(p$sigma, 5), matrix(2000, 2, 1, dimnames = list(NULL, "sp1")),
      dispersal = p$m, n_steps = t_end, record_steps = rec,
      evolution = evolution_control(genetic_var = p$G, env_var = p$E),
      control = individual_control(selection = "fecundity", microsites = 2000)))
  }, mc.cores = min(reps, n_cores))
  unlist(out)
}

if (sys.nframe() == 0) {
  options(comdynamite.cite = FALSE)
  devtools::load_all(quiet = TRUE)
  t0 <- Sys.time()

  # T1, T3, T4: one trait
  one <- do.call(rbind, lapply(seq_len(nrow(cells)), function(r) {
    stamp("cell ", r)
    p <- cell_par(r)
    expected <- recursion_1(p$K, p$m, p$D)
    t1 <- divergence(population(p, "lottery", 1e5, r_max = 50))
    t3 <- divergence(population(p, "lottery", 2000))
    ibm <- individual(p, r)
    bh <- population(p, "beverton_holt")
    bh_default <- population(p, "beverton_holt", imm = FALSE)
    ab <- drop(bh$abundance)
    data.frame(cell = r, K = p$K, m = p$m, D = p$D, recursion = expected,
               t1 = t1, t1_rel = t1 / expected - 1, pass_t1 = abs(t1 / expected - 1) <= 0.01,
               t3 = t3, ibm = mean(ibm), ibm_se = stats::sd(ibm) / sqrt(reps),
               t3_rel = t3 / mean(ibm) - 1,
               pass_t3 = if (r == 1) NA else abs(t3 / mean(ibm) - 1) <= 0.05,
               bh_divergence = divergence(bh), bh_default_divergence = divergence(bh_default),
               bh_ratio = min(ab) / max(ab),
               pass_t4 = if (r %in% c(1, 4, 5)) min(ab) / max(ab) >= 0.5 else NA)
  }))
  print(one, digits = 4)

  # T2: two traits, the design of V7
  stamp("T2")
  source("data-raw/validation_individuals_v7_posthoc.R", local = (v7 <- new.env()))
  t2 <- do.call(rbind, lapply(c(0.005, 0.02, 0.05, 0.1), function(m) {
    expected <- v7$two_class(m) * v7$dstar(m)
    niche <- list(axis1 = one_sp(v7$sigma[1], 5), axis2 = one_sp(v7$sigma[2], 1))
    set.seed(1)
    sim <- simulate_metacommunity(
      v7$ls, niche, matrix(2e-5, 1, 1, dimnames = list("sp1", "sp1")), dispersal = m,
      n_steps = 300, seed_steps = integer(0), initial = v7$start, record_steps = 151:300,
      env = v7$env,
      evolution = evolution_control(genetic_var = v7$G, env_var = v7$E, plasticity = v7$b,
                                    ne_ratio = Inf, immigrant_selection = "two_class"))
    got <- divergence(sim)
    data.frame(m = m, axis = 1:2, recursion = expected, got = got, rel = got / expected - 1,
               pass_t2 = abs(got / expected - 1) <= 0.01)
  }))
  print(t2, digits = 4)

  pass <- c(T1 = all(one$pass_t1), T2 = all(t2$pass_t2), T3 = all(one$pass_t3, na.rm = TRUE),
            T4 = all(one$pass_t4, na.rm = TRUE))
  saveRDS(list(one_trait = one, two_traits = t2, pass = pass,
               elapsed_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          out_file)
  stamp("T1 ", pass["T1"], ", T2 ", pass["T2"], ", T3 ", pass["T3"], ", T4 ", pass["T4"])
}
