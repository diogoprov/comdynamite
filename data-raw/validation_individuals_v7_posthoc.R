# POST HOC analysis of criterion V7 of data-raw/validation_individuals_mv.R, run after its
# results were seen; it is not part of the validation and fixes no criterion. V7 passed, but
# the individual engine gave an equilibrium divergence between two sites about 6% above the
# population engine and above d*, the equilibrium of the recursion of the population engine,
# on both axes. This script asks why. All data are simulated. Same parameters as V7.
#
# (1) The individual engine (selection on fecundity, labile plasticity, 2000 microsites per
#     site, 6 replicates of 300 generations, generations 151 to 300) at m = 0, 0.005, 0.02,
#     0.05 and 0.1, with sexual inheritance, and with clonal inheritance at m = 0.02 and 0.05.
# (2) The population engine with `immigrant_selection` FALSE (the default) and TRUE.
# (3) A deterministic recursion with two classes: the adults of a site are residents
#     (1 - m) and immigrants (m), each Gaussian with its own genetic mean and covariance G;
#     selection on fecundity reweights each class by its mean Gaussian fitness and shifts its
#     mean by K (e - p); the offspring take the mean of the selected mixture (the midparent of
#     two parents drawn from it) and form one class. Merging the classes before selection
#     gives the recursion of the population engine.
#
# Result (2026-12-03). Ratio of the divergence to d* on the two axes:
#   m       individual (sexual)   two-class recursion   population, immigrant_selection TRUE
#   0       1.007, 0.992          -                     -
#   0.005   1.033, 1.011          1.032, 1.020          1.059, 1.038
#   0.02    1.072, 1.044          1.061, 1.051          1.141, 1.118
#   0.05    1.050, 1.058          1.058, 1.054          1.185, 1.173
#   0.1     1.031, 1.028          1.041, 1.039          1.212, 1.205
# The population engine with the default gave 0.994 to 1.005. With clonal inheritance the
# individual engine gave 1.338, 1.164 (m = 0.02) and 1.336, 1.154 (m = 0.05).
# Reading: the excess vanishes without migration and is reproduced, within about one
# percentage point, by the two-class recursion. In the individual engine immigrants are
# selected as a distinct group, with their own breeding values and lower fecundity, before
# recombination merges them with residents; the population engine, by default, merges them
# first and selects the mixed mean. The remaining point agrees with the realised covariance
# within sites slightly above G. With clonal inheritance the immigrant lineages keep their
# identity and the excess is larger; selecting immigrants before mixing in the population
# engine (`immigrant_selection = TRUE`) overshoots the individual engine with sexual
# inheritance, since recombination dilutes the immigrant group after one generation.
#
# Usage, from the root of the package: Rscript data-raw/validation_individuals_v7_posthoc.R

options(comdynamite.cite = FALSE)
devtools::load_all(quiet = TRUE)

G <- matrix(c(1, 0.4, 0.4, 0.8), 2)
E <- matrix(c(0.6, -0.3, -0.3, 1.2), 2)
b <- c(0.3, 0.1)
sigma <- c(5, 4)
n <- 2000
env <- data.frame(axis1 = c(2, -2), axis2 = c(1, -1))
ls <- landscape_points(cbind(c(0, 1), c(0, 0)), env$axis1, disp_scale = 0.5)
one <- function(sigma, r_max = 1) {
  data.frame(optimum = 0, sigma = sigma, r_max = r_max, row.names = "sp1")
}
niche <- list(axis1 = one(sigma[1], 5), axis2 = one(sigma[2]))
start <- matrix(n, 2, 1, dimnames = list(NULL, "sp1"))
P <- G + E
A <- solve(diag(sigma^2) + P)
K <- G %*% A
d_env <- unlist(env[1, ] - env[2, ])

# d*, the equilibrium of the recursion of the population engine
dstar <- function(m) {
  as.vector(solve(diag(2) - (1 - 2 * m) * (diag(2) - K)) %*%
              ((1 - 2 * m) * K %*% ((1 - b) * d_env)))
}
# divergence of the mean genetic values between the sites, averaged over recorded steps
divergence <- function(sim) {
  h <- sim$evolution$history
  rowMeans(h[1, 1, , ] - h[2, 1, , ])
}

# (1) the individual engine
individual <- function(m, inheritance = "sexual", reps = 6, t = 300) {
  runs <- parallel::mclapply(seq_len(reps), function(i) {
    set.seed(9000 + i)
    divergence(simulate_individuals(
      ls, niche, start, dispersal = m, n_steps = t, record_steps = 151:t, env = env,
      evolution = evolution_control(genetic_var = G, env_var = E, plasticity = b),
      control = individual_control(selection = "fecundity", microsites = n,
                                   plasticity = "labile", inheritance = inheritance)))
  }, mc.cores = min(reps, parallel::detectCores()))
  rowMeans(sapply(runs, identity)) / dstar(m)
}

# (2) the population engine
population <- function(m, immigrant_selection) {
  set.seed(1)
  divergence(simulate_metacommunity(
    ls, niche, matrix(0.002, 1, 1, dimnames = list("sp1", "sp1")), dispersal = m,
    n_steps = 300, seed_steps = integer(0), initial = start, record_steps = 151:300,
    env = env,
    evolution = evolution_control(genetic_var = G, env_var = E, plasticity = b,
                                  ne_ratio = Inf,
                                  immigrant_selection = immigrant_selection))) / dstar(m)
}

# (3) the two-class recursion; `a` holds the genetic means of the offspring of each site
# (rows) before dispersal
two_class <- function(m, steps = 3000) {
  fitness <- function(d) exp(-0.5 * sum(d * (A %*% d)))
  e <- as.matrix(env)
  a <- matrix(0, 2, 2)
  for (i in seq_len(steps)) {
    new <- a
    for (s in 1:2) {
      o <- 3 - s
      plastic <- b * e[s, ]  # E0 = 0
      d_res <- e[s, ] - (a[s, ] + plastic)
      d_imm <- e[s, ] - (a[o, ] + plastic)
      w_res <- (1 - m) * fitness(d_res)
      w_imm <- m * fitness(d_imm)
      new[s, ] <- (w_res * (a[s, ] + K %*% d_res) + w_imm * (a[o, ] + K %*% d_imm)) /
        (w_res + w_imm)
    }
    a <- new
  }
  # the adults after dispersal, the state recorded by both engines
  ((1 - m) * a[1, ] + m * a[2, ] - ((1 - m) * a[2, ] + m * a[1, ])) / dstar(m)
}

if (sys.nframe() == 0) {
  show <- function(label, x) cat(sprintf("%-40s %.3f, %.3f\n", label, x[1], x[2]))
  for (m in c(0, 0.005, 0.02, 0.05, 0.1)) {
    show(sprintf("m = %.3f individual, sexual", m), individual(m))
    if (m > 0) {
      show(sprintf("m = %.3f two-class recursion", m), two_class(m))
      show(sprintf("m = %.3f population, default", m), population(m, FALSE))
      show(sprintf("m = %.3f population, immigrant selection", m), population(m, TRUE))
    }
  }
  for (m in c(0.02, 0.05)) show(sprintf("m = %.3f individual, clonal", m), individual(m, "clonal"))
}
