# Cost of the case of data-raw/ibm_prototype.R in IBMPopSim (1.1.0, CRAN, MIT; Giorgi, Kaakai &
# Lemaire), for criterion L-c of that script. IBMPopSim is not a dependency of comdynamite;
# install it in a separate library and point R_LIBS to it to run this script.
#
# IBMPopSim simulates in continuous time with Poisson events, so the case is translated, not
# copied (the translation was fixed before running, 2026-11-30):
# * individuals carry patch, species, breeding value and phenotype;
# * birth at rate r_max exp(-(E - z)^2 / (2 sigma^2)) per unit time, with the offspring
#   keeping the breeding value of its parent plus a segregation deviation of variance G / 2
#   (an asexual stand-in for the sexual mode, since a birth event sees one parent only), a
#   new non-genetic deviation of variance 4, and dispersal with probability 10 / 400 to a
#   patch drawn from the kernel exp(-distance / 0.5);
# * death by interaction with every other individual of the same patch at rate r_max / 400,
#   so that a patch at the optimum holds about 400 individuals; the default randomised
#   algorithm draws partners from the whole population, so most candidate deaths are
#   rejected, which is the cost of local interaction in IBMPopSim;
# * no patch extinction (a rare event, of little weight in the cost).
# One generation is taken as the mean lifespan at equilibrium, 1 / r_max = 0.2 time units, so
# that about 40,000 births and 40,000 deaths occur per generation, as in the discrete engine.
# The time to compile the model is reported apart from the time to simulate.
#
# Result (2026-11-30, 100 generations, Apple M5 Pro): 2.3 s to compile and 0.072 s per
# generation to simulate, with about 378 individuals per patch at the end. Of 365 million
# proposed events, 7.2 million (2%) were accepted, since partners of interaction are drawn
# from the whole population. The pure R engine of data-raw/ibm_prototype.R was 6 to 9 times
# faster, so IBMPopSim fails criterion L-c.
#
# Run from the root of the package: R_LIBS=<library with IBMPopSim> Rscript
# data-raw/ibm_prototype_ibmpopsim.R. GENERATIONS (default 100) changes the length.
suppressMessages(devtools::load_all(".", quiet = TRUE))
options(comdynamite.cite = FALSE)
library(IBMPopSim)
generations <- as.numeric(Sys.getenv("GENERATIONS", "100"))

set.seed(1)
side <- 10
xy <- expand.grid(x = seq_len(side) - 1, y = seq_len(side) - 1)
env <- sample(rep(c(40, 60), side^2 / 2))
d <- as.matrix(dist(xy))
k <- exp(-d / 0.5)
diag(k) <- 0
k <- k / rowSums(k)
cum <- t(apply(k, 1, cumsum))
cum[, side^2] <- 1

n0 <- 400
patch0 <- rep(seq_len(side^2) - 1L, each = n0)
species0 <- ifelse(env[patch0 + 1] == 40, 0L, 1L)
bv0 <- c(40, 60)[species0 + 1] + rnorm(length(patch0), 0, 2)
pop_df <- data.frame(birth = 0, death = as.double(NA), patch = patch0, species = species0,
                     bv = bv0, z = bv0 + rnorm(length(patch0), 0, 2))
pop <- population(pop_df)

params <- list(env = env, cum = cum, r_max = 5, sigma = 20, half_g_sd = sqrt(2),
               e_sd = 2, p_disp = 10 / 400, c_death = 5 / 400, n_patch = side^2)

birth <- mk_event_individual(
  type = "birth",
  intensity_code = "result = r_max * exp(-pow(env[I.patch] - I.z, 2) / (2 * sigma * sigma));",
  kernel_code = "newI.species = I.species;
                 newI.bv = CNorm(I.bv, half_g_sd);
                 newI.z = CNorm(newI.bv, e_sd);
                 newI.patch = I.patch;
                 if (CUnif() < p_disp) {
                   double u = CUnif();
                   int j = 0;
                   while (j < n_patch - 1 && cum(I.patch, j) < u) j++;
                   newI.patch = j;
                 }")
death <- mk_event_interaction(
  type = "death",
  interaction_code = "result = (I.patch == J.patch) ? c_death : 0.;")

if (sys.nframe() == 0) {
  t0 <- Sys.time()
  model <- mk_model(characteristics = get_characteristics(pop), events = list(birth, death),
                    parameters = params)
  compile_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  t1 <- Sys.time()
  out <- popsim(model, pop, events_bounds = c(birth = params$r_max, death = params$c_death),
                parameters = params, time = generations * 0.2, seed = 2)
  sim_s <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  alive <- population_alive(out$population, t = generations * 0.2)
  res <- list(compile_seconds = compile_s, simulate_seconds = sim_s,
              seconds_per_generation = sim_s / generations, generations = generations,
              alive_end = nrow(alive), per_patch = summary(as.vector(table(alive$patch))),
              logs = out$logs, date = Sys.Date(),
              versions = c(IBMPopSim = as.character(packageVersion("IBMPopSim")),
                           R = as.character(getRversion())))
  saveRDS(res, "data-raw/ibm_prototype_ibmpopsim.rds", compress = "xz")
  cat("compile:", round(compile_s, 1), "s; simulate:", round(sim_s, 1), "s;",
      signif(sim_s / generations, 3), "s per generation;", nrow(alive), "alive\n")
  print(res$per_patch)
  print(out$logs)
}
