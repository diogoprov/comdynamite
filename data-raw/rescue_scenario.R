# The scenario of question 27 (dev/plano-pergunta-27.md), shared by data-raw/rescue_factorial.R
# and data-raw/rescue_factorial_analysis.R. It is the scenario of data-raw/rescue_pilot.R, with
# the rate of change fixed in units of the environment per step, as the pilot decided.
#
# 25 sites in one of three topologies (grid, random points, river), with the kernel tuned so
# that every topology has the same mean effective number of destinations of an emigrant,
# exp(entropy) of its row of the dispersal matrix; an environmental gradient from 0 to 100;
# species with optima spread along it, competing by the overlap of their niches; assembly with
# seeds in the first 10 steps; change from step T0 on, gradual (a trend of RATE per step) or
# abrupt (the same total shift at T0), measured HORIZON steps later.

N_SITES <- 25
CONNECTIVITY <- 4 # mean effective number of destinations of an emigrant
T0 <- 101
HORIZON <- 50
N_STEPS <- T0 + HORIZON - 1
RATE <- 0.45 # units of the environment per step (pilot, part 4)

effective_destinations <- function(p) {
  h <- -rowSums(ifelse(p > 0, p * log(p), 0))
  mean(exp(h))
}

# the scale of the kernel that gives the target connectivity, found on a log scale
tune <- function(make) {
  f <- function(log_s) effective_destinations(make(exp(log_s))$dispersal) - CONNECTIVITY
  exp(stats::uniroot(f, c(-6, 6), tol = 1e-4)$root)
}

rescale <- function(x) 100 * (x - min(x)) / (max(x) - min(x))

make_landscape <- function(topology) {
  side <- sqrt(N_SITES)
  switch(topology,
    grid = {
      make <- function(s) landscape_grid(side, disp_scale = s, torus = FALSE)
      env <- make(1)$env
      ls <- make(tune(make))
      ls$env <- rescale(env)
      ls
    },
    points = {
      xy <- cbind(x = stats::runif(N_SITES, 0, side), y = stats::runif(N_SITES, 0, side))
      env <- rescale(xy[, "x"] + stats::rnorm(N_SITES, 0, side / 10))
      make <- function(s) landscape_points(xy, env, disp_scale = s)
      make(tune(make))
    },
    river = {
      net <- river_network(N_SITES)
      make <- function(s) landscape_river(net, scale_down = s)
      env <- make(1)$env
      ls <- make(tune(make))
      ls$env <- rescale(env)
      ls
    })
}

make_traits <- function(n_species) {
  species_traits(n_species, optima = seq(10, 90, length.out = n_species), sigma_mean = 15,
                 sigma_sd = 3)
}

env_change <- function(env, rate, change) {
  e <- env_over_time(env, N_STEPS, sd = 0, trend = rate, start = T0)
  if (change == "abrupt") e[, T0:N_STEPS] <- env + rate * HORIZON
  e
}

# one cell of the factorial as the function of a counterfactual that rescue_partition() runs
scenario <- function(topology, dispersal, genetic_var, change, n_species, inter) {
  force(list(topology, dispersal, genetic_var, change, n_species, inter))
  function(cf) {
    ls <- make_landscape(topology)
    tr <- make_traits(n_species)
    simulate_metacommunity(ls, tr, competition_matrix(type = "trait", traits = tr,
                                                      inter_max = inter),
                           dispersal = dispersal, n_steps = N_STEPS, seed_steps = 1:10,
                           env_time = env_change(ls$env, RATE, change),
                           evolution = evolution_control(genetic_var), counterfactual = cf)
  }
}

# the outcomes: the three of rescue_partition(), and two descriptions of the start that are the
# same in the 12 combinations of a replicate (species present and mean local richness at T0)
OUTCOMES <- c(rescue_builtin_outcomes(),
              list(species_t0 = function(start, end) sum(colSums(start) > 0),
                   local_t0 = function(start, end) mean(rowSums(start))))
