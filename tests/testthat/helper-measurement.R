# The cases of the regression test M0 of the measurement error and the sessions by groups of
# sites of sample_individuals() (#233): calls with the three sources and the arguments that
# existed before, which must give what they gave before the option. Each case is a function
# that sets its seed and returns the sample; the simulations of the sources "traits" and
# "evolution" are two of the cases of helper-individuals-natal.R (one and two traits), and
# those of the source "snapshot" are built here. The outputs of the code before the option
# (commit 7d6d8c1b) are in tests/testthat/fixtures/sample_pre_measurement.rds, written by
# data-raw/sample_pre_measurement_fixtures.R.
measurement_snapshot_sim <- function(two = FALSE, seed = 12001) {
  sizes <- c(8, 15, 30, 45)
  ls <- landscape_implicit(4)
  ls$env <- rep(50, 4)
  tr <- data.frame(optimum = 50, sigma = 20, r_max = 5, row.names = "sp1")
  control <- individual_control(selection = "fecundity", microsites = sizes,
                                snapshots = TRUE)
  set.seed(seed)
  if (!two) {
    return(simulate_individuals(ls, tr, cbind(sp1 = sizes), dispersal = 0.05, n_steps = 8,
                                record_steps = c(4, 8),
                                evolution = evolution_control(genetic_var = 4, env_var = 2),
                                control = control))
  }
  axis2 <- data.frame(optimum = 0, sigma = 5, r_max = 1, row.names = "sp1")
  simulate_individuals(ls, list(axis1 = tr, axis2 = axis2), cbind(sp1 = sizes),
                       dispersal = 0.05, n_steps = 8, record_steps = c(4, 8),
                       env = data.frame(axis1 = ls$env, axis2 = 0),
                       evolution = evolution_control(genetic_var = matrix(c(4, 1.5, 1.5, 2), 2),
                                                     env_var = diag(c(2, 1))),
                       control = control)
}

sample_pre_measurement_cases <- function() {
  runs <- individuals_pre_natal_cases()
  one <- runs$lottery_developmental_one()
  two <- runs$survival_developmental_two()
  snap_one <- measurement_snapshot_sim()
  snap_two <- measurement_snapshot_sim(two = TRUE, seed = 12002)
  case <- function(seed, sim, ...) {
    function() {
      set.seed(seed)
      suppressWarnings(sample_individuals(sim, ...))
    }
  }
  list(
    traits_one_step = case(12101, one, n = 5, local_adaptation = 0.5, population_sd = 1,
                           session_sd = 0.5, session = "visit"),
    traits_steps_visits = case(12102, one, n = 4, step = c(6, 12), visits = 3,
                               session_sd = 0.5, population_sd = 1),
    evolution_steps_visits = case(12103, one, n = 3, step = c(6, 12), visits = 2,
                                  session_sd = 1, session = "visit",
                                  intraspecific_sd = 0.5, source = "evolution"),
    evolution_two_traits = case(12104, two, n = 3, step = c(6, 12), visits = 2,
                                session_sd = 0.3, intraspecific_sd = c(0.1, 0.2),
                                source = "evolution"),
    snapshot_one_step = case(12105, snap_one, n = c(10, 10, 20, 50), source = "snapshot"),
    snapshot_two_traits = case(12106, snap_two, n = 12, step = c(4, 8), visits = 2,
                               session_sd = 0.4, session = "visit",
                               intraspecific_sd = c(0.1, 0.2), source = "snapshot"))
}
